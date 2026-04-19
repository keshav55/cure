"""
cure microservice — standalone FastAPI server.

Exposes the cure/ pipeline over HTTP so any caller (atrisos-backend, a
customer app, a CLI) can submit mutations and get back ranked neoantigens
and an mRNA vaccine memo without bundling MHCflurry/TensorFlow/BioPython.

Run:
    uvicorn server:app --host 0.0.0.0 --port 8787

Env:
    CURE_JOBS_DIR   where job artifacts are written (default: data/jobs)
    CURE_API_KEY    if set, require `X-Cure-Key: <value>` on requests
"""

import json
import logging
import os
import sys
import uuid
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import List, Optional

from fastapi import FastAPI, Header, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

JOBS_DIR = Path(os.environ.get("CURE_JOBS_DIR", HERE / "data" / "jobs"))
JOBS_DIR.mkdir(parents=True, exist_ok=True)
API_KEY = os.environ.get("CURE_API_KEY")

logger = logging.getLogger("cure_server")

app = FastAPI(
    title="cure",
    description="Personalized cancer vaccine pipeline. From tumor mutations to mRNA vaccine candidates.",
    version="0.2.0",
)

_executor = ThreadPoolExecutor(max_workers=int(os.environ.get("CURE_WORKERS", "2")), thread_name_prefix="cure-job")


# ── Auth helper ────────────────────────────────────────────────
def _require_key(x_cure_key: Optional[str]):
    if API_KEY and x_cure_key != API_KEY:
        raise HTTPException(401, "bad or missing X-Cure-Key header")


# ── Models ────────────────────────────────────────────────────
class MutationIn(BaseModel):
    gene: str = Field(..., description="HUGO gene symbol, e.g. TP53")
    protein_position: int = Field(..., ge=1)
    wildtype_aa: str = Field(..., min_length=1, max_length=1)
    mutant_aa: str = Field(..., min_length=1, max_length=1)


class AnalyzeRequest(BaseModel):
    patient_id: Optional[str] = None
    cancer_type: Optional[str] = None
    mutations: List[MutationIn]
    hla_alleles: Optional[List[str]] = Field(
        None,
        description="6 HLA class I alleles, e.g. ['A*02:01','A*01:01','B*07:02',...]. "
                    "If omitted, uses the generic default profile (flagged in the memo).",
    )
    top_n: int = Field(15, ge=1, le=50)


class JobSummary(BaseModel):
    job_id: str
    patient_id: str
    status: str
    submitted_at: str
    started_at: Optional[str] = None
    completed_at: Optional[str] = None
    mutation_count: int
    drivers_found: List[str] = []
    strong_binder_count: Optional[int] = None
    top_candidate: Optional[dict] = None
    error: Optional[str] = None


# ── Job helpers ───────────────────────────────────────────────
def _job_dir(job_id: str) -> Path:
    if not job_id.replace("-", "").isalnum():
        raise HTTPException(400, "invalid job_id")
    return JOBS_DIR / job_id


def _write_status(job_dir: Path, status: dict) -> None:
    (job_dir / "status.json").write_text(json.dumps(status, indent=2))


def _read_status(job_dir: Path) -> dict:
    path = job_dir / "status.json"
    if not path.exists():
        raise HTTPException(404, "job not found")
    return json.loads(path.read_text())


def _build_hla_profile(alleles: Optional[List[str]]):
    from hla_typing import DEFAULT_PROFILES, HLAProfile, parse_hla_input

    if not alleles:
        return DEFAULT_PROFILES["generic"], True

    parsed = parse_hla_input(",".join(alleles))
    a = [x for x in parsed if x.startswith("A*")] or ["A*02:01"]
    b = [x for x in parsed if x.startswith("B*")] or ["B*07:02"]
    c = [x for x in parsed if x.startswith("C*")] or ["C*07:01"]
    for lst in (a, b, c):
        if len(lst) == 1:
            lst *= 2
    return HLAProfile(hla_a=a[:2], hla_b=b[:2], hla_c=c[:2]), False


def _run_job(job_id: str, req: AnalyzeRequest) -> None:
    job_dir = _job_dir(job_id)
    status = _read_status(job_dir)
    status["status"] = "running"
    status["started_at"] = datetime.now(timezone.utc).isoformat()
    _write_status(job_dir, status)

    try:
        from pipeline import Mutation, resolve_protein_context
        from fast_pipeline import run_fast
        import generate_memo as gm

        profile, hla_placeholder = _build_hla_profile(req.hla_alleles)
        muts_raw = [m.model_dump() for m in req.mutations]
        muts = resolve_protein_context([Mutation(**m) for m in muts_raw])

        candidates = run_fast(muts, profile, top_n=req.top_n)
        results = [{
            "rank": c.rank,
            "peptide": c.peptide,
            "wildtype": c.wildtype,
            "gene": c.gene,
            "mutation_position": c.mutation_position,
            "length": c.length,
            "mhc_affinity_nm": c.mhc_affinity_nm,
            "mhc_presentation": c.mhc_presentation,
            "immunogenicity_score": 0.0,
            "mrna_sequence": c.mrna_sequence,
        } for c in candidates]
        (job_dir / "results.json").write_text(json.dumps(results, indent=2))
        (job_dir / "mutations.json").write_text(json.dumps(muts_raw, indent=2))

        known_drivers = {
            "TP53", "RB1", "ATRX", "MYC", "CDK4", "CDKN2A", "MDM2",
            "PIK3CA", "KRAS", "BRAF", "EGFR", "PTEN", "APC",
        }
        manifest = {
            "patient_id": status["patient_id"],
            "study": "submitted via /analyze",
            "cancer_type": req.cancer_type or "unspecified",
            "sample_id": status["patient_id"],
            "mutation_count": len(muts_raw),
            "drivers_found": sorted({m["gene"] for m in muts_raw if m["gene"] in known_drivers}),
            "hla_note": (
                "HLA not supplied. Using generic placeholder profile; production "
                "should call HLA from the patient's own WGS/WES."
                if hla_placeholder
                else "HLA supplied by caller."
            ),
        }
        (job_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))

        alleles = sorted(profile.all_alleles)
        memo_md = gm.render(muts_raw, results, manifest, alleles)
        (job_dir / "memo.md").write_text(memo_md)
        gm.write_html(memo_md, f"Cancer Vaccine Memo — {status['patient_id']}", job_dir / "memo.html")
        try:
            gm.write_pdf(job_dir / "memo.html", job_dir / "memo.pdf")
        except Exception as e:
            logger.warning(f"pdf failed: {e}")

        strong = sum(1 for r in results if r["mhc_affinity_nm"] < 500)
        status.update({
            "status": "completed",
            "completed_at": datetime.now(timezone.utc).isoformat(),
            "drivers_found": manifest["drivers_found"],
            "strong_binder_count": strong,
            "top_candidate": results[0] if results else None,
        })
        _write_status(job_dir, status)
    except Exception as e:
        logger.exception(f"job {job_id} failed")
        status.update({
            "status": "failed",
            "completed_at": datetime.now(timezone.utc).isoformat(),
            "error": str(e),
        })
        _write_status(job_dir, status)


# ── Endpoints ─────────────────────────────────────────────────
@app.get("/health")
def health():
    return {"ok": True, "service": "cure", "version": "0.2.0"}


@app.post("/analyze", response_model=JobSummary)
def analyze(req: AnalyzeRequest, x_cure_key: Optional[str] = Header(None)):
    _require_key(x_cure_key)
    if not req.mutations:
        raise HTTPException(400, "at least one mutation is required")

    job_id = uuid.uuid4().hex[:12]
    job_dir = _job_dir(job_id)
    job_dir.mkdir(parents=True, exist_ok=True)

    patient_id = req.patient_id or f"patient-{job_id}"
    status = {
        "job_id": job_id,
        "patient_id": patient_id,
        "status": "queued",
        "submitted_at": datetime.now(timezone.utc).isoformat(),
        "started_at": None,
        "completed_at": None,
        "mutation_count": len(req.mutations),
        "drivers_found": [],
        "strong_binder_count": None,
        "top_candidate": None,
        "error": None,
    }
    _write_status(job_dir, status)
    _executor.submit(_run_job, job_id, req)
    return JobSummary(**status)


@app.get("/jobs/{job_id}", response_model=JobSummary)
def get_job(job_id: str, x_cure_key: Optional[str] = Header(None)):
    _require_key(x_cure_key)
    return JobSummary(**_read_status(_job_dir(job_id)))


@app.get("/jobs/{job_id}/results.json")
def get_results(job_id: str, x_cure_key: Optional[str] = Header(None)):
    _require_key(x_cure_key)
    path = _job_dir(job_id) / "results.json"
    if not path.exists():
        raise HTTPException(404, "results not ready")
    return json.loads(path.read_text())


@app.get("/jobs/{job_id}/memo.md")
def get_memo_md(job_id: str, x_cure_key: Optional[str] = Header(None)):
    _require_key(x_cure_key)
    path = _job_dir(job_id) / "memo.md"
    if not path.exists():
        raise HTTPException(404, "memo not ready")
    return FileResponse(path, media_type="text/markdown")


@app.get("/jobs/{job_id}/memo.html")
def get_memo_html(job_id: str, x_cure_key: Optional[str] = Header(None)):
    _require_key(x_cure_key)
    path = _job_dir(job_id) / "memo.html"
    if not path.exists():
        raise HTTPException(404, "memo not ready")
    return FileResponse(path, media_type="text/html")


@app.get("/jobs/{job_id}/memo.pdf")
def get_memo_pdf(job_id: str, x_cure_key: Optional[str] = Header(None)):
    _require_key(x_cure_key)
    path = _job_dir(job_id) / "memo.pdf"
    if not path.exists():
        raise HTTPException(404, "PDF not ready")
    return FileResponse(path, media_type="application/pdf")

"""
Fleet runner — process every TARGET-OS patient in one pass.

Takes the all_mutations.json dump (all 135 patients × 2627 mutations),
splits per patient, runs fast_pipeline.run_fast on each, generates a memo
for each, and writes a cross-patient summary report.

Usage:
    python fleet_runner.py \
        --input  data/target_os/all_mutations.json \
        --out    data/target_os/fleet \
        --hla-profile generic \
        --top 15

Runtime: ~30-60s per patient × N patients. 135 patients → ~60-120 min.
Parallelizes across processes (default: half of CPU cores).
"""
import argparse
import json
import re
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))


MISSENSE_TYPES = {"Missense_Mutation"}
KNOWN_DRIVERS = {
    "TP53", "RB1", "ATRX", "MYC", "CDK4", "CDKN2A", "MDM2",
    "PIK3CA", "KRAS", "BRAF", "EGFR", "PTEN", "APC", "H3F3A",
    "DLG2", "RUNX2", "WWOX", "NF1", "NF2",
}


def parse_protein_change(pc: str):
    m = re.match(r"^([A-Z])(\d+)([A-Z])$", pc or "")
    if not m:
        return None
    return m.group(1), int(m.group(2)), m.group(3)


def split_by_patient(all_muts: list) -> dict:
    """Return {patient_id: [mutation_dict, ...]} filtered to parsable missense."""
    by_pt = defaultdict(list)
    for m in all_muts:
        if m.get("mutationType") not in MISSENSE_TYPES:
            continue
        parsed = parse_protein_change(m.get("proteinChange", ""))
        if not parsed:
            continue
        wt, pos, mut = parsed
        by_pt[m["patientId"]].append({
            "gene": m["gene"]["hugoGeneSymbol"],
            "protein_position": pos,
            "wildtype_aa": wt,
            "mutant_aa": mut,
        })
    return by_pt


def build_manifest(patient_id: str, muts: list, study: str = "TARGET-OS (os_target_gdc, cBioPortal)") -> dict:
    genes = [m["gene"] for m in muts]
    drivers = sorted(set(g for g in genes if g in KNOWN_DRIVERS))
    return {
        "patient_id": patient_id,
        "study": study,
        "cancer_type": "Osteosarcoma",
        "sample_id": f"{patient_id}-01A",
        "mutation_count": len(muts),
        "drivers_found": drivers,
        "hla_note": "HLA not in source data. Using generic profile for fleet demo; production would call HLA from WES/WGS via optitype/arcasHLA.",
    }


def _process_one(args):
    """Worker: mutations → fast pipeline → memo → result summary."""
    pid, muts, out_dir, hla_profile_name, top_n = args
    try:
        from pipeline import Mutation, resolve_protein_context
        from fast_pipeline import run_fast
        from hla_typing import DEFAULT_PROFILES
        import generate_memo as gm

        t0 = time.perf_counter()
        pt_dir = Path(out_dir) / pid
        pt_dir.mkdir(parents=True, exist_ok=True)

        (pt_dir / "mutations.json").write_text(json.dumps(muts, indent=2))
        manifest = build_manifest(pid, muts)
        (pt_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))

        mut_objs = resolve_protein_context([Mutation(**m) for m in muts])
        profile = DEFAULT_PROFILES[hla_profile_name]

        candidates = run_fast(mut_objs, profile, top_n=top_n)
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

        (pt_dir / "results.json").write_text(json.dumps(results, indent=2))

        alleles = sorted(profile.all_alleles)
        memo_md = gm.render(muts, results, manifest, alleles)
        (pt_dir / "memo.md").write_text(memo_md)
        gm.write_html(memo_md, f"Cancer Vaccine Memo — {pid}", pt_dir / "memo.html")

        elapsed = time.perf_counter() - t0
        return {
            "patient_id": pid,
            "ok": True,
            "elapsed_s": round(elapsed, 1),
            "mutation_count": len(muts),
            "drivers": manifest["drivers_found"],
            "top_candidate": results[0] if results else None,
            "strong_binder_count": sum(1 for r in results if r["mhc_affinity_nm"] < 500),
        }
    except Exception as e:
        import traceback
        return {"patient_id": pid, "ok": False, "error": str(e), "tb": traceback.format_exc()}


def run_fleet(input_path: str, out_dir: str, hla_profile: str, top_n: int, workers: int, limit: int | None = None):
    t0 = time.perf_counter()
    all_muts = json.load(open(input_path))
    by_pt = split_by_patient(all_muts)
    print(f"patients found: {len(by_pt)}")

    pids = sorted(by_pt.keys())
    if limit:
        pids = pids[:limit]
        print(f"limiting to first {limit} patients")

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    jobs = [(pid, by_pt[pid], str(out_dir), hla_profile, top_n) for pid in pids]
    summaries = []
    done = 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(_process_one, j) for j in jobs]
        for fut in as_completed(futures):
            s = fut.result()
            summaries.append(s)
            done += 1
            if s.get("ok"):
                tc = s.get("top_candidate") or {}
                print(f"[{done}/{len(jobs)}] {s['patient_id']}  muts={s['mutation_count']:3d}  "
                      f"strong={s['strong_binder_count']:3d}  top={tc.get('peptide','-'):<12s} "
                      f"({tc.get('gene','-')})  drivers={s['drivers'] or '-'}  t={s['elapsed_s']}s")
            else:
                print(f"[{done}/{len(jobs)}] {s['patient_id']}  FAIL: {s.get('error')}")

    total_s = time.perf_counter() - t0
    summary_path = out_dir / "fleet_summary.json"
    payload = {
        "total_patients": len(pids),
        "succeeded": sum(1 for s in summaries if s.get("ok")),
        "failed": sum(1 for s in summaries if not s.get("ok")),
        "total_elapsed_s": round(total_s, 1),
        "hla_profile": hla_profile,
        "top_n_per_patient": top_n,
        "summaries": summaries,
    }
    summary_path.write_text(json.dumps(payload, indent=2))
    print(f"\nfleet done: {payload['succeeded']}/{payload['total_patients']} ok  "
          f"in {payload['total_elapsed_s']}s  → {summary_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="path to all_mutations.json (cBioPortal dump)")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--hla-profile", default="generic")
    ap.add_argument("--top", type=int, default=15)
    ap.add_argument("--workers", type=int, default=4, help="parallel patient workers")
    ap.add_argument("--limit", type=int, default=None, help="process only the first N patients (for smoke test)")
    args = ap.parse_args()
    run_fleet(args.input, args.out, args.hla_profile, args.top, args.workers, args.limit)


if __name__ == "__main__":
    main()

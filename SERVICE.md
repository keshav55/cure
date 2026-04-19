# cure service

Personalized cancer vaccine microservice. From tumor mutations to mRNA vaccine candidates.

Runs as a standalone FastAPI app. Call it from any client (atrisos-backend, a
customer workspace, a CLI). Nothing else in the Atris tree needs to bundle
MHCflurry / TensorFlow / BioPython.

## Run locally

```bash
pip install -r requirements.txt
mhcflurry-downloads fetch models_class1 models_class1_presentation
uvicorn server:app --host 0.0.0.0 --port 8787
```

## Run in Docker

```bash
docker build -t cure:latest .
docker run -p 8787:8787 -e CURE_API_KEY=your-key cure:latest
```

## Endpoints

| Method | Path                               | What |
|--------|------------------------------------|------|
| GET    | `/health`                          | liveness |
| POST   | `/analyze`                         | submit mutations, returns `job_id` |
| GET    | `/jobs/{job_id}`                   | job status + top candidate summary |
| GET    | `/jobs/{job_id}/results.json`      | ranked neoantigen list |
| GET    | `/jobs/{job_id}/memo.md`           | markdown memo |
| GET    | `/jobs/{job_id}/memo.html`         | styled HTML memo |
| GET    | `/jobs/{job_id}/memo.pdf`          | PDF memo (if Chrome available) |

Auth: set `CURE_API_KEY=<value>` to require `X-Cure-Key: <value>` on all calls.

## Analyze payload

```json
{
  "patient_id": "pt-123",
  "cancer_type": "Osteosarcoma",
  "mutations": [
    {"gene": "TP53", "protein_position": 175, "wildtype_aa": "R", "mutant_aa": "H"},
    {"gene": "KRAS", "protein_position": 12,  "wildtype_aa": "G", "mutant_aa": "V"}
  ],
  "hla_alleles": ["A*02:01","A*01:01","B*07:02","B*08:01","C*07:01","C*07:02"],
  "top_n": 15
}
```

If `hla_alleles` is omitted, the service uses a generic placeholder and
flags it in the memo. Production callers should supply the patient's HLA
typed from WGS/WES.

## Client

Two-liner from Python:

```python
import requests
j = requests.post("http://localhost:8787/analyze", json={...}).json()
print(requests.get(f"http://localhost:8787/jobs/{j['job_id']}/memo.md").text)
```

## What's in this repo

- `pipeline.py` — full clinical-grade pipeline (slow, v3 ensemble scorer)
- `fast_pipeline.py` — batched MHCflurry, ~30s per patient (ranking by presentation score)
- `fleet_runner.py` — runs pipeline across many patients in parallel
- `fleet_summary.py` — cross-patient analytics report
- `generate_memo.py` — markdown + HTML + PDF memo rendering
- `server.py` — FastAPI microservice (this is what you run)
- `scorer.py`, `hla_typing.py`, `multi_epitope.py`, `protein_db.py`, `vcf_parser.py` — pipeline internals

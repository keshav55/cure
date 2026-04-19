"""
Fast pipeline — batched MHCflurry for fleet-scale screening.

Runs the same mutations → peptides → ranking flow as pipeline.py, but calls
MHCflurry once with all peptides × all alleles instead of per-peptide. Skips
the slow v3 ensemble scorer — uses MHCflurry presentation score as the ranking
signal. Acceptable for fleet screening; run pipeline.py on the top hits for
clinical-grade scoring.

Runtime: ~30s-2min per patient (vs ~60min for pipeline.py on the same input).

Usage:
    python fast_pipeline.py \
        --mutations data/target_os/TARGET-40-PATMXR_mutations.json \
        --hla-profile generic \
        --top 15 \
        --output data/target_os/out/TARGET-40-PATMXR_fast.json
"""
import argparse
import json
import sys
import warnings
from dataclasses import asdict
from pathlib import Path
from time import perf_counter

warnings.filterwarnings("ignore")

sys.path.insert(0, str(Path(__file__).parent))

from pipeline import Mutation, PeptideCandidate, generate_peptide_candidates, resolve_protein_context, design_mrna_construct
from hla_typing import DEFAULT_PROFILES, HLAProfile, parse_hla_input


def batch_predict(candidates, alleles):
    """One MHCflurry call for all peptides × all alleles. ~50-100x faster than looping."""
    from mhcflurry import Class1PresentationPredictor
    predictor = Class1PresentationPredictor.load()

    # Build a sample per allele so presentation scores come out per-allele
    sample_alleles = {f"sample_{i}": [a] for i, a in enumerate(alleles)}
    peptides = [c.peptide for c in candidates]

    df = predictor.predict(
        peptides=peptides,
        alleles=sample_alleles,
        verbose=0,
    )
    # df has rows for each peptide × sample. Group by peptide, pick best.
    best = {}
    for _, row in df.iterrows():
        pep = row["peptide"]
        aff = float(row["affinity"])
        pres = float(row["presentation_score"])
        if pep not in best or aff < best[pep][0]:
            best[pep] = (aff, pres)

    for c in candidates:
        aff, pres = best.get(c.peptide, (50000.0, 0.0))
        c.mhc_affinity_nm = aff
        c.mhc_presentation = pres

    return candidates


def run_fast(mutations, hla_profile, top_n=15):
    alleles = [f"HLA-{a}" for a in hla_profile.unique_alleles]
    print(f"HLA: {sorted(alleles)}")

    t0 = perf_counter()
    all_candidates = []
    for mut in mutations:
        all_candidates.extend(generate_peptide_candidates(mut))
    print(f"peptides generated: {len(all_candidates)}  ({perf_counter()-t0:.1f}s)")

    if not all_candidates:
        return []

    t0 = perf_counter()
    all_candidates = batch_predict(all_candidates, alleles)
    print(f"MHCflurry batch scored: {len(all_candidates)}  ({perf_counter()-t0:.1f}s)")

    binders = [c for c in all_candidates if c.mhc_affinity_nm < 2000]
    strong = [c for c in all_candidates if c.mhc_affinity_nm < 500]
    print(f"strong binders <500 nM: {len(strong)}  / weak <2000: {len(binders)}")

    # Rank by presentation score (tiebreak: lower affinity)
    binders.sort(key=lambda c: (-c.mhc_presentation, c.mhc_affinity_nm))
    for i, c in enumerate(binders[:top_n]):
        c.rank = i + 1
        c.mrna_sequence = design_mrna_construct(c.peptide)

    return binders[:top_n]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutations", required=True)
    ap.add_argument("--hla-profile", default="generic")
    ap.add_argument("--hla", help="comma-separated HLA alleles, overrides --hla-profile")
    ap.add_argument("--top", type=int, default=15)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    data = json.load(open(args.mutations))
    muts = resolve_protein_context([Mutation(**m) for m in data])

    if args.hla:
        alleles = parse_hla_input(args.hla)
        a = [x for x in alleles if x.startswith("A*")] or ["A*02:01"]
        b = [x for x in alleles if x.startswith("B*")] or ["B*07:02"]
        c = [x for x in alleles if x.startswith("C*")] or ["C*07:01"]
        if len(a) == 1: a *= 2
        if len(b) == 1: b *= 2
        if len(c) == 1: c *= 2
        profile = HLAProfile(hla_a=a[:2], hla_b=b[:2], hla_c=c[:2])
    else:
        profile = DEFAULT_PROFILES[args.hla_profile]

    results = run_fast(muts, profile, top_n=args.top)

    out = [{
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
    } for c in results]
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w") as f:
        json.dump(out, f, indent=2)
    print(f"wrote {args.output}  ({len(out)} candidates)")


if __name__ == "__main__":
    main()

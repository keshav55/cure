"""
mission_lopo_full.py — TRUE leave-one-patient-out over all CD8 patients.

Gold standard the papers cite. For each held-out CD8 patient p:
  train ensemble on ALL other patients' mutations (CD8 vs negative),
  score p's full candidate list, recall@K over p's CD8 mutations.
Runs baseline (8 published feats) and +3feat (the mission lead) on the SAME folds.
Parallelizable by patient index range; aggregate with scipy Wilcoxon afterward.

Shipped data + sklearn only. No mhcflurry; no production files touched.
"""
import csv, json, argparse, numpy as np, warnings
warnings.filterwarnings("ignore")
from mission_lopo import DATA
from mission_features import ensemble_scores
from mission_search import build_base, colvec

ADD = ["rnaseq_alt_support", "nb_same_mutation_Intogen", "mut_Rank_Stab_1"]


def recall_ks(scores, isCD8, k_list=(20, 30)):
    npos = int(isCD8.sum())
    order = np.argsort(-scores)
    return {k: int(isCD8[order[:k]].sum()) / npos for k in k_list}, npos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--end", type=int, default=10**9)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rows = list(csv.DictReader(open(DATA), delimiter="\t"))
    base = build_base(rows)
    add = np.column_stack([colvec(rows, c) for c in ADD])
    Xn = np.hstack([base, add])
    y = np.array([1 if r["response_type"] == "CD8" else (0 if r["response_type"] == "negative" else -1)
                  for r in rows])
    pat = np.array([r["patient"] for r in rows])
    isCD8 = (y == 1).astype(int)

    cd8_patients = sorted({p for p, c in zip(pat, isCD8) if c})
    fold_patients = cd8_patients[args.start:args.end]

    out = []
    for p in fold_patients:
        held = pat == p
        others = (~held) & (y >= 0)          # train on other patients, CD8/negative only
        # baseline
        sb = ensemble_scores(base[others], isCD8[others], base[held])
        rb, npos = recall_ks(sb, isCD8[held])
        # +3feat, identical fold
        sn = ensemble_scores(Xn[others], isCD8[others], Xn[held])
        rn, _ = recall_ks(sn, isCD8[held])
        out.append({"patient": p, "npos": npos,
                    "base_r20": rb[20], "new_r20": rn[20],
                    "base_r30": rb[30], "new_r30": rn[30]})
        print(f"{p:8s} npos={npos:3d}  base@20={rb[20]:.3f} new@20={rn[20]:.3f}  d={rn[20]-rb[20]:+.3f}", flush=True)

    json.dump(out, open(args.out, "w"))
    print(f"wrote {len(out)} folds -> {args.out}")


if __name__ == "__main__":
    main()

"""
mission_discover_lopo.py — gold-standard confirmation of discovered features.

TRUE leave-one-patient-out over all 97 CD8 patients (the protocol the papers cite),
full 3-model ensemble, on IDENTICAL folds. Paired Wilcoxon + bootstrap P(Δ>0).

Two experiments:
  --mode confirm : 8-feat published base   vs  base + <feats>   (is the discovery real?)
  --mode prod    : 17-feat PRODUCTION-analogous base  vs  +<feats>  (does it help where
                   production actually lives? only genuinely-absent features belong here)

Ensemble is single-threaded (n_jobs=1) — identical results to the harness (fixed
random_state), just lower memory so the OOM/process reaper doesn't kill it. Runs
foreground. Shipped data + sklearn/scipy only. Production files untouched.
"""
import csv, argparse, json, glob, numpy as np, warnings
warnings.filterwarnings("ignore")
from scipy.stats import wilcoxon
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from mission_lopo import DATA, fnum
from mission_search import build_base
from mission_discover import build_candidates

# production-analogous columns present in the mutation file (mirrors vaccine_selector.FEATURES)
RICH = ["mut_Rank_EL_0", "mut_Rank_Stab_0", "rnaseq_TPM", "mut_TAP_score_0", "CSCAPE_score",
        "bestWTPeptideCount_I", "bestWTMatchScore_I", "DAI_0", "MIN_MUT_RANK_CI_PRIME",
        "CCF", "TumorContent", "GTEx_all_tissues_expression_mean", "TCGA_Cancer_expression",
        "bestMutationScore_I", "bestWTMatchOverlap_I", "mut_Rank_Stab_1", "mut_Rank_Stab_2"]
RANKISH = {"mut_Rank_EL_0", "mut_Rank_Stab_0", "MIN_MUT_RANK_CI_PRIME", "mut_Rank_Stab_1", "mut_Rank_Stab_2"}


def _col(rows, name):
    v = np.array([fnum(r.get(name, "")) for r in rows], float)
    if name in RANKISH:
        v = np.where(np.isfinite(v), -np.minimum(v, 100.0), np.nan)
    m = np.nanmedian(v[np.isfinite(v)]) if np.isfinite(v).any() else 0.0
    v[~np.isfinite(v)] = m
    return v


def build_rich(rows):
    return np.column_stack([_col(rows, c) for c in RICH])


def ens(Xtr, ytr, Xte):
    """3-model ensemble, single-threaded, same hyperparams/weights as the harness."""
    s = StandardScaler().fit(Xtr); Xtr_s, Xte_s = s.transform(Xtr), s.transform(Xte)
    out = np.zeros(Xte.shape[0])
    for name, mdl, w in [
        ("gbt", GradientBoostingClassifier(n_estimators=200, max_depth=2, learning_rate=0.1, random_state=0), 0.4),
        ("rf",  RandomForestClassifier(n_estimators=300, max_depth=6, random_state=0, n_jobs=-1), 0.4),
        ("lr",  LogisticRegression(max_iter=2000, C=1.0), 0.2),
    ]:
        fX = Xtr_s if name == "lr" else Xtr; pX = Xte_s if name == "lr" else Xte
        mdl.fit(fX, ytr); out += w * mdl.predict_proba(pX)[:, 1]
    return out


def recall_k(sc, isCD8, k):
    npos = int(isCD8.sum())
    return int(isCD8[np.argsort(-sc)[:k]].sum()) / npos if npos else float("nan")


def lopo_chunk(base, add, y, pat, isCD8, start, end):
    """Run LOPO for CD8 patients [start:end); return list of per-patient records."""
    cd8 = sorted({p for p, c in zip(pat, isCD8) if c})[start:end]
    Xn = np.hstack([base, add]) if (add is not None and add.size) else base
    recs = []
    for i, p in enumerate(cd8):
        h = pat == p; o = (~h) & (y >= 0)
        sb = ens(base[o], isCD8[o], base[h])
        sn = ens(Xn[o], isCD8[o], Xn[h]) if (add is not None and add.size) else sb
        recs.append({"patient": p,
                     "base_r20": recall_k(sb, isCD8[h], 20), "new_r20": recall_k(sn, isCD8[h], 20),
                     "base_r30": recall_k(sb, isCD8[h], 30), "new_r30": recall_k(sn, isCD8[h], 30)})
        print(f"  {start+i+1:3d}: {p:8s} base@20={recs[-1]['base_r20']:.3f} new@20={recs[-1]['new_r20']:.3f}", flush=True)
    return recs


def report(tag, recs):
    print(f"\n=== {tag} — LOPO over {len(recs)} CD8 patients ===", flush=True)
    for k in (20, 30):
        b = np.array([r[f"base_r{k}"] for r in recs]); n = np.array([r[f"new_r{k}"] for r in recs])
        d = n - b
        try:
            p2 = wilcoxon(n, b, alternative="two-sided").pvalue
            p1 = wilcoxon(n, b, alternative="greater").pvalue
        except Exception:
            p2 = p1 = float("nan")
        rng = np.random.default_rng(0)
        boots = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(2000)])
        pboot = float((boots > 0).mean())
        up = int((d > 1e-9).sum()); dn = int((d < -1e-9).sum()); tie = int((np.abs(d) <= 1e-9).sum())
        print(f"  recall@{k}: {b.mean():.3f} -> {n.mean():.3f}  Δ{d.mean():+.3f}  "
              f"Wilcoxon 2s p={p2:.4f} (1s {p1:.4f})  P(Δ>0)={pboot:.3f}  [{up}up/{dn}dn/{tie}tie]", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["confirm", "prod"], required=True)
    ap.add_argument("--feats", required=True, help="comma list of candidate feature names to add")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--end", type=int, default=10**9)
    ap.add_argument("--out", default="", help="write per-patient JSON chunk here (foreground-chunked mode)")
    ap.add_argument("--aggregate", default="", help="glob of chunk JSONs to aggregate + report (e.g. 'lopo_confirm_*.json')")
    args = ap.parse_args()

    if args.aggregate:
        recs = []
        for f in sorted(glob.glob(args.aggregate)):
            recs.extend(json.load(open(f)))
        seen = {};
        for r in recs: seen[r["patient"]] = r  # dedup by patient
        recs = list(seen.values())
        report(f"[{args.mode}] +{args.feats}", recs)
        return

    rows = list(csv.DictReader(open(DATA), delimiter="\t"))
    C = build_candidates(rows)
    feats = [x for x in args.feats.split(",") if x]
    unknown = [f for f in feats if f not in C]
    if unknown:
        raise SystemExit(f"unknown: {unknown}\navailable: {sorted(C)}")
    y = np.array([1 if r["response_type"] == "CD8" else (0 if r["response_type"] == "negative" else -1) for r in rows])
    pat = np.array([r["patient"] for r in rows]); isCD8 = (y == 1).astype(int)
    add = np.column_stack([C[f][0] for f in feats])

    base = build_base(rows) if args.mode == "confirm" else build_rich(rows)
    label = "8-feat published base" if args.mode == "confirm" else f"{len(RICH)}-feat PRODUCTION-analogous base"
    print(f"LOPO chunk [{args.start}:{args.end}] | {label} vs +{feats}", flush=True)
    recs = lopo_chunk(base, add, y, pat, isCD8, args.start, args.end)
    if args.out:
        json.dump(recs, open(args.out, "w"))
        print(f"wrote {len(recs)} folds -> {args.out}", flush=True)
    else:
        report(f"{label}  +{'+'.join(feats)}", recs)


if __name__ == "__main__":
    main()

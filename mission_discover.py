"""
mission_discover.py — broadened, honest feature discovery on the mutation-level benchmark.

Extends mission_search.py beyond raw unused columns to include:
  (a) unused RAW published columns,
  (b) unused CATEGORICAL columns encoded as biology-grounded indicators
      (clonal, LOH, frameshift) — the production selector uses none of these,
  (c) ENGINEERED features that neither production nor any single raw column expresses:
      multi-allele presentation breadth, best-of-3 presentation, the
      "presented AND transcribed" biological AND, expression products, and a
      stability-vs-affinity gap.

Discipline (identical to mission_features / mission_search):
  - selection uses PATIENT-GROUPED 5-fold CV on the TRAIN split ONLY,
  - the held-out test split is scored exactly once with the set frozen,
  - a candidate is only a lead if train-CV and locked-test AGREE in direction;
    the real gate is LOPO + Wilcoxon (mission_discover_lopo.py).

Shipped data + sklearn only. scorer.py / vaccine_selector.py untouched.
"""
import csv, numpy as np, warnings
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold
from mission_lopo import DATA, fnum
from mission_features import ensemble_scores, recall, cv_recall_at20
from mission_search import build_base, colvec  # build_base -> 8-feat published base


def _lr(Xtr, ytr, Xte):
    s = StandardScaler().fit(Xtr)
    return LogisticRegression(max_iter=1000).fit(s.transform(Xtr), ytr).predict_proba(s.transform(Xte))[:, 1]


def cv_recall_lr(X, y, pat, isCD8, train_mask, n_splits=5):
    """Fast patient-grouped 5-fold CV recall@20 on TRAIN only, LR proxy (cheap screen)."""
    idx = np.where(train_mask)[0]
    Xtr, ytr, ptr, ctr = X[idx], y[idx], pat[idx], isCD8[idx]
    gkf = GroupKFold(n_splits=n_splits); recs = []
    for tr, va in gkf.split(Xtr, (ctr > 0), groups=ptr):
        trm = tr[(ytr[tr] >= 0)]
        sc = _lr(Xtr[trm], ctr[trm], Xtr[va])
        for p in sorted(set(ptr[va])):
            m = ptr[va] == p; npos = int(ctr[va][m].sum())
            if npos:
                order = np.argsort(-sc[m])
                recs.append(int(ctr[va][m][order[:20]].sum()) / npos)
    return float(np.mean(recs)) if recs else float("nan")

RANKCAP = 100.0


def _num(rows, name):
    v = np.array([fnum(r.get(name, "")) for r in rows], float)
    return v


def _impute(v):
    v = v.copy()
    finite = v[np.isfinite(v)]
    med = np.median(finite) if finite.size else 0.0
    v[~np.isfinite(v)] = med
    return v


def _negrank(v):
    """rank -> higher is better; cap tail, NaN -> neutral (0) like build_base."""
    out = np.where(np.isfinite(v), -np.minimum(v, RANKCAP), 0.0)
    return out


def build_candidates(rows):
    """Return dict name -> (vector, rationale). All oriented higher = more immunogenic."""
    C = {}

    # --- (a) raw unused published columns (superset of mission_search) ---
    raw_pos = {  # higher = better as-is
        "rnaseq_alt_support": "RNA reads supporting the MUTANT allele (allele-specific transcription)",
        "CCF": "cancer cell fraction (clonality proxy; clonal = present in all tumor cells)",
        "TumorContent": "tumor purity",
        "nb_same_mutation_Intogen": "cross-tumor recurrence (hotspot/driver signal)",
        "mut_netchop_score": "C-terminal proteasomal cleavage score (processing)",
        "GTEx_all_tissues_expression_mean": "germline tissue expression",
        "Sample_Tissue_expression_GTEx": "matched-tissue GTEx expression",
        "bestWTMatchScore_I": "self-similarity to WT proteome (foreignness proxy)",
        "bestWTMatchOverlap_I": "WT overlap fraction",
        "bestWTPeptideCount_I": "count of near-self WT peptides",
    }
    for c, why in raw_pos.items():
        if c in rows[0]:
            C[c] = (_impute(_num(rows, c)), why)

    raw_rank = {  # lower is better -> negate
        "mut_Rank_EL_1": "2nd-allele EL presentation rank",
        "mut_Rank_EL_2": "3rd-allele EL presentation rank",
        "mut_Rank_Stab_1": "2nd-allele pMHC stability rank",
        "mut_Rank_Stab_2": "3rd-allele pMHC stability rank",
        "MIN_MUT_RANK_CI_MIXMHC": "min MixMHCpred rank over context",
        "next_best_BA_mut_ranks": "next-best binding-affinity rank",
    }
    for c, why in raw_rank.items():
        if c in rows[0]:
            C[c] = (_negrank(_num(rows, c)), why)

    # --- (b) categorical indicators (production uses NONE of these) ---
    clon = np.array([1.0 if r.get("Clonality", "") == "clonal" else 0.0 for r in rows])
    C["is_clonal"] = (clon, "clonal mutation (McGranahan 2016: clonal neoantigens drive response)")
    loh = np.array([1.0 if "LOH" in r.get("Zygosity", "") else 0.0 for r in rows])
    C["is_LOH"] = (loh, "locus loss-of-heterozygosity")
    fs = np.array([1.0 if r.get("mutation_type", "") in ("FSS", "INSERTION", "DELETION") else 0.0 for r in rows])
    C["is_frameshift"] = (fs, "frameshift/indel -> long novel ORF, more foreign (Turajlic 2017)")

    # --- (c) engineered features (no single column expresses these) ---
    el0 = _num(rows, "mut_Rank_EL_0"); el1 = _num(rows, "mut_Rank_EL_1"); el2 = _num(rows, "mut_Rank_EL_2")
    el = np.vstack([el0, el1, el2])
    with np.errstate(invalid="ignore"):
        min_el = np.nanmin(el, axis=0)
    C["min_EL_over_alleles"] = (_negrank(min_el), "best presentation across the patient's alleles")
    # breadth: how many of the 3 alleles present the peptide strongly
    n_pres2 = np.nansum(el < 2.0, axis=0).astype(float)
    C["n_alleles_pres_2pct"] = (n_pres2, "breadth: #alleles with EL rank <2% (multi-HLA presentation)")
    n_pres05 = np.nansum(el < 0.5, axis=0).astype(float)
    C["n_alleles_pres_0p5pct"] = (n_pres05, "breadth: #alleles with EL rank <0.5% (strong binders)")

    logalt = np.log1p(_impute(_num(rows, "rnaseq_alt_support")))
    C["log_alt_support"] = (logalt, "log allele-specific mutant RNA support (LR-friendly form)")
    logtpm = np.log1p(_impute(_num(rows, "rnaseq_TPM")))
    # presented AND transcribed: the biological AND neither expr nor binding alone gives
    presented0 = (np.where(np.isfinite(el0), el0, RANKCAP) < 2.0).astype(float)
    C["presented_AND_transcribed"] = (presented0 * logalt,
                                      "AND of (best-allele presented) x (mutant transcribed)")
    C["logTPM_x_logalt"] = (logtpm * logalt, "gene expressed AND mutant allele transcribed")
    ccf = _impute(_num(rows, "CCF"))
    C["CCF_x_logTPM"] = (ccf * logtpm, "clonal AND expressed")
    # stability-vs-affinity gap: presented but does it stay bound?
    stab0 = _negrank(_num(rows, "mut_Rank_Stab_0"))
    elneg0 = _negrank(el0)
    C["stab_minus_affinity"] = (stab0 - elneg0, "pMHC stability beyond what affinity predicts")
    # per-allele foreignness magnitude (repo says DAI anti-correlates; trees can use sign)
    dai = np.vstack([_impute(_num(rows, "DAI_0")), _impute(_num(rows, "DAI_1")), _impute(_num(rows, "DAI_2"))])
    C["max_DAI_over_alleles"] = (np.nanmax(dai, axis=0), "max differential agretopicity across alleles")

    return C


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--min_gain", type=float, default=1e-4)
    args = ap.parse_args()

    rows = list(csv.DictReader(open(DATA), delimiter="\t"))
    base = build_base(rows)                       # 8 published features
    y = np.array([1 if r["response_type"] == "CD8" else (0 if r["response_type"] == "negative" else -1) for r in rows])
    tt = np.array([r["train_test"] for r in rows]); pat = np.array([r["patient"] for r in rows])
    isCD8 = (y == 1).astype(int)
    train_mask = (tt == "train"); test_mask = (tt == "test")

    C = build_candidates(rows)
    print(f"candidates: {len(C)}  (rows={len(rows)}, CD8={int(isCD8.sum())})", flush=True)

    cv0 = cv_recall_lr(base, y, pat, isCD8, train_mask)
    print(f"\nbaseline (8 published feats) TRAIN-CV recall@20 [LR proxy] = {cv0:.4f}", flush=True)
    print("--- single-add screen (TRAIN CV only, LR proxy) ---", flush=True)
    scored = []
    for name, (vec, why) in C.items():
        X = np.hstack([base, vec[:, None]])
        cv = cv_recall_lr(X, y, pat, isCD8, train_mask)
        keep = cv > cv0 + args.min_gain
        scored.append((cv, name))
        print(f"  +{name:26s} CV {cv:.4f}  Δ{cv-cv0:+.4f}  {'KEEP' if keep else ''}   [{why}]", flush=True)
    scored.sort(reverse=True)

    # greedy forward selection, TRAIN CV only (LR proxy)
    print("\n--- greedy forward selection (TRAIN CV only, LR proxy) ---", flush=True)
    chosen = []; cur = cv0; curX = base
    for cv, name in scored:
        if cv <= cv0 + args.min_gain:
            continue
        vec = C[name][0]
        tryX = np.hstack([curX, vec[:, None]])
        cvn = cv_recall_lr(tryX, y, pat, isCD8, train_mask)
        if cvn > cur + args.min_gain:
            chosen.append(name); cur = cvn; curX = tryX
            print(f"  add {name:26s} CV -> {cvn:.4f}", flush=True)
    print(f"\nchosen ({len(chosen)}): {chosen}")
    print(f"final TRAIN-CV recall@20 = {cur:.4f}  (baseline {cv0:.4f})")

    # locked test, touched once — DIRECTION CHECK ONLY (LOPO is the real gate)
    print("\n=== LOCKED TEST (touched once) — direction check ===")
    from sklearn.metrics import roc_auc_score
    tp = sorted(set(pat[test_mask]))
    for label, Xf in [("baseline", base), (f"+{len(chosen)} chosen", curX)]:
        sc = ensemble_scores(Xf[train_mask & (y >= 0)], isCD8[train_mask & (y >= 0)], Xf[test_mask])
        m = y[test_mask] >= 0
        auc = roc_auc_score(isCD8[test_mask][m], sc[m]); r = recall(sc, isCD8[test_mask], pat[test_mask], tp)
        print(f"{label:16s} AUC {auc:.3f}  recall@20 {r[20]:.3f}  recall@30 {r[30]:.3f}")
    # emit chosen list for the LOPO script
    print("\nCHOSEN_FEATURES=" + ",".join(chosen))


if __name__ == "__main__":
    main()

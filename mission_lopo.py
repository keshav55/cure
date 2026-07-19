"""
mission_lopo.py — reproducible mutation-level NeoRanking benchmark.

Built during the "God's work" mission (2026-07-19) to make the cure pipeline's
mutation-level result reproducible from the data that actually ships in the repo
(data/Mutation_data_org.txt), since the peptide-level Neopep_data_org.txt is absent.

Protocol (Gfeller NeoRanking convention):
  - positives = response_type == 'CD8' (immunogenic, T-cell validated)
  - negatives (train) = response_type == 'negative' (tested, no response)
  - 'not_tested' rows are ranking-pool distractors at eval, excluded from training
  - train on train_test=='train' patients, evaluate on 'test' patients
  - per test patient: rank ALL candidate mutations, recall@K = fraction of that
    patient's CD8 mutations in the top K. Average over test patients with >=1 CD8.
  - also report pooled mutation-level ROC AUC on test (CD8 vs negative).

Nothing here imports mhcflurry or touches scorer.py / vaccine_selector.py.
"""
import csv, sys, argparse
import numpy as np
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

DATA = "data/Mutation_data_org.txt"

# Published feature set (binding + stability + processing + expression + driver).
# Rank features: LOWER is better binding -> we negate so higher=more immunogenic.
RANK_FEATURES = ["mut_Rank_EL_0", "mut_Rank_Stab_0", "MIN_MUT_RANK_CI_PRIME"]
POS_FEATURES  = ["DAI_0", "mut_TAP_score_0", "rnaseq_TPM",
                 "TCGA_Cancer_expression", "CSCAPE_score"]
BASE_FEATURES = RANK_FEATURES + POS_FEATURES


def fnum(v, default=np.nan):
    try:
        x = float(v)
        return x if x == x else default
    except Exception:
        return default


def load(extra_features=None):
    extra_features = extra_features or []
    rows = list(csv.DictReader(open(DATA), delimiter="\t"))
    feats = BASE_FEATURES + [f for f in extra_features if f not in BASE_FEATURES]
    X, meta = [], []
    for r in rows:
        vec = []
        for f in feats:
            v = fnum(r.get(f, ""))
            if f in RANK_FEATURES:
                # rank: cap huge tails, negate so higher == stronger binder
                v = -(min(v, 100.0)) if v == v else 0.0
            vec.append(v)
        X.append(vec)
        meta.append((r["patient"], r["train_test"], r["response_type"]))
    X = np.array(X, dtype=float)
    # median-impute per column
    col_med = np.nanmedian(np.where(np.isfinite(X), X, np.nan), axis=0)
    col_med = np.where(np.isfinite(col_med), col_med, 0.0)
    inds = np.where(~np.isfinite(X))
    X[inds] = np.take(col_med, inds[1])
    return X, meta, feats


def split(meta):
    y = np.array([1 if m[2] == "CD8" else (0 if m[2] == "negative" else -1) for m in meta])
    tt = np.array([m[1] for m in meta])
    pat = np.array([m[0] for m in meta])
    return y, tt, pat


def recall_at_k(scores, y_isCD8, pat, patients_eval, ks=(20, 30)):
    out = {k: [] for k in ks}
    for p in patients_eval:
        idx = np.where(pat == p)[0]
        if idx.size == 0:
            continue
        npos = int(y_isCD8[idx].sum())
        if npos == 0:
            continue
        order = idx[np.argsort(-scores[idx])]
        for k in ks:
            topk = order[:k]
            hits = int(y_isCD8[topk].sum())
            out[k].append(hits / npos)
    return {k: float(np.mean(v)) if v else float("nan") for k, v in out.items()}, \
           (len(out[ks[0]]))


def build_model():
    return [
        ("gbt", GradientBoostingClassifier(n_estimators=200, max_depth=2,
                                           learning_rate=0.1, subsample=1.0,
                                           random_state=0), 0.4),
        ("rf",  RandomForestClassifier(n_estimators=300, max_depth=6,
                                       random_state=0, n_jobs=-1), 0.4),
        ("lr",  LogisticRegression(max_iter=2000, C=1.0), 0.2),
    ]


def train_predict(Xtr, ytr, Xte):
    scaler = StandardScaler().fit(Xtr)
    Xtr_s, Xte_s = scaler.transform(Xtr), scaler.transform(Xte)
    score = np.zeros(Xte.shape[0])
    for name, mdl, w in build_model():
        fit_X = Xtr_s if name == "lr" else Xtr
        pred_X = Xte_s if name == "lr" else Xte
        mdl.fit(fit_X, ytr)
        score += w * mdl.predict_proba(pred_X)[:, 1]
    return score


def evaluate(extra_features=None, seeds=(0,), verbose=True):
    X, meta, feats = load(extra_features)
    y, tt, pat = split(meta)
    y_isCD8 = (y == 1).astype(int)

    train_mask = (tt == "train") & (y >= 0)   # CD8 or negative in train patients
    test_mask = (tt == "test")
    Xtr, ytr = X[train_mask], y_isCD8[train_mask]
    test_patients = sorted(set(pat[test_mask]))

    # ML ensemble
    Xte = X[test_mask]
    score = train_predict(Xtr, ytr, Xte)
    # AUC on tested test rows (CD8 vs negative)
    te_y = y[test_mask]
    auc_mask = te_y >= 0
    auc = roc_auc_score(y_isCD8[test_mask][auc_mask], score[auc_mask]) if auc_mask.sum() else float("nan")
    ml_rec, npat = recall_at_k(score, y_isCD8[test_mask], pat[test_mask], test_patients)

    # Baseline: binding rank alone (mut_Rank_EL_0 ascending == -feat higher better)
    bidx = feats.index("mut_Rank_EL_0")
    base_score = Xte[:, bidx]
    base_auc = roc_auc_score(y_isCD8[test_mask][auc_mask], base_score[auc_mask]) if auc_mask.sum() else float("nan")
    base_rec, _ = recall_at_k(base_score, y_isCD8[test_mask], pat[test_mask], test_patients)

    if verbose:
        print(f"features ({len(feats)}): {feats}")
        print(f"test patients w/ >=1 CD8: {npat}")
        print(f"BASELINE binding-rank : AUC {base_auc:.3f}  recall@20 {base_rec[20]:.3f}  recall@30 {base_rec[30]:.3f}")
        print(f"ML ENSEMBLE           : AUC {auc:.3f}  recall@20 {ml_rec[20]:.3f}  recall@30 {ml_rec[30]:.3f}")
    return {"auc": auc, "recall@20": ml_rec[20], "recall@30": ml_rec[30],
            "base_auc": base_auc, "base_recall@20": base_rec[20], "base_recall@30": base_rec[30],
            "n_test_patients": npat, "n_features": len(feats)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--extra", nargs="*", default=[], help="extra feature column names to add")
    args = ap.parse_args()
    evaluate(extra_features=args.extra)

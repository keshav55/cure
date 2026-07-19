"""
Fast feature-attribution ablation via LogisticRegression LOPO (proxy model).
NOT the headline number — a fast, internally-consistent probe of which of the 3
features carries the signal. Baseline is recomputed with the SAME LR so deltas
are comparable. Full-ensemble headline lives in mission_lopo_full.py.
"""
import csv, numpy as np, warnings
warnings.filterwarnings("ignore")
from scipy.stats import wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from mission_lopo import DATA
from mission_search import build_base, colvec

R="rnaseq_alt_support"; N="nb_same_mutation_Intogen"; S="mut_Rank_Stab_1"
CONDS={"baseline":[], "rnaseq":[R], "nb":[N], "stab":[S],
       "rnaseq+nb":[R,N], "rnaseq+stab":[R,S], "nb+stab":[N,S], "all3":[R,N,S]}


def lr_scores(Xtr,ytr,Xte):
    sc=StandardScaler().fit(Xtr)
    m=LogisticRegression(max_iter=1000,C=1.0).fit(sc.transform(Xtr),ytr)
    return m.predict_proba(sc.transform(Xte))[:,1]


def recall_ks(scores,isCD8,ks=(20,30)):
    npos=int(isCD8.sum()); order=np.argsort(-scores)
    return {k:int(isCD8[order[:k]].sum())/npos for k in ks}


def main():
    rows=list(csv.DictReader(open(DATA),delimiter='\t'))
    base=build_base(rows)
    cols={c:colvec(rows,c) for c in (R,N,S)}
    y=np.array([1 if r['response_type']=='CD8' else (0 if r['response_type']=='negative' else -1) for r in rows])
    pat=np.array([r['patient'] for r in rows]); isCD8=(y==1).astype(int)
    cd8=sorted({p for p,c in zip(pat,isCD8) if c})

    # per-patient recall for each condition
    res={t:{'r20':[],'r30':[]} for t in CONDS}
    for p in cd8:
        held=pat==p; others=(~held)&(y>=0)
        for t,feats in CONDS.items():
            X=base if not feats else np.hstack([base]+[cols[f][:,None] for f in feats])
            s=lr_scores(X[others],isCD8[others],X[held])
            r=recall_ks(s,isCD8[held])
            res[t]['r20'].append(r[20]); res[t]['r30'].append(r[30])

    b20=np.array(res['baseline']['r20']); b30=np.array(res['baseline']['r30'])
    print(f"LR-proxy LOPO ablation over {len(cd8)} CD8 patients\n")
    print(f"{'condition':14s} {'r@20':>7s} {'Δ@20':>7s} {'p@20':>8s}   {'r@30':>7s} {'Δ@30':>7s} {'p@30':>8s}")
    for t in CONDS:
        n20=np.array(res[t]['r20']); n30=np.array(res[t]['r30'])
        def pv(nw,bl):
            if np.all(nw-bl==0): return float('nan')
            try: return wilcoxon(nw,bl,alternative='two-sided').pvalue
            except: return float('nan')
        print(f"{t:14s} {n20.mean():7.3f} {n20.mean()-b20.mean():+7.3f} {pv(n20,b20):8.4f}   "
              f"{n30.mean():7.3f} {n30.mean()-b30.mean():+7.3f} {pv(n30,b30):8.4f}")


if __name__=="__main__":
    main()

"""
mission_resplit.py — is the 3-feature gain robust across many patient splits?
Repeated random patient-level 65/35 splits (all patients pooled). For each split:
select nothing (features frozen from the honest train-CV run), fit on train patients,
score test patients, record recall@20 delta (+3feat - baseline). Report distribution.
This is a robustness check, not re-selection. Shipped data + sklearn only.
"""
import csv, numpy as np, warnings
warnings.filterwarnings("ignore")
from mission_lopo import fnum, DATA
from mission_features import ensemble_scores
from mission_search import build_base, colvec

ADD = ["rnaseq_alt_support","nb_same_mutation_Intogen","mut_Rank_Stab_1"]


def recall20(scores,isCD8,pat,patients):
    vals=[]
    for p in patients:
        idx=np.where(pat==p)[0]; npos=int(isCD8[idx].sum())
        if npos==0: continue
        order=idx[np.argsort(-scores[idx])]
        vals.append(int(isCD8[order[:20]].sum())/npos)
    return float(np.mean(vals)) if vals else float('nan')


def main(n_splits=20):
    rows=list(csv.DictReader(open(DATA),delimiter='\t'))
    base=build_base(rows)
    add=np.column_stack([colvec(rows,c) for c in ADD])
    Xn=np.hstack([base,add])
    y=np.array([1 if r['response_type']=='CD8' else (0 if r['response_type']=='negative' else -1) for r in rows])
    pat=np.array([r['patient'] for r in rows]); isCD8=(y==1).astype(int)

    pos_pats=sorted({p for p,c in zip(pat,isCD8) if c})  # patients with >=1 CD8
    rng=np.random.default_rng(0)
    d_all,b_all,n_all=[],[],[]
    for s in range(n_splits):
        perm=rng.permutation(pos_pats)
        cut=int(len(perm)*0.35)
        test_p=set(perm[:cut])
        tem=np.array([p in test_p for p in pat])
        trm=(~tem)&(y>=0)
        tp=sorted(test_p)
        sb=ensemble_scores(base[trm],isCD8[trm],base[tem])
        sn=ensemble_scores(Xn[trm],isCD8[trm],Xn[tem])
        rb=recall20(sb,isCD8[tem],pat[tem],tp)
        rn=recall20(sn,isCD8[tem],pat[tem],tp)
        d_all.append(rn-rb); b_all.append(rb); n_all.append(rn)
    d=np.array(d_all)
    print(f"{n_splits} random patient splits ({len(pos_pats)} CD8-patients pooled)")
    print(f"mean recall@20  baseline {np.mean(b_all):.3f}  +3feat {np.mean(n_all):.3f}")
    print(f"mean delta {d.mean():+.4f}  std {d.std():.4f}")
    print(f"delta>0 in {int((d>0).sum())}/{n_splits} splits")
    lo,hi=np.percentile(d,[2.5,97.5])
    print(f"delta 95% range across splits: [{lo:+.3f}, {hi:+.3f}]")
    # one-sample: is mean delta > 0?
    from math import sqrt
    t=d.mean()/(d.std(ddof=1)/sqrt(len(d))) if d.std()>0 else 0
    print(f"paired t across splits: t={t:.2f} (n={len(d)})")


if __name__=="__main__":
    main()

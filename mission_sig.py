"""
mission_sig.py — significance of the +3-feature gain on the locked test split.
Paired per-patient recall@20 delta, bootstrap CI + sign test. Honest read only.
"""
import csv, numpy as np, warnings
warnings.filterwarnings("ignore")
from mission_lopo import BASE_FEATURES, RANK_FEATURES, fnum, DATA
from mission_features import ensemble_scores
from mission_search import build_base, colvec

ADD = ["rnaseq_alt_support","nb_same_mutation_Intogen","mut_Rank_Stab_1"]


def per_patient_recall(scores, isCD8, pat, patients, k=20):
    out={}
    for p in patients:
        idx=np.where(pat==p)[0]
        npos=int(isCD8[idx].sum())
        if npos==0: continue
        order=idx[np.argsort(-scores[idx])]
        out[p]=int(isCD8[order[:k]].sum())/npos
    return out


def main():
    rows=list(csv.DictReader(open(DATA),delimiter='\t'))
    base=build_base(rows)
    add=np.column_stack([colvec(rows,c) for c in ADD])
    y=np.array([1 if r['response_type']=='CD8' else (0 if r['response_type']=='negative' else -1) for r in rows])
    tt=np.array([r['train_test'] for r in rows]); pat=np.array([r['patient'] for r in rows])
    isCD8=(y==1).astype(int); trm=(tt=="train")&(y>=0); tem=(tt=="test")
    tp=sorted(set(pat[tem]))

    sc_b=ensemble_scores(base[trm],isCD8[trm],base[tem])
    Xn=np.hstack([base,add])
    sc_n=ensemble_scores(Xn[trm],isCD8[trm],Xn[tem])

    rb=per_patient_recall(sc_b,isCD8[tem],pat[tem],tp)
    rn=per_patient_recall(sc_n,isCD8[tem],pat[tem],tp)
    keys=sorted(set(rb)&set(rn))
    db=np.array([rb[k] for k in keys]); dn=np.array([rn[k] for k in keys])
    delta=dn-db
    print(f"test patients w/ CD8: {len(keys)}")
    print(f"mean recall@20  baseline {db.mean():.3f}  +3feat {dn.mean():.3f}  delta {delta.mean():+.3f}")
    better=int((delta>0).sum()); worse=int((delta<0).sum()); tie=int((delta==0).sum())
    print(f"patients better {better} / worse {worse} / tie {tie}")

    rng=np.random.default_rng(0)
    boots=np.array([delta[rng.integers(0,len(delta),len(delta))].mean() for _ in range(5000)])
    lo,hi=np.percentile(boots,[2.5,97.5])
    print(f"bootstrap 95% CI of mean delta: [{lo:+.3f}, {hi:+.3f}]  P(delta>0)={(boots>0).mean():.3f}")

    # exact-ish sign test p (two-sided) among non-ties
    from math import comb
    n=better+worse; k=max(better,worse)
    p=sum(comb(n,i) for i in range(k,n+1))*2/2**n if n else 1.0
    print(f"sign test (non-ties n={n}, {k} in majority dir): two-sided p ~ {min(p,1.0):.4f}")


if __name__=="__main__":
    main()

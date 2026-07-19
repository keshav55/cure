"""
Does rnaseq_alt_support still help on top of a PRODUCTION-like baseline?
Rich baseline = the vaccine_selector.FEATURES that exist in Mutation_data_org.txt.
LOPO, LR proxy (fast) — relative test of incremental signal. If positive, confirms the
recommendation isn't an artifact of a thin 8-feature baseline.
"""
import csv, numpy as np, warnings
warnings.filterwarnings("ignore")
from scipy.stats import wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from mission_lopo import DATA, fnum

# production-analogous columns present in the mutation file (mapped names)
RICH = ["mut_Rank_EL_0","mut_Rank_Stab_0","rnaseq_TPM","mut_TAP_score_0","CSCAPE_score",
        "bestWTPeptideCount_I","bestWTMatchScore_I","DAI_0","MIN_MUT_RANK_CI_PRIME",
        "CCF","TumorContent","GTEx_all_tissues_expression_mean","TCGA_Cancer_expression",
        "bestMutationScore_I","bestWTMatchOverlap_I","mut_Rank_Stab_1","mut_Rank_Stab_2"]
ADD = "rnaseq_alt_support"


def col(rows,name):
    v=np.array([fnum(r.get(name,"")) for r in rows],float)
    m=np.nanmedian(v[np.isfinite(v)]) if np.isfinite(v).any() else 0.0
    v[~np.isfinite(v)]=m; return v


def lr(Xtr,ytr,Xte):
    s=StandardScaler().fit(Xtr)
    return LogisticRegression(max_iter=1000).fit(s.transform(Xtr),ytr).predict_proba(s.transform(Xte))[:,1]


def rec(sc,isCD8,k):
    return int(isCD8[np.argsort(-sc)[:k]].sum())/int(isCD8.sum())


def main():
    rows=list(csv.DictReader(open(DATA),delimiter='\t'))
    rich=np.column_stack([col(rows,c) for c in RICH])
    add=col(rows,ADD)[:,None]
    y=np.array([1 if r['response_type']=='CD8' else (0 if r['response_type']=='negative' else -1) for r in rows])
    pat=np.array([r['patient'] for r in rows]); isCD8=(y==1).astype(int)
    cd8=sorted({p for p,c in zip(pat,isCD8) if c})

    b20,b30,n20,n30=[],[],[],[]
    for p in cd8:
        h=pat==p; o=(~h)&(y>=0)
        sb=lr(rich[o],isCD8[o],rich[h])
        Xn=np.hstack([rich,add])
        sn=lr(Xn[o],isCD8[o],Xn[h])
        b20.append(rec(sb,isCD8[h],20)); b30.append(rec(sb,isCD8[h],30))
        n20.append(rec(sn,isCD8[h],20)); n30.append(rec(sn,isCD8[h],30))
    b20,b30,n20,n30=map(np.array,(b20,b30,n20,n30))
    print(f"RICH baseline ({len(RICH)} production-analogous feats), LR-proxy LOPO over {len(cd8)} patients")
    for nm,b,n in [("recall@20",b20,n20),("recall@30",b30,n30)]:
        d=n-b
        try: p=wilcoxon(n,b,alternative='two-sided').pvalue
        except: p=float('nan')
        print(f"  {nm}: rich {b.mean():.3f} -> +alt_support {n.mean():.3f}  Δ{d.mean():+.3f}  p={p:.4f}")


if __name__=="__main__":
    main()

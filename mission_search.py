"""
mission_search.py — honest forward-selection over UNUSED published columns.

Same discipline as mission_features.py: patient-grouped 5-fold CV on TRAIN ONLY
for selection; the test split is scored once with the feature set frozen.
Trees (GBT/RF, weight 0.8) are monotonic-invariant so raw sign is fine.
"""
import csv, numpy as np, warnings
warnings.filterwarnings("ignore")
from mission_lopo import BASE_FEATURES, RANK_FEATURES, fnum, DATA
from mission_features import ensemble_scores, recall, cv_recall_at20

CANDIDATES = [
    "mut_Rank_EL_1","mut_Rank_EL_2","mut_Rank_Stab_1","mut_Rank_Stab_2",
    "DAI_1","DAI_2","mut_netchop_score","MIN_MUT_RANK_CI_MIXMHC",
    "COUNT_MUT_RANK_CI_PRIME","COUNT_MUT_RANK_CI_netMHCpan","next_best_BA_mut_ranks",
    "wt_Rank_EL_0","bestWTMatchScore_I","bestWTMatchOverlap_I","bestMutationScore_I",
    "CCF","TumorContent","rnaseq_alt_support","nb_mutations_in_gene_Intogen",
    "nb_same_mutation_Intogen","GTEx_all_tissues_expression_mean","Sample_Tissue_expression_GTEx",
]


def colvec(rows, name):
    v=np.array([fnum(r.get(name,"")) for r in rows],float)
    med=np.nanmedian(v[np.isfinite(v)]) if np.isfinite(v).any() else 0.0
    v[~np.isfinite(v)]=med
    return v


def build_base(rows):
    base=[]
    for r in rows:
        vec=[]
        for f in BASE_FEATURES:
            x=fnum(r.get(f,""))
            if f in RANK_FEATURES: x=-(min(x,100.0)) if x==x else 0.0
            vec.append(x)
        base.append(vec)
    base=np.array(base,float)
    med=np.nanmedian(np.where(np.isfinite(base),base,np.nan),axis=0)
    med=np.where(np.isfinite(med),med,0.0)
    ii=np.where(~np.isfinite(base)); base[ii]=np.take(med,ii[1])
    return base


def main():
    rows=list(csv.DictReader(open(DATA),delimiter='\t'))
    base=build_base(rows)
    y=np.array([1 if r['response_type']=='CD8' else (0 if r['response_type']=='negative' else -1) for r in rows])
    tt=np.array([r['train_test'] for r in rows]); pat=np.array([r['patient'] for r in rows])
    isCD8=(y==1).astype(int)
    train_mask=(tt=="train"); test_mask=(tt=="test")
    avail=[c for c in CANDIDATES if c in rows[0]]
    cand={c:colvec(rows,c) for c in avail}

    cv0=cv_recall_at20(base,y,pat,isCD8,train_mask)
    print(f"baseline CV recall@20 = {cv0:.4f}\n--- single-add screen (TRAIN CV) ---")
    scored=[]
    for c in avail:
        X=np.hstack([base,cand[c][:,None]])
        cv=cv_recall_at20(X,y,pat,isCD8,train_mask)
        scored.append((cv,c)); print(f"  +{c:32s} {cv:.4f}  {'KEEP' if cv>cv0+1e-4 else ''}")
    scored.sort(reverse=True)

    # greedy forward selection from best-screened, TRAIN CV only
    chosen=[]; cur=cv0; curX=base
    for cv,c in scored:
        if cv<=cv0+1e-4: continue
        tryX=np.hstack([curX,cand[c][:,None]])
        cvn=cv_recall_at20(tryX,y,pat,isCD8,train_mask)
        if cvn>cur+1e-4:
            chosen.append(c); cur=cvn; curX=tryX
            print(f"  forward-add {c}: CV -> {cvn:.4f} (accept)")
    print(f"chosen: {chosen}  final TRAIN CV recall@20 = {cur:.4f}")

    print("\n=== LOCKED TEST EVAL (once) ===")
    from sklearn.metrics import roc_auc_score
    tp=sorted(set(pat[test_mask]))
    for label,Xf in [("baseline",base),(f"+{chosen or 'none'}",curX)]:
        sc=ensemble_scores(Xf[train_mask&(y>=0)],isCD8[train_mask&(y>=0)],Xf[test_mask])
        m=y[test_mask]>=0
        auc=roc_auc_score(isCD8[test_mask][m],sc[m]); r=recall(sc,isCD8[test_mask],pat[test_mask],tp)
        print(f"{label:40s} AUC {auc:.3f}  recall@20 {r[20]:.3f}  recall@30 {r[30]:.3f}")


if __name__=="__main__":
    main()

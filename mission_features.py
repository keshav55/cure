"""
mission_features.py — honest feature search on top of mission_lopo's baseline.

Adds computed amino-acid physicochemical-change features and selects them using
PATIENT-GROUPED cross-validation on the TRAIN split ONLY. The held-out test set is
scored exactly once, at the end, with the feature set frozen. This is the discipline
the repo demands ("never trust a perfect score — always run the real benchmark").

No mhcflurry; does not touch scorer.py / vaccine_selector.py.
"""
import csv, numpy as np
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
from mission_lopo import BASE_FEATURES, RANK_FEATURES, fnum, DATA

# --- amino-acid physicochemical scales (standard published values) ---
KD_HYDRO = {  # Kyte-Doolittle hydropathy
 'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,
 'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
VOLUME = {  # residue volume (A^3)
 'A':88.6,'R':173.4,'N':114.1,'D':111.1,'C':108.5,'Q':143.8,'E':138.4,'G':60.1,'H':153.2,
 'I':166.7,'L':166.7,'K':168.6,'M':162.9,'F':189.9,'P':112.7,'S':89.0,'T':116.1,'W':227.8,'Y':193.6,'V':140.0}
CHARGE = {'D':-1,'E':-1,'K':1,'R':1,'H':0.1}
AROMATIC = set('FWY')
POLAR = set('STNQCY')  # polar uncharged (+Y)


def aa_feats(wt, mt):
    if len(wt) != 1 or len(mt) != 1 or wt not in KD_HYDRO or mt not in KD_HYDRO:
        return [0.0]*6
    d_hydro = KD_HYDRO[mt] - KD_HYDRO[wt]
    d_vol   = VOLUME[mt] - VOLUME[wt]
    d_charge = CHARGE.get(mt, 0) - CHARGE.get(wt, 0)
    polar_to_arom = 1.0 if (wt in POLAR and mt in AROMATIC) else 0.0
    to_arom = 1.0 if (mt in AROMATIC and wt not in AROMATIC) else 0.0
    gain_charge = 1.0 if abs(CHARGE.get(mt,0)) > abs(CHARGE.get(wt,0)) else 0.0
    return [d_hydro, d_vol, d_charge, polar_to_arom, to_arom, gain_charge]

AA_NAMES = ["d_hydro","d_vol","d_charge","polar->arom","to_arom","gain_charge"]


def load_full():
    rows = list(csv.DictReader(open(DATA), delimiter="\t"))
    base = []
    for r in rows:
        vec=[]
        for f in BASE_FEATURES:
            v=fnum(r.get(f,""))
            if f in RANK_FEATURES:
                v = -(min(v,100.0)) if v==v else 0.0
            vec.append(v)
        base.append(vec)
    base=np.array(base,float)
    med=np.nanmedian(np.where(np.isfinite(base),base,np.nan),axis=0)
    med=np.where(np.isfinite(med),med,0.0)
    ii=np.where(~np.isfinite(base)); base[ii]=np.take(med,ii[1])
    aa=np.array([aa_feats(r.get('aa_wt',''),r.get('aa_mutant','')) for r in rows],float)
    y=np.array([1 if r['response_type']=='CD8' else (0 if r['response_type']=='negative' else -1) for r in rows])
    tt=np.array([r['train_test'] for r in rows]); pat=np.array([r['patient'] for r in rows])
    return base, aa, y, tt, pat, rows


def ensemble_scores(Xtr,ytr,Xte):
    sc=StandardScaler().fit(Xtr); Xtr_s,Xte_s=sc.transform(Xtr),sc.transform(Xte)
    out=np.zeros(Xte.shape[0])
    for name,mdl,w in [("gbt",GradientBoostingClassifier(n_estimators=200,max_depth=2,learning_rate=0.1,random_state=0),0.4),
                       ("rf",RandomForestClassifier(n_estimators=300,max_depth=6,random_state=0,n_jobs=-1),0.4),
                       ("lr",LogisticRegression(max_iter=2000,C=1.0),0.2)]:
        fX=Xtr_s if name=="lr" else Xtr; pX=Xte_s if name=="lr" else Xte
        mdl.fit(fX,ytr); out+=w*mdl.predict_proba(pX)[:,1]
    return out


def recall(scores,isCD8,pat,patients,ks=(20,30)):
    o={k:[] for k in ks}
    for p in patients:
        idx=np.where(pat==p)[0]
        if idx.size==0: continue
        npos=int(isCD8[idx].sum())
        if npos==0: continue
        order=idx[np.argsort(-scores[idx])]
        for k in ks: o[k].append(int(isCD8[order[:k]].sum())/npos)
    return {k:(float(np.mean(v)) if v else float('nan')) for k,v in o.items()}


def cv_recall_at20(X, y, pat, isCD8, train_mask, n_splits=5):
    """Patient-grouped CV recall@20 on TRAIN patients only."""
    idx=np.where(train_mask)[0]
    Xtr,ytr,ptr,ctr = X[idx], y[idx], pat[idx], isCD8[idx]
    fitmask = ytr>=0  # CD8 or negative only for fitting
    gkf=GroupKFold(n_splits=n_splits)
    recs=[]
    # split on patients present in train
    for tr,va in gkf.split(Xtr, (ctr>0), groups=ptr):
        trm = tr[(ytr[tr]>=0)]
        sc = ensemble_scores(Xtr[trm], ctr[trm], Xtr[va])
        vp = sorted(set(ptr[va]))
        r = recall(sc, ctr[va], ptr[va], vp)
        if r[20]==r[20]: recs.append(r[20])
    return float(np.mean(recs))


def main():
    base, aa, y, tt, pat, rows = load_full()
    isCD8=(y==1).astype(int)
    train_mask=(tt=="train"); test_mask=(tt=="test")

    print("=== TRAIN-ONLY patient-grouped 5-fold CV (feature selection) ===")
    cv_base = cv_recall_at20(base, y, pat, isCD8, train_mask)
    print(f"baseline (8 published feats)      CV recall@20 = {cv_base:.4f}")

    # evaluate each aa feature added singly, on TRAIN CV only
    keep=[]
    for j,name in enumerate(AA_NAMES):
        Xj=np.hstack([base, aa[:, [j]]])
        cvj=cv_recall_at20(Xj, y, pat, isCD8, train_mask)
        flag = "KEEP" if cvj > cv_base + 1e-4 else "drop"
        if cvj > cv_base + 1e-4: keep.append(j)
        print(f"  +{name:14s} CV recall@20 = {cvj:.4f}  ({flag})")

    # combined kept set, still TRAIN CV only
    if keep:
        Xk=np.hstack([base, aa[:, keep]])
        cvk=cv_recall_at20(Xk, y, pat, isCD8, train_mask)
        print(f"combined kept {[AA_NAMES[j] for j in keep]} CV recall@20 = {cvk:.4f}")
        use_extra = keep if cvk > cv_base + 1e-4 else []
    else:
        use_extra=[]

    print("\n=== FINAL LOCKED TEST EVAL (touched once) ===")
    Xbase_final = base
    Xnew_final  = np.hstack([base, aa[:, use_extra]]) if use_extra else base
    tp=sorted(set(pat[test_mask]))
    for label, Xf in [("baseline (published)", Xbase_final),
                      (f"+aa {[AA_NAMES[j] for j in use_extra] or 'none kept'}", Xnew_final)]:
        sc=ensemble_scores(Xf[train_mask & (y>=0)], isCD8[train_mask & (y>=0)], Xf[test_mask])
        aucm=y[test_mask]>=0
        auc=roc_auc_score(isCD8[test_mask][aucm], sc[aucm])
        r=recall(sc, isCD8[test_mask], pat[test_mask], tp)
        print(f"{label:34s} AUC {auc:.3f}  recall@20 {r[20]:.3f}  recall@30 {r[30]:.3f}")


if __name__=="__main__":
    import warnings; warnings.filterwarnings("ignore")
    main()

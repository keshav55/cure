"""Aggregate LOPO folds + paired Wilcoxon: baseline vs +3feat over all CD8 patients."""
import json, glob, numpy as np
from scipy.stats import wilcoxon

folds = []
for f in sorted(glob.glob(".mission_lopo_out/fold_*.json")):
    folds.extend(json.load(open(f)))
folds.sort(key=lambda d: d["patient"])
n = len(folds)
b20 = np.array([d["base_r20"] for d in folds]); n20 = np.array([d["new_r20"] for d in folds])
b30 = np.array([d["base_r30"] for d in folds]); n30 = np.array([d["new_r30"] for d in folds])

print(f"TRUE LOPO over {n} CD8 patients")
for name, b, nw in [("recall@20", b20, n20), ("recall@30", b30, n30)]:
    d = nw - b
    better = int((d > 0).sum()); worse = int((d < 0).sum()); tie = int((d == 0).sum())
    print(f"\n{name}: baseline {b.mean():.4f} -> +3feat {nw.mean():.4f}  delta {d.mean():+.4f}")
    print(f"  patients better {better} / worse {worse} / tie {tie}")
    nonzero = d[d != 0]
    if len(nonzero) >= 1:
        try:
            w, p = wilcoxon(nw, b, zero_method="wilcox", alternative="two-sided")
            wg, pg = wilcoxon(nw, b, zero_method="wilcox", alternative="greater")
            print(f"  Wilcoxon signed-rank: two-sided p={p:.4g} ; one-sided(greater) p={pg:.4g}")
        except Exception as e:
            print(f"  Wilcoxon failed: {e}")
    # bootstrap CI on mean delta
    rng = np.random.default_rng(0)
    boots = np.array([d[rng.integers(0, n, n)].mean() for _ in range(5000)])
    lo, hi = np.percentile(boots, [2.5, 97.5])
    print(f"  bootstrap 95% CI mean delta: [{lo:+.4f}, {hi:+.4f}]  P(delta>0)={(boots>0).mean():.3f}")

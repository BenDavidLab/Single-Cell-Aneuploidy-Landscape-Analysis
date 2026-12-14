"""Gradient boosting (+count) on Bill's label: with vs without the count feature; Platt calibration inside CV (fit on the other
folds' held-out scores); thresholds for target precision / NPV; precision and AUC by transcript count (look for a knee);
then the final model (all macrophages) saved for Xenium."""
import os, sys, pickle, numpy as np, pandas as pd
sys.argv = [sys.argv[0], "none"]
HERE = os.path.dirname(os.path.abspath(__file__)); exec(open(f"{HERE}/sweep.py").read().split("if __name__")[0])
from sklearn.linear_model import LogisticRegression as LR
def hgb_nc(thr=3):
    def make(tr, test, fit, val):
        c = cols_for(tr, thr); rc = wcorr(np.where(tr)[0], ylog)[c]; cc = c[np.argsort(-np.abs(rc))[:300]]
        m = HistGradientBoostingClassifier(max_iter=500, learning_rate=0.05, max_leaf_nodes=31, min_samples_leaf=50,
                                           l2_regularization=1.0, early_stopping=True, random_state=0)
        return m.fit(Z[tr][:, cc], yb[tr]).decision_function(Z[test][:, cc])
    return make
s_c = np.load(f"{L}/bill_score_gradient_boosting_(+count).npy"); s_n = run("hgb no count", hgb_nc())
fold = np.zeros(len(o), int)
for k_, te in enumerate(FOLDS): fold[np.isin(pat, te)] = k_
def platt(s):
    P = np.zeros(len(s))
    for k_ in range(5):
        m = LR(C=1e6).fit(s[fold != k_, None], yb[fold != k_]); P[fold == k_] = m.predict_proba(s[fold == k_, None])[:, 1]
    return P
out = []
for name, s in (("with count", s_c), ("without count", s_n)):
    P = platt(s); out.append((name, P))
    print(f"== {name}: pooled AUC {auc(P, yb):.3f}; within patient {np.nanmean([auc(P[pat == q], yb[pat == q]) for q in np.unique(pat) if (pat == q).sum() >= 20]):.3f}")
    cal = pd.DataFrame({"P": P, "y": yb}).assign(bin=pd.qcut(P, 10, labels=False)).groupby("bin").agg(pred=("P", "mean"), obs=("y", "mean"))
    print("calibration (decile: mean predicted vs observed):", "; ".join(f"{a:.2f}/{b:.2f}" for a, b in cal.values))
    for tp, tn in ((0.85, 0.85), (0.9, 0.8), (0.9, 0.9)):
        grid = np.linspace(0.01, 0.99, 197)
        hi = next((g for g in grid if (P >= g).sum() > 50 and yb[P >= g].mean() >= tp), None)
        lo = next((g for g in grid[::-1] if (P <= g).sum() > 50 and (~yb[P <= g]).mean() >= tn), None)
        if hi is None or lo is None: print(f"  target PPV {tp} / NPV {tn}: not reachable (hi {hi}, lo {lo})"); continue
        h, l_ = P >= hi, P <= lo
        print(f"  target PPV {tp} / NPV {tn}: SPP1+ if P >= {hi:.2f} ({100 * h.mean():.0f}% of macs, precision {yb[h].mean():.2f}); "
              f"SPP1- if P <= {lo:.2f} ({100 * l_.mean():.0f}%, NPV {(~yb[l_]).mean():.2f}); middle {100 * (~h & ~l_).mean():.0f}%; "
              f"patients with >= 10 in both groups {int(((pd.Series(h).groupby(pat).sum() >= 10) & (pd.Series(l_).groupby(pat).sum() >= 10)).sum())}/{len(set(pat))}")
# by transcript count (with count model)
P = out[0][1]; Tq = pd.qcut(T, 10)
print("== by transcript-count decile (with-count model): AUC | precision of top 15% within decile | SPP1+ prevalence")
for b in Tq.categories:
    i = np.asarray(Tq == b); c_ = P[i] >= np.quantile(P[i], 0.85)
    print(f"  {b}: AUC {auc(P[i], yb[i]):.3f} | prec {yb[i][c_].mean():.2f} | prev {yb[i].mean():.2f}")
pd.DataFrame({"patient": pat, "state": st, "T": T, "y": yb, "P_count": out[0][1], "P_nocount": out[1][1]}).to_parquet(f"{L}/bill_calib.parquet")

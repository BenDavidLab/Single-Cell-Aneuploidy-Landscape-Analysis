"""Final L2 logistic (filter 1.5x, Bill label) on all scRNA macrophages; C chosen by 5-fold patient CV (within-patient AUC)."""
import os, sys, numpy as np, pandas as pd
sys.argv = [sys.argv[0], "none"]
HERE = os.path.dirname(os.path.abspath(__file__)); exec(open(f"{HERE}/sweep.py").read().split("if __name__")[0])
c = cols_for(np.ones(len(o), bool), 1.5); best = None
for C in (0.001, 0.003, 0.01, 0.03):
    s = np.full(len(o), np.nan)
    for te in FOLDS:
        t_ = np.isin(pat, te); s[t_] = LogisticRegression(C=C, max_iter=500).fit(Z[~t_][:, c], yb[~t_]).decision_function(Z[t_][:, c])
    a = np.nanmean([auc(s[pat == q], yb[pat == q]) for q in np.unique(pat) if (pat == q).sum() >= 20]); print(C, round(a, 4))
    if best is None or a > best[0]: best = (a, C)
m = LogisticRegression(C=best[1], max_iter=1000).fit(Z[:, c], yb)
pd.DataFrame({"gene": pg[c], "coef": m.coef_[0]}).to_csv(f"{HERE}/final_l2.csv", index=False); print("C", best[1], "genes", len(c))

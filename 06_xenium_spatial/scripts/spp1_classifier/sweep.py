"""Bill et al. label (SPP1 > 3 UMI, full depth) from Xenium-like cells. Each scRNA macrophage thinned to a depth drawn from the
real Xenium macrophage transcript counts. Features log1p(per 1,000 panel transcripts), z-scored within patient; optional
log(transcripts) feature. 5-fold patient-held-out; tuning on an inner 25% of training patients. Saves held-out scores."""
import os, sys, warnings, numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.ensemble import HistGradientBoostingClassifier
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); L = f"/lscratch/{os.environ['SLURM_JOB_ID']}"
CL = os.path.join(os.path.dirname(HERE), "classifier")
src = open(f"{CL}/models_cv.py").read(); exec(src[src.index("import os"):src.index("def features(")].replace("ratio[ratio >= 3]", "ratio[ratio >= 0]"))
def auc(s, t): return stats.mannwhitneyu(s[t], s[~t]).statistic / (t.sum() * (~t).sum()) if 0 < t.sum() < len(t) else np.nan
yb = spp1 > 3
B = ".../projects/breast_sc_models"; sys.path[:0] = [f"{B}/navin_xenium_cna", f"{B}/navin_mac_cna", f"{B}/notebooks/scripts/spatial"]
import spatial_test as stt
xd = np.concatenate([(lambda m: m.nCount_Xenium.values[m.cell_state.astype(str).str.startswith("mac-").values])(
    pd.read_parquet(f"{stt.XC}/x_{s_}_meta.parquet", columns=["cell_state", "nCount_Xenium"])) for s_ in sorted(stt.XCONS)])
rng = np.random.default_rng(0); target = rng.choice(xd, len(o)); p = np.minimum(1, target / tot)
Tc = M[:, pan].tocoo(); k = rng.binomial(Tc.data.astype(int), p[Tc.row])
full = sp.csr_matrix((k, (Tc.row, Tc.col)), shape=(len(o), len(pan))); T = np.maximum(1, np.asarray(full.sum(1)).ravel())
X = (sp.diags(1e3 / T) @ full[:, keepg]).tocsr(); X.data = np.log1p(X.data); X = X.toarray().astype(np.float32)
G = pd.DataFrame(X).groupby(pat); Z = ((X - G.transform("mean").values) / (G.transform("std").values + 1e-6)).astype(np.float32)
logT = ((np.log(T) - np.log(T).mean()) / np.log(T).std()).astype(np.float32)
rat = ratio.reindex(pg).values
np.save(f"{L}/bill_T.npy", T)
pts = np.array(sorted(set(pat))); r = np.random.default_rng(1); r.shuffle(pts); FOLDS = np.array_split(pts, 5)
def wcorr(rows, t):
    Zc = Z[rows]; tc = t[rows] - pd.Series(t[rows]).groupby(pat[rows]).transform("mean").values
    return (Zc * ((tc - tc.mean()) / tc.std())[:, None]).mean(0) / (Zc.std(0) + 1e-9)
def run(name, make):
    s = np.full(len(o), np.nan)
    for k_, te in enumerate(FOLDS):
        test = np.isin(pat, te); tr = ~test
        trp = np.array(sorted(set(pat[tr]))); rr = np.random.default_rng(10 + k_); rr.shuffle(trp)
        inner = np.isin(pat, trp[: len(trp) // 4])
        s[test] = make(tr, test, tr & ~inner, tr & inner)
    return s
def feats(cols, count):
    return (lambda rows: np.column_stack([Z[rows][:, cols], logT[rows]]) if count else Z[rows][:, cols])
def cols_for(tr, thr):
    return np.where(((X[tr] > 0).mean(0) >= 0.01) & (rat >= thr))[0]
def logistic(pen, thr=3, count=False, l1s=(None,)):
    def make(tr, test, fit, val):
        c = cols_for(tr, thr); F = feats(c, count); best = None
        for l1 in l1s:
            for C in (0.001, 0.003, 0.01, 0.03, 0.1):
                kw = dict(penalty=pen, C=C, max_iter=400, tol=1e-3, solver="saga" if pen != "l2" else "lbfgs")
                if l1 is not None: kw["l1_ratio"] = l1
                m = LogisticRegression(**kw).fit(F(np.where(fit)[0]), yb[fit]); a = auc(m.decision_function(F(np.where(val)[0])), yb[val])
                if best is None or a > best[0]: best = (a, kw)
        return LogisticRegression(**best[1]).fit(F(np.where(tr)[0]), yb[tr]).decision_function(F(np.where(test)[0]))
    return make
def ridge_log(thr=3):
    def make(tr, test, fit, val):
        c = cols_for(tr, thr); return Ridge(alpha=3000).fit(Z[tr][:, c], ylog[tr]).predict(Z[test][:, c])
    return make
def corr_top(k_, thr=3):
    def make(tr, test, fit, val):
        c = cols_for(tr, thr); rc = wcorr(np.where(tr)[0], ylog)[c]; cc = c[np.argsort(-rc)[:k_]]
        return LogisticRegression(C=0.1, max_iter=500).fit(Z[tr][:, cc], yb[tr]).decision_function(Z[test][:, cc])
    return make
def module(thr=3):
    def make(tr, test, fit, val):
        c = cols_for(tr, thr); d = Z[tr & (st == "mac-angio")][:, c].mean(0) - Z[tr & (st != "mac-angio")][:, c].mean(0)
        return Z[test][:, c[np.argsort(-d)[:30]]].mean(1)
    return make
def stability(thr=3):
    def make(tr, test, fit, val):
        c = cols_for(tr, thr); trp = np.array(sorted(set(pat[tr]))); rr = np.random.default_rng(3); cnt = np.zeros(len(c))
        for b in range(20):
            h = np.isin(pat, rr.choice(trp, len(trp) // 2, replace=False)) & tr
            cnt += LogisticRegression(penalty="l1", C=0.01, solver="liblinear").fit(Z[h][:, c], yb[h]).coef_[0] != 0
        cc = c[cnt >= 14]; return LogisticRegression(C=0.1, max_iter=500).fit(Z[tr][:, cc], yb[tr]).decision_function(Z[test][:, cc])
    return make
def hgb(thr=3):
    def make(tr, test, fit, val):
        c = cols_for(tr, thr); rc = wcorr(np.where(tr)[0], ylog)[c]; cc = c[np.argsort(-np.abs(rc))[:300]]
        F = lambda rows: np.column_stack([Z[rows][:, cc], logT[rows]])
        m = HistGradientBoostingClassifier(max_iter=500, learning_rate=0.05, max_leaf_nodes=31, min_samples_leaf=50,
                                           l2_regularization=1.0, early_stopping=True, random_state=0)
        return m.fit(F(np.where(tr)[0]), yb[tr]).decision_function(F(np.where(test)[0]))
    return make
MODELS = {"L2 logistic": logistic("l2"), "L1 logistic": logistic("l1"), "elastic-net logistic": logistic("elasticnet", l1s=(0.2, 0.5, 0.8)),
          "ridge on log SPP1": ridge_log(), "gradient boosting (+count)": hgb(), "correlation-ranked top 50": corr_top(50),
          "correlation-ranked top 15": corr_top(15), "stability-selected": stability(), "mac-angio module": module(),
          "L2 logistic, filter 1.5x": logistic("l2", thr=1.5), "L2 logistic, filter 2x": logistic("l2", thr=2),
          "L2 logistic, filter 5x": logistic("l2", thr=5), "L2 logistic, all genes (spillover risk)": logistic("l2", thr=0),
          "L2 logistic + count": logistic("l2", count=True)}
if __name__ == "__main__":
    name = sys.argv[1]; s = run(name, MODELS[name]); np.save(f"{L}/bill_score_{name.replace(' ', '_').replace('/', '')}.npy", s)
    rows = {}
    for c in (10, 15, 25):
        call = pd.Series(s).groupby(pat).transform(lambda x: x >= x.quantile(1 - c / 100)).values.astype(bool)
        rows[f"prec top {c}%"] = round(yb[call].mean(), 3)
    a = np.nanmean([auc(s[pat == q], yb[pat == q]) for q in np.unique(pat) if (pat == q).sum() >= 20])
    print(f"{name} | AUC within patient {a:.3f} | pooled AUC {auc(s, yb):.3f} | " + " | ".join(f"{k}: {v}" for k, v in rows.items()), flush=True)

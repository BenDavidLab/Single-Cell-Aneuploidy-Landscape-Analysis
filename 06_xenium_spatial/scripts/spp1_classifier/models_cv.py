"""Exploratory: a real attempt at a better SPP1 predictor for macrophages from Xenium panel genes.
Cells: Yan et al. scRNA cells annotated as macrophages (cell_state mac-*), raw counts. Features: macrophage-specific panel genes
(Xenium macrophage / cancer level >= 3, CD68 dropped, detected in >= 1% of training cells), log1p(per 1,000 panel transcripts).
Depths: full scRNA depth (ceiling) and thinned to ~300 panel transcripts (Xenium-like). Outer CV: 5 folds by patient; every
selection and tuning step inside the training patients (inner split: 25% of training patients).
Targets: binary = SPP1 in the patient's top quarter; continuous = log1p(SPP1 per 10,000), centred within patient.
Evaluation: calls within patient; within-patient AUC (mean over patients with >= 20 cells), pooled AUC, precision/recall of the
top 15%. Usage: python models_cv.py NWORKERS"""
import os, sys, warnings, numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.ensemble import HistGradientBoostingClassifier
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); L = f"/lscratch/{os.environ['SLURM_JOB_ID']}"
M = sp.load_npz(f"{L}/cs_scrna_macs.npz").tocsr(); o = pd.read_parquet(f"{L}/cs_scrna_obs.parquet")
g = np.array(pd.read_csv(f"{L}/cs_scrna_genes.csv").iloc[:, 0].values); gi = {x: i for i, x in enumerate(g)}
ratio = pd.read_csv(f"{L}/cs_xen_ratio_all.csv", index_col=0).ratio
spp1 = M[:, gi["SPP1"]].toarray().ravel(); f = spp1 / o.ncount.values; pat = o.donor.values; st = o.state.values
pan = np.array([i for i, x in enumerate(g) if x != "SPP1"]); pg = g[pan]; Mp = M[:, pan]
keepg = np.isin(pg, ratio[ratio >= 3].index) & (pg != "CD68"); Mp = Mp[:, keepg]; pg = pg[keepg]
tot = np.asarray(M[:, pan].sum(1)).ravel()
topq = lambda v, q=0.75: pd.Series(v).groupby(pat).transform(lambda x: x >= x.quantile(q)).values.astype(bool)
y = topq(f); ylog = np.log1p(1e4 * f); ylog = ylog - pd.Series(ylog).groupby(pat).transform("mean").values
GENES9 = open(f"{HERE}/../spp1_proxy_genes.txt").read().split()

def features(depth):
    if depth == "full": C, T = Mp, tot
    else:
        rng = np.random.default_rng(0); p = np.minimum(1, 300 / tot); Tc = M[:, pan].tocoo()
        k = rng.binomial(Tc.data.astype(int), p[Tc.row]); full = sp.csr_matrix((k, (Tc.row, Tc.col)), shape=(len(o), len(pan)))
        T = np.maximum(1, np.asarray(full.sum(1)).ravel()); C = full[:, keepg]
    X = (sp.diags(1e3 / T) @ C).tocsr(); X.data = np.log1p(X.data)
    s9 = np.asarray(C[:, [list(pg).index(x) for x in GENES9]].sum(1)).ravel() / T
    return X.toarray().astype(np.float32), s9

def wcorr(X, t, rows):
    # within-patient-centred correlation of each gene with target t over rows
    Xc = X[rows] - pd.DataFrame(X[rows]).groupby(pat[rows]).transform("mean").values
    tc = t[rows] - pd.Series(t[rows]).groupby(pat[rows]).transform("mean").values
    return (Xc * ((tc - tc.mean()) / tc.std())[:, None]).mean(0) / (Xc.std(0) + 1e-9)

def auc(s, t):
    return stats.mannwhitneyu(s[t], s[~t]).statistic / (t.sum() * (~t).sum()) if 0 < t.sum() < len(t) else np.nan

def wauc(s, rows):
    a = [auc(s[rows][pat[rows] == p_], y[rows][pat[rows] == p_]) for p_ in np.unique(pat[rows]) if (pat[rows] == p_).sum() >= 20]
    return np.nanmean(a)

def run(args):
    depth, k = args
    X, s9 = features(depth)
    pts = np.array(sorted(set(pat))); r = np.random.default_rng(1); r.shuffle(pts); te_p = np.array_split(pts, 5)[k]
    test = np.isin(pat, te_p); tr = ~test
    det = (X[tr] > 0).mean(0) >= 0.01; X = X[:, det]; genes = pg[det]
    mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-6; Xs = (X - mu) / sd
    trp = np.array(sorted(set(pat[tr]))); r3 = np.random.default_rng(10 + k); r3.shuffle(trp)
    inner = np.isin(pat, trp[: len(trp) // 4]); fit = tr & ~inner; val = tr & inner
    out = {"9-gene score (fixed)": s9[test]}
    rc = wcorr(Xs, ylog, np.where(fit)[0]); order = np.argsort(-rc)
    # 1. correlation-ranked gene sum (z-scored genes), k tuned
    best = max((wauc(Xs[:, order[:kk]].sum(1), np.where(val)[0]), kk) for kk in (5, 9, 15, 25, 50, 100))
    rc_all = wcorr(Xs, ylog, np.where(tr)[0]); o_all = np.argsort(-rc_all)
    out[f"top-correlated genes, summed"] = Xs[test][:, o_all[:best[1]]].sum(1)
    # 2. correlation-weighted sum of all positively correlated genes
    w = np.clip(rc_all, 0, None); out["correlation-weighted sum"] = Xs[test] @ w
    # 3. elastic-net logistic (binary), tuned
    best = None
    for l1 in (0.1, 0.5, 0.9):
        for C in (0.003, 0.01, 0.03, 0.1):
            m = LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=l1, C=C, max_iter=300, tol=1e-3).fit(Xs[fit], y[fit])
            a = wauc(m.decision_function(Xs), np.where(val)[0])
            if best is None or a > best[0]: best = (a, l1, C)
    m = LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=best[1], C=best[2], max_iter=500, tol=1e-3).fit(Xs[tr], y[tr])
    out["elastic-net logistic"] = m.decision_function(Xs[test])
    # 4. ridge regression on log SPP1 (within-patient centred), tuned
    best = max((wauc(Ridge(alpha=a_).fit(Xs[fit], ylog[fit]).predict(Xs), np.where(val)[0]), a_) for a_ in (10, 100, 1000, 10000))
    out["ridge regression, log SPP1"] = Ridge(alpha=best[1]).fit(Xs[tr], ylog[tr]).predict(Xs[test])
    # 5. gradient boosting on the 300 most correlated genes (early stopping on an internal split)
    top = o_all[:300]
    hgb = HistGradientBoostingClassifier(max_iter=400, learning_rate=0.05, max_leaf_nodes=31, min_samples_leaf=40,
                                         l2_regularization=1.0, early_stopping=True, validation_fraction=0.15, random_state=0)
    out["gradient boosting"] = hgb.fit(Xs[tr][:, top], y[tr]).decision_function(Xs[test][:, top])
    # 6. stability selection: L1 logistic on 20 half-samples of training patients; genes kept in >= 70%, then L2 logistic
    cnt = np.zeros(Xs.shape[1]); rr = np.random.default_rng(20 + k)
    for b in range(20):
        half = np.isin(pat, rr.choice(trp, len(trp) // 2, replace=False)) & tr
        cnt += LogisticRegression(penalty="l1", C=0.01, solver="liblinear").fit(Xs[half], y[half]).coef_[0] != 0
    sel = cnt >= 14
    m = LogisticRegression(C=0.1, max_iter=1000).fit(Xs[tr][:, sel], y[tr])
    out["stability-selected logistic"] = m.decision_function(Xs[test][:, sel])
    # 7. mac-angio module: top 30 genes up in mac-angio vs other macrophages (training cells), mean z
    d = Xs[tr & (st == "mac-angio")].mean(0) - Xs[tr & (st != "mac-angio")].mean(0); mod = np.argsort(-d)[:30]
    out["mac-angio module score"] = Xs[test][:, mod].mean(1)
    print(depth, k, "done; stability genes", int(sel.sum()), flush=True)
    return depth, k, np.where(test)[0], out, list(genes[sel]), list(genes[o_all[:20]])

if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.environ["OMP_NUM_THREADS"] = "1"
    jobs = [(d, k) for d in ("full", "300") for k in range(5)]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = list(ex.map(run, jobs))
    rows = []; S = {}
    for depth in ("full", "300"):
        names = list(R[0][3])
        for n in names:
            s = np.full(len(o), np.nan)
            for d_, k, idx, out, _, _ in R:
                if d_ == depth: s[idx] = out[n]
            S[(depth, n)] = s
            call = topq(s, 0.85); low = ~topq(s, 0.5)
            rows.append({"depth": depth, "predictor": n, "AUC within patient": round(wauc(s, np.arange(len(o))), 3),
                         "AUC pooled": round(auc(s, y), 3), "top 15% precision": round(y[call].mean(), 3),
                         "top 15% recall": round((call & y).sum() / y.sum(), 3),
                         "SPP1 top15 / bottom half": round(f[call].mean() / f[low].mean(), 2),
                         "% mac-angio in top 15%": round(100 * (st[call] == "mac-angio").mean())})
    t = pd.DataFrame(rows); t.to_csv(f"{HERE}/models_cv.csv", index=False); print(t.to_string())
    print("prevalence", round(y.mean(), 3), "| mac-angio % of all", round(100 * (st == "mac-angio").mean(), 1))
    for d_, k, _, _, sel, top20 in R:
        if d_ == "300": print("fold", k + 1, "stability genes:", sel[:25], "| top correlated:", top20[:12])
    pd.DataFrame({f"{a}|{b}": v for (a, b), v in S.items()}).assign(patient=pat, state=st, y=y).to_parquet(f"{L}/cs_models_cv_scores.parquet")

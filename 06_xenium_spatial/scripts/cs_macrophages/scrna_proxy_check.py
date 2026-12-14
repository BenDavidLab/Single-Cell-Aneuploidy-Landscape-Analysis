"""Check the chosen SPP1-like proxy in scRNA macrophages: AUC for SPP1+ and for top-quarter SPP1, by depth; proxy share by state."""
import os, numpy as np, pandas as pd, scipy.sparse as sp
from sklearn.metrics import roc_auc_score
HERE = os.path.dirname(os.path.abspath(__file__)); L = f"/lscratch/{os.environ['SLURM_JOB_ID']}"
M = sp.load_npz(f"{L}/cs_scrna_macs.npz").tocsr(); o = pd.read_parquet(f"{L}/cs_scrna_obs.parquet")
g = list(pd.read_csv(f"{L}/cs_scrna_genes.csv").iloc[:, 0].values); gi = {x: i for i, x in enumerate(g)}
top = open(f"{HERE}/spp1_proxy_genes.txt").read().split()
spp1 = M[:, gi["SPP1"]].toarray().ravel(); f = spp1 / o.ncount.values
pan = [i for i, x in enumerate(g) if x != "SPP1"]; Mp = M[:, pan]; tot = np.asarray(Mp.sum(1)).ravel()
tk = [pan.index(gi[x]) for x in top]; rng = np.random.default_rng(0); out = []
for depth in (None, 1000, 300, 150):
    if depth is None: S = np.asarray(Mp[:, tk].sum(1)).ravel() / tot
    else:
        p = np.minimum(1, depth / tot); Cc = rng.binomial(Mp[:, tk].toarray().astype(int), p[:, None])
        S = Cc.sum(1) / np.maximum(1, rng.binomial(tot.astype(int), p))
    # within-patient top quarter, as in Xenium
    hiS = pd.Series(S).groupby(o.donor.values).transform(lambda v: v >= np.quantile(v, .75)).values.astype(bool)
    hiF = pd.Series(f).groupby(o.donor.values).transform(lambda v: v >= np.quantile(v, .75)).values.astype(bool)
    out.append(dict(depth=depth or "full", AUC_SPP1_any=roc_auc_score(spp1 > 0, S), AUC_SPP1_topQ=roc_auc_score(hiF, S),
                    pct_proxyhigh_that_are_SPP1topQ=100 * hiF[hiS].mean(), SPP1_fold_proxyhigh_vs_rest=f[hiS].mean() / f[~hiS].mean()))
    if depth == 300:
        o["proxy_high"] = hiS
        print((100 * o.groupby("state").proxy_high.mean()).round(1).to_string())
r = pd.DataFrame(out).round(3); print(r.to_string()); r.to_csv(f"{HERE}/scrna_proxy_check.csv", index=False)

"""SPP1/CXCL9 by Yan state in scRNA macrophages; SPP1-proxy gene choice (Xenium-panel genes). Writes only here."""
import os, numpy as np, pandas as pd, scipy.sparse as sp
from sklearn.metrics import roc_auc_score
HERE = os.path.dirname(os.path.abspath(__file__)); L = f"/lscratch/{os.environ['SLURM_JOB_ID']}"
M = sp.load_npz(f"{L}/cs_scrna_macs.npz").tocsc(); o = pd.read_parquet(f"{L}/cs_scrna_obs.parquet")
g = pd.read_csv(f"{L}/cs_scrna_genes.csv").iloc[:, 0].values; gi = {x: i for i, x in enumerate(g)}
spp1 = M[:, gi["SPP1"]].toarray().ravel(); cx9 = M[:, gi["CXCL9"]].toarray().ravel()
XEN = {f"P{i}" for i in [4,7,9,10,11,12,23,27,28,31,35,40,45,47,49,53,54,59,64,65,66,69,71,72,73,77,78,80,81,84,87,88,89,90,92,93,99,102,103,104,105,106,107,108]}
o["SPP1pos"] = spp1 > 0; o["CXCL9pos"] = cx9 > 0
o["SPP1_cp10k"] = 1e4 * spp1 / o.ncount; o["CXCL9_cp10k"] = 1e4 * cx9 / o.ncount
def tab(d):
    t = d.groupby("state").agg(n=("state", "size"), SPP1_pos=("SPP1pos", "mean"), CXCL9_pos=("CXCL9pos", "mean"),
                               both=("SPP1pos", lambda s: (s & d.loc[s.index, "CXCL9pos"]).mean()),
                               SPP1_mean_cp10k=("SPP1_cp10k", "mean"), CXCL9_mean_cp10k=("CXCL9_cp10k", "mean"))
    t.loc["All macrophages"] = [len(d), d.SPP1pos.mean(), d.CXCL9pos.mean(), (d.SPP1pos & d.CXCL9pos).mean(),
                                d.SPP1_cp10k.mean(), d.CXCL9_cp10k.mean()]
    # share of all SPP1 / CXCL9 transcripts (per-cell normalised) coming from each state
    t["share_of_SPP1"] = d.groupby("state").SPP1_cp10k.sum() / d.SPP1_cp10k.sum()
    t["share_of_CXCL9"] = d.groupby("state").CXCL9_cp10k.sum() / d.CXCL9_cp10k.sum()
    return t.round(3)
t_all = tab(o); t_x = tab(o[o.donor.isin(XEN)])
print("ALL 101 patients\n", t_all.to_string()); print("44 XENIUM PATIENTS\n", t_x.to_string())
t_all.to_csv(f"{HERE}/scrna_spp1_cxcl9_by_state_all.csv"); t_x.to_csv(f"{HERE}/scrna_spp1_cxcl9_by_state_xenium_pts.csv")
print("Xenium patients present in scRNA:", o.donor.isin(XEN).groupby(o.donor).any().sum())
# SPP1 proxy: panel genes most correlated with SPP1 in macrophages, within patient (donor-centred log1p cp10k)
N = sp.diags(1e4 / o.ncount.values) @ M.tocsr(); Lg = N.copy(); Lg.data = np.log1p(Lg.data); Lg = Lg.toarray()
dc = pd.DataFrame(Lg).groupby(o.donor.values).transform("mean").values; Z = Lg - dc
y = Z[:, gi["SPP1"]]; Zs = (Z - Z.mean(0)) / (Z.std(0) + 1e-12); ys = (y - y.mean()) / y.std()
r = pd.Series(Zs.T @ ys / len(ys), index=g).drop(["SPP1"]).sort_values(ascending=False)
print("top SPP1-correlated panel genes:\n", r.head(20).round(3).to_string())
print("CXCL9 corr with SPP1 (within patient):", round(float(r["CXCL9"]), 3))
r.to_csv(f"{HERE}/scrna_spp1_correlation_panel_genes.csv", header=["r_within_patient"])
top = list(r.head(10).index)
# validation: proxy (sum of top-10 panel counts / panel total) at Xenium-like depth (binomial thinning to ~150 panel counts)
rng = np.random.default_rng(0); pan = [gi[x] for x in g if x != "SPP1"]
Mp = M.tocsr()[:, pan]; tot = np.asarray(Mp.sum(1)).ravel(); tk = [pan.index(gi[x]) for x in top]
for depth in (None, 300, 150):
    if depth is None: S = np.asarray(Mp[:, tk].sum(1)).ravel() / tot
    else:
        p = np.minimum(1, depth / tot); C = Mp[:, tk].toarray(); C = rng.binomial(C.astype(int), p[:, None])
        S = C.sum(1) / np.maximum(1, rng.binomial(tot.astype(int), p))
    hi = spp1 / o.ncount >= np.quantile((spp1 / o.ncount)[spp1 > 0], 0.0)  # any SPP1
    print("proxy AUC for SPP1+ (depth", depth, "):", round(roc_auc_score(spp1 > 0, S), 3),
          "| for top-25% SPP1 cells:", round(roc_auc_score(spp1 / o.ncount >= np.quantile(spp1 / o.ncount, .75), S), 3))
open(f"{HERE}/spp1_proxy_genes.txt", "w").write("\n".join(top) + "\n")

"""Exploratory: Yan et al. scRNA macrophages (raw counts) -> SPP1 / CXCL9 by state, and SPP1-proxy genes from the Xenium panel.
Reads the scRNA h5ad and the Xenium feature lists (read-only); writes only into this folder."""
import os, sys, h5py, numpy as np, pandas as pd, scipy.sparse as sp
B = ".../projects/breast_sc_models"
sys.path[:0] = [f"{B}/navin_xenium_cna", f"{B}/navin_mac_cna", f"{B}/notebooks/scripts/spatial"]
import xenium_cna as xc, spatial_test as stt
HERE = os.path.dirname(os.path.abspath(__file__))
f = h5py.File(".../komen/TNBC_nic_navin/data/scRNA/single_cell.h5ad", "r")
def cat(g):
    o = f["obs"][g]; c = np.array([x.decode() for x in o["categories"][:]]); return c[o["codes"][:]]
st, donor = cat("cell_state"), cat("donor_id")
fn = f["raw"]["var"]["feature_name"]; genes = np.array([x.decode() for x in fn["categories"][:]])[fn["codes"][:]]
rows = np.where(np.char.startswith(st, "mac-"))[0]
X = f["raw"]["X"]; ip = X["indptr"][:]
panel = set.intersection(*[set(xc.slide_feats(s)) for s in sorted(stt.XCONS)])
keep_g = np.where(np.isin(genes, sorted(panel | {"SPP1", "CXCL9"})))[0]
colmap = -np.ones(len(genes), int); colmap[keep_g] = np.arange(len(keep_g))
parts = []; ncount = np.zeros(len(rows))
# read in contiguous blocks covering the macrophage rows
blocks = np.split(rows, np.where(np.diff(rows) > 1)[0] + 1)
D, I, P = [], [], [0]
for k, b in enumerate(blocks):
    a, z = ip[b[0]], ip[b[-1] + 1]
    d = X["data"][a:z]; ix = X["indices"][a:z]; loc = ip[b[0]:b[-1] + 2] - a
    for j in range(len(b)):
        dd, ii = d[loc[j]:loc[j + 1]], ix[loc[j]:loc[j + 1]]
        ncount[len(P) - 1] = dd.sum(); m = colmap[ii] >= 0
        D.append(dd[m]); I.append(colmap[ii[m]]); P.append(P[-1] + m.sum())
M = sp.csr_matrix((np.concatenate(D), np.concatenate(I), np.array(P)), shape=(len(rows), len(keep_g)))
sp.save_npz(f"/lscratch/{os.environ['SLURM_JOB_ID']}/cs_scrna_macs.npz", M)
pd.DataFrame({"state": st[rows], "donor": donor[rows], "ncount": ncount}).to_parquet(f"/lscratch/{os.environ['SLURM_JOB_ID']}/cs_scrna_obs.parquet")
pd.Series(genes[keep_g]).to_csv(f"/lscratch/{os.environ['SLURM_JOB_ID']}/cs_scrna_genes.csv", index=False)
print(M.shape, "SPP1 in panel:", "SPP1" in panel, "CXCL9 in panel:", "CXCL9" in panel, len(panel))

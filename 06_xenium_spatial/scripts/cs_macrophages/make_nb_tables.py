"""Write the inputs of notebooks 5 and 6 into notebooks/data/tables (new files only)."""
import os, shutil, numpy as np, pandas as pd, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__)); L = f"/lscratch/{os.environ['SLURM_JOB_ID']}"
TB = ".../projects/breast_sc_models/notebooks/data/tables"
M = sp.load_npz(f"{L}/cs_scrna_macs.npz").tocsr(); o = pd.read_parquet(f"{L}/cs_scrna_obs.parquet")
g = list(pd.read_csv(f"{L}/cs_scrna_genes.csv").iloc[:, 0].values); gi = {x: i for i, x in enumerate(g)}
top = open(f"{HERE}/spp1_proxy_genes.txt").read().split()
pan = [i for i, x in enumerate(g) if x != "SPP1"]; tot = np.asarray(M[:, pan].sum(1)).ravel()
P = M[:, [gi[x] for x in top]].toarray().astype(int); prox = P.sum(1)
rng = np.random.default_rng(0); p = np.minimum(1, 300 / tot)
prox300 = rng.binomial(P, p[:, None]).sum(1); tot300 = np.maximum(1, rng.binomial(tot.astype(int), p))
cells = pd.DataFrame({"patient": o.donor.values, "state": o.state.values, "n_transcripts": o.ncount.values.astype(int),
                      "SPP1": M[:, gi["SPP1"]].toarray().ravel().astype(int), "CXCL9": M[:, gi["CXCL9"]].toarray().ravel().astype(int),
                      "panel_total": tot.astype(int), "proxy_count": prox, "panel_total_300": tot300, "proxy_count_300": prox300})
cells.to_parquet(f"{TB}/cs_scrna_macrophages.parquet", index=False)
c = pd.read_csv(f"{HERE}/spp1_proxy_candidates.csv", index_col=0); c.index.name = "gene"
c.to_csv(f"{TB}/cs_spp1_proxy_candidates.csv")
shutil.copy(f"{HERE}/per_patient_all.csv", f"{TB}/cs_macrophages_per_slide.csv")
shutil.copy(f"{HERE}/cxcl9_counts_per_slide.csv", f"{TB}/cs_cxcl9_counts_per_slide.csv")
shutil.copy(f"{HERE}/overlap_with_states_per_slide.csv", f"{TB}/cs_overlap_with_states_per_slide.csv")
print(cells.shape, os.path.getsize(f"{TB}/cs_scrna_macrophages.parquet") / 1e6, "MB")

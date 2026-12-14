"""Simulation of the Xenium-only clonal profile and of the measure across depth (checks 1a and 2a). Writes only to this folder.

Per patient (the 20 scRNA patients of notebook 2), same setup and thinning as sim_armratio.py:
  scRNA cells -> Xenium 5K panel -> thinned to the patient's Xenium depth (scsim.thin_to_xenium, same seed).
1a  Xenium-only clonal profile built from the SIMULATED Xenium-depth cells exactly as xenium_cna.infer_slide builds it for a
    slide (xenium_cna.infer on labelled cells, reference = immune/stromal cells, consensus = mean profile of the top half of
    cancer cells by burden, arm means).  Compared with the scRNA profile used for the 33 slides (cna_summary.json 'scrna'):
      - Pearson across arms
      - Spearman of the per-pool measure (armratio.arm_ratio, 30-cell clonal pools as in sim_armratio) under the two profiles
      - each one's Spearman with the same pools at full depth under the scRNA profile
2a  Measure agreement with full depth across depths: thin the full-depth panel counts to f x the Xenium-depth totals
    (cv_depth_sweep.thin, f in cv_depth_sweep.FACTORS), measure under the scRNA profile, Spearman with full depth.
Usage: python sim_profile_and_depth.py NWORKERS
"""
import os, sys, json
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
B = ".../projects/breast_sc_models"
for d in ("navin_scrna_downsample", "navin_xenium_cna", "navin_mac_cna"):
    sys.path.insert(0, f"{B}/{d}")
import scsim as ss, xenium_cna as xc, armratio as ar
from quant_pool10 import profile
import cv_depth_sweep as cds

HERE = os.path.dirname(os.path.abspath(__file__))
SC = json.load(open(f"{xc.OUT}/cna_summary.json"))["scrna"]


def xenium_only_profile(Xc, meta, g):
    """xenium_cna.infer_slide's consensus, on any cells x genes count matrix with Xenium-style cell types."""
    rng = np.random.default_rng(1)
    is_ref = meta.cell_type.isin(xc.NORMAL).values; is_tum = (meta.cell_type == "Tumor").values
    S, ref_use, ref_hold, tot = xc.infer(Xc, is_ref, is_tum, g, rng)
    b0, _ = xc.scores(S, np.zeros(S.shape[1]))
    tum = np.where(is_tum)[0]
    top = tum[b0[tum] >= np.quantile(b0[tum], 0.5)]
    cons = S[top].mean(0)
    arms, A = xc.arm_means(cons[None], g)
    return dict(zip(arms, np.round(A[0], 4).tolist()))


def patient(p):
    # ---- identical setup to sim_armratio.patient ----
    rng = np.random.default_rng(int(p[1:]) * 1000 + 11)
    genes = pd.read_csv(f"{ss.SCR}/genes.csv"); sym = genes.symbol.values.astype(str); ens = genes.ensembl.values.astype(str)
    X = sp.load_npz(f"{ss.SCR}/pat/{p}_X.npz").tocsr(); meta = pd.read_parquet(f"{ss.SCR}/pat/{p}_meta.parquet")
    pg = pd.read_csv(ss.PANEL)
    feats = set(pd.read_csv(f"{ss.SRC}/xenium_output/{p}/features.tsv", sep="\t", header=None)[0].astype(str))
    pg = pg[pg.gene.isin(feats)]
    in_panel = np.isin(ens, pg.ensembl.dropna().values) | np.isin(sym, list(feats))
    Xp_all = X[:, np.where(in_panel)[0]].tocsr()
    Xx_all, _ = ss.thin_to_xenium(Xp_all, meta.cell_type.values, p, rng)
    psym, pens = sym[in_panel], ens[in_panel]
    g = pd.read_csv(f"{xc.OUT}/gene_set_used.csv")
    e2i = {e: i for i, e in enumerate(pens)}; s2i = {x: i for i, x in enumerate(psym)}
    cols = np.array([e2i.get(e, s2i.get(x, -1)) for e, x in zip(g.ensembl.astype(str), g.gene.astype(str))])
    g = g[cols >= 0].reset_index(drop=True); cols = cols[cols >= 0]; g["chrom"] = g.chrom.astype(str)
    Xp, Xx = Xp_all[:, cols].tocsr(), Xx_all[:, cols].tocsr()
    ih = pd.read_parquet(f"{ss.OUT}/per_cell/{p}_cells_inhouse.parquet"); ih = ih[ih.condition == "inhouse_panel"]
    role = meta.cellname.map(dict(zip(ih.cellname, ih.role))).values
    full = pd.read_parquet(f"{ss.OUT}/per_cell/{p}_cells.parquet"); full = full[full.condition == "full"]
    paper = meta.cellname.map(dict(zip(full.cellname, full.cnv_score))).values.astype(float)
    tum = (meta.cell_type == "Tumor").values & np.isfinite(paper); T = np.where(tum)[0]
    is_mac = meta.cell_state.astype(str).str.startswith("mac-").values
    if is_mac.sum() < 20: is_mac = (meta.cell_type == "Mye").values
    arm = ar.arm_of_genes(g, xc.CEN)
    keep = ar.mac_gene_mask(Xp, tum, is_mac) & (arm != "")
    c_sc = SC[p]["consensus_arms"]
    Sp, _ = profile(Xp, g, role == "tme_baseline")
    A = Sp[T] - Sp[T].mean(0); U, s_, _ = np.linalg.svd(A, full_matrices=False); E = U[:, :20] * s_[:20]
    pools = {k: T[cKDTree(E).query(E, k=k)[1]] for k in (10, 30)}
    # ---- 1a: Xenium-only profile from the simulated Xenium-depth cells ----
    c_x = xenium_only_profile(Xx, meta, g)
    common = [a for a in c_sc if a in c_x]
    r_arms = float(np.corrcoef([c_sc[a] for a in common], [c_x[a] for a in common])[0, 1])
    prof_rows = []
    for k, Ig in pools.items():
        a_full_sc, _ = ar.arm_ratio(Xp, arm, keep, T, Ig, c_sc)
        a_xen_sc, tot = ar.arm_ratio(Xx, arm, keep, T, Ig, c_sc)
        a_xen_x, _ = ar.arm_ratio(Xx, arm, keep, T, Ig, c_x)
        prof_rows.append(dict(patient=p, pool=f"clonal{k}", n_cancer=len(T), n_arms_common=len(common),
                              n_ref_cells=int(meta.cell_type.isin(xc.NORMAL).sum()), pearson_arms=r_arms,
                              rho_pool_scprofile_vs_xenprofile=float(stats.spearmanr(a_xen_sc, a_xen_x)[0]),
                              rho_full_scprofile_vs_xen_scprofile=float(stats.spearmanr(a_xen_sc, a_full_sc)[0]),
                              rho_full_scprofile_vs_xen_xenprofile=float(stats.spearmanr(a_xen_x, a_full_sc)[0]),
                              median_tx_cancer_xenium=float(np.median(np.asarray(Xx_all.sum(1)).ravel()[T]))))
    # ---- 2a: agreement with full depth across depths (scRNA profile) ----
    tot_p = np.asarray(Xp_all.sum(1)).ravel(); tot_x = np.asarray(Xx_all.sum(1)).ravel()
    sweep_rows = []
    for f in cds.FACTORS:
        rt = np.random.default_rng(int(p[1:]) * 100 + int(f * 100))
        Mf_all = cds.thin(Xp_all, np.minimum(1.0, f * tot_x / np.maximum(tot_p, 1)), rt)
        Mf = Mf_all[:, cols].tocsr(); totf = np.asarray(Mf_all.sum(1)).ravel()
        for k, Ig in pools.items():
            a_full, _ = ar.arm_ratio(Xp, arm, keep, T, Ig, c_sc)
            a_f, _ = ar.arm_ratio(Mf, arm, keep, T, Ig, c_sc)
            sweep_rows.append(dict(patient=p, factor=f, pool=f"clonal{k}", median_tx_cancer=float(np.median(totf[T])),
                                   rho_vs_full=float(stats.spearmanr(a_f, a_full)[0])))
    print(p, round(r_arms, 2), flush=True)
    return prof_rows, sweep_rows, dict(patient=p, sc=c_sc, xen=c_x)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = list(ex.map(patient, ss.PATIENTS))
    pd.DataFrame([r for a, _, _ in res for r in a]).to_csv(f"{HERE}/sim_profile_per_patient.csv", index=False)
    pd.DataFrame([r for _, b, _ in res for r in b]).to_csv(f"{HERE}/sim_depth_sweep_measure.csv", index=False)
    json.dump([c for _, _, c in res], open(f"{HERE}/sim_profiles.json", "w"))

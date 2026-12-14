"""Does the 10-cell pooled copy-number score measure HOW aneuploid a group of cancer cells is, at Xenium genes and depth?

The calls (aneuploid yes/no) were validated before.  Here the question is the amount.
Per patient (the 20 CV patients), scRNA cancer cells only:
  truth    = the paper's CNA score (Tirosh, CopyKAT profile, all genes, full depth) from per_cell/<P>_cells.parquet
  measured = the in-house profile (navin_xenium_cna method) on Xenium panel genes, thinned to the patient's Xenium depth,
             averaged over a pool of 10 cells, then
               burden = mean squared signal, amp = projection on the tumour consensus, arm_rms = RMS of arm means
  pools    = each cancer cell + its 9 nearest cancer cells in full-depth copy-number space (best case: a clonal patch;
             real spatial neighbours are less alike) ; also 'random' pools of 10 and single cells.
  reported = Spearman(measured, truth of the same cells), partial Spearman given pooled depth, Spearman(measured, depth),
             also at full depth on the panel (ceiling).  Pools overlap, so per-patient p-values are not used.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree

sys.path.insert(0, ".../projects/breast_sc_models/navin_scrna_downsample")
sys.path.insert(0, ".../projects/breast_sc_models/navin_xenium_cna")
import scsim as ss
import xenium_cna as xc

OUT = ss.OUT


def prank(y, x, c):
    r = stats.rankdata; Z = np.column_stack([np.ones(len(y)), r(c)])
    ey = r(y) - Z @ np.linalg.lstsq(Z, r(y), rcond=None)[0]; ex = r(x) - Z @ np.linalg.lstsq(Z, r(x), rcond=None)[0]
    return float(np.corrcoef(ey, ex)[0, 1])


def profile(Xc, g, ref):
    tot = np.asarray(Xc.sum(1)).ravel(); med = np.median(tot[tot > 0])
    L = np.log1p(sp.diags(med / np.maximum(tot, 1)) @ Xc).toarray().astype(np.float32)
    Z = np.clip(L - L[ref].mean(0), -3, 3)
    S = xc.smooth_chrom(Z, g.chrom.values, xc.WINDOW); S -= np.median(S, axis=1, keepdims=True)
    mu, sd = S[ref].mean(0), S[ref].std(0) + 1e-6
    S = S - mu; S[np.abs(S) < 1.5 * sd] = 0
    return S, tot


def patient(p):
    rng = np.random.default_rng(int(p[1:]) * 1000 + 11)
    genes = pd.read_csv(f"{ss.SCR}/genes.csv"); sym = genes.symbol.values.astype(str); ens = genes.ensembl.values.astype(str)
    X = sp.load_npz(f"{ss.SCR}/pat/{p}_X.npz").tocsr(); meta = pd.read_parquet(f"{ss.SCR}/pat/{p}_meta.parquet")
    # same panel as scsim.run_patient
    pg = pd.read_csv(ss.PANEL)
    feats = set(pd.read_csv(f"{ss.SRC}/xenium_output/{p}/features.tsv", sep="\t", header=None)[0].astype(str))
    pg = pg[pg.gene.isin(feats)]
    in_panel = np.isin(ens, pg.ensembl.dropna().values) | np.isin(sym, list(feats))
    Xp = X[:, np.where(in_panel)[0]]
    Xx, _ = ss.thin_to_xenium(Xp, meta.cell_type.values, p, rng)
    psym, pens = sym[in_panel], ens[in_panel]
    g = pd.read_csv(f"{xc.OUT}/gene_set_used.csv")
    e2i = {e: i for i, e in enumerate(pens)}; s2i = {x: i for i, x in enumerate(psym)}
    cols = np.array([e2i.get(e, s2i.get(x, -1)) for e, x in zip(g.ensembl.astype(str), g.gene.astype(str))])
    g = g[cols >= 0].reset_index(drop=True); cols = cols[cols >= 0]; g["chrom"] = g.chrom.astype(str)
    # roles and truth from the earlier run
    ih = pd.read_parquet(f"{OUT}/per_cell/{p}_cells_inhouse.parquet"); ih = ih[ih.condition == "inhouse_panel"]
    role = meta.cellname.map(dict(zip(ih.cellname, ih.role))).values
    full = pd.read_parquet(f"{OUT}/per_cell/{p}_cells.parquet"); full = full[full.condition == "full"]
    truth_all = meta.cellname.map(dict(zip(full.cellname, full.cnv_score))).values.astype(float)
    ref = role == "tme_baseline"; tum = (meta.cell_type == "Tumor").values & np.isfinite(truth_all)
    Sp, _ = profile(Xp[:, cols].tocsr(), g, ref)
    Sx, totx = profile(Xx[:, cols].tocsr(), g, ref)
    T = np.where(tum)[0]; truth = truth_all[T]; dep = np.log1p(totx[T])
    # pools: kNN in full-depth (panel) copy-number space, PCA 20
    A = Sp[T] - Sp[T].mean(0); U, s_, _ = np.linalg.svd(A, full_matrices=False); E = U[:, :20] * s_[:20]
    _, Ik = cKDTree(E).query(E, k=10)
    Ir = np.column_stack([np.arange(len(T))] + [rng.permutation(len(T)) for _ in range(9)])
    rows = []
    for depth_name, S in (("panel_full_depth", Sp), ("xenium_depth", Sx)):
        St = S[T]
        b0 = (St ** 2).mean(1); cons = St[b0 >= np.quantile(b0, 0.5)].mean(0)
        for pool_name, I in (("single", np.arange(len(T))[:, None]), ("pool10_clonal", Ik), ("pool10_random", Ir)):
            P = St[I].mean(1)
            arms, AR = xc.arm_means(P, g)
            meas = dict(burden=(P ** 2).mean(1), amp=P @ cons / (cons @ cons), arm_rms=np.sqrt((AR ** 2).mean(1)))
            tr, dp = truth[I].mean(1), dep[I].mean(1)
            for mn, v in meas.items():
                rows.append(dict(patient=p, depth=depth_name, pool=pool_name, measure=mn, n_cells=len(T),
                                 truth_cv=float(tr.std() / tr.mean()),
                                 rho_truth=float(stats.spearmanr(v, tr)[0]), partial_rho_truth_given_depth=prank(v, tr, dp),
                                 rho_depth=float(stats.spearmanr(v, dp)[0]) if depth_name == "xenium_depth" else np.nan,
                                 median_measure=float(np.median(v)), median_truth=float(np.median(truth)),
                                 median_depth=float(np.median(totx[T]))))
    print(p, len(T), flush=True)
    return rows


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    with ProcessPoolExecutor(nw) as ex:
        rows = [r for rr in ex.map(patient, ss.PATIENTS) for r in rr]
    d = pd.DataFrame(rows); d.to_csv(f"{OUT}/quant_pool10_per_patient.csv", index=False)
    s = d.groupby(["depth", "pool", "measure"]).agg(
        median_rho_truth=("rho_truth", "median"), min_rho=("rho_truth", "min"), max_rho=("rho_truth", "max"),
        median_partial_rho=("partial_rho_truth_given_depth", "median"), median_rho_depth=("rho_depth", "median"),
        truth_cv=("truth_cv", "median")).round(2)
    # between patients: per-patient median measure vs per-patient median truth (n = 20)
    bp = []
    for (dn, pn, mn), gg in d.groupby(["depth", "pool", "measure"]):
        bp.append(dict(depth=dn, pool=pn, measure=mn,
                       between_patients_rho_truth=stats.spearmanr(gg.median_measure, gg.median_truth)[0],
                       between_patients_rho_depth=stats.spearmanr(gg.median_measure, gg.median_depth)[0]))
    s = s.join(pd.DataFrame(bp).set_index(["depth", "pool", "measure"]).round(2))
    s.to_csv(f"{OUT}/quant_pool10_summary.csv")
    pd.set_option("display.width", 220); print(s.to_string())

"""Simulation check of armratio.amp: scRNA cancer cells of the 20 CV patients, Xenium panel genes, thinned to Xenium depth.
Pools = each cancer cell + nearest cancer cells in full-depth copy-number space (k = 10, 30) or random (k = 10).
Compares amp at Xenium depth with amp of the SAME pools at full depth (panel genes) and with the paper's CNA score."""
import sys, json
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
sys.path.insert(0, ".../projects/breast_sc_models/navin_scrna_downsample")
sys.path.insert(0, ".../projects/breast_sc_models/navin_xenium_cna")
sys.path.insert(0, ".../projects/breast_sc_models/navin_mac_cna")
import scsim as ss, xenium_cna as xc, armratio as ar
from quant_pool10 import profile, prank
SC = json.load(open(f"{xc.OUT}/cna_summary.json"))["scrna"]


def patient(p):
    rng = np.random.default_rng(int(p[1:]) * 1000 + 11)          # same thinning as quant_pool10
    genes = pd.read_csv(f"{ss.SCR}/genes.csv"); sym = genes.symbol.values.astype(str); ens = genes.ensembl.values.astype(str)
    X = sp.load_npz(f"{ss.SCR}/pat/{p}_X.npz").tocsr(); meta = pd.read_parquet(f"{ss.SCR}/pat/{p}_meta.parquet")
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
    Xp, Xx = Xp[:, cols].tocsr(), Xx[:, cols].tocsr()
    ih = pd.read_parquet(f"{ss.OUT}/per_cell/{p}_cells_inhouse.parquet"); ih = ih[ih.condition == "inhouse_panel"]
    role = meta.cellname.map(dict(zip(ih.cellname, ih.role))).values
    full = pd.read_parquet(f"{ss.OUT}/per_cell/{p}_cells.parquet"); full = full[full.condition == "full"]
    paper = meta.cellname.map(dict(zip(full.cellname, full.cnv_score))).values.astype(float)
    tum = (meta.cell_type == "Tumor").values & np.isfinite(paper); T = np.where(tum)[0]
    is_mac = meta.cell_state.astype(str).str.startswith("mac-").values
    if is_mac.sum() < 20: is_mac = (meta.cell_type == "Mye").values
    arm = ar.arm_of_genes(g, xc.CEN)
    keep = ar.mac_gene_mask(Xp, tum, is_mac) & (arm != "")
    c = SC[p]["consensus_arms"]
    Sp, _ = profile(Xp, g, role == "tme_baseline")
    A = Sp[T] - Sp[T].mean(0); U, s_, _ = np.linalg.svd(A, full_matrices=False); E = U[:, :20] * s_[:20]
    rows = []
    for pool, k in (("clonal10", 10), ("clonal30", 30), ("random10", 10)):
        I = cKDTree(E).query(E, k=k)[1] if pool.startswith("clonal") else \
            np.column_stack([np.arange(len(T))] + [rng.permutation(len(T)) for _ in range(k - 1)])
        Ig = T[I]
        a_full, _ = ar.arm_ratio(Xp, arm, keep, T, Ig, c)
        a_xen, tot = ar.arm_ratio(Xx, arm, keep, T, Ig, c)
        pap = paper[Ig].mean(1); dep = np.log1p(tot)
        rows.append(dict(patient=p, pool=pool, n=len(T), genes_kept=int(keep.sum()),
                         rho_xen_vs_full=stats.spearmanr(a_xen, a_full)[0],
                         rho_xen_vs_depth=stats.spearmanr(a_xen, dep)[0], partial_xen_full_given_depth=prank(a_xen, a_full, dep),
                         rho_full_vs_paper=stats.spearmanr(a_full, pap)[0], rho_xen_vs_paper=stats.spearmanr(a_xen, pap)[0],
                         sd_full=float(a_full.std()), median_counts_pool=float(np.median(tot))))
    print(p, flush=True)
    return rows


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        d = pd.DataFrame([r for rr in ex.map(patient, ss.PATIENTS) for r in rr])
    d.to_csv(".../projects/breast_sc_models/navin_mac_cna/sim_armratio_per_patient.csv", index=False)
    pd.set_option("display.width", 220)
    print(d.groupby("pool")[[c for c in d.columns if c.startswith(("rho", "partial"))] + ["genes_kept", "median_counts_pool"]].median().round(2).to_string())
    print(d[d.pool == "clonal10"][["patient", "rho_xen_vs_full", "rho_xen_vs_depth", "rho_full_vs_paper", "median_counts_pool"]].round(2).to_string(index=False))

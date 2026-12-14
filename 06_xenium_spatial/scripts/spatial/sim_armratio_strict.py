"""Simulation check of the aneuploidy measure with the strict gene set (sim_armratio.py with the gene set as the only change).

Same 20 patients, thinning, pools (10 / 30 nearest cancer cells in full-depth copy-number space, or 10 random) and comparisons
as sim_armratio.py. Gene sets:
  main          genes whose mean in scRNA macrophages is < 0.5x that in cancer cells (sim_armratio.py; reproduces its table)
  strict        the strict set as used on the patient's own Xenium slide (spatial_test.py, MODE=strict): mean in each of Mye, T,
                B, Fibro, Endo and Peri below that in cancer cells
  strict_scrna  the same rule on the scRNA cells (check; many patients' scRNA has no fibroblasts, endothelial cells or pericytes)
The other half of the strict version, pooling interior cancer cells only, is spatial and has no scRNA counterpart.
Also: the pooled measure with the Xenium-only vs the scRNA clonal profile, strict version, in simulation and on the 33 slides.
Usage: python sim_armratio_strict.py NWORKERS OUTDIR
"""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
B = ".../projects/breast_sc_models"
for d in ("navin_scrna_downsample", "navin_xenium_cna", "navin_mac_cna"): sys.path.insert(0, f"{B}/{d}")
sys.path.insert(0, f"{B}/notebooks/scripts/spatial")
import scsim as ss, xenium_cna as xc, armratio as ar
from quant_pool10 import profile, prank
from sim_profile_and_depth import xenium_only_profile
SUMM = json.load(open(f"{xc.OUT}/cna_summary.json"))
SC = SUMM["scrna"]; XCONS = {r["slide"]: r["consensus_arms"] for r in SUMM["xenium"]}
STRICT = ("Mye", "T", "B", "Fibro", "Endo", "Peri")
rho = lambda a, b: float(stats.spearmanr(a, b)[0])


def strict_mask(X, ct):
    k = np.ones(X.shape[1], bool)
    for t in STRICT: k &= ar.mac_gene_mask(X, ct == "Tumor", ct == t, thr=1.0)
    return k


def load_slide(s):
    m = pd.read_parquet(f"{xc.SCR}/x_{s}_meta.parquet"); lab = m.cell_type.notna().values
    g = pd.read_csv(f"{xc.OUT}/gene_set_used.csv"); g["chrom"] = g.chrom.astype(str)
    fi = {x: i for i, x in enumerate(xc.slide_feats(s))}
    X = sp.load_npz(f"{xc.SCR}/x_{s}_X.npz")[:, [fi[x] for x in g.gene]].tocsr()[lab]
    P = pd.read_parquet(f"{xc.SCR}/x_{s}_xy.parquet").values[lab].astype(float)
    ct = m.cell_type[lab].astype(str).values
    return X, P, ct, g, strict_mask(X, ct)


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
    ok = cols >= 0
    g = g[ok].reset_index(drop=True); cols = cols[ok]; g["chrom"] = g.chrom.astype(str)
    Xp, Xx = Xp[:, cols].tocsr(), Xx[:, cols].tocsr()
    ih = pd.read_parquet(f"{ss.OUT}/per_cell/{p}_cells_inhouse.parquet"); ih = ih[ih.condition == "inhouse_panel"]
    role = meta.cellname.map(dict(zip(ih.cellname, ih.role))).values
    full = pd.read_parquet(f"{ss.OUT}/per_cell/{p}_cells.parquet"); full = full[full.condition == "full"]
    paper = meta.cellname.map(dict(zip(full.cellname, full.cnv_score))).values.astype(float)
    ct = meta.cell_type.astype(str).values
    tum = (ct == "Tumor") & np.isfinite(paper); T = np.where(tum)[0]
    is_mac = meta.cell_state.astype(str).str.startswith("mac-").values
    if is_mac.sum() < 20: is_mac = ct == "Mye"
    arm = ar.arm_of_genes(g, xc.CEN)
    masks = {"main": ar.mac_gene_mask(Xp, tum, is_mac), "strict": load_slide(p)[4][ok], "strict_scrna": strict_mask(Xp, ct)}
    c = SC[p]["consensus_arms"]; c_x = xenium_only_profile(Xx, meta, g)
    Sp, _ = profile(Xp, g, role == "tme_baseline")
    A = Sp[T] - Sp[T].mean(0); U, s_, _ = np.linalg.svd(A, full_matrices=False); E = U[:, :20] * s_[:20]
    rows = []
    for pool, k in (("clonal10", 10), ("clonal30", 30), ("random10", 10)):
        I = cKDTree(E).query(E, k=k)[1] if pool.startswith("clonal") else \
            np.column_stack([np.arange(len(T))] + [rng.permutation(len(T)) for _ in range(k - 1)])
        Ig = T[I]; pap = paper[Ig].mean(1)
        for name, kp in masks.items():
            keep = kp & (arm != "")
            a_full, _ = ar.arm_ratio(Xp, arm, keep, T, Ig, c)
            a_xen, tot = ar.arm_ratio(Xx, arm, keep, T, Ig, c)
            a_x, _ = ar.arm_ratio(Xx, arm, keep, T, Ig, c_x); dep = np.log1p(tot)
            dep_all = np.log1p(np.asarray(Xx.sum(1)).ravel()[Ig].sum(1))
            rows.append(dict(patient=p, genes=name, pool=pool, n=len(T), genes_kept=int(keep.sum()), rho_xen_vs_full=rho(a_xen, a_full),
                             rho_xen_vs_depth=rho(a_xen, dep), rho_xen_vs_depth_all_genes=rho(a_xen, dep_all),
                             partial_xen_full_given_depth=prank(a_xen, a_full, dep), rho_full_vs_paper=rho(a_full, pap),
                             rho_xen_vs_paper=rho(a_xen, pap), sd_full=float(a_full.std()), median_counts_pool=float(np.median(tot)),
                             spearman_measure_xenium_profile=rho(a_xen, a_x)))
    print(p, flush=True); return rows


def slide(s):
    X, P, ct, g, keep = load_slide(s)
    arm = ar.arm_of_genes(g, xc.CEN); keep = keep & (arm != "")
    T = np.where(ct == "Tumor")[0]
    Ti = T[cKDTree(P[ct != "Tumor"]).query(P[T])[0] > 12.0]
    if len(Ti) <= 1000: return dict(slide=s)
    Ig = Ti[cKDTree(P[Ti]).query(P[T], k=30)[1]]
    out = [ar.arm_ratio(X, arm, keep, T, Ig, cc) for cc in (SC[s]["consensus_arms"], XCONS[s])]
    return dict(slide=s, genes_kept=int(keep.sum()), spearman_measure=rho(out[0][0], out[1][0]), rho_depth=rho(out[0][0], out[0][1]))


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    OUT = sys.argv[2]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        fs = [ex.submit(slide, s) for s in SC if s in XCONS]
        d = pd.DataFrame([r for rr in ex.map(patient, ss.PATIENTS) for r in rr])
        r = pd.DataFrame([f.result() for f in fs])
    d.to_csv(f"{OUT}/sim_armratio_by_gene_set.csv", index=False); r.to_csv(f"{OUT}/xenium_only_profile_strict_slides.csv", index=False)
    cc = [c for c in d.columns if c.startswith(("rho", "partial", "spearman"))] + ["genes_kept", "median_counts_pool"]
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(d.groupby(["pool", "genes"])[cc].median().round(3).to_string()); print(r.describe().round(2).to_string())

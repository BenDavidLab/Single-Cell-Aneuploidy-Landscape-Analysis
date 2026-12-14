"""Can the paper's single-cell aneuploidy calling survive Xenium's gene panel and depth?

The paper (Yan et al., Nature 2026, 'Ecotypes of TNBC in response to chemotherapy') called aneuploid cells in scRNA with
CopyKAT v1.0.8 run per sample with ~800 normal HBCA breast cells mixed in (analysis/scripts/copykat_mix.R), then:
  Tirosh-like: CNA score > 99% quantile of the HBCA cells AND correlation with the top-1% profile > 99% quantile of HBCA
  Leiden-based: PCA(30) -> UMAP -> 50-NN Jaccard graph -> Leiden (resolution +0.1 until >=5 clusters); a cluster is
                aneuploid if it holds <10 and <=1% HBCA cells
  final: aneuploid if both.

CopyKAT itself could not be installed here, so step 'copykat_like' below re-implements CopyKAT v1.0.8's algorithm in numpy
(Freeman-Tukey transform, dlm local-level Kalman smoother with dV=0.16 dW=0.001, baseline, KS-test segmentation on
Poisson-gamma posteriors of 25-gene windows, per-cell segment means, 220-kb bins from CopyKAT's own DNA.hg20 table,
diploid-based denoising).  One deliberate difference: the baseline uses 'known normal' cells (half of the patient's own
immune/stromal cells plus half of the HBCA cells) instead of CopyKAT's automatic search for normal cells.

Conditions per patient (same cells each time):
  full      all genes, full scRNA depth                       (should reproduce the paper's labels)
  panel     only the Xenium 5K panel genes, full depth
  xenium    panel genes, each cell binomially thinned to a total drawn from the same patient's Xenium cells of the same type
  xenium10  'xenium', then each cell's CNA profile averaged with 9 random cells of the same type (mimics the 10-neighbour
            spatial pooling used on the real Xenium slides)
Truth: the scRNA object keeps only cancer cells the paper called aneuploid (author_cell_type 'Tumor') and immune/stromal cells
it called non-aneuploid.  Evaluation negatives are the immune/stromal cells NOT used in the baseline.

Sub-commands:  prep | run NWORKERS | summarize
"""
import os, sys, json, time, collections
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io

JOB = os.environ.get("SLURM_JOB_ID", "x")
SRC = ".../komen/TNBC_nic_navin"
OUT = ".../projects/breast_sc_models/navin_scrna_downsample"
SCR = f"/lscratch/{JOB}/scsim"
REF = f"{SCR}/ref"                     # CopyKAT tables + HBCA export (export_ref.R / export_hbca.R)
XC = f"/lscratch/{JOB}/cna/cache"      # Xenium cache from navin_xenium_cna/xenium_cna.py xprep
PANEL = ".../projects/breast_sc_models/navin_xenium_cna/panel_gene_positions.csv"
TME = ["T", "B", "Mye", "Fibro", "Endo", "Peri"]
PATIENTS = ["P31", "P93", "P54", "P88", "P12", "P10", "P87", "P23", "P53", "P69", "P35", "P47", "P40", "P99", "P27",
            "P64", "P81", "P49", "P4", "P28"]          # all Xenium patients with >= 388 scRNA cancer cells
CONDS = ["full", "panel", "xenium", "xenium10"]
# CopyKAT settings used by the paper (copykat_mix.R)
LOW_DR, UP_DR, WIN, KS_CUT, NGENE_CHR = 0.05, 0.1, 25, 0.2, 1


# ----------------------------------------------------------------------------------------------------------------- prep
def cmd_prep():
    import h5py
    os.makedirs(f"{SCR}/pat", exist_ok=True)
    f = h5py.File(f"{SRC}/data/scRNA/single_cell.h5ad", "r"); ob = f["obs"]
    def cat(k):
        g = ob[k]; c = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]]); return c[g["codes"][:]]
    donor, act, state = cat("donor_id"), cat("author_cell_type"), cat("cell_state")
    names = np.array([x.decode() for x in ob["_index"][:]])
    rv = f["raw"]["var"]
    sym = np.array([x.decode() for x in rv["gene_symbols"][:]]); ens = np.array([x.decode() for x in rv["gene_ids"][:]])
    pd.DataFrame(dict(symbol=sym, ensembl=ens)).to_csv(f"{SCR}/genes.csv", index=False)
    X = f["raw"]["X"]; ip = X["indptr"][:]; ng = len(sym)
    rows = np.where(np.isin(donor, PATIENTS))[0]
    B = 20000; blocks = []
    for b0 in range(0, len(ip) - 1, B):
        b1 = min(b0 + B, len(ip) - 1)
        sel = rows[(rows >= b0) & (rows < b1)]
        if not len(sel): continue
        a, z = ip[b0], ip[b1]
        blk = sp.csr_matrix((X["data"][a:z], X["indices"][a:z], ip[b0:b1 + 1] - a), shape=(b1 - b0, ng))[sel - b0]
        blocks.append(blk)
    M = sp.vstack(blocks).tocsr().astype(np.float32)
    meta = pd.DataFrame(dict(cellname=names[rows], donor=donor[rows], cell_type=act[rows], cell_state=state[rows]))
    for p in PATIENTS:
        ii = np.where(meta.donor.values == p)[0]
        sp.save_npz(f"{SCR}/pat/{p}_X.npz", M[ii]); meta.iloc[ii].reset_index(drop=True).to_parquet(f"{SCR}/pat/{p}_meta.parquet")
        print(p, len(ii), collections.Counter(meta.cell_type.values[ii]), flush=True)
    # HBCA normal reference cells (847), aligned to scRNA gene order by symbol as copykat_mix.R does (missing -> 0)
    H = scipy.io.mmread(f"{REF}/hbca_counts.mtx").tocsr().T.tocsr().astype(np.float32)        # cells x genes
    hg = [l.strip() for l in open(f"{REF}/hbca_genes.txt")]
    h2i = {g: i for i, g in enumerate(hg)}
    col = np.array([h2i.get(s, -1) for s in sym])
    keep = col >= 0
    Ha = (H.tocsc()[:, np.where(keep, col, 0)] @ sp.diags(keep.astype(np.float32))).tocsr()
    # epithelial vs other, for depth matching
    epi_genes = ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14", "KRT17", "KRT7", "KRT15"]
    ei = [h2i[g] for g in epi_genes if g in h2i]
    tot = np.asarray(H.sum(1)).ravel(); epi = np.asarray(H[:, ei].sum(1)).ravel() / np.maximum(tot, 1)
    hmeta = pd.DataFrame(dict(cellname=[f"ref{i+1}" for i in range(H.shape[0])], donor="HBCA",
                              cell_type=np.where(epi > 0.01, "HBCA_epi", "HBCA_other"), cell_state="HBCA"))
    sp.save_npz(f"{SCR}/pat/HBCA_X.npz", Ha); hmeta.to_parquet(f"{SCR}/pat/HBCA_meta.parquet")
    print("HBCA", Ha.shape, "matched genes", keep.sum(), collections.Counter(hmeta.cell_type), "epi frac quantiles",
          np.quantile(epi, [.1, .25, .5, .75, .9]).round(4))


# --------------------------------------------------------------------------------------------------- CopyKAT re-implementation
def kalman_smooth(Y, V=0.16, W=0.001, C0=1e7):
    """dlm::dlmSmooth(dlmModPoly(order=1, dV=V, dW=W)) on each column of Y (time x series); returns s_1..s_T.
    Gains do not depend on the data, so all cells are smoothed together."""
    T = Y.shape[0]
    m = np.zeros((T + 1,) + Y.shape[1:], np.float64); C = np.empty(T + 1); R = np.empty(T + 1)
    C[0] = C0; mt = np.zeros(Y.shape[1:])
    for t in range(1, T + 1):
        R[t] = C[t - 1] + W; K = R[t] / (R[t] + V)
        mt = mt + K * (Y[t - 1] - mt); m[t] = mt; C[t] = R[t] * (1 - K)
    s = m[T].copy(); out = np.empty(Y.shape, np.float64); out[T - 1] = s
    for t in range(T - 1, 0, -1):
        s = m[t] + (C[t] / R[t + 1]) * (s - m[t]); out[t - 1] = s
    return out


def ward_clusters(Xc, k, wardD=False):
    """hclust(dist(Xc), 'ward.D2') (or 'ward.D' if wardD) cut at k; Xc = cells x features"""
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    X = Xc.astype(np.float32); sq = (X * X).sum(1)
    D2 = np.maximum(sq[:, None] + sq[None, :] - 2 * (X @ X.T), 0).astype(np.float64)
    np.fill_diagonal(D2, 0); D = np.sqrt(D2)
    D = (D + D.T) / 2
    d = squareform(D, checks=False)
    Z = linkage(np.sqrt(d) if wardD else d, method="ward")   # R ward.D on d == scipy ward on sqrt(d)
    return Z


def cut(Z, k):
    from scipy.cluster.hierarchy import fcluster
    return fcluster(Z, k, criterion="maxclust")


def ks_gamma(s1, r1, s2, r2, ngrid=400):
    """sup |F1-F2| between Gamma(shape s1, rate r1) and Gamma(s2, r2) (vectorised); stands in for the KS test on 1000
    MCMC draws from MCMCpack::MCpoissongamma posteriors."""
    from scipy.stats import gamma
    q = np.linspace(0.0005, 0.9995, ngrid // 2)
    g1 = gamma.ppf(q[None, :], s1[:, None], scale=1 / r1[:, None]); g2 = gamma.ppf(q[None, :], s2[:, None], scale=1 / r2[:, None])
    grid = np.concatenate([g1, g2], 1)
    F1 = gamma.cdf(grid, s1[:, None], scale=1 / r1[:, None]); F2 = gamma.cdf(grid, s2[:, None], scale=1 / r2[:, None])
    return np.abs(F1 - F2).max(1)


def cna_mcmc(clu, relat, bins, cut_cor):
    """CopyKAT CNA.MCMC: breakpoints from cluster-consensus profiles, then per-cell segment means (genes x cells in, out)"""
    n = relat.shape[0]
    BR = set([1, n])
    for c in np.unique(clu):
        x = np.exp(np.median(relat[:, clu == c], axis=1))
        breks = list(range(1, int(n / bins - 1) * bins + 1, bins)) + [n]
        s1 = []; r1 = []; s2 = []; r2 = []; pos = []
        for i in range(len(breks) - 2):
            w1 = x[breks[i] - 1:breks[i + 1]]; w2 = x[breks[i + 1]:breks[i + 2]]
            if len(w2) == 0: continue
            a1 = max(w1.mean(), 0.001); a2 = max(w2.mean(), 0.001)
            s1.append(a1 + w1.sum()); r1.append(1 + len(w1)); s2.append(a2 + w2.sum()); r2.append(1 + len(w2)); pos.append(breks[i + 1])
        if pos:
            ks = ks_gamma(np.array(s1), np.array(r1), np.array(s2), np.array(r2))
            BR |= set(np.array(pos)[ks > cut_cor].tolist())
    BR = sorted(BR)
    E = np.exp(relat)
    out = np.empty_like(relat)
    cs = np.vstack([np.zeros((1, E.shape[1])), np.cumsum(E, 0)])
    for i in range(len(BR) - 1):
        a, b = BR[i] - 1, BR[i + 1]          # genes a..b-1 (0-based), inclusive of BR[i+1] like R
        m = b - a; sm = cs[b] - cs[a]
        al = np.maximum(sm / m, 0.001)
        out[a:b] = np.log((al + sm) / (1 + m))[None, :]
    return out, BR


def copykat_like(counts, genes_sym, anno, cyc, dna, ref_mask, seed):
    """counts: cells x genes (sparse), genes_sym: symbols. ref_mask: cells used as known normals (baseline, preN).
    Returns dict with bins x cells CNA matrix (mat.adj), default prediction and diagnostics."""
    rng = np.random.default_rng(seed)
    N = counts.shape[0]
    ng_cell = np.asarray((counts > 0).sum(1)).ravel()
    diag = dict(n_cells=N, frac_cells_ge200genes=float((ng_cell >= 200).mean()), median_genes_per_cell=float(np.median(ng_cell)))
    der = np.asarray((counts > 0).mean(0)).ravel()
    g = np.where(der > LOW_DR)[0]
    up_dr = UP_DR if len(g) >= 7000 else LOW_DR
    diag.update(genes_lowdr=int(len(g)), up_dr=up_dr)
    # annotate (symbols), drop cell-cycle and HLA genes, order by genomic position
    sym = genes_sym[g]
    a = anno.drop_duplicates("hgnc_symbol").set_index("hgnc_symbol")
    ok = np.array([(s in a.index) and (s not in cyc) and not s.startswith("HLA-") for s in sym])
    g, sym = g[ok], sym[ok]
    _, first = np.unique(sym, return_index=True); first = np.sort(first); g, sym = g[first], sym[first]
    ab = a.loc[sym, "abspos"].values.astype(float); o = np.argsort(ab, kind="stable"); g, sym = g[o], sym[o]
    chrom = a.loc[sym, "chromosome_name"].values.astype(int)
    raw = counts[:, g].toarray().T.astype(np.float64)                  # genes x cells
    # CopyKAT per-cell filter (diagnostic only): >= NGENE_CHR expressed genes on every chromosome
    nz = raw > 0
    per_chr = np.vstack([nz[chrom == c].sum(0) for c in np.unique(chrom)])
    diag["frac_cells_all_chrom"] = float((per_chr >= NGENE_CHR).all(0).mean())
    norm = np.log(np.sqrt(raw) + np.sqrt(raw + 1)); norm -= norm.mean(0, keepdims=True)
    sm = kalman_smooth(norm); sm -= sm.mean(0, keepdims=True)
    # clusters for segmentation (known-normal branch: ward.D2 on smoothed, k=6 down to all > 5 cells)
    Z = ward_clusters(sm.T, 6)
    km = 6; CL = cut(Z, km)
    while not (np.bincount(CL)[1:] > 5).all():
        km -= 1; CL = cut(Z, km)
        if km == 2: break
    basel = np.median(sm[:, ref_mask], axis=1)
    relat = sm - basel[:, None]
    DR2 = nz.mean(1)
    keepg = DR2 >= up_dr
    relat, g2sym, chrom2 = relat[keepg], sym[keepg], chrom[keepg]
    diag["genes_segmentation"] = int(keepg.sum())
    cut_cor = KS_CUT
    for attempt in range(3):
        logcna, BR = cna_mcmc(CL, relat, WIN, cut_cor)
        if len(BR) >= 25 or attempt == 2: break
        cut_cor *= 0.5
    # real CopyKAT stops here with 'too few segments' if < 25 breakpoints remain; we carry on to evaluate the calls
    diag.update(n_breaks=len(BR), ks_cut_used=cut_cor, copykat_would_stop=bool(len(BR) < 25))
    res = logcna - logcna.mean(0, keepdims=True)
    # genes -> 220 kb bins (CopyKAT convert.all.bins.hg20, quirks kept)
    d = dna[dna.chrom != 24].reset_index(drop=True)
    end = d.chrompos.values; start = np.r_[0, end[:-1]]
    cen = 0.5 * (anno.start_position.values + anno.end_position.values)
    s2i = {s: i for i, s in enumerate(g2sym)}
    by_chr = {c: np.where(anno.chromosome_name.values == c)[0] for c in np.unique(d.chrom)}
    bins_idx = []
    for i in range(len(d)):
        idx = by_chr[d.chrom[i]]
        hit = anno.hgnc_symbol.values[idx[(cen[idx] <= end[i]) & (cen[idx] >= start[i])]]
        bins_idx.append(sorted({s2i[s] for s in hit if s in s2i}))
    nb = len(d); B = np.full((nb, res.shape[1]), np.nan)
    for i, ix in enumerate(bins_idx):
        if len(ix) == 1: B[i] = res[ix[0]]
        elif len(ix) > 1: B[i] = np.median(res[ix], axis=0)
    filled = np.array([len(ix) > 0 for ix in bins_idx]); Rw = np.where(filled)[0]
    for i in np.where(~filled)[0]:
        B[i] = B[Rw[np.argmin(np.abs(Rw - i))]]
    diag["bins_with_genes"] = int(filled.sum())
    # baseline adjustment + default prediction (non-cell-line branch)
    def pred2(M):
        Z2 = ward_clusters(M.T, 2, wardD=True); hc = cut(Z2, 2)
        fr = [ref_mask[hc == k].mean() if (hc == k).any() else -1 for k in (1, 2)]
        dip = 1 + int(np.argmax(fr))
        return hc == dip
    dip = pred2(B)
    rat = B - B[:, dip].mean(1, keepdims=True); rat -= rat.mean(0, keepdims=True)
    cf = rat[:, dip].std(1, ddof=1); base = rat[:, dip].mean(1)
    cm = rat.mean(0, keepdims=True)
    adj = np.where(np.abs(rat - base[:, None]) <= 0.25 * cf[:, None], np.broadcast_to(cm, rat.shape), rat)
    adj = adj - adj.mean(0, keepdims=True)
    dip2 = pred2(adj)
    return dict(mat=adj.astype(np.float32), default_aneuploid=~dip2, diag=diag, bin_chrom=d.chrom.values)


# ------------------------------------------------------------------------------------------------ the paper's decision rules
def tirosh(X, is_ref, is_obs):
    """decide_aneuploid() from copykat_mix.R; X = bins x cells"""
    mr, mo = X[:, is_ref], X[:, is_obs]
    sr = np.sqrt((mr ** 2).sum(0)); so = np.sqrt((mo ** 2).sum(0))
    lo, hi = np.quantile(sr, [0.005, 0.995]); sr = (sr - lo) / (hi - lo); so = (so - lo) / (hi - lo)
    mr = np.where(mr == 0, np.log2(1 + 1e-4), mr); mo = np.where(mo == 0, np.log2(1 + 1e-4), mo)
    top = np.argsort(-so)[:int(np.ceil(0.01 * mo.shape[1]))]
    model = mo[:, top].mean(1)
    def cor(M, v):
        Mc = M - M.mean(0); vc = v - v.mean()
        return (vc @ Mc) / (np.sqrt((Mc ** 2).sum(0)) * np.sqrt((vc ** 2).sum()) + 1e-12)
    cref = cor(mr, model); cobs = cor(mo, model)
    thr_s = max(np.quantile(sr, 0.99), 1.0); thr_c = np.quantile(cref, 0.99)
    return (so > thr_s) & (cobs > thr_c), so, cobs, sr, cref, thr_s, thr_c


def leiden_calls(X, is_ref, seed):
    """PCA(30) -> UMAP(2) -> phenograph 50-NN Jaccard graph -> Leiden, resolution 0.1 upward until >= 5 clusters (max 2);
    a cluster is aneuploid if it holds < 10 and <= 1% reference (HBCA) cells"""
    from sklearn.decomposition import PCA
    from sklearn.neighbors import NearestNeighbors
    import umap, igraph as ig, leidenalg
    pcs = PCA(30, random_state=seed, svd_solver="randomized").fit_transform(X.T)
    emb = umap.UMAP(n_components=2, random_state=seed, n_jobs=1).fit_transform(pcs)
    k = 50
    idx = NearestNeighbors(n_neighbors=k + 1).fit(emb).kneighbors(emb, return_distance=False)[:, 1:]
    n = emb.shape[0]
    A = sp.csr_matrix((np.ones(n * k), (np.repeat(np.arange(n), k), idx.ravel())), shape=(n, n))
    shared = (A @ A.T).multiply(A)                    # |N(i) & N(j)| on kNN edges
    shared = shared.tocoo()
    w = shared.data / (2 * k - shared.data)
    G = sp.csr_matrix((w, (shared.row, shared.col)), shape=(n, n)); G = (G + G.T).tocoo()   # simplify(): weights summed
    m = G.row < G.col
    g = ig.Graph(n=n, edges=list(zip(G.row[m], G.col[m])), edge_attrs=dict(weight=G.data[m]))
    res = 0.1
    while True:
        part = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition, weights="weight",
                                        resolution_parameter=res, seed=seed)
        lab = np.array(part.membership)
        if len(set(lab)) >= 5 or res >= 2: break
        res = round(res + 0.1, 1)
    an = np.zeros(n, bool)
    for c in np.unique(lab):
        mm = lab == c; nref = (mm & is_ref).sum()
        if nref < 10 and nref / mm.sum() <= 0.01: an |= mm
    return an, lab, res


# ---------------------------------------------------------------------------------------------------------------- run
def thin_to_xenium(Xp, types, slide, rng):
    """binomial thinning of each cell (panel genes) to a total drawn from the slide's Xenium cells of the same type"""
    xm = pd.read_parquet(f"{XC}/x_{slide}_meta.parquet"); xt = np.load(f"{XC}/x_{slide}.npz")["tot"]
    pools = {t: xt[xm.cell_type.values == t] for t in TME + ["Tumor"]}
    pools["TME_all"] = xt[xm.cell_type.isin(TME).values]
    tot = np.asarray(Xp.sum(1)).ravel()
    tgt = np.empty(len(tot))
    for i, t in enumerate(types):
        key = {"HBCA_epi": "Tumor", "HBCA_other": "TME_all"}.get(t, t)
        pool = pools.get(key, pools["TME_all"])
        if len(pool) < 20: pool = pools["TME_all"]
        tgt[i] = rng.choice(pool)
    p = np.minimum(1.0, tgt / np.maximum(tot, 1))
    Xc = Xp.tocsr().copy()
    rows = np.repeat(np.arange(Xc.shape[0]), np.diff(Xc.indptr))
    Xc.data = rng.binomial(Xc.data.astype(np.int64), p[rows]).astype(np.float32)
    Xc.eliminate_zeros()
    return Xc, dict(frac_cells_not_reducible=float((tgt >= tot).mean()), median_target=float(np.median(tgt)),
                    median_panel_total_before=float(np.median(tot)))


def pool10(M, groups, rng, k=10):
    out = np.empty_like(M)
    for gname in np.unique(groups):
        ii = np.where(groups == gname)[0]
        for j in ii:
            nb = rng.choice(ii[ii != j], min(k - 1, len(ii) - 1), replace=False) if len(ii) > 1 else np.array([], int)
            out[:, j] = M[:, np.r_[j, nb]].mean(1)
    return out


def run_patient(p):
    t0 = time.time()
    seed = int(p[1:]) * 1000 + 7
    rng = np.random.default_rng(seed)
    genes = pd.read_csv(f"{SCR}/genes.csv")
    sym = genes.symbol.values.astype(str); ens = genes.ensembl.values.astype(str)
    anno = pd.read_csv(f"{REF}/full_anno_hg20.csv"); anno = anno[anno.hgnc_symbol.notna()]
    cyc = set(l.strip() for l in open(f"{REF}/cyclegenes.txt"))
    dna = pd.read_csv(f"{REF}/DNA_hg20.csv")
    Xo = sp.load_npz(f"{SCR}/pat/{p}_X.npz"); mo = pd.read_parquet(f"{SCR}/pat/{p}_meta.parquet")
    Xh = sp.load_npz(f"{SCR}/pat/HBCA_X.npz"); mh = pd.read_parquet(f"{SCR}/pat/HBCA_meta.parquet")
    X = sp.vstack([Xo, Xh]).tocsr(); meta = pd.concat([mo, mh], ignore_index=True)
    is_hbca = (meta.donor == "HBCA").values; is_tum = (meta.cell_type == "Tumor").values
    is_tme = meta.cell_type.isin(TME).values
    # baseline ('known normal') = random half of this patient's TME cells + random half of HBCA; the rest is held out
    base = np.zeros(len(meta), bool)
    for m_ in (is_tme, is_hbca):
        ii = np.where(m_)[0]; base[rng.choice(ii, len(ii) // 2, replace=False)] = True
    role = np.where(is_tum, "tumor", np.where(is_hbca, np.where(base, "hbca_baseline", "hbca_heldout"),
                                                np.where(base, "tme_baseline", "tme_heldout")))
    # Xenium panel genes of this patient's slide
    pg = pd.read_csv(PANEL)
    feats = set(pd.read_csv(f"{SRC}/xenium_output/{p}/features.tsv", sep="\t", header=None)[0].astype(str))
    pg = pg[pg.gene.isin(feats)]
    in_panel = np.isin(ens, pg.ensembl.dropna().values) | np.isin(sym, list(feats))
    X_panel = X[:, np.where(in_panel)[0]]
    X_xen, thin_diag = thin_to_xenium(X_panel, meta.cell_type.values, p, rng)
    rows, summ = [], []
    full_mat = None
    for cond in CONDS:
        if cond == "xenium10":
            M = pool10(xen_mat, meta.cell_type.values, rng)
            r = dict(mat=M, default_aneuploid=np.full(len(meta), False), diag=dict(xen_diag), no_default=True)
        else:
            Xc = {"full": X, "panel": X_panel, "xenium": X_xen}[cond]
            extra = thin_diag if cond == "xenium" else {}
            gs = sym if cond == "full" else sym[in_panel]
            r = copykat_like(Xc, gs, anno, cyc, dna, base, seed)
            r["diag"].update(extra)
            if cond == "xenium": xen_mat, xen_diag = r["mat"], r["diag"]
        M = r["mat"]
        tir, score, acc, sref, cref, ts, tc = tirosh(M, is_hbca, ~is_hbca)
        lei, lab, lres = leiden_calls(M, is_hbca, seed)
        sc_all = np.full(len(meta), np.nan); ac_all = np.full(len(meta), np.nan); tr_all = np.zeros(len(meta), bool)
        sc_all[~is_hbca], ac_all[~is_hbca], tr_all[~is_hbca] = score, acc, tir
        sc_all[is_hbca], ac_all[is_hbca] = sref, cref
        final = tr_all & lei
        if cond == "full": full_mat = M
        # per-cell fidelity vs the full-data profile
        Mc = M - M.mean(0); Fc = full_mat - full_mat.mean(0)
        r_full = (Mc * Fc).sum(0) / np.sqrt((Mc ** 2).sum(0) * (Fc ** 2).sum(0) + 1e-12)
        df = meta.assign(role=role, condition=cond, cnv_score=sc_all, cnv_cor=ac_all, call_default=r["default_aneuploid"],
                         call_tirosh=tr_all, call_leiden=lei, call_final=final, leiden_cluster=lab, r_vs_full=r_full,
                         n_counts=np.asarray((X if cond == "full" else Xc).sum(1)).ravel() if cond != "xenium10" else np.nan)
        rows.append(df)
        def rate(mask, call): return float(call[mask].mean()) if mask.any() else np.nan
        ev_neg = role == "tme_heldout"
        s = dict(patient=p, condition=cond, n_tumor=int(is_tum.sum()), n_tme_heldout=int(ev_neg.sum()),
                 sens_final=rate(is_tum, final), fpr_final=rate(ev_neg, final),
                 sens_tirosh=rate(is_tum, tr_all), fpr_tirosh=rate(ev_neg, tr_all),
                 sens_leiden=rate(is_tum, lei), fpr_leiden=rate(ev_neg, lei),
                 sens_default=np.nan if r.get("no_default") else rate(is_tum, r["default_aneuploid"]),
                 fpr_default=np.nan if r.get("no_default") else rate(ev_neg, r["default_aneuploid"]),
                 hbca_called=rate(is_hbca, final), leiden_res=lres, thr_score=float(ts), thr_cor=float(tc),
                 median_r_vs_full_tumor=float(np.median(r_full[is_tum])), **r["diag"])
        summ.append(s)
        print(json.dumps(s), flush=True)
    pd.concat(rows, ignore_index=True).to_parquet(f"{SCR}/out/{p}_cells.parquet")
    summ += inhouse(p, X_panel, X_xen, sym[in_panel], ens[in_panel], meta[~is_hbca].reset_index(drop=True),
                    role[~is_hbca], np.random.default_rng(seed + 1))
    return summ, time.time() - t0


def inhouse(p, X_panel, X_xen, psym, pens, meta, role, rng):
    """the method used on the real Xenium slides (navin_xenium_cna/xenium_cna.py): 1,729 panel genes, log-normalised,
    centred on in-sample normal cells, 25-gene moving average per chromosome, cell-median centred, +-1.5 SD denoised;
    corr = r with the tumour consensus; call = corr > max(95th pct of held-out normal cells, 0.2).  Patient cells only
    (no HBCA); reference = the same baseline immune/stromal half as above."""
    sys.path.insert(0, ".../projects/breast_sc_models/navin_xenium_cna")
    import xenium_cna as xc
    from sklearn.metrics import roc_auc_score
    g = pd.read_csv(f"{xc.OUT}/gene_set_used.csv")
    e2i = {e: i for i, e in enumerate(pens)}; s2i = {x: i for i, x in enumerate(psym)}
    cols = np.array([e2i.get(e, s2i.get(x, -1)) for e, x in zip(g.ensembl.astype(str), g.gene.astype(str))])
    g = g[cols >= 0].reset_index(drop=True); cols = cols[cols >= 0]
    g["chrom"] = g.chrom.astype(str)
    nb = len(meta); ntot = nb
    is_tum = (meta.cell_type == "Tumor").values; ref_use = role == "tme_baseline"; hold = role == "tme_heldout"
    out, rows = [], []
    prof = {}
    for cond, Xm in (("panel", X_panel), ("xenium", X_xen), ("xenium10", X_xen)):
        Xc = Xm[:nb][:, cols].tocsr()
        tot = np.asarray(Xc.sum(1)).ravel(); med = np.median(tot[tot > 0])
        L = np.log1p(sp.diags(med / np.maximum(tot, 1)) @ Xc).toarray().astype(np.float32)
        Z = np.clip(L - L[ref_use].mean(0), -3, 3)
        S = xc.smooth_chrom(Z, g.chrom.values, xc.WINDOW); S -= np.median(S, axis=1, keepdims=True)
        mu, sd = S[ref_use].mean(0), S[ref_use].std(0) + 1e-6
        S = S - mu; S[np.abs(S) < 1.5 * sd] = 0
        if cond == "xenium10":
            S = pool10(S.T, meta.cell_type.values, rng).T
        b0, _ = xc.scores(S, np.zeros(S.shape[1])); tum = np.where(is_tum)[0]
        cons = S[tum[b0[tum] >= np.quantile(b0[tum], 0.5)]].mean(0)
        burden, corr = xc.scores(S, cons)
        thr = max(np.quantile(corr[hold], 0.95), 0.2)
        call = corr > thr
        prof[cond] = (S, burden)
        def au(v): return float(roc_auc_score(np.r_[np.ones(is_tum.sum()), np.zeros(hold.sum())], np.r_[v[is_tum], v[hold]]))
        from scipy.stats import spearmanr
        St = prof["panel"][0][is_tum]; Sx = S[is_tum]
        rcell = np.array([np.corrcoef(a, b)[0, 1] if a.std() > 0 and b.std() > 0 else np.nan for a, b in zip(St, Sx)])
        d = dict(patient=p, condition=f"inhouse_{cond}", n_tumor=int(is_tum.sum()), n_tme_heldout=int(hold.sum()), n_genes=len(g),
                 sens_final=float(call[is_tum].mean()), fpr_final=float(call[hold].mean()), thr_cor=float(thr),
                 auc_corr=au(corr), auc_burden=au(burden),
                 median_r_vs_full_tumor=float(np.nanmedian(rcell)),
                 spearman_burden_vs_panel_tumor=float(spearmanr(burden[is_tum], prof["panel"][1][is_tum]).correlation),
                 median_counts=float(np.median(tot)))
        out.append(d); print(json.dumps(d), flush=True)
        rows.append(meta.assign(role=role, condition=f"inhouse_{cond}", cna_burden=burden, cna_corr=corr, call=call, n_counts=tot))
    pd.concat(rows, ignore_index=True).to_parquet(f"{SCR}/out/{p}_cells_inhouse.parquet")
    return out


def _worker(p):
    try:
        return run_patient(p)
    except Exception as e:
        import traceback; traceback.print_exc(); return [dict(patient=p, error=repr(e))], 0


def cmd_run(nw, pats=None):
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(f"{SCR}/out", exist_ok=True)
    pats = pats or PATIENTS
    allr = []
    with ProcessPoolExecutor(nw) as ex:
        for summ, dt in ex.map(_worker, pats):
            allr += summ; print("DONE", summ[0].get("patient"), round(dt), "s", flush=True)
    pd.DataFrame(allr).to_csv(f"{SCR}/out/summary_{'_'.join(pats) if len(pats) < 4 else 'all'}.csv", index=False)


# ------------------------------------------------------------------------------------- real CopyKAT (installed 7 Dec 2026)
CK = f"{SCR}/ck"


def cmd_export(p, conds):
    """write counts (genes x cells, MatrixMarket) for the real CopyKAT run; same cells, panel and thinning as run_patient
    (the RNG calls are replayed in the same order).  xenium10 here = counts of each cell summed with 9 random cells of the
    same type (CopyKAT needs counts, so pooling is done before it)."""
    seed = int(p[1:]) * 1000 + 7
    rng = np.random.default_rng(seed)
    genes = pd.read_csv(f"{SCR}/genes.csv"); sym = genes.symbol.values.astype(str); ens = genes.ensembl.values.astype(str)
    Xo = sp.load_npz(f"{SCR}/pat/{p}_X.npz"); mo = pd.read_parquet(f"{SCR}/pat/{p}_meta.parquet")
    Xh = sp.load_npz(f"{SCR}/pat/HBCA_X.npz"); mh = pd.read_parquet(f"{SCR}/pat/HBCA_meta.parquet")
    X = sp.vstack([Xo, Xh]).tocsr(); meta = pd.concat([mo, mh], ignore_index=True)
    is_hbca = (meta.donor == "HBCA").values; is_tum = (meta.cell_type == "Tumor").values
    is_tme = meta.cell_type.isin(TME).values
    base = np.zeros(len(meta), bool)
    for m_ in (is_tme, is_hbca):
        ii = np.where(m_)[0]; base[rng.choice(ii, len(ii) // 2, replace=False)] = True
    role = np.where(is_tum, "tumor", np.where(is_hbca, np.where(base, "hbca_baseline", "hbca_heldout"),
                                                np.where(base, "tme_baseline", "tme_heldout")))
    pg = pd.read_csv(PANEL)
    feats = set(pd.read_csv(f"{SRC}/xenium_output/{p}/features.tsv", sep="\t", header=None)[0].astype(str))
    pg = pg[pg.gene.isin(feats)]
    in_panel = np.isin(ens, pg.ensembl.dropna().values) | np.isin(sym, list(feats))
    X_panel = X[:, np.where(in_panel)[0]]
    X_xen, _ = thin_to_xenium(X_panel, meta.cell_type.values, p, rng)
    rng2 = np.random.default_rng(seed + 2)
    names = np.array([f"c{i+1}" for i in range((~is_hbca).sum())] + list(meta.cellname[is_hbca]))
    for cond in conds:
        if cond == "full": M, gs = X, sym
        elif cond == "panel": M, gs = X_panel, sym[in_panel]
        elif cond == "xenium": M, gs = X_xen, sym[in_panel]
        elif cond == "xenium10":
            P = sp.lil_matrix((len(meta), len(meta)), dtype=np.float32)
            rows, cols = [], []
            for t in np.unique(meta.cell_type.values):
                ii = np.where(meta.cell_type.values == t)[0]
                for j in ii:
                    nb = rng2.choice(ii[ii != j], min(9, len(ii) - 1), replace=False) if len(ii) > 1 else np.array([], int)
                    rows += [j] * (1 + len(nb)); cols += [j] + list(nb)
            P = sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(len(meta), len(meta)))
            M, gs = P @ X_xen, sym[in_panel]
        _, first = np.unique(gs, return_index=True); first = np.sort(first)
        M = M.tocsc()[:, first]; gs = gs[first]
        d = f"{CK}/{p}/{cond}"; os.makedirs(d, exist_ok=True)
        scipy.io.mmwrite(f"{d}/counts.mtx", M.T.tocoo())
        open(f"{d}/genes.txt", "w").write("\n".join(gs) + "\n"); open(f"{d}/cells.txt", "w").write("\n".join(names) + "\n")
    meta.assign(role=role, ck_name=names).to_parquet(f"{CK}/{p}/meta.parquet")
    print(p, "exported", conds, flush=True)


def eval_ck(p, cond, seed=0):
    d = f"{CK}/{p}/{cond}"
    meta = pd.read_parquet(f"{CK}/{p}/meta.parquet")
    is_tum = (meta.role == "tumor").values; neg = (meta.role == "tme_heldout").values
    base = dict(patient=p, condition=f"copykat_{cond}", n_tumor=int(is_tum.sum()), n_tme_heldout=int(neg.sum()))
    if os.path.exists(f"{d}/ERROR.txt"):
        msg = open(f"{d}/ERROR.txt").read().strip()
        return dict(base, copykat_error=msg, frac_cells_kept=0.0, sens_final=0.0, fpr_final=0.0), None
    dims = [int(x) for x in open(f"{d}/cna_dim.txt").read().split()]
    M = np.fromfile(f"{d}/cna.f32", dtype=np.float32).reshape(dims[1], dims[0]).T          # bins x cells
    cn = [l.strip() for l in open(f"{d}/cna_cells.txt")]
    pr = pd.read_csv(f"{d}/prediction.tsv", sep="\t")
    pos = {c: i for i, c in enumerate(meta.ck_name)}
    ix = np.array([pos[c] for c in cn])
    is_ref = np.array([c.startswith("ref") for c in cn])          # HBCA cells keep their 'ref*' names
    tir, so, cobs, sr, cref, ts, tc = tirosh(M, is_ref, ~is_ref)
    lei, lab, lres = leiden_calls(M, is_ref, seed)
    tr = np.zeros(len(cn), bool); tr[~is_ref] = tir
    n = len(meta)
    def full_len(v):
        o = np.zeros(n, bool); o[ix] = v; return o
    final = full_len(tr & lei); tr_f = full_len(tr); le_f = full_len(lei)
    pr = pr[pr["copykat.pred"].astype(str) != "not.defined"]       # v1.0.8 lists kept cells twice (pred + not.defined)
    dp = dict(zip(pr["cell.names"].astype(str), pr["copykat.pred"].astype(str)))
    de_f = full_len(np.array([dp.get(c, "") == "aneuploid" for c in cn]))
    kept = np.zeros(n, bool); kept[ix] = True
    r = lambda m, v: float(v[m].mean())
    s = dict(base, frac_cells_kept=float(kept.mean()), frac_tumor_kept=r(is_tum, kept),
             sens_final=r(is_tum, final), fpr_final=r(neg, final), sens_tirosh=r(is_tum, tr_f), fpr_tirosh=r(neg, tr_f),
             sens_leiden=r(is_tum, le_f), fpr_leiden=r(neg, le_f), sens_default=r(is_tum, de_f), fpr_default=r(neg, de_f),
             sens_final_kept=float(final[is_tum & kept].mean()) if (is_tum & kept).any() else np.nan,
             n_bins=dims[0], leiden_res=lres)
    sc = np.full(n, np.nan); sc[ix[~is_ref]] = so; sc[ix[is_ref]] = sr
    cells = meta.assign(condition=f"copykat_{cond}", kept=kept, cnv_score=sc, call_tirosh=tr_f, call_leiden=le_f,
                        call_default=de_f, call_final=final)
    return s, cells


def cmd_evalck(nw, pats):
    from concurrent.futures import ProcessPoolExecutor
    tasks = [(p, c) for p in pats for c in ("full", "panel", "xenium", "xenium10") if os.path.isdir(f"{CK}/{p}/{c}")
             and (os.path.exists(f"{CK}/{p}/{c}/ERROR.txt") or os.path.exists(f"{CK}/{p}/{c}/cna_dim.txt"))]
    out, cells = [], []
    with ProcessPoolExecutor(nw) as ex:
        for s, c in ex.map(_eval_star, tasks):
            out.append(s); print(json.dumps(s), flush=True)
            if c is not None: cells.append(c)
    pd.DataFrame(out).to_csv(f"{CK}/summary_copykat.csv", index=False)
    pd.concat(cells, ignore_index=True).to_parquet(f"{CK}/cells_copykat.parquet")


def _eval_star(t):
    try:
        return eval_ck(*t)
    except Exception as e:
        import traceback; traceback.print_exc(); return dict(patient=t[0], condition=f"copykat_{t[1]}", error=repr(e)), None


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "prep": cmd_prep()
    elif c == "run": cmd_run(int(sys.argv[2]), sys.argv[3:] or None)
    elif c == "export": cmd_export(sys.argv[2], sys.argv[3].split(","))
    elif c == "evalck": cmd_evalck(int(sys.argv[2]), sys.argv[3:] or PATIENTS)

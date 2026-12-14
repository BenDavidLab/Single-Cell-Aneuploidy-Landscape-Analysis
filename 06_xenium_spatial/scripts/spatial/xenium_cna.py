"""Copy-number (aneuploidy) inference for the Navin TNBC Xenium 5K slides, validated against patient-matched scRNA.

inferCNV/Tirosh-style: log-normalised expression on the Xenium panel genes, centred on in-slide normal reference cells,
smoothed along each chromosome, cell-median centred, reference-denoised.  Per cell:
  cna_burden = mean squared smoothed signal (Tirosh "CNA signal"),  cna_corr = r with the slide's tumour consensus profile.
Also a spatial-kNN (10 nearest tumour cells) smoothed version, and chromosome-arm means.

Steps (sub-commands):
  genes   : gene positions (GENCODE, refGene fallback) for the Xenium panel
  xprep   : parse each slide (matrix.mtx/features/barcodes(meta)/spatial_xy) -> cache        [parallel]
  scprep  : scRNA cells of Xenium patients (all Tumor + <=400 per normal type per donor), panel genes -> cache
  infer   : run the inference on all slides and on scRNA donors; write per-cell parquet + summaries  [parallel]
Read-only on the source data; writes to OUT and SCR only.
"""
import os, sys, re, json, glob, gzip, collections
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io

SRC = ".../komen/TNBC_nic_navin"
OUT = ".../projects/breast_sc_models/navin_xenium_cna"
SCR = f"/lscratch/{os.environ.get('SLURM_JOB_ID', 'x')}/cna/cache"
GENCODE = "/fdb/igenomes/Homo_sapiens/UCSC/hg38/Annotation/Genes.gencode/genes.gtf"
REFGENE = "/fdb/igenomes/Homo_sapiens/UCSC/hg38/Annotation/Genes/genes.gtf"
CHROMS = [str(i) for i in range(1, 23)] + ["X"]
# approximate hg38 centromere midpoints (Mb), for arm-level summaries only
CEN = dict(zip(CHROMS, [123.4, 93.9, 90.9, 50.0, 48.8, 59.8, 60.1, 45.2, 43.0, 39.8, 53.4, 35.5, 17.7, 17.2, 19.0, 36.8,
                        25.1, 18.5, 26.2, 28.1, 12.0, 15.0, 60.6]))
NORMAL = ["T", "B", "Mye", "Fibro", "Endo", "Peri"]
WINDOW = 25          # genes in the moving average (panel genes after filtering)
KNN = 10


def gtf_positions(path, key):
    pos = collections.defaultdict(list)
    with open(path) as f:
        for l in f:
            p = l.split("\t", 9)
            if len(p) < 9 or p[2] not in ("exon", "gene"):
                continue
            c = p[0].replace("chr", "")
            if c not in CEN:
                continue
            m = re.search(key + r' "([^"]+)"', p[8])
            if m:
                pos[m.group(1).split(".")[0] if key == "gene_id" else m.group(1)].append((c, int(p[3])))
    out = {}
    for g, v in pos.items():
        c = collections.Counter(x[0] for x in v).most_common(1)[0][0]
        out[g] = (c, min(x[1] for x in v if x[0] == c))
    return out


def cmd_genes():
    feats = [l.strip() for l in open(f"{SRC}/xenium_output/P10/features.tsv")]
    import h5py
    f = h5py.File(f"{SRC}/data/scRNA/single_cell.h5ad", "r")
    rv = f["raw"]["var"]
    ens = [x.decode() for x in rv["gene_ids"][:]] if "gene_ids" in rv else None
    fn = rv["feature_name"]
    names = [x.decode() for x in fn["categories"][:]][:] if isinstance(fn, h5py.Group) else [x.decode() for x in fn[:]]
    if isinstance(fn, h5py.Group):
        names = np.array(names)[fn["codes"][:]].tolist()
    sym2ens = {}
    for s, e in zip(names, ens):
        sym2ens.setdefault(s.split("_ENSG")[0], e)
    gid = gtf_positions(GENCODE, "gene_id"); gnm = gtf_positions(GENCODE, "gene_name"); rfg = gtf_positions(REFGENE, "gene_name")
    rows = []
    for g in feats:
        e = sym2ens.get(g)
        src, p = None, None
        if e and e in gid: src, p = "gencode_id", gid[e]
        elif g in gnm: src, p = "gencode_name", gnm[g]
        elif g in rfg: src, p = "refgene", rfg[g]
        rows.append(dict(gene=g, ensembl=e, chrom=p[0] if p else None, start=p[1] if p else None, pos_source=src,
                         in_scrna=e is not None))
    d = pd.DataFrame(rows)
    d.to_csv(f"{OUT}/panel_gene_positions.csv", index=False)
    print(d.pos_source.value_counts(dropna=False).to_dict(), "in scRNA:", int(d.in_scrna.sum()), "of", len(d))


def xprep_one(s):
    o = f"{SCR}/x_{s}.npz"
    if os.path.exists(o):
        return s, "cached"
    d = f"{SRC}/xenium_output/{s}"
    M = scipy.io.mmread(f"{d}/matrix.mtx").T.tocsr().astype(np.float32)          # cells x features
    meta = pd.read_csv(f"{d}/barcodes.tsv", sep="\t")
    xy = pd.read_csv(f"{d}/spatial_xy.tsv", sep="\t")
    assert M.shape[0] == len(meta), (s, M.shape, len(meta))
    meta = meta.reset_index(drop=True)
    xy = xy.set_index(xy.columns[0]) if xy.columns[0] not in ("x", "X") else xy
    sp.save_npz(o.replace(".npz", "_X.npz"), M)
    meta.to_parquet(f"{SCR}/x_{s}_meta.parquet")
    xy.to_parquet(f"{SCR}/x_{s}_xy.parquet")
    np.savez(o, n=M.shape[0], gene_sum=np.asarray(M.sum(0)).ravel(), tot=np.asarray(M.sum(1)).ravel())
    return s, f"{M.shape} meta cols {list(meta.columns)} xy cols {list(xy.columns)[:4]}"


def cmd_xprep(nw):
    from concurrent.futures import ProcessPoolExecutor
    sl = sorted(os.listdir(f"{SRC}/xenium_output"))
    with ProcessPoolExecutor(nw) as ex:
        for r in ex.map(xprep_one, sl):
            print(*r, flush=True)


def cmd_scprep():
    import h5py
    f = h5py.File(f"{SRC}/data/scRNA/single_cell.h5ad", "r"); ob = f["obs"]
    def cat(k):
        g = ob[k]; c = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]]); return c[g["codes"][:]]
    donor, act, state = cat("donor_id"), cat("author_cell_type"), cat("cell_state")
    xen = set(os.listdir(f"{SRC}/xenium_output"))
    rng = np.random.default_rng(0)
    keep = np.zeros(len(donor), bool)
    for dn in xen & set(donor):
        idx = np.where(donor == dn)[0]
        keep[idx[act[idx] == "Tumor"]] = True
        for t in NORMAL:
            ii = idx[act[idx] == t]
            keep[rng.choice(ii, min(400, len(ii)), replace=False)] = True
    rows = np.where(keep)[0]
    pg = pd.read_csv(f"{OUT}/panel_gene_positions.csv")
    rv = f["raw"]["var"]; ens = np.array([x.decode() for x in rv["gene_ids"][:]])
    e2c = {e: i for i, e in enumerate(ens)}
    cols = np.array([e2c.get(e, -1) if isinstance(e, str) else -1 for e in pg.ensembl])
    X = f["raw"]["X"]; ip = X["indptr"][:]
    colmap = np.full(len(ens), -1); colmap[cols[cols >= 0]] = np.where(cols >= 0)[0]
    blocks = []; B = 20000
    for b0 in range(0, len(ip) - 1, B):
        sel = rows[(rows >= b0) & (rows < b0 + B)]
        if not len(sel): continue
        a, z = ip[b0], ip[min(b0 + B, len(ip) - 1)]
        dat = X["data"][a:z]; ind = X["indices"][a:z]; lp = ip[b0:min(b0 + B, len(ip) - 1) + 1] - a
        blk = sp.csr_matrix((dat, ind, lp), shape=(len(lp) - 1, len(ens)))[sel - b0]
        blk = blk.tocoo(); m = colmap[blk.col] >= 0
        blocks.append(sp.csr_matrix((blk.data[m], (blk.row[m], colmap[blk.col[m]])), shape=(len(sel), len(pg))))
        print("block", b0, len(sel), flush=True)
    M = sp.vstack(blocks).tocsr().astype(np.float32)
    sp.save_npz(f"{SCR}/sc_X.npz", M)
    pd.DataFrame(dict(row=rows, donor=donor[rows], cell_type=act[rows], cell_state=state[rows])).to_parquet(f"{SCR}/sc_meta.parquet")
    print("scRNA cells", M.shape, collections.Counter(act[rows]))


def smooth_chrom(Z, chrom_of_gene, w):
    """moving average over w genes within each chromosome (genes already sorted by position)"""
    out = np.empty_like(Z)
    for c in CHROMS:
        j = np.where(chrom_of_gene == c)[0]
        if not len(j): continue
        cs = np.cumsum(np.pad(Z[:, j], ((0, 0), (1, 0))), axis=1)
        n = len(j); h = w // 2
        lo = np.clip(np.arange(n) - h, 0, n); hi = np.clip(np.arange(n) + h + 1, 0, n)
        out[:, j] = (cs[:, hi] - cs[:, lo]) / (hi - lo)
    return out


def infer(X, is_ref, is_tum, genes_df, rng, ref_frac=0.5):
    """X cells x genes (raw counts, panel genes sorted by position). Returns dict of per-cell arrays and profiles."""
    tot = np.asarray(X.sum(1)).ravel(); med = np.median(tot[tot > 0])
    L = np.log1p(sp.diags(med / np.maximum(tot, 1)) @ X).toarray().astype(np.float32)
    ref = np.where(is_ref)[0]; rng.shuffle(ref)
    ref_use, ref_hold = ref[: int(len(ref) * ref_frac)], ref[int(len(ref) * ref_frac):]
    Z = np.clip(L - L[ref_use].mean(0), -3, 3)
    S = smooth_chrom(Z, genes_df.chrom.values, WINDOW)
    S -= np.median(S, axis=1, keepdims=True)
    mu, sd = S[ref_use].mean(0), S[ref_use].std(0) + 1e-6
    S = S - mu
    S[np.abs(S) < 1.5 * sd] = 0              # denoise: inside the reference noise band -> 0
    return S, ref_use, ref_hold, tot


def scores(S, cons):
    burden = (S ** 2).mean(1)
    Sc = S - S.mean(1, keepdims=True); cc = cons - cons.mean()
    corr = (Sc @ cc) / (np.sqrt((Sc ** 2).sum(1)) * np.sqrt((cc ** 2).sum()) + 1e-9)
    return burden, corr


def arm_means(S, genes_df):
    arms, cols = [], []
    for c in CHROMS:
        for a, m in (("p", genes_df.start.values < CEN[c] * 1e6), ("q", genes_df.start.values >= CEN[c] * 1e6)):
            j = np.where((genes_df.chrom.values == c) & m)[0]
            if len(j) >= 8:
                arms.append(f"{c}{a}"); cols.append(S[:, j].mean(1))
    return arms, np.stack(cols, 1)


def auc(pos, neg):
    from sklearn.metrics import roc_auc_score
    if len(pos) < 5 or len(neg) < 5: return None
    return float(roc_auc_score(np.r_[np.ones(len(pos)), np.zeros(len(neg))], np.r_[pos, neg]))


def load_gene_set():
    g = pd.read_csv(f"{OUT}/gene_set_used.csv")
    return g


def infer_slide(s):
    rng = np.random.default_rng(1)
    g = load_gene_set()
    fi = {x: i for i, x in enumerate(slide_feats(s))}
    X = sp.load_npz(f"{SCR}/x_{s}_X.npz")[:, [fi[x] for x in g.gene]]
    meta = pd.read_parquet(f"{SCR}/x_{s}_meta.parquet")
    keep = meta.cell_type.notna().values
    X, meta = X[keep], meta[keep].reset_index(drop=True)
    is_ref = meta.cell_type.isin(NORMAL).values; is_tum = (meta.cell_type == "Tumor").values
    S, ref_use, ref_hold, tot = infer(X, is_ref, is_tum, g, rng)
    b0, _ = scores(S, np.zeros(S.shape[1]))
    tum = np.where(is_tum)[0]
    top = tum[b0[tum] >= np.quantile(b0[tum], 0.5)] if len(tum) else tum
    cons = S[top].mean(0) if len(top) else np.zeros(S.shape[1])
    burden, corr = scores(S, cons)
    # spatial kNN smoothing among tumour cells (and separately among held-out normal cells, for the null)
    xy = pd.read_parquet(f"{SCR}/x_{s}_xy.parquet")
    xy = xy.loc[meta.cellname.values] if meta.cellname.isin(xy.index).all() else None
    from sklearn.neighbors import NearestNeighbors
    Sk = np.full_like(S, np.nan)
    if xy is not None:
        P = xy.iloc[:, :2].values.astype(float)
        for grp in (tum, ref_hold):
            if len(grp) > KNN:
                nn = NearestNeighbors(n_neighbors=KNN).fit(P[grp]); _, I = nn.kneighbors(P[grp])
                Sk[grp] = S[grp][I].mean(1)
    bk, ck = scores(np.nan_to_num(Sk), cons)
    bk[np.isnan(Sk[:, 0])] = np.nan; ck[np.isnan(Sk[:, 0])] = np.nan
    arms, A = arm_means(np.where(np.isnan(Sk), S, Sk), g)
    thr_b = np.nanquantile(bk[ref_hold], 0.95) if len(ref_hold) else np.nan
    call = np.where(np.isnan(bk), "NA", np.where((bk > thr_b) & (ck > 0.2), "aneuploid", np.where(bk <= thr_b, "diploid-like", "uncertain")))
    role = np.full(len(meta), "", object); role[ref_use] = "reference"; role[ref_hold] = "normal_heldout"; role[tum] = "tumor"
    df = pd.DataFrame(dict(cellname=meta.cellname, slide=s, cell_type=meta.cell_type, cell_state=meta.cell_state, Niche=meta.Niche,
                           role=role, n_counts=tot, cna_burden=burden.astype(np.float32), cna_corr=corr.astype(np.float32),
                           cna_burden_knn=bk.astype(np.float32), cna_corr_knn=ck.astype(np.float32), cna_call=call))
    df = df[df.role.isin(["tumor", "normal_heldout"])]
    for i, a in enumerate(arms):
        v = A[:, i]; df[f"arm_{a}"] = v[df.index.values].astype(np.float16)
    os.makedirs(f"{OUT}/per_cell", exist_ok=True)
    df.to_parquet(f"{OUT}/per_cell/{s}.parquet", index=False)
    t = df.role == "tumor"; n = df.role == "normal_heldout"
    summ = dict(slide=s, n_tumor=int(t.sum()), n_normal_heldout=int(n.sum()), n_ref=len(ref_use), n_genes=int(S.shape[1]),
                auc_raw=auc(df.cna_burden[t], df.cna_burden[n]), auc_knn=auc(df.cna_burden_knn[t].dropna(), df.cna_burden_knn[n].dropna()),
                auc_corr_knn=auc(df.cna_corr_knn[t].dropna(), df.cna_corr_knn[n].dropna()),
                frac_aneuploid=float((df.cna_call[t] == "aneuploid").mean()) if t.any() else None,
                frac_diploid_like=float((df.cna_call[t] == "diploid-like").mean()) if t.any() else None,
                consensus_arms=dict(zip(arms, np.round(arm_means(cons[None], g)[1][0], 4).tolist())))
    return summ


def infer_sc():
    rng = np.random.default_rng(1)
    g = load_gene_set()
    X = sp.load_npz(f"{SCR}/sc_X.npz")[:, g.col_sc.values]; meta = pd.read_parquet(f"{SCR}/sc_meta.parquet")
    out, per = {}, []
    for dn, idx in meta.groupby("donor").indices.items():
        m = meta.iloc[idx].reset_index(drop=True)
        is_ref = m.cell_type.isin(NORMAL).values; is_tum = (m.cell_type == "Tumor").values
        if is_tum.sum() < 30 or is_ref.sum() < 100: continue
        S, ref_use, ref_hold, tot = infer(X[idx], is_ref, is_tum, g, rng)
        b0, _ = scores(S, np.zeros(S.shape[1])); tum = np.where(is_tum)[0]
        top = tum[b0[tum] >= np.quantile(b0[tum], 0.5)]; cons = S[top].mean(0)
        b, c = scores(S, cons)
        arms, A = arm_means(cons[None], g)
        out[dn] = dict(n_tumor=int(is_tum.sum()), auc=auc(b[tum], b[ref_hold]), consensus_arms=dict(zip(arms, np.round(A[0], 4).tolist())))
        per.append(pd.DataFrame(dict(donor=dn, cell_type=m.cell_type[tum], cell_state=m.cell_state[tum], cna_burden=b[tum], cna_corr=c[tum])))
    pd.concat(per).to_parquet(f"{OUT}/scrna_tumor_cell_scores.parquet", index=False)
    return out


def slide_feats(s):
    return [l.strip() for l in open(f"{SRC}/xenium_output/{s}/features.tsv")]


def cmd_geneset():
    pg = pd.read_csv(f"{OUT}/panel_gene_positions.csv")
    gi = {g: i for i, g in enumerate(pg.gene)}
    gs = np.zeros(len(pg)); n = 0; present = np.zeros(len(pg), int); ns = 0
    for f in glob.glob(f"{SCR}/x_*.npz"):
        if f.endswith("_X.npz"): continue
        s = os.path.basename(f)[2:-4]; fe = slide_feats(s); z = np.load(f)
        j = np.array([gi[g] for g in fe if g in gi]); k = np.array([i for i, g in enumerate(fe) if g in gi])
        gs[j] += z["gene_sum"][k]; present[j] += 1; n += int(z["n"]); ns += 1
    pg["x_mean"] = gs / n; pg["in_all_slides"] = present == ns
    M = sp.load_npz(f"{SCR}/sc_X.npz"); pg["sc_mean"] = np.asarray(M.mean(0)).ravel()
    pg["col_x"] = np.arange(len(pg))
    ok = pg.chrom.notna() & pg.in_scrna & pg.in_all_slides & (pg.x_mean >= 0.05) & (pg.sc_mean >= 0.02)
    g = pg[ok].copy(); g["col_sc"] = g.col_x
    g["chrom"] = g.chrom.astype(str); g["k"] = g.chrom.map({c: i for i, c in enumerate(CHROMS)})
    g = g.sort_values(["k", "start"]).reset_index(drop=True)
    g.to_csv(f"{OUT}/gene_set_used.csv", index=False)
    print("panel", len(pg), "positioned", int(pg.chrom.notna().sum()), "used", len(g), g.chrom.value_counts().reindex(CHROMS).to_dict())


def cmd_infer(nw):
    from concurrent.futures import ProcessPoolExecutor
    sl = sorted(os.listdir(f"{SRC}/xenium_output"))
    res = []
    with ProcessPoolExecutor(nw) as ex:
        futs = [ex.submit(infer_slide, s) for s in sl]
        fsc = ex.submit(infer_sc)
        for f in futs:
            r = f.result(); res.append(r)
            print(json.dumps({k: v for k, v in r.items() if k != "consensus_arms"}), flush=True)
        sc = fsc.result()
    json.dump(dict(xenium=res, scrna=sc), open(f"{OUT}/cna_summary.json", "w"), indent=1)
    # patient-matched validation: Xenium consensus arm profile vs scRNA consensus arm profile
    xs = {r["slide"]: r["consensus_arms"] for r in res}
    arms = sorted(set.intersection(*[set(v) for v in list(xs.values()) + [v["consensus_arms"] for v in sc.values()]]))
    common = sorted(set(xs) & set(sc))
    XA = np.array([[xs[p][a] for a in arms] for p in common]); SA = np.array([[sc[p]["consensus_arms"][a] for a in arms] for p in common])
    C = np.corrcoef(XA, SA)[: len(common), len(common):]
    rows = []
    for i, p in enumerate(common):
        others = np.delete(C[i], i)
        rows.append(dict(patient=p, r_matched=C[i, i], r_mismatched_mean=others.mean(), rank_of_match=int((C[i] > C[i, i]).sum()) + 1,
                         n_candidates=len(common)))
    v = pd.DataFrame(rows); v.to_csv(f"{OUT}/validation_matched_scrna.csv", index=False)
    print(v.describe().to_string()); print("top-1 matches:", int((v.rank_of_match == 1).sum()), "of", len(v))


if __name__ == "__main__":
    os.makedirs(SCR, exist_ok=True)
    c = sys.argv[1]; nw = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    dict(genes=cmd_genes, scprep=cmd_scprep, geneset=cmd_geneset).get(c, lambda: None)() if c in ("genes", "scprep", "geneset") else \
        dict(xprep=cmd_xprep, infer=cmd_infer)[c](nw)

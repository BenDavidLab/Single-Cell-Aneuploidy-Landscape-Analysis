"""How does the in-house aneuploidy call depend on depth?  Same cells, same 5-fold CV as cv_eval.py, at several depths.

For each patient, start from the full-depth panel counts (ck/<P>/panel) and thin every cell binomially to
    target_i = f x (that cell's Xenium-depth total in ck/<P>/xenium),  f in FACTORS
so f = 1 is the patient's own Xenium depth (re-drawn), f = 0.5 half of it, f = 4 four times it (capped at the full-depth
total).  Then the cv_eval.py procedure: reference normals = 'tme_baseline'; cancer cells + 'tme_heldout' in 5 stratified
folds; tumour profile and the 99th-percentile cut-off from the other 4 folds; pooled = each cell averaged with 9 random
cells of the same type from its own fold.

Output: cv_depth_sweep_counts.csv (patient x factor x pooled x fold counts) and cv_depth_sweep_metrics.csv (per patient x
factor x pooled: precision, recall, balanced accuracy, realised median transcripts per cancer / normal cell).
Usage: python cv_depth_sweep.py NWORKERS
"""
import os, sys
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp

JOB = os.environ.get("SLURM_JOB_ID", "x")
CK = f"/lscratch/{JOB}/scsim/ck"
OUT = ".../projects/breast_sc_models/navin_scrna_downsample"
sys.path.insert(0, ".../projects/breast_sc_models/navin_xenium_cna")
import xenium_cna as xc

PATIENTS = ["P31", "P93", "P54", "P88", "P12", "P10", "P87", "P23", "P53", "P69", "P35", "P47", "P40", "P99", "P27",
            "P64", "P81", "P49", "P4", "P28"]
FACTORS = [0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
K = 5
GS = pd.read_csv(f"{xc.OUT}/gene_set_used.csv"); GS["chrom"] = GS.chrom.astype(str)


def profiles(Xc, ref, chrom):                      # identical to cv_eval.py
    tot = np.asarray(Xc.sum(1)).ravel(); med = np.median(tot[tot > 0])
    L = np.log1p(sp.diags(med / np.maximum(tot, 1)) @ Xc).toarray().astype(np.float32)
    Z = np.clip(L - L[ref].mean(0), -3, 3)
    S = xc.smooth_chrom(Z, chrom, xc.WINDOW); S -= np.median(S, axis=1, keepdims=True)
    mu, sd = S[ref].mean(0), S[ref].std(0) + 1e-6
    S = S - mu; S[np.abs(S) < 1.5 * sd] = 0
    return S


def pool(S, groups, rng, k=10):                    # identical to cv_eval.py
    out = S.copy()
    for gname in sorted(set(groups) - {""}):
        ii = np.where(groups == gname)[0]
        for j in ii:
            nb = rng.choice(ii[ii != j], min(k - 1, len(ii) - 1), replace=False) if len(ii) > 1 else np.array([], int)
            out[j] = S[np.r_[j, nb]].mean(0)
    return out


def thin(M, p, rng):
    Xc = M.tocsr().copy()
    rows = np.repeat(np.arange(Xc.shape[0]), np.diff(Xc.indptr))
    Xc.data = rng.binomial(Xc.data.astype(np.int64), p[rows]).astype(np.float32)
    Xc.eliminate_zeros()
    return Xc


def run(p):
    meta = pd.read_parquet(f"{CK}/{p}/meta.parquet")
    pat = (meta.donor != "HBCA").values; n = int(pat.sum())
    m = meta[pat].reset_index(drop=True)
    role = m.role.values; ctype = m.cell_type.values
    rng = np.random.default_rng(int(p[1:]) * 1000 + 5)            # same folds as cv_eval.py
    is_c = role == "tumor"; is_n = role == "tme_heldout"; ev = is_c | is_n
    fold = np.full(n, -1)
    for cls in (is_c, is_n):
        ii = rng.permutation(np.where(cls)[0]); fold[ii] = np.arange(len(ii)) % K
    n_norm_all = int(np.isin(role, ["tme_heldout", "tme_baseline"]).sum())
    groups = np.array([f"{'C' if c else 'N'}{f}_{t}" if f >= 0 else "" for c, f, t in zip(is_c, fold, ctype)], dtype=object)
    Mp = scipy.io.mmread(f"{CK}/{p}/panel/counts.mtx").T.tocsr()[:n].astype(np.float32)
    Mx = scipy.io.mmread(f"{CK}/{p}/xenium/counts.mtx").T.tocsr()[:n]
    gi = {s: i for i, s in enumerate(l.strip() for l in open(f"{CK}/{p}/panel/genes.txt"))}
    assert [l.strip() for l in open(f"{CK}/{p}/xenium/genes.txt")] == list(gi)
    tot_p = np.asarray(Mp.sum(1)).ravel(); tot_x = np.asarray(Mx.sum(1)).ravel()
    g = GS[GS.gene.astype(str).isin(gi)].reset_index(drop=True); cols = [gi[s] for s in g.gene.astype(str)]
    rows = []
    for f in FACTORS:
        rt = np.random.default_rng(int(p[1:]) * 100 + int(f * 100))
        M = thin(Mp, np.minimum(1.0, f * tot_x / np.maximum(tot_p, 1)), rt)
        tot = np.asarray(M.sum(1)).ravel()
        S = profiles(M[:, cols].tocsr(), role == "tme_baseline", g.chrom.values)
        sig = (S ** 2).mean(1)
        for pooled in (False, True):
            Su = pool(S, groups, np.random.default_rng(int(p[1:]) + 11)) if pooled else S
            for k in range(K):
                tr_c = np.where(is_c & (fold != k))[0]; tr_n = np.where(is_n & (fold != k))[0]
                te = np.where(ev & (fold == k))[0]
                cons = S[tr_c[sig[tr_c] >= np.quantile(sig[tr_c], 0.5)]].mean(0)
                s_tr = xc.scores(Su[tr_n], cons)[1]; s_te = xc.scores(Su[te], cons)[1]
                cut = max(float(np.quantile(s_tr, 0.99)), 0.2)
                call = s_te > cut; tc = is_c[te]
                fpr = float(call[~tc].mean()) if (~tc).any() else 0.0
                rows.append(dict(patient=p, factor=f, pooled_10=pooled, fold=k,
                                 median_transcripts_cancer=float(np.median(tot[is_c])),
                                 median_transcripts_normal=float(np.median(tot[np.isin(role, ['tme_heldout', 'tme_baseline'])])),
                                 frac_cancer_capped=float((f * tot_x[is_c] >= tot_p[is_c]).mean()),
                                 tp=int(call[tc].sum()), fn=int((~call[tc]).sum()),
                                 fp=fpr * n_norm_all / K, tn=(1 - fpr) * n_norm_all / K))
    print(p, "done", flush=True)
    return rows


def metrics(df):
    tp, fn, fp, tn = df.tp.sum(), df.fn.sum(), df.fp.sum(), df.tn.sum()
    rec = tp / (tp + fn); spec = tn / (tn + fp)
    return pd.Series(dict(precision=tp / (tp + fp), recall=rec, specificity=spec, balanced_accuracy=(rec + spec) / 2,
                          median_transcripts_cancer=df.median_transcripts_cancer.iloc[0],
                          median_transcripts_normal=df.median_transcripts_normal.iloc[0],
                          frac_cancer_capped=df.frac_cancer_capped.iloc[0]))


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    nw = int(sys.argv[1])
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(nw) as ex:
        allrows = [r for rows in ex.map(run, PATIENTS) for r in rows]
    c = pd.DataFrame(allrows); c.to_csv(f"{OUT}/cv_depth_sweep_counts.csv", index=False)
    per = c.groupby(["patient", "factor", "pooled_10"]).apply(metrics).reset_index()
    per.round(4).to_csv(f"{OUT}/cv_depth_sweep_metrics.csv", index=False)
    pd.set_option("display.width", 200)
    print(per.groupby(["factor", "pooled_10"])[["median_transcripts_cancer", "precision", "recall", "balanced_accuracy"]]
          .median().round(3).to_string())

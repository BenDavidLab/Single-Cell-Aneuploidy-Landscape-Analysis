"""5-fold cross-validation of the in-house aneuploidy call on scRNA cells downsampled to the Xenium panel and depth.

Truth: the paper's calls on the full scRNA (its cancer cells = aneuploid; its immune/stromal cells = not).
Data: ck/<P>/{panel,xenium}/counts.mtx (written by scsim.py export; same cells and random thinning as before).

Per patient:
  reference normals ('tme_baseline', half of the immune/stromal cells): centring and noise band only, never scored
  evaluation cells = all cancer cells + the other half of immune/stromal cells, split into 5 folds (stratified by class)
  for each fold k, from the other 4 folds only:
      tumour profile = mean of the training cancer cells in the top half by signal
      cut-off       = 99th (or 95th) percentile of the training normal cells' scores, and at least 0.2
  the fold-k cells are scored against that profile and called with that cut-off  -> one out-of-fold call per cell
  pooled: each cell averaged with 9 random cells of the same type from its own fold before scoring
Precision is computed for each patient's real mix of cancer vs immune/stromal cells (false-positive rate x all normals).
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
K = 5
CUTS = (0.95, 0.99)
GS = pd.read_csv(f"{xc.OUT}/gene_set_used.csv"); GS["chrom"] = GS.chrom.astype(str)


def profiles(Xc, ref, chrom):
    tot = np.asarray(Xc.sum(1)).ravel(); med = np.median(tot[tot > 0])
    L = np.log1p(sp.diags(med / np.maximum(tot, 1)) @ Xc).toarray().astype(np.float32)
    Z = np.clip(L - L[ref].mean(0), -3, 3)
    S = xc.smooth_chrom(Z, chrom, xc.WINDOW); S -= np.median(S, axis=1, keepdims=True)
    mu, sd = S[ref].mean(0), S[ref].std(0) + 1e-6
    S = S - mu; S[np.abs(S) < 1.5 * sd] = 0
    return S


def pool(S, groups, rng, k=10):
    out = S.copy()
    for gname in sorted(set(groups) - {""}):
        ii = np.where(groups == gname)[0]
        for j in ii:
            nb = rng.choice(ii[ii != j], min(k - 1, len(ii) - 1), replace=False) if len(ii) > 1 else np.array([], int)
            out[j] = S[np.r_[j, nb]].mean(0)
    return out


cells, counts = [], []
for p in PATIENTS:
    meta = pd.read_parquet(f"{CK}/{p}/meta.parquet")
    pat = (meta.donor != "HBCA").values; n = int(pat.sum())
    m = meta[pat].reset_index(drop=True)
    role = m.role.values; ctype = m.cell_type.values
    rng = np.random.default_rng(int(p[1:]) * 1000 + 5)
    is_c = role == "tumor"; is_n = role == "tme_heldout"; ev = is_c | is_n
    fold = np.full(n, -1)
    for cls in (is_c, is_n):                                   # stratified folds
        ii = rng.permutation(np.where(cls)[0]); fold[ii] = np.arange(len(ii)) % K
    n_norm_all = int(np.isin(role, ["tme_heldout", "tme_baseline"]).sum())
    groups = np.array([f"{'C' if c else 'N'}{f}_{t}" if f >= 0 else "" for c, f, t in zip(is_c, fold, ctype)], dtype=object)
    for data in ("panel", "xenium"):
        d = f"{CK}/{p}/{data}"
        M = scipy.io.mmread(f"{d}/counts.mtx").T.tocsr()[:n]
        gi = {s: i for i, s in enumerate(l.strip() for l in open(f"{d}/genes.txt"))}
        g = GS[GS.gene.astype(str).isin(gi)].reset_index(drop=True)
        S = profiles(M[:, [gi[s] for s in g.gene.astype(str)]].tocsr().astype(np.float32), role == "tme_baseline", g.chrom.values)
        sig = (S ** 2).mean(1)
        for pooled in (False, True):
            Su = pool(S, groups, np.random.default_rng(int(p[1:]) + 11)) if pooled else S
            for k in range(K):
                tr_c = np.where(is_c & (fold != k))[0]; tr_n = np.where(is_n & (fold != k))[0]
                te = np.where(ev & (fold == k))[0]
                cons = S[tr_c[sig[tr_c] >= np.quantile(sig[tr_c], 0.5)]].mean(0)
                s_tr = xc.scores(Su[tr_n], cons)[1]; s_te = xc.scores(Su[te], cons)[1]
                for q in CUTS:
                    cut = max(float(np.quantile(s_tr, q)), 0.2)
                    call = s_te > cut
                    tc = is_c[te]
                    fpr = float(call[~tc].mean()) if (~tc).any() else 0.0
                    counts.append(dict(patient=p, data=data, pooled_10=pooled, cutoff=f"{int(q*100)}th", fold=k,
                                       tp=int(call[tc].sum()), fn=int((~call[tc]).sum()), n_norm_test=int((~tc).sum()),
                                       fp_test=int(call[~tc].sum()),
                                       fp=fpr * n_norm_all / K, tn=(1 - fpr) * n_norm_all / K))
                    if q == 0.99:
                        cells.append(pd.DataFrame(dict(patient=p, data=data, pooled_10=pooled, fold=k,
                                                       cell_class=np.where(tc, "cancer", "normal"),
                                                       cell_type=ctype[te], cell_state=m.cell_state.values[te],
                                                       score=s_te.astype(np.float32), cutoff=np.float32(cut), call=call)))
    print(p, "done", flush=True)

c = pd.DataFrame(counts); c.to_csv(f"{OUT}/cv_counts_per_patient_fold.csv", index=False)
pd.concat(cells, ignore_index=True).to_parquet(f"{OUT}/cv_cells_out_of_fold.parquet")


def metrics(df):
    tp, fn, fp, tn = df.tp.sum(), df.fn.sum(), df.fp.sum(), df.tn.sum()
    rec = tp / (tp + fn); spec = tn / (tn + fp)
    return pd.Series(dict(precision=tp / (tp + fp), recall=rec, specificity=spec,
                          accuracy=(tp + tn) / (tp + fn + fp + tn), balanced_accuracy=(rec + spec) / 2))


keys = ["data", "pooled_10", "cutoff"]
overall = c.groupby(keys).apply(metrics).reset_index()
per_fold = c.groupby(keys + ["fold"]).apply(metrics).reset_index()
spread = per_fold.groupby(keys)[["precision", "recall", "balanced_accuracy"]].agg(["min", "max"]).round(3)
spread.columns = [f"{a}_{b}_over_folds" for a, b in spread.columns]
overall = overall.merge(spread.reset_index(), on=keys)
per_patient = c.groupby(keys + ["patient"]).apply(metrics).reset_index()
overall.round(4).to_csv(f"{OUT}/cv_metrics.csv", index=False)
per_fold.round(4).to_csv(f"{OUT}/cv_metrics_per_fold.csv", index=False)
per_patient.round(4).to_csv(f"{OUT}/cv_metrics_per_patient.csv", index=False)
pd.set_option("display.width", 250)
print(overall.round(3).to_string(index=False))

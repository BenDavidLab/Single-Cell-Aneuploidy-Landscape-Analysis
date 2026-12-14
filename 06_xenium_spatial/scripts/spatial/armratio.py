"""Depth-robust regional copy-number amount for groups of cancer cells (count-based, linear in counts).

For a pool of cells, for each chromosome arm a:
    r_a = (pooled counts on arm a) / (pooled total counts x arm share in this slide's average cancer cell) - 1
amp  = projection of r onto the tumour's clonal arm profile c   (sum_a r_a c_a / sum_a c_a^2)
       > 0: the region carries MORE of the clonal copy-number changes than the slide's average cancer cell; < 0: less.
E[r_a] does not depend on depth (pooled counts are unbiased; no log, no thresholding), so depth adds noise, not bias.
Genes expressed in macrophages at >= 0.5x the cancer-cell level are dropped to limit spill-over from neighbouring macrophages.
"""
import numpy as np, scipy.sparse as sp

CHROMS = [str(i) for i in range(1, 23)] + ["X"]


def arm_of_genes(g, CEN, min_genes=8):
    arm = np.full(len(g), "", object)
    for c in CHROMS:
        for a, m in (("p", g.start.values < CEN[c] * 1e6), ("q", g.start.values >= CEN[c] * 1e6)):
            j = np.where((g.chrom.astype(str).values == c) & m)[0]
            if len(j) >= min_genes: arm[j] = f"{c}{a}"
    return arm


def mac_gene_mask(X, is_tum, is_mac, thr=0.5):
    """True for genes to KEEP: mean normalised expression in macrophages < thr x that in cancer cells."""
    if is_mac.sum() < 10: return np.ones(X.shape[1], bool)     # no macrophages to estimate from: keep all genes
    tot = np.asarray(X.sum(1)).ravel()
    N = sp.diags(1 / np.maximum(tot, 1)) @ X
    mt = np.asarray(N[is_tum].mean(0)).ravel(); mm = np.asarray(N[is_mac].mean(0)).ravel()
    return mm < thr * np.maximum(mt, 1e-9)


def pool_matrix(I, n):
    """I: pools x k member indices -> sparse pools x n."""
    r = np.repeat(np.arange(I.shape[0]), I.shape[1])
    return sp.csr_matrix((np.ones(I.size), (r, I.ravel())), shape=(I.shape[0], n))


def arm_ratio(X, arm, keep, tum_idx, I, c_by_arm):
    """X cells x genes counts; arm per gene; keep gene mask; tum_idx: rows of the slide's cancer cells (baseline);
    I pools x k (row indices into X); c_by_arm: dict arm -> clonal value.  Returns amp, pooled total counts."""
    arms = [a for a in dict.fromkeys(arm[keep]) if a and a in c_by_arm]
    G = np.zeros((X.shape[1], len(arms)))
    for j, a in enumerate(arms): G[(arm == a) & keep, j] = 1
    base = np.asarray(X[tum_idx].sum(0)).ravel() @ G           # baseline counts per arm (all cancer cells)
    share = base / base.sum()
    PC = pool_matrix(I, X.shape[0]) @ X                         # pooled counts per gene
    obs = np.asarray(PC @ G)                                    # pools x arms
    tot = obs.sum(1)
    r = obs / np.maximum(tot[:, None] * share[None], 1e-9) - 1
    c = np.array([c_by_arm[a] for a in arms]); c = c - c.mean()
    amp = r @ c / (c @ c)
    return amp, tot

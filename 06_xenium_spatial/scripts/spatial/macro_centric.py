"""The opposite direction: seen from the macrophage, are the cancer cells next to it more aneuploid than the cancer cells
next to other immune/stromal cells at the same spot?

Per slide:
  aneuploidy of each cancer cell = amp (armratio.py) of its 30-cell neighbourhood, as within-slide percentile (0-100)
      main   : genes expressed in macrophages dropped
      strict : genes higher in cancer cells than in every non-tumour type; pools from interior cancer cells only
  for every non-tumour cell within 50 um of a cancer cell:
      A = mean percentile of the cancer cells within 50 um   (check: percentile of the single nearest cancer cell)
  OLS  A ~ is_<type> + covariates, type vs all other non-tumour cells (for macrophage states: vs non-macrophage cells)
      covariates: distance to nearest cancer cell (0-10, 10-20, 20-30, 30-50 um), log cancer cells and log all cells within
      50 um, the paper's niche, mean log interface distance and mean depth percentile (counts of the version's own pools) of those cancer
      cells
  coefficient = difference in percentile points.  Across slides: median, slides > 0, signed-rank test.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
sys.path.insert(0, ".../projects/breast_sc_models/navin_mac_cna")
import spatial_test as stt
from spatial_test import xc, ar, XC, SCONS, XCONS, dummies

OUT = stt.OUT
R = 50.0
TYPES = ["Mac", "OtherMye", "T", "B", "Fibro", "Endo", "Peri"]


def amps(s):
    m = pd.read_parquet(f"{XC}/x_{s}_meta.parquet"); xy = pd.read_parquet(f"{XC}/x_{s}_xy.parquet")
    lab = m.cell_type.notna().values
    g = pd.read_csv(f"{xc.OUT}/gene_set_used.csv")
    fi = {x: i for i, x in enumerate(xc.slide_feats(s))}
    X = sp.load_npz(f"{XC}/x_{s}_X.npz")[:, [fi[x] for x in g.gene]].tocsr()[lab]
    m = m[lab].reset_index(drop=True); P = xy.values[lab].astype(float)
    ct, st = m.cell_type.astype(str).values, m.cell_state.astype(str).values
    tum = ct == "Tumor"; T = np.where(tum)[0]; non = ~tum
    mac = np.char.startswith(st.astype(str), "mac-")
    arm = ar.arm_of_genes(g, xc.CEN); c = SCONS.get(s, XCONS[s])
    Pt = P[T]
    keep = ar.mac_gene_mask(X, tum, mac) & (arm != "")
    a_main, tot = ar.arm_ratio(X, arm, keep, T, T[cKDTree(Pt).query(Pt, k=30)[1]], c)
    keep_s = arm != ""
    for t_ in ("Mye", "T", "B", "Fibro", "Endo", "Peri"):
        keep_s &= ar.mac_gene_mask(X, tum, ct == t_, thr=1.0)
    d_non = cKDTree(P[non]).query(Pt)[0]; inner = d_non > stt.R_CLEAN
    Ti = T[inner]
    if inner.sum() > 1000:
        a_strict, tot_s = ar.arm_ratio(X, arm, keep_s, T, Ti[cKDTree(P[Ti]).query(Pt, k=30)[1]], c)
    else:
        a_strict = tot_s = np.full(len(T), np.nan)
    pct = lambda v: 100 * (stats.rankdata(v) - 0.5) / len(v)
    cells = pd.DataFrame(dict(cellname=m.cellname.values[T], amp_main=a_main, amp_strict=a_strict, pool_counts=tot, pool_counts_strict=tot_s,
                              pct_main=pct(a_main), pct_strict=pct(a_strict) if np.isfinite(a_strict).all() else np.nan,
                              d_interface=d_non))
    os.makedirs(f"{OUT}/per_cell_amp", exist_ok=True)
    cells.to_parquet(f"{OUT}/per_cell_amp/{s}.parquet", index=False)
    return m, P, ct, st, tum, mac, cells


def ols_coef(y, x, C):
    Z = np.column_stack([np.ones(len(y)), x, C]); keep = Z.std(0) > 0; keep[:2] = True
    b = np.linalg.lstsq(Z[:, keep], y, rcond=None)[0]
    return float(b[1])


def slide(s):
    m, P, ct, st, tum, mac, cells = amps(s)
    T = np.where(tum)[0]; Pt = P[T]
    group = np.where(mac, "Mac", np.where(ct == "Mye", "OtherMye", ct))
    dT, nnT = cKDTree(Pt).query(P)
    U = np.where(~tum & (dT <= R))[0]                                   # non-tumour cells next to cancer
    nb = cKDTree(Pt).query_ball_point(P[U], R)
    n_c = np.array([len(v) for v in nb]); n_all = cKDTree(P).query_ball_point(P[U], R, return_length=True)
    li = np.log1p(cells.d_interface.values)
    mean_over = lambda v: np.array([v[i].mean() for i in nb])
    cov = np.column_stack([dummies(np.digitize(dT[U], [10, 20, 30]), prefix="dist"), dummies(m.Niche.values[U], prefix="niche"),
                           np.log(n_c), np.log(n_all), mean_over(li)])
    gU, sU = group[U], st[U]
    rows = []
    for ver in ("main", "strict"):
        p = cells[f"pct_{ver}"].values
        if not np.isfinite(p).all(): continue
        tot = cells["pool_counts" if ver == "main" else "pool_counts_strict"].values          # each version's own pools
        cov_v = np.column_stack([cov, mean_over(100 * (stats.rankdata(tot) - 0.5) / len(tot))])
        for outc, A in (("mean50", mean_over(p)), ("nearest", p[nnT[U]])):
            r = dict(slide=s, version=ver, outcome=outc, n_adjacent=len(U), n_mac_adjacent=int((gU == "Mac").sum()))
            for t in TYPES:
                if (gU == t).sum() >= 30:
                    r[f"{t}"] = ols_coef(A, (gU == t).astype(float), cov_v)
            nonmac = gU != "Mac"
            for ms in stt.MAC_STATES if hasattr(stt, "MAC_STATES") else []:
                sel = nonmac | (sU == ms)
                if (sU[sel] == ms).sum() >= 30:
                    r[ms] = ols_coef(A[sel], (sU[sel] == ms).astype(float), cov_v[sel])
            r["mac_top_quarter_frac"] = float((A[gU == "Mac"] > np.quantile(A, 0.75)).mean()) if (gU == "Mac").any() else np.nan
            rows.append(r)
    print(s, len(U), flush=True)
    return rows


MAC_STATES = ["mac-M1-CCL", "mac-lip-C1Q", "mac-M2-CXCL", "mac-angio", "mac-IFN", "mac-ECM", "mac-lip-CD36"]
stt.MAC_STATES = MAC_STATES

if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
        df = pd.DataFrame([r for rr in ex.map(slide, sorted(XCONS)) for r in rr])
    df.to_csv(f"{OUT}/macro_centric_per_slide.csv", index=False)
    dep = pd.read_csv(".../projects/breast_sc_models/navin_scrna_downsample/xenium_depth_all_slides.csv")
    df = df.merge(dep[["slide", "median_transcripts_per_cancer_cell"]], on="slide")
    res = []
    for sub, sel in (("all", df.slide.notna()), ("deep", df.median_transcripts_per_cancer_cell >= 340)):
        for (ver, outc), d in df[sel].groupby(["version", "outcome"]):
            for col in TYPES + MAC_STATES + ["mac_top_quarter_frac"]:
                v = d[col].dropna() if col in d else pd.Series(dtype=float)
                if len(v) < 6: continue
                ref = 0.25 if col == "mac_top_quarter_frac" else 0
                res.append(dict(slides=sub, version=ver, outcome=outc, cells=col, n_slides=len(v), median=v.median(),
                                slides_above=int((v > ref).sum()), p_signed_rank=stats.wilcoxon(v - ref)[1]))
    S = pd.DataFrame(res); S.to_csv(f"{OUT}/macro_centric_summary.csv", index=False)
    pd.set_option("display.width", 220)
    print(S[S.outcome == "mean50"].round(3).to_string(index=False))
    print(S[(S.outcome == "nearest") & S.cells.isin(TYPES)].round(3).to_string(index=False))

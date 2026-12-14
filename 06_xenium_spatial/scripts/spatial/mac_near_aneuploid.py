"""Are macrophages enriched near highly aneuploid tumour cells?  Navin TNBC Xenium 5K slides (44 patients).

Two tests.
 A. Between patients: patient tumour aneuploidy vs macrophage enrichment next to tumour cells on that patient's slide.
    Aneuploidy = RMS of the tumour consensus chromosome-arm CNA profile.
      - from full-depth scRNA (33 patients; reliable)          -> primary
      - from the Xenium slide itself (44 patients; depth-sensitive) -> secondary
    Macrophage metrics per slide (non-tumour cells only; 'near' = nearest tumour cell <= 30 um, 'far' = > 100 um):
      share_near   = macrophages / non-tumour cells near tumour
      per100_tumour= macrophages near tumour per 100 tumour cells
      log2OR       = log2 odds of a non-tumour cell being a macrophage near vs far from tumour
 B. Within each slide: tumour regions (10 nearest tumour cells pooled) with stronger copy-number signal vs the number of
    macrophages within 50 um.  Per-slide partial Spearman (rank residuals after covariates), then signed-rank across slides.
      covariates: regional log depth (mean log1p transcripts of the same 10 cells) + all cells within 50 um   [M1]
                  + non-tumour cells within 50 um (composition: macrophages vs other TME cells)              [M2]
      interior:   tumour cells with no non-tumour cell within 15 um; macrophages counted 15-50 um (less spill-over) [M3]
    Fibroblasts and T cells are run the same way as comparisons.
Inputs are read only: Xenium cache (/lscratch/<job>/cna/cache) and ../navin_xenium_cna/{per_cell,cna_summary.json}.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy import stats

JOB = os.environ.get("SLURM_JOB_ID", "38018755")
XC = f"/lscratch/{JOB}/cna/cache"
CNA = ".../projects/breast_sc_models/navin_xenium_cna"
OUT = ".../projects/breast_sc_models/navin_mac_cna"
NEAR, FAR, R, R_IN, KNN = 30.0, 100.0, 50.0, 15.0, 10
COMP = {"Mac": None, "Fibro": "Fibro", "T": "T", "B": "B", "Endo": "Endo"}
MAC_STATES = ["mac-M1-CCL", "mac-lip-C1Q", "mac-M2-CXCL", "mac-angio", "mac-IFN", "mac-ECM", "mac-lip-CD36"]

SUMM = json.load(open(f"{CNA}/cna_summary.json"))
XCONS = {r["slide"]: r["consensus_arms"] for r in SUMM["xenium"]}
SCONS = {d: v["consensus_arms"] for d, v in SUMM["scrna"].items()}


def rms(d): v = np.array(list(d.values()), float); return float(np.sqrt((v ** 2).mean()))


def prank(y, x, C, D=None):
    """partial Spearman of y and x given covariates C (ranked) and dummy matrix D (rank-transform, OLS residuals)."""
    r = lambda v: stats.rankdata(v)
    Z = np.column_stack([np.ones(len(y))] + [r(c) for c in C.T] + ([] if D is None else [D]))
    ry, rx = r(y), r(x)
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]; ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    return float(np.corrcoef(ey, ex)[0, 1])


def slide(s):
    m = pd.read_parquet(f"{XC}/x_{s}_meta.parquet"); xy = pd.read_parquet(f"{XC}/x_{s}_xy.parquet")
    assert (xy.index.values == m.cellname.values).all()
    keep = m.cell_type.notna().values
    m, P = m[keep].reset_index(drop=True), xy.values[keep].astype(float)
    ct, st = m.cell_type.astype(str).values, m.cell_state.astype(str).values
    tum = ct == "Tumor"; non = ~tum
    is_ = {k: (np.char.startswith(st.astype(str), "mac-") if v is None else ct == v) for k, v in COMP.items()}
    for ms in MAC_STATES: is_[ms] = st == ms
    d_t = np.full(len(m), np.inf); d_t[non] = cKDTree(P[tum]).query(P[non])[0]
    near, far = non & (d_t <= NEAR), non & (d_t > FAR)
    row = dict(slide=s, n_cells=len(m), n_tumour=int(tum.sum()), n_near=int(near.sum()), n_far=int(far.sum()),
               aneup_xenium=rms(XCONS[s]), aneup_scrna=rms(SCONS[s]) if s in SCONS else np.nan)
    for k, v in is_.items():
        a, b = (v & near).sum(), (v & far).sum()
        row[f"{k}_share_all"] = v[non].mean()
        row[f"{k}_share_near"] = a / max(near.sum(), 1)
        row[f"{k}_per100_tumour"] = 100 * a / tum.sum()
        row[f"{k}_log2OR"] = np.log2(((a + .5) / (near.sum() - a + .5)) / ((b + .5) / (far.sum() - b + .5)))

    # ---- within slide (tumour cells with per-cell CNA output)
    pc = pd.read_parquet(f"{CNA}/per_cell/{s}.parquet"); pc = pc[pc.role == "tumor"]
    idx = pd.Series(np.arange(len(m)), index=m.cellname.values)[pc.cellname.values].values
    arms = [c for c in pc.columns if c.startswith("arm_")]
    A = pc[arms].values.astype(float)                          # 10-NN pooled arm profile per tumour cell
    c = np.array([XCONS[s][a[4:]] for a in arms])
    amp = A @ c / (c @ c)                                       # how strongly the region carries the slide's clonal CNAs
    arms_rms = np.sqrt((A ** 2).mean(1))                        # any arm-level CNA signal
    Pt = P[idx]
    _, I = cKDTree(Pt).query(Pt, k=min(KNN, len(Pt)))
    depth = np.log1p(pc.n_counts.values.astype(float))[I].mean(1)
    qb = np.unique(np.quantile(depth, np.linspace(0, 1, 21)[1:-1]))
    Dd = np.eye(len(qb) + 1)[np.searchsorted(qb, depth)][:, 1:]  # 20 depth-bin dummies: flexible depth control
    trees = {k: cKDTree(P[v]) if v.sum() else None for k, v in is_.items() if k in COMP}
    cnt = lambda tree, r: tree.query_ball_point(Pt, r, return_length=True) if tree is not None else np.zeros(len(Pt))
    allT, nonT = cKDTree(P), cKDTree(P[non])
    all50, non50, non15 = cnt(allT, R), cnt(nonT, R), cnt(nonT, R_IN)
    interior = non15 == 0
    row.update(n_tumour_scored=len(pc), frac_interior=float(interior.mean()),
               rho_amp_depth=float(stats.spearmanr(amp, depth)[0]), rho_rms_depth=float(stats.spearmanr(arms_rms, depth)[0]))
    for k, tree in trees.items():
        y50 = cnt(tree, R); y15 = cnt(tree, R_IN)
        for xn, x in (("amp", amp), ("rms", arms_rms)):
            row[f"w_{k}_{xn}_M1"] = prank(y50, x, np.column_stack([depth, all50]), Dd)
            row[f"w_{k}_{xn}_M2"] = prank(y50, x, np.column_stack([depth, all50, non50]), Dd)
            ii = interior
            row[f"w_{k}_{xn}_M3"] = prank((y50 - y15)[ii], x[ii], np.column_stack([depth[ii], all50[ii]]), Dd[ii]) \
                if ii.sum() > 200 and (y50 - y15)[ii].std() > 0 else np.nan
    print(s, len(pc), flush=True)
    return row


if __name__ == "__main__":
    slides = sorted(r["slide"] for r in SUMM["xenium"])
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
        rows = list(ex.map(slide, slides))
    df = pd.DataFrame(rows)
    dep = pd.read_csv(".../projects/breast_sc_models/navin_scrna_downsample/xenium_depth_all_slides.csv")
    df = df.merge(dep[["slide", "median_transcripts_per_cancer_cell"]], on="slide")
    df.to_csv(f"{OUT}/per_slide.csv", index=False)

    # ---- A. between patients
    res = []
    for an in ("aneup_scrna", "aneup_xenium"):
        for k in list(COMP) + MAC_STATES:
            for met in ("share_near", "per100_tumour", "log2OR", "share_all"):
                d = df[[an, f"{k}_{met}"]].dropna()
                r, p = stats.spearmanr(d[an], d[f"{k}_{met}"])
                res.append(dict(aneuploidy=an, cells=k, metric=met, n=len(d), spearman=r, p=p))
    A = pd.DataFrame(res)
    from statsmodels.stats.multitest import multipletests
    A["fdr"] = np.nan
    for an, g in A.groupby("aneuploidy"):
        A.loc[g.index, "fdr"] = multipletests(g.p, method="fdr_bh")[1]
    A.to_csv(f"{OUT}/between_patients.csv", index=False)

    # ---- B. within slides
    res = []
    for sub, keep in (("all", np.ones(len(df), bool)), ("depth_clean", (df.rho_amp_depth.abs() < 0.2).values)):
        for col in [c for c in df.columns if c.startswith("w_")]:
            v = df.loc[keep, col].dropna()
            _, k, xn, mod = col.split("_")
            res.append(dict(slides=sub, cells=k, aneuploidy=xn, model=mod, n_slides=len(v), median_rho=v.median(),
                            slides_positive=int((v > 0).sum()), p_signed_rank=stats.wilcoxon(v)[1] if len(v) > 5 else np.nan))
    B = pd.DataFrame(res); B.to_csv(f"{OUT}/within_slides.csv", index=False)

    pd.set_option("display.width", 200)
    print("\ncheck: aneuploidy scRNA vs Xenium", stats.spearmanr(df.aneup_scrna, df.aneup_xenium, nan_policy="omit"),
          "\n       Xenium aneuploidy vs depth", stats.spearmanr(df.aneup_xenium, df.median_transcripts_per_cancer_cell),
          "\n       scRNA aneuploidy vs depth", stats.spearmanr(df.aneup_scrna, df.median_transcripts_per_cancer_cell, nan_policy="omit"))
    print("\nA. between patients (Mac, T, Fibro)\n", A[A.cells.isin(["Mac", "T", "Fibro"])].round(3).to_string(index=False))
    print("\nA. macrophage states, scRNA aneuploidy, share_near\n",
          A[(A.aneuploidy == "aneup_scrna") & A.cells.isin(MAC_STATES) & (A.metric == "share_near")].round(3).to_string(index=False))
    print("\nB. within slides\n", B.round(3).to_string(index=False))
    print("\ndepth confound within slides: median rho(amp,depth)", df.rho_amp_depth.median().round(2),
          " median rho(rms,depth)", df.rho_rms_depth.median().round(2))

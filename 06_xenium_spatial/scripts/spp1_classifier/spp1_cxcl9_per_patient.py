"""Notebook 6 (new): SPP1+ / SPP1- macrophages (L2 classifier of notebook 5, Bill et al.'s label) and CXCL9+ macrophages with
the four measures of notebook 3 (A share change, B share-model rate ratio, C raw percentile difference, D adjusted percentile
difference vs the non-macrophage non-tumour cells), strict and main versions.
Classifier on Xenium: genes and coefficients in ../../data/tables/spp1_classifier_l2_genes.csv; per cell log1p(transcripts per 1,000)
z-scored over the slide's macrophages; score = Z @ coef. Among the slide's macrophages with >= 150 transcripts: top 19% of the
score = SPP1+, bottom 19% = SPP1-; macrophages with < 150 transcripts and the middle are in neither.
Among the same macrophages (>= 150 transcripts): CXCL9+ = at least one CXCL9 transcript, CXCL9- = none. CS-low = SPP1+ and CXCL9-; CS-high = CXCL9+ and not SPP1+.
Same code as ../cs_macrophages/cs_per_patient.py (itself the macrophage-states code) with these rows.
Writes ../../data/tables/spp1_cxcl9_macrophages_per_slide.csv and spp1_cxcl9_overlap_with_states_per_slide.csv.
Usage: python spp1_cxcl9_per_patient.py NWORKERS
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
SP = ".../projects/breast_sc_models/notebooks/scripts/spatial"
sys.path.insert(0, SP)
import slide_variants as sv                      # load(), covariates(): same cells/controls as the notebook-3 models
stt, mc, ar = sv.stt, sv.mc, sv.ar
HERE = os.path.dirname(os.path.abspath(__file__)); TB = os.path.normpath(f"{HERE}/../../data/tables")
PCELL = ".../projects/breast_sc_models/navin_mac_cna/per_cell_amp"
R = 50.0
STATES = ["mac-angio", "mac-lip-C1Q", "mac-M2-CXCL", "mac-M1-CCL", "mac-IFN", "mac-ECM", "mac-lip-CD36"]
L2M = pd.read_csv(f"{TB}/spp1_classifier_l2_genes.csv")
MIN_TX, SHARE = 150, 0.19
ROWS = ["All macrophages", "SPP1+", "SPP1-", "rest (not SPP1+)", "CXCL9+", "CXCL9-", "CS-low", "CS-high", "rest (not CS-low)"]


def slide(s):
    D = sv.load(s); V = sv.covariates(D)
    P, T, st, mac, non, ct, X, arm = D["P"], D["T"], D["st"], D["mac"], D["non"], D["ct"], D["X"], D["arm"]
    Pt = P[T]
    pc = pd.read_parquet(f"{PCELL}/{s}.parquet")
    assert (pc.cellname.values == D["m"].cellname.values[T]).all()
    c = stt.SCONS.get(s, stt.XCONS[s])
    # strict exposure exactly as spatial_test MODE=strict (needed for its pool depth); check vs the per-cell table
    keep_s = arm != ""
    for t_ in ("Mye", "T", "B", "Fibro", "Endo", "Peri"):
        keep_s &= ar.mac_gene_mask(X, D["tum"], ct == t_, thr=1.0)
    inner = cKDTree(P[non]).query(Pt)[0] > stt.R_CLEAN
    Ti = T[inner]
    amp_s, tot_s = ar.arm_ratio(X, arm, keep_s, T, Ti[cKDTree(P[Ti]).query(Pt, k=30)[1]], c)
    pct = lambda v: 100 * (stats.rankdata(v) - 0.5) / len(v)
    chk_s = float(np.nanmax(np.abs(pct(amp_s) - pc.pct_strict.values)))
    amp_m, tot_m = sv.exposure(D, c)
    chk_m = float(np.nanmax(np.abs(pct(amp_m) - pc.pct_main.values)))
    print(s, 'max |pct diff| main', round(chk_m, 4), 'strict', round(chk_s, 4), 'interior', int(inner.sum()), flush=True)
    vers = {"main": (pc.pct_main.values, tot_m), "strict": (pc.pct_strict.values, tot_s)}

    import scipy.sparse as sp
    fi = {x: i for i, x in enumerate(sv.xc.slide_feats(s))}
    lab = pd.read_parquet(f"{stt.XC}/x_{s}_meta.parquet").cell_type.notna().values
    genes = ["CXCL9"] + list(L2M.gene)
    G = sp.load_npz(f"{stt.XC}/x_{s}_X.npz")[:, [fi[x] for x in genes]].tocsr()[lab].toarray()
    Xm = np.log1p(G[:, 1:] * 1e3 / D["ntx"][:, None])
    mu, sd = Xm[mac].mean(0), Xm[mac].std(0) + 1e-6; Zx = ((Xm - mu) / sd).astype(np.float32)
    sc_ = Zx @ L2M.coef.values
    kp = mac & (D["ntx"] >= MIN_TX); v = sc_[kp]
    hi = kp & (sc_ >= np.quantile(v, 1 - SHARE)); lo = kp & (sc_ <= np.quantile(v, SHARE))
    cx = kp & (G[:, 0] > 0); cx0 = kp & (G[:, 0] == 0)
    rowmask = {"All macrophages": mac, "SPP1+": hi, "SPP1-": lo, "rest (not SPP1+)": mac & ~hi, "CXCL9+": cx,
               "CXCL9-": cx0, "CS-low": hi & ~cx, "CS-high": cx & ~hi, "rest (not CS-low)": mac & ~(hi & ~cx)}
    ov = [dict(slide=s, group=r, state=x, n=int((rowmask[r] & (st == x)).sum())) for r in ROWS[1:] for x in STATES]
    ov = pd.DataFrame(ov)
    tree_non = cKDTree(P[non])
    nn = tree_non.query_ball_point(Pt, R, return_length=True)                      # non-tumour cells within 50 um
    cnt = {r: (cKDTree(P[m]).query_ball_point(Pt, R, return_length=True) if m.any() else np.zeros(len(T), int))
           for r, m in rowmask.items()}
    # macrophage-side cells (macro_centric / nearby_percentile: non-tumour cells with a cancer cell within 50 um)
    treeT = cKDTree(Pt)
    dT = treeT.query(P)[0]
    U = np.where(~D["tum"] & (dT <= R))[0]
    nb = treeT.query_ball_point(P[U], R)
    gU, sU = mac[U], st[U]
    li = np.log1p(pc.d_interface.values)
    mean_over = lambda v: np.array([v[i].mean() for i in nb])
    cov = np.column_stack([stt.dummies(np.digitize(dT[U], [10, 20, 30]), prefix="dist"),
                           stt.dummies(D["m"].Niche.values[U], prefix="niche"),
                           np.log([len(i) for i in nb]), np.log(cKDTree(P).query_ball_point(P[U], R, return_length=True)),
                           mean_over(li)])
    n_mac_slide = int(mac.sum())
    out = []
    for ver, (p, tot) in vers.items():
        if not np.isfinite(p).all(): continue
        q = pd.qcut(stats.rankdata(p), 4, labels=False)
        dq = pd.qcut(stats.rankdata(tot), 5, labels=False)
        C2 = np.column_stack([V["Dcat"], stt.dummies(dq, prefix="dep"), np.log1p(V["dens"]), np.log1p(V["non50"])])
        A_ = mean_over(p)
        cov_v = np.column_stack([cov, mean_over(100 * (stats.rankdata(tot) - 0.5) / len(tot))])      # depth of this version's own pools
        for r, m in rowmask.items():
            y = cnt[r]
            sh = [100 * y[q == k].sum() / nn[q == k].sum() for k in range(4)]
            k_ = m[U]                                      # the row's adjacent cells
            sel = ~gU | k_                                 # row vs non-macrophage non-tumour cells
            out.append(dict(slide=s, version=ver, row=r, n_row_cells=int(m.sum()), n_row_adjacent=int(k_.sum()),
                            pct_of_macrophages=100 * m.sum() / n_mac_slide,
                            A=sh[3] - sh[0], share_Q1=sh[0], share_Q4=sh[3], y_sum=int(y.sum()),
                            B=stt.glm_rr(y, q, C2) if y.sum() > 0 else np.nan,
                            C=A_[k_].mean() - A_[~gU].mean() if k_.any() else np.nan,
                            D=mc.ols_coef(A_[sel], k_[sel].astype(float), cov_v[sel]) if k_.any() else np.nan))
    print(s, flush=True)
    return out, ov


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = list(ex.map(slide, sorted(stt.XCONS)))
    pd.DataFrame([r for rr, _ in res for r in rr]).to_csv(f"{TB}/spp1_cxcl9_macrophages_per_slide.csv", index=False)
    pd.concat([o for _, o in res]).to_csv(f"{TB}/spp1_cxcl9_overlap_with_states_per_slide.csv", index=False)
    print("written")

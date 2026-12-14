"""Macrophage states (notebook 4): notebook 3's four measures for all macrophages, each of Yan et al.'s seven states and
the TAM/M2-like group (all states but mac-M1-CCL), main and strict versions, per slide (= patient).
  A  change in share: the row's cells within 50 um of a quarter's cancer cells, as % of all non-tumour cells within 50 um
     of them; most minus least aneuploid quarter (as neighbours_by_quarter.py)
  B  rate ratio, most vs least aneuploid quarter, from spatial_test.py's share model (controls C2), the row's count as outcome
  C  mean aneuploidy percentile of the cancer cells within 50 um, the row's cells minus the non-macrophage non-tumour cells
     (as nearby_percentile_by_type.py)
  D  macro_centric.py's model, the row's cells vs the non-macrophage non-tumour cells (as for the states in S3)
Quarters use the per-cell percentiles of macro_centric.py (main and strict); B's depth control uses each version's own pools,
as spatial_test.py does. n_row_adjacent = the row's cells with a cancer cell within 50 um (notebook 4 keeps a patient in a
row if >= 30). Writes ../../data/tables/macrophage_states_per_slide.csv.  Usage: python macrophage_states.py NWORKERS
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import slide_variants as sv                      # load(), covariates(): same cells/controls as the notebook-3 models
stt, mc, ar = sv.stt, sv.mc, sv.ar
PCELL = ".../projects/breast_sc_models/navin_mac_cna/per_cell_amp"
R = 50.0
STATES = ["mac-angio", "mac-lip-C1Q", "mac-M2-CXCL", "mac-M1-CCL", "mac-IFN", "mac-ECM", "mac-lip-CD36"]
TAM = ["mac-angio", "mac-lip-C1Q", "mac-lip-CD36", "mac-M2-CXCL", "mac-ECM", "mac-IFN"]
ROWS = {"All macrophages": None, **{s: [s] for s in STATES}, "TAM/M2-like": TAM}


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
    print(s, 'max |percentile diff| vs per-cell table: main', round(chk_m, 4), 'strict', round(chk_s, 4), 'interior', int(inner.sum()), flush=True)
    vers = {"main": (pc.pct_main.values, tot_m), "strict": (pc.pct_strict.values, tot_s)}

    rowmask = {r: (mac if v is None else np.isin(st, v)) for r, v in ROWS.items()}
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
    return out


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = [r for rr in ex.map(slide, sorted(stt.XCONS)) for r in rr]
    OUTF = os.path.normpath(f"{HERE}/../../data/tables/macrophage_states_per_slide.csv")
    pd.DataFrame(res).to_csv(OUTF, index=False)
    print("written", OUTF)

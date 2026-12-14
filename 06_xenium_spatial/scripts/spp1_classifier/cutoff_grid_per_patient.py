"""Cut-off grid for notebook 6 (new): the SPP1+ / SPP1- calls of the L2 classifier at top/bottom 10, 15, 19, 25 and 33% of a
slide's macrophages, with no transcript filter or >= 100, 150, 200 transcripts (rows "f<filter> q<share> SPP1+/-"); four measures,
main and strict versions. Run from the working folder (paths there); its output is ../../data/tables/spp1_cutoff_grid_per_slide.csv.
Exploratory (CS / CXCL9:SPP1 macrophages): same code as ../macrophage_states/states_per_patient.py with macrophage rows
defined by CXCL9 transcripts and an SPP1-like proxy score (SPP1 is not on the Xenium panel) instead of Yan's states.
Original docstring: the four notebook-3 numbers (A share change, B share-model rate ratio, C raw percentile difference,
D macro_centric adjusted difference) for all macrophages, each of Yan et al.'s 7 states and the pooled TAM/M2-like group,
main and strict versions. Reuses neighbours_by_quarter / spatial_test / nearby_percentile_by_type / macro_centric code
and definitions; writes only into this folder. Usage: python states_per_patient.py NWORKERS
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
SP = ".../projects/breast_sc_models/notebooks/scripts/spatial"
sys.path.insert(0, SP)
import slide_variants as sv                      # load(), covariates(): same cells/controls as the notebook-3 models
stt, mc, ar = sv.stt, sv.mc, sv.ar
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
PCELL = ".../projects/breast_sc_models/navin_mac_cna/per_cell_amp"
R = 50.0
STATES = ["mac-angio", "mac-lip-C1Q", "mac-M2-CXCL", "mac-M1-CCL", "mac-IFN", "mac-ECM", "mac-lip-CD36"]
PROXY = open(os.path.join(os.path.dirname(HERE), "spp1_proxy_genes.txt")).read().split()
import pickle
FM = pickle.load(open(os.path.join(HERE, "final_hgb.pkl"), "rb")); CMAP = pd.read_csv(os.path.join(HERE, "final_calibration_map.csv"))
L2M = pd.read_csv(os.path.join(HERE, "final_l2.csv"))
MODEL = pd.DataFrame({"gene": list(FM["genes"]) + list(L2M.gene)})
ROWS = ["All macrophages"] + [f"f{f_} q{q_} {g}" for f_ in (0, 100, 150, 200) for q_ in (10, 15, 19, 25, 33) for g in ("SPP1+", "SPP1-")]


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
    genes = ["CXCL9"] + PROXY + list(MODEL.gene)
    G = sp.load_npz(f"{stt.XC}/x_{s}_X.npz")[:, [fi[x] for x in genes]].tocsr()[lab].toarray()
    n9 = len(PROXY) + 1
    sc9 = G[:, 1:n9].sum(1) / D["ntx"]
    Xm = np.log1p(G[:, n9:] * 1e3 / D["ntx"][:, None])
    mu, sd = Xm[mac].mean(0), Xm[mac].std(0) + 1e-6; Zx = ((Xm - mu) / sd).astype(np.float32); nh = len(FM["genes"])
    scores = {"hgb": FM["model"].decision_function(Zx[:, :nh]), "l2": Zx[:, nh:] @ L2M.coef.values}
    rowmask = {"All macrophages": mac}; sc_ = scores["l2"]
    for f_ in (0, 100, 150, 200):
        kp = mac & (D["ntx"] >= f_); v = sc_[kp]
        for q_ in (10, 15, 19, 25, 33):
            rowmask[f"f{f_} q{q_} SPP1+"] = kp & (sc_ >= np.quantile(v, 1 - q_ / 100)); rowmask[f"f{f_} q{q_} SPP1-"] = kp & (sc_ <= np.quantile(v, q_ / 100))
    ov = [dict(slide=s, group=r, state=x, n=int((rowmask[r] & (st == x)).sum())) for r in ROWS[1:3] for x in STATES]
    pd.DataFrame(ov).to_csv(f"{HERE}/overlap/{s}.csv", index=False)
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
    os.makedirs(f"{HERE}/overlap", exist_ok=True); os.makedirs(f"{HERE}/xen_P", exist_ok=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = [r for rr in ex.map(slide, sorted(stt.XCONS)) for r in rr]
    pd.DataFrame(res).to_csv(f"{HERE}/bill_grid_per_patient_all.csv", index=False)
    pd.concat([pd.read_csv(f"{HERE}/overlap/{s}.csv") for s in sorted(stt.XCONS)]).to_csv(f"{HERE}/bill_grid_overlap_with_states_per_slide.csv", index=False)
    print("written")

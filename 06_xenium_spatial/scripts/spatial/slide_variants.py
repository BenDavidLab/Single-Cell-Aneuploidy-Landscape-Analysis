"""Real-slide variants (checks 1b, 2b cell level, 3). Writes only to this folder; reads the Xenium cache and the
existing code.  Main version only (genes expressed in macrophages at >= 0.5x the cancer level dropped, 30-cell pools).

Per slide, the exposure is armratio.arm_ratio exactly as in spatial_test.py (k30) and macro_centric.py (main); test 1 and
test 2 use the same covariates and models as those scripts (spatial_test.dummies / glm_rr, macro_centric.ols_coef):
  base        profile as in the notebooks (scRNA profile if the patient has one, else the slide's Xenium profile);
              test 1 with tertiles, quartiles (current) and quintiles (top vs bottom group); test 2
  xenprof     the 33 slides with an scRNA profile, rerun with the slide's own Xenium-only profile (cna_summary.json 'xenium',
              built by xenium_cna.infer_slide); test 1 quartiles, test 2; plus agreement with base
  percell/    per cancer cell: base percentile, interface distance, macrophages / T cells / non-tumour cells / other cancer
              cells within 50 um (for check 4)
  cellcut_N   pools built only from cancer cells with >= N transcripts (nCount_Xenium); every cancer cell still gets an
              exposure (its 30 nearest kept cancer cells), as the strict version does with interior cells; slide skipped if
              fewer than 1000 cancer cells are kept (same minimum as the strict version)
Usage: python slide_variants.py NWORKERS CUT1,CUT2,...
"""
import os, sys, warnings
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
B = ".../projects/breast_sc_models"
for d in ("navin_xenium_cna", "navin_mac_cna"):
    sys.path.insert(0, f"{B}/{d}")
import xenium_cna as xc, armratio as ar, spatial_test as stt, macro_centric as mc
import statsmodels.api as sm

HERE = os.path.dirname(os.path.abspath(__file__))
mc.OUT = HERE              # safeguard: nothing in this script calls macro_centric.amps, which writes per-cell tables
MIN_KEPT = 1000


def glm_top_vs_bottom(y, q, C, G):
    """Poisson GLM y ~ group dummies (2..G vs 1) + C; rate ratio of the top group vs the bottom group.
    For G = 4 this is spatial_test.glm_rr."""
    Q = np.column_stack([(q == k).astype(float) for k in range(1, G)])
    Xm = np.column_stack([np.ones(len(y)), Q, C])
    keep = Xm.std(0) > 0; keep[0] = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = sm.GLM(y, Xm[:, keep], family=sm.families.Poisson()).fit()
    names = np.array(["c"] + [f"Q{k + 1}" for k in range(1, G)] + [f"x{i}" for i in range(C.shape[1])])[keep]
    return float(np.exp(fit.params[list(names).index(f"Q{G}")])) if f"Q{G}" in names else np.nan


def load(s):
    """Same loading as spatial_test.slide / macro_centric.amps."""
    m = pd.read_parquet(f"{stt.XC}/x_{s}_meta.parquet"); xy = pd.read_parquet(f"{stt.XC}/x_{s}_xy.parquet")
    lab = m.cell_type.notna().values
    g = pd.read_csv(f"{xc.OUT}/gene_set_used.csv")
    fi = {x: i for i, x in enumerate(xc.slide_feats(s))}
    X = sp.load_npz(f"{stt.XC}/x_{s}_X.npz")[:, [fi[x] for x in g.gene]].tocsr()[lab]
    m = m[lab].reset_index(drop=True); P = xy.values[lab].astype(float)
    ct, st = m.cell_type.astype(str).values, m.cell_state.astype(str).values
    tum = ct == "Tumor"; T = np.where(tum)[0]; non = ~tum
    mac = np.char.startswith(st.astype(str), "mac-")
    arm = ar.arm_of_genes(g, xc.CEN)
    keep = ar.mac_gene_mask(X, tum, mac) & (arm != "")
    return dict(s=s, m=m, X=X, P=P, ct=ct, st=st, tum=tum, T=T, non=non, mac=mac, arm=arm, keep=keep,
                ntx=m.nCount_Xenium.values.astype(float))


def covariates(D):
    """Everything in both tests that does not depend on the exposure."""
    P, T, non, ct, st, m = D["P"], D["T"], D["non"], D["ct"], D["st"], D["m"]
    Pt = P[T]
    # test 1 (spatial_test.slide)
    d_int = cKDTree(P[non]).query(Pt)[0]
    intb = np.digitize(d_int, stt.INT_BINS[1:-1])
    dens = cKDTree(P).query_ball_point(Pt, stt.R_OUT, return_length=True) - 1
    non50 = cKDTree(P[non]).query_ball_point(Pt, stt.R_OUT, return_length=True)
    Dcat = np.column_stack([stt.dummies(intb, prefix="int"), stt.dummies(m.Niche.values[T], prefix="niche"),
                            stt.dummies(st[T], prefix="state")])
    is_ = {"Mac": D["mac"], "T": ct == "T"}
    counts = {k: cKDTree(P[v]).query_ball_point(Pt, stt.R_OUT, return_length=True) if v.sum() else np.zeros(len(T))
              for k, v in is_.items()}
    # test 2 (macro_centric.slide)
    group = np.where(D["mac"], "Mac", np.where(ct == "Mye", "OtherMye", ct))
    dT, _ = cKDTree(Pt).query(P)
    U = np.where(~D["tum"] & (dT <= mc.R))[0]
    nb = cKDTree(Pt).query_ball_point(P[U], mc.R)
    n_c = np.array([len(v) for v in nb]); n_all = cKDTree(P).query_ball_point(P[U], mc.R, return_length=True)
    rows = np.repeat(np.arange(len(U)), n_c); colsW = np.concatenate([np.asarray(v, int) for v in nb])
    W = sp.csr_matrix((1.0 / n_c[rows], (rows, colsW)), shape=(len(U), len(T)))   # mean over the cancer cells within 50 um
    li = np.log1p(d_int)                                                           # = macro_centric cells.d_interface
    cov2 = np.column_stack([stt.dummies(np.digitize(dT[U], [10, 20, 30]), prefix="dist"),
                            stt.dummies(m.Niche.values[U], prefix="niche"), np.log(n_c), np.log(n_all), W @ li])
    return dict(Dcat=Dcat, dens=dens, non50=non50, counts=counts, gU=group[U], W=W, cov2=cov2, d_int=d_int)


def exposure(D, c, members=None):
    T, P = D["T"], D["P"]; Pt = P[T]
    if members is None:
        I = T[cKDTree(Pt).query(Pt, k=30)[1]]
    else:
        Tm = T[members]; I = Tm[cKDTree(P[Tm]).query(Pt, k=30)[1]]
    return ar.arm_ratio(D["X"], D["arm"], D["keep"], T, I, c)


def tests(V, amp, tot, groups=(4,)):
    out = {}
    dq = pd.qcut(stats.rankdata(tot), 5, labels=False)
    C1 = np.column_stack([V["Dcat"], stt.dummies(dq, prefix="dep"), np.log1p(V["dens"])])
    C2 = np.column_stack([C1, np.log1p(V["non50"])])
    for G in groups:
        q = pd.qcut(stats.rankdata(amp), G, labels=False)
        for k, y in V["counts"].items():
            if y.sum() < 50: continue
            out[f"t1_{k}_g{G}"] = stt.glm_rr(y, q, C2) if G == 4 else glm_top_vs_bottom(y, q, C2, G)
    pct = 100 * (stats.rankdata(amp) - 0.5) / len(amp)
    dep_pct = 100 * (stats.rankdata(tot) - 0.5) / len(tot)
    A = V["W"] @ pct
    cov = np.column_stack([V["cov2"], V["W"] @ dep_pct])
    for t in ("Mac", "T"):
        if (V["gU"] == t).sum() >= 30:
            out[f"t2_{t}"] = mc.ols_coef(A, (V["gU"] == t).astype(float), cov)
    return out


def slide(args):
    s, cuts = args
    D = load(s); V = covariates(D)
    c_base = stt.SCONS.get(s, stt.XCONS[s]); src = "scrna" if s in stt.SCONS else "xenium"
    rows = []
    amp, tot = exposure(D, c_base)
    # per cancer cell, for check 4 (plain fractions and permutations): base exposure and cell counts within 50 um
    Pt = D["P"][D["T"]]
    os.makedirs(f"{HERE}/percell", exist_ok=True)
    pd.DataFrame(dict(cellname=D["m"].cellname.values[D["T"]], x=Pt[:, 0], y=Pt[:, 1],
                      pct=100 * (stats.rankdata(amp) - 0.5) / len(amp), d_int=V["d_int"],
                      n_mac50=V["counts"]["Mac"], n_T50=V["counts"]["T"], n_non50=V["non50"],
                      n_can50=cKDTree(Pt).query_ball_point(Pt, stt.R_OUT, return_length=True) - 1)
                 ).to_parquet(f"{HERE}/percell/{s}.parquet", index=False)
    rows.append(dict(slide=s, variant="base", profile_source=src, n_cancer=len(D["T"]), **tests(V, amp, tot, (3, 4, 5))))
    if s in stt.SCONS:
        cx = stt.XCONS[s]
        common = [a for a in c_base if a in cx]
        amp_x, tot_x = exposure(D, cx)
        rows.append(dict(slide=s, variant="xenprof", profile_source="xenium", n_cancer=len(D["T"]),
                         pearson_arms=float(np.corrcoef([c_base[a] for a in common], [cx[a] for a in common])[0, 1]),
                         n_arms=len(common), rho_amp_scprof_vs_xenprof=float(stats.spearmanr(amp, amp_x)[0]),
                         **tests(V, amp_x, tot_x)))
    ntx_T = D["ntx"][D["T"]]
    for cut in cuts:
        mem = ntx_T >= cut
        r = dict(slide=s, variant=f"cellcut_{cut}", profile_source=src, n_cancer=len(D["T"]), n_kept=int(mem.sum()))
        if mem.sum() >= MIN_KEPT:
            a_c, t_c = exposure(D, c_base, mem)
            r.update(rho_amp_vs_base=float(stats.spearmanr(amp, a_c)[0]), **tests(V, a_c, t_c))
        rows.append(r)
    print(s, flush=True)
    return rows


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    nw = int(sys.argv[1]); cuts = [int(x) for x in sys.argv[2].split(",")]
    slides = sorted(stt.XCONS)
    with ProcessPoolExecutor(nw) as ex:
        res = [r for rr in ex.map(slide, [(s, cuts) for s in slides]) for r in rr]
    pd.DataFrame(res).to_csv(f"{HERE}/slide_variants_per_slide.csv", index=False)

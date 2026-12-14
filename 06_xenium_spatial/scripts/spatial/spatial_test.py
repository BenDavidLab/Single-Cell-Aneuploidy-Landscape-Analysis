"""Within each Xenium slide: are macrophages closer to the more aneuploid cancer cells than to other cancer cells,
at the same position relative to the tumour-stroma interface?

Exposure  amp (armratio.py): count-based copy-number intensity of each cancer cell's neighbourhood (itself + its k-1
          nearest cancer cells, k = 30 main, 10 check), projected on the tumour's clonal arm profile (scRNA consensus
          when the patient has scRNA, else the Xenium consensus).  Depth-independent in simulation (sim_armratio.py).
          Cut into within-slide quartiles; Q4 = most aneuploid quarter.
Outcome   number of macrophages (7 mac-* states) within 50 um of the cancer cell.  Comparators: T, B, fibroblasts,
          endothelial cells, all non-tumour cells.
Controls  (all as dummies/terms in a Poisson GLM, per slide)
          - distance to nearest non-tumour cell (interface): 0-10, 10-20, 20-40, 40-80, >80 um   (core vs interface)
          - the paper's spatial niche of the cancer cell
          - the cancer cell's own state (module_score_M*)
          - log number of cells within 50 um (density); pooled-depth quintile
          M2 also: log(1 + non-tumour cells within 50 um)  -> macrophages vs other non-tumour cells at the same amount of stroma
Spill-over  genes expressed in macrophages at >= 0.5x the cancer level are not used; 'clean' version pools only cancer
          cells with no macrophage within 12 um.
Result    per slide: rate ratio Q4 vs Q1; across the 44 slides: median, slides > 1, signed-rank test on log RR.
"""
import json, os, sys, warnings
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
sys.path.insert(0, ".../projects/breast_sc_models/navin_xenium_cna")
sys.path.insert(0, ".../projects/breast_sc_models/navin_mac_cna")
import xenium_cna as xc, armratio as ar
import statsmodels.api as sm

OUT = ".../projects/breast_sc_models/navin_mac_cna"
XC = xc.SCR
SUMM = json.load(open(f"{xc.OUT}/cna_summary.json"))
XCONS = {r["slide"]: r["consensus_arms"] for r in SUMM["xenium"]}
SCONS = {d: v["consensus_arms"] for d, v in SUMM["scrna"].items()}
TYPES = {"Mac": None, "T": "T", "B": "B", "Fibro": "Fibro", "Endo": "Endo", "NonTumour": "__non__"}
R_OUT, R_CLEAN = 50.0, 12.0
INT_BINS = [0, 10, 20, 40, 80, np.inf]
MODE = os.environ.get("MODE", "main")


def dummies(v, min_n=50, prefix="d"):
    v = pd.Series(v).astype(str)
    vc = v.value_counts(); v = v.where(v.map(vc) >= min_n, "other")
    D = pd.get_dummies(v, prefix=prefix, drop_first=True, dtype=float)
    return D.values


def glm_rr(y, q, C):
    """Poisson GLM: y ~ quartile dummies (Q2,Q3,Q4 vs Q1) + C.  Returns RR(Q4 vs Q1)."""
    Q = np.column_stack([(q == k).astype(float) for k in (1, 2, 3)])
    Xm = np.column_stack([np.ones(len(y)), Q, C])
    keep = Xm.std(0) > 0; keep[0] = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = sm.GLM(y, Xm[:, keep], family=sm.families.Poisson()).fit()
    names = np.array(["c", "Q2", "Q3", "Q4"] + [f"x{i}" for i in range(C.shape[1])])[keep]
    return float(np.exp(fit.params[list(names).index("Q4")])) if "Q4" in names else np.nan


def slide(s):
    m = pd.read_parquet(f"{XC}/x_{s}_meta.parquet"); xy = pd.read_parquet(f"{XC}/x_{s}_xy.parquet")
    lab = m.cell_type.notna().values
    g = pd.read_csv(f"{xc.OUT}/gene_set_used.csv")
    fi = {x: i for i, x in enumerate(xc.slide_feats(s))}
    X = sp.load_npz(f"{XC}/x_{s}_X.npz")[:, [fi[x] for x in g.gene]].tocsr()[lab]
    m = m[lab].reset_index(drop=True); P = xy.values[lab].astype(float)
    ct, st = m.cell_type.astype(str).values, m.cell_state.astype(str).values
    tum = ct == "Tumor"; T = np.where(tum)[0]; non = ~tum
    is_ = {k: (np.char.startswith(st.astype(str), "mac-") if v is None else non if v == "__non__" else ct == v)
           for k, v in TYPES.items()}
    arm = ar.arm_of_genes(g, xc.CEN)
    keep = ar.mac_gene_mask(X, tum, is_["Mac"]) & (arm != "")
    c = SCONS.get(s, XCONS[s]); c_src = "scrna" if s in SCONS else "xenium"
    Pt = P[T]; treeT = cKDTree(Pt)
    # spill-over-clean pools: only cancer cells with no macrophage within 12 um
    dmac = cKDTree(P[is_["Mac"]]).query(Pt)[0] if is_["Mac"].sum() else np.full(len(T), np.inf)
    clean = dmac > R_CLEAN
    expo = {}
    if MODE == "strict":
        # strict contamination control: genes higher in cancer cells than in EVERY non-tumour type, and pools built
        # only from interior cancer cells (no non-tumour cell within 12 um)
        keep_s = arm != ""
        for t_ in ("Mye", "T", "B", "Fibro", "Endo", "Peri"):
            keep_s &= ar.mac_gene_mask(X, tum, ct == t_, thr=1.0)
        d_non = cKDTree(P[non]).query(Pt)[0]
        inner = d_non > R_CLEAN
        if inner.sum() > 1000:
            Ti = T[inner]; Ii = cKDTree(P[Ti]).query(Pt, k=30)[1]
            expo["k30_strict"] = ar.arm_ratio(X, arm, keep_s, T, Ti[Ii], c)
        print(s, "strict genes", int(keep_s.sum()), "interior frac", round(float(inner.mean()), 2), flush=True)
    for k in ((10, 30) if MODE != "strict" else ()):
        expo[f"k{k}"] = ar.arm_ratio(X, arm, keep, T, T[treeT.query(Pt, k=k)[1]], c)
    Tc = T[clean]
    if clean.sum() > 1000 and MODE != "strict":
        Ic = cKDTree(P[Tc]).query(Pt, k=30)[1]
        expo["k30_clean"] = ar.arm_ratio(X, arm, keep, T, Tc[Ic], c)
    # covariates
    d_int = cKDTree(P[non]).query(Pt)[0]
    intb = np.digitize(d_int, INT_BINS[1:-1])
    dens = cKDTree(P).query_ball_point(Pt, R_OUT, return_length=True) - 1
    non50 = cKDTree(P[non]).query_ball_point(Pt, R_OUT, return_length=True)
    Dcat = np.column_stack([dummies(intb, prefix="int"), dummies(m.Niche.values[T], prefix="niche"),
                            dummies(st[T], prefix="state")])
    counts = {k: cKDTree(P[v]).query_ball_point(Pt, R_OUT, return_length=True) if v.sum() else np.zeros(len(T))
              for k, v in is_.items()}
    rows = []
    for en, (amp, tot) in expo.items():
        q = pd.qcut(stats.rankdata(amp), 4, labels=False)
        dq = pd.qcut(stats.rankdata(tot), 5, labels=False)
        C1 = np.column_stack([Dcat, dummies(dq, prefix="dep"), np.log1p(dens)])
        C2 = np.column_stack([C1, np.log1p(non50)])
        r = dict(slide=s, exposure=en, consensus=c_src, n_cancer=len(T), frac_clean=float(clean.mean()),
                 rho_amp_depth=float(stats.spearmanr(amp, tot)[0]), rho_amp_interface=float(stats.spearmanr(amp, d_int)[0]),
                 median_depth_pool=float(np.median(tot)))
        for k, y in counts.items():
            if y.sum() < 50: continue
            r[f"RR_{k}_M1"] = glm_rr(y, q, C1)
            if k != "NonTumour": r[f"RR_{k}_M2"] = glm_rr(y, q, C2)
            r[f"raw_{k}_Q4_vs_Q1"] = float((y[q == 3].mean() + 1e-9) / (y[q == 0].mean() + 1e-9))
        rows.append(r)
    print(s, len(T), flush=True)
    return rows


def summarise(df):
    res = []
    dep = pd.read_csv(".../projects/breast_sc_models/navin_scrna_downsample/xenium_depth_all_slides.csv")
    df = df.merge(dep[["slide", "median_transcripts_per_cancer_cell"]], on="slide")
    for sub, sel in (("all", df.slide.notna()), ("deep (>=340 tx/cell)", df.median_transcripts_per_cancer_cell >= 340)):
        for en, d in df[sel].groupby("exposure"):
            for col in [c for c in d.columns if c.startswith(("RR_", "raw_"))]:
                v = np.log(d[col].dropna()); v = v[np.isfinite(v)]
                if len(v) < 6: continue
                res.append(dict(slides=sub, exposure=en, test=col, n_slides=len(v), median_RR=float(np.exp(v.median())),
                                slides_RR_above_1=int((v > 0).sum()), p_signed_rank=float(stats.wilcoxon(v)[1])))
    return pd.DataFrame(res)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    slides = sorted(XCONS)
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
        df = pd.DataFrame([r for rr in ex.map(slide, slides) for r in rr])
    sfx = "" if MODE == "main" else f"_{MODE}"
    df.to_csv(f"{OUT}/spatial_per_slide{sfx}.csv", index=False)
    S = summarise(df); S.to_csv(f"{OUT}/spatial_summary{sfx}.csv", index=False)
    pd.set_option("display.width", 220)
    print(df.groupby("exposure")[["rho_amp_depth", "rho_amp_interface", "frac_clean"]].median().round(2))
    print(S[S.test.str.contains("_M1|_M2")].round(3).to_string(index=False))
    print(S[S.test.str.startswith("raw_")].round(3).to_string(index=False))

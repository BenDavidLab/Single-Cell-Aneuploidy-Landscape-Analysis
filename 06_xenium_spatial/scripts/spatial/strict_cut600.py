"""Strict version with the pools built only from interior cancer cells with >= 600 transcripts; every cancer cell still scored
from its 30 nearest such cells; patients with < 1,000 such cells left out. Four measures for macrophages (T cells: no raw percentile).
Writes ../../data/tables/cell_cutoff_600_strict_per_slide.csv.  Usage: python strict_cut600.py NWORKERS"""
import sys, os
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
sys.path.insert(0, ".../projects/breast_sc_models/notebooks/scripts/spatial")
import slide_variants as sv
stt, mc, ar = sv.stt, sv.mc, sv.ar
CUT = 600
def slide(s):
    D = sv.load(s); P, T, ct, mac, non, X, arm = (D[k] for k in ("P","T","ct","mac","non","X","arm")); Pt = P[T]
    c = stt.SCONS.get(s, stt.XCONS[s])
    ks = arm != ""
    for t_ in ("Mye","T","B","Fibro","Endo","Peri"): ks &= ar.mac_gene_mask(X, D["tum"], ct == t_, thr=1.0)
    inner = cKDTree(P[non]).query(Pt)[0] > stt.R_CLEAN; ok = inner & (D["ntx"][T] >= CUT)
    rows = []
    base = dict(slide=s, n_kept=int(ok.sum()))
    if ok.sum() < sv.MIN_KEPT: return [dict(base, version="skipped")]
    V = sv.covariates(D)
    nn = cKDTree(P[non]).query_ball_point(Pt, 50., return_length=True)
    for ver, mem in (("strict", inner), ("strict600", ok)):
        Tm = T[mem]; amp, tot = ar.arm_ratio(X, arm, ks, T, Tm[cKDTree(P[Tm]).query(Pt, k=30)[1]], c)
        r = dict(base, version=ver, **sv.tests(V, amp, tot))
        q = pd.qcut(stats.rankdata(amp), 4, labels=False)
        for k, y in V["counts"].items(): r["A_" + k] = 100*(y[q==3].sum()/nn[q==3].sum() - y[q==0].sum()/nn[q==0].sum())
        A = V["W"] @ (100*(stats.rankdata(amp)-.5)/len(amp)); g = V["gU"] == "Mac"
        r["C_Mac"] = A[g].mean() - A[~g].mean(); rows.append(r)
    return rows
if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: df = pd.DataFrame([r for rr in ex.map(slide, sorted(stt.XCONS)) for r in rr])
    COLS = {"n_kept": "n_interior_cancer_600", "t1_Mac_g4": "test1_rate_ratio_Mac", "t1_T_g4": "test1_rate_ratio_T", "t2_Mac": "test2_Mac",
            "t2_T": "test2_T", "A_Mac": "share_change_Mac", "A_T": "share_change_T", "C_Mac": "nearby_percentile_Mac"}
    df[df.version == "strict600"].rename(columns=COLS).drop(columns="version").to_csv(
        os.path.dirname(os.path.abspath(__file__)) + "/../../data/tables/cell_cutoff_600_strict_per_slide.csv", index=False)
    print('skipped', df[df.version=='skipped'][['slide','n_kept']].values.tolist())
    for ver in ("strict", "strict600"):
        d = df[df.version == ver]
        for m, ref in (("A_Mac",0),("t1_Mac_g4",1),("C_Mac",0),("t2_Mac",0),("A_T",0),("t1_T_g4",1),("t2_T",0)):
            v = d[m].dropna(); w = np.log(v) if ref else v
            print(ver, m, round(v.median(),3), f"{int((v>ref).sum())}/{len(v)}", "p=%.4g" % stats.wilcoxon(w)[1])

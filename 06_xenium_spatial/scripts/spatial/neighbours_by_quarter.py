"""Cells around each quarter of cancer cells (notebook 3, Figure 2 and S3; extends check 4a with the same definitions).

Per slide and version, the cancer cells are split into within-slide aneuploidy quarters (Q1 least .. Q4 most aneuploid; ranks
cut into quarters as in test 1). For each quarter and each non-tumour type:
  share_pct      = 100 x (cells of the type within 50 um, summed over the quarter's cancer cells)
                        / (non-tumour cells within 50 um, summed over the same cancer cells)
  per_100_cancer = 100 x mean number of cells of the type within 50 um of a cancer cell of the quarter   ('count')
Types: macrophages ('mac-' states), other myeloid cells, T cells, B cells, fibroblasts, endothelial cells, pericytes; together
they are all the labelled non-tumour cells.
Versions:
  main       percentile of macro_centric.py's per-cell table (= the exposure of both tests in notebook 3)
  strict     the same table's strict percentile
  cutoff600  main version with pools built only from cancer cells with >= 600 transcripts (slide_variants.py, cellcut_600);
             every cancer cell is still scored; slide kept if >= 1000 such cells
Writes ../../data/tables/neighbours_by_quarter.csv.  Usage: python neighbours_by_quarter.py NWORKERS
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import slide_variants as sv          # same cells, loading and exposure as the notebook-3 tests

PCELL = ".../projects/breast_sc_models/navin_mac_cna/per_cell_amp"
OUTF = os.path.normpath(f"{HERE}/../../data/tables/neighbours_by_quarter.csv")
R, CUT = 50.0, 600


def slide(s):
    D = sv.load(s)
    P, T, ct, mac, non = D["P"], D["T"], D["ct"], D["mac"], D["non"]
    groups = {"Macrophages": mac, "Other myeloid": (ct == "Mye") & ~mac, "T cells": ct == "T", "B cells": ct == "B",
              "Fibroblasts": ct == "Fibro", "Endothelial": ct == "Endo", "Pericytes": ct == "Peri"}
    assert sum(int(g.sum()) for g in groups.values()) == int(non.sum())      # the types cover all non-tumour cells
    Pt = P[T]
    n50 = {k: cKDTree(P[v]).query_ball_point(Pt, R, return_length=True) if v.any() else np.zeros(len(T), int)
           for k, v in groups.items()}
    nn = cKDTree(P[non]).query_ball_point(Pt, R, return_length=True)
    pc = pd.read_parquet(f"{PCELL}/{s}.parquet")
    assert (pc.cellname.values == D["m"].cellname.values[T]).all()
    pcts = {"main": pc.pct_main.values, "strict": pc.pct_strict.values}
    kept = D["ntx"][T] >= CUT
    if kept.sum() >= sv.MIN_KEPT:
        pcts["cutoff600"] = sv.exposure(D, sv.stt.SCONS.get(s, sv.stt.XCONS[s]), kept)[0]
    rows = []
    for ver, v in pcts.items():
        if not np.isfinite(v).all(): continue
        q = pd.qcut(stats.rankdata(v), 4, labels=False)
        for k in range(4):
            m = q == k; den = int(nn[m].sum())
            for t, c in n50.items():
                rows.append(dict(slide=s, version=ver, quarter=f"Q{k + 1}", cell_type=t, n_cancer=int(m.sum()),
                                 n_type_50um=int(c[m].sum()), n_nontumour_50um=den, share_pct=100 * c[m].sum() / den,
                                 per_100_cancer=100 * c[m].mean()))
    print(s, flush=True)
    return rows


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = [r for rr in ex.map(slide, sorted(sv.stt.XCONS)) for r in rr]
    pd.DataFrame(res).to_csv(OUTF, index=False)
    print("written", OUTF)

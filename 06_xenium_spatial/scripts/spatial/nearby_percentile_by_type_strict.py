"""Strict-version copy of nearby_percentile_by_type.py. Raw view of the adjusted model from the non-tumour cells (macro_centric.py), notebook 3, Figure 4.

Per slide (strict version: pct_strict) and non-tumour type, using the same cells as that model: every non-tumour cell with at least one
cancer cell within 50 um ('adjacent').
  A (per cell)            = mean aneuploidy percentile (0-100, within the slide) of the cancer cells within 50 um
  mean_pct_nearby         = mean of A over the adjacent cells of the type
  mean_pct_nearby_other   = mean of A over all other adjacent non-tumour cells (every non-tumour type except this one)
  diff                    = mean_pct_nearby - mean_pct_nearby_other   (percentile points; no adjustment)
Types: macrophages ('mac-' states), other myeloid cells, T cells, B cells, fibroblasts, endothelial cells, pericytes; together
they are all the labelled non-tumour cells.
Writes ../../data/tables/nearby_percentile_per_slide_strict.csv.  Usage: python nearby_percentile_by_type.py NWORKERS
"""
import os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import slide_variants as sv          # same paths and slides as the notebook-3 models (read-only)

PCELL = ".../projects/breast_sc_models/navin_mac_cna/per_cell_amp"
OUTF = os.path.normpath(f"{HERE}/../../data/tables/nearby_percentile_per_slide_strict.csv")
R = 50.0


def slide(s):
    m = pd.read_parquet(f"{sv.stt.XC}/x_{s}_meta.parquet"); xy = pd.read_parquet(f"{sv.stt.XC}/x_{s}_xy.parquet")
    lab = m.cell_type.notna().values
    m = m[lab].reset_index(drop=True); P = xy.values[lab].astype(float)
    ct, st = m.cell_type.astype(str).values, m.cell_state.astype(str).values
    tum = ct == "Tumor"; T = np.where(tum)[0]
    mac = np.char.startswith(st.astype(str), "mac-")
    groups = {"Macrophages": mac, "Other myeloid": (ct == "Mye") & ~mac, "T cells": ct == "T", "B cells": ct == "B",
              "Fibroblasts": ct == "Fibro", "Endothelial": ct == "Endo", "Pericytes": ct == "Peri"}
    assert sum(int(g.sum()) for g in groups.values()) == int((~tum).sum())     # the types cover all non-tumour cells
    pc = pd.read_parquet(f"{PCELL}/{s}.parquet")
    assert (pc.cellname.values == m.cellname.values[T]).all()
    p = pc.pct_strict.values
    tree = cKDTree(P[T])
    U = np.where(~tum & (tree.query(P)[0] <= R))[0]                    # adjacent non-tumour cells (the model's cells)
    A = np.array([p[v].mean() for v in tree.query_ball_point(P[U], R)])
    rows = []
    for name, sel in groups.items():
        k = sel[U]
        a, o = (A[k].mean() if k.any() else np.nan), (A[~k].mean() if (~k).any() else np.nan)
        rows.append(dict(slide=s, cell_type=name, n_adjacent=int(k.sum()), mean_pct_nearby=a,
                         n_other_adjacent=int((~k).sum()), mean_pct_nearby_other=o, diff=a - o))
    print(s, len(U), flush=True)
    return rows


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = [r for rr in ex.map(slide, sorted(sv.stt.XCONS)) for r in rr]
    pd.DataFrame(res).to_csv(OUTF, index=False)
    print("written", OUTF)

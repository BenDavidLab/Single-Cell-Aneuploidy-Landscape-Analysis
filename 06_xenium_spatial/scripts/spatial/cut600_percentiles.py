"""Check 5, step 1 (vision_ml env): per cancer cell, the main-version aneuploidy percentile under the cell-level 600 cutoff
(pools built only from cancer cells with >= 600 transcripts; every cancer cell gets an exposure), exactly as variant
cellcut_600 of slide_variants.py. Slides with < 1000 kept cancer cells are skipped (same rule). Writes percell_cut600/<slide>.parquet.
Usage: python cut600_percentiles.py NWORKERS
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import slide_variants as sv
CUT = 600


def slide(s):
    D = sv.load(s)
    mem = D["ntx"][D["T"]] >= CUT
    if mem.sum() < sv.MIN_KEPT:
        return s, int(mem.sum()), False
    amp, _ = sv.exposure(D, sv.stt.SCONS.get(s, sv.stt.XCONS[s]), mem)
    os.makedirs(f"{HERE}/percell_cut600", exist_ok=True)
    pd.DataFrame(dict(cellname=D["m"].cellname.values[D["T"]], pct=100 * (stats.rankdata(amp) - 0.5) / len(amp),
                      kept=mem)).to_parquet(f"{HERE}/percell_cut600/{s}.parquet", index=False)
    return s, int(mem.sum()), True


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = list(ex.map(slide, sorted(sv.stt.XCONS)))
    print(sum(r[2] for r in res), "slides written;", [r[0] for r in res if not r[2]], "skipped")

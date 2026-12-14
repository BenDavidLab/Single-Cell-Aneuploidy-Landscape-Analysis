"""Simulation: do the most (Q4) and least (Q1) aneuploid quarters at Xenium depth hold at full depth?

Same simulation as sim_armratio_strict.py (strict genes, 30-cell pools, 20 patients). Per patient, the pools are cut into quarters
by the Xenium-depth measure; pct_pairs_q4_higher = % of (Q4 pool, Q1 pool) pairs in which the Q4 pool has the higher measure at
full depth (an AUC x 100; ties count half; 50 = chance).
Usage: python sim_quarter_agreement.py NWORKERS OUTDIR
"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sim_armratio_strict as S
orig = S.ar.arm_ratio


def patient(p):
    log = []
    def rec(*a):
        r = orig(*a); log.append(r[0]); return r
    S.ar.arm_ratio = rec
    rows = S.patient(p); S.ar.arm_ratio = orig
    i, r = next((i, r) for i, r in enumerate(rows) if r["genes"] == "strict" and r["pool"] == "clonal30")
    full, xen = log[3 * i], log[3 * i + 1]                     # the order of the calls in S.patient
    assert abs(stats.spearmanr(full, xen)[0] - r["rho_xen_vs_full"]) < 1e-9
    q = pd.qcut(stats.rankdata(xen), 4, labels=False); hi, lo = full[q == 3], full[q == 0]
    return dict(patient=p, n=len(full), pct_pairs_q4_higher=100 * stats.mannwhitneyu(hi, lo)[0] / (len(hi) * len(lo)))


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        d = pd.DataFrame(ex.map(patient, S.ss.PATIENTS))
    d.to_csv(f"{sys.argv[2]}/sim_quarter_agreement.csv", index=False)
    print(d.pct_pairs_q4_higher.describe().round(2).to_string())

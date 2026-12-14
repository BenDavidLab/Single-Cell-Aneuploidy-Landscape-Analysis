"""Direct paired comparisons between macrophage groups, per patient (both groups pass the >= 30 adjacent-cell rule).
A is compared as the relative change (share Q4 / share Q1), because groups differ in size; B as log rate ratio; C, D as differences."""
import os, numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
df = pd.read_csv(f"{HERE}/per_patient_all.csv"); df = df[df.n_row_adjacent >= 30]
df["A_rel"] = np.log(df.share_Q4 / df.share_Q1); df["logB"] = np.log(df.B)
PAIRS = [("CS-low: SPP1-like CXCL9-", "rest: not CS-low"), ("CS-low: SPP1-like CXCL9-", "CS-high: CXCL9+ not SPP1-like"),
         ("SPP1-like (top 25% proxy)", "not SPP1-like"), ("CXCL9+ (>=1)", "CXCL9- (0)")]
out = []
for ver in ("main", "strict"):
    for g1, g2 in PAIRS:
        a = df[(df.version == ver) & (df.row == g1)].set_index("slide"); b = df[(df.version == ver) & (df.row == g2)].set_index("slide")
        ix = a.index.intersection(b.index); r = dict(version=ver, group=g1, vs=g2, n=len(ix))
        for col, name, ex in (("A_rel", "A rel. share change ratio", True), ("logB", "B rate ratio ratio", True), ("C", "C diff", False), ("D", "D diff", False)):
            d = (a.loc[ix, col] - b.loc[ix, col]).dropna()
            med = np.exp(np.median(d)) if ex else np.median(d)
            r[name] = (f"{med:.2f}" if ex else f"{med:+.2f}") + f" ({(d > 0).sum()}/{len(d)}, p={stats.wilcoxon(d)[1]:.3g})"
        out.append(r)
t = pd.DataFrame(out); t.to_csv(f"{HERE}/direct_comparisons.csv", index=False); print(t.to_string())

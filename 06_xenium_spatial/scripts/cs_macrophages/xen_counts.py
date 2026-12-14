"""Pass 1: per slide, CXCL9 counts in macrophages (any / >=2 transcripts), and macrophage vs cancer-cell levels of the
top-50 SPP1-correlated panel genes (to drop genes that cancer cells also express, which would leak into macrophages)."""
import os, sys, numpy as np, pandas as pd, scipy.sparse as sp
B = ".../projects/breast_sc_models"
sys.path[:0] = [f"{B}/navin_xenium_cna", f"{B}/navin_mac_cna", f"{B}/notebooks/scripts/spatial"]
import xenium_cna as xc, spatial_test as stt
HERE = os.path.dirname(os.path.abspath(__file__))
CAND = list(pd.read_csv(f"{HERE}/scrna_spp1_correlation_panel_genes.csv", index_col=0).index[:50])
def slide(s):
    m = pd.read_parquet(f"{stt.XC}/x_{s}_meta.parquet"); lab = m.cell_type.notna().values; m = m[lab]
    fi = {x: i for i, x in enumerate(xc.slide_feats(s))}; G = ["CXCL9"] + CAND
    X = sp.load_npz(f"{stt.XC}/x_{s}_X.npz")[:, [fi[x] for x in G]].tocsr()[lab].toarray()
    st = m.cell_state.astype(str).values.astype(str); mac = np.char.startswith(st, "mac-"); tum = m.cell_type.values == "Tumor"
    n = m.nCount_Xenium.values.astype(float); c9 = X[mac, 0]
    r = dict(slide=s, n_mac=int(mac.sum()), cxcl9_any=int((c9 >= 1).sum()), cxcl9_ge2=int((c9 >= 2).sum()),
             mac_median_transcripts=float(np.median(n[mac])))
    for j, x in enumerate(G):
        r[f"mac_{x}"] = (X[mac, j] / n[mac]).mean() * 1e3; r[f"tum_{x}"] = (X[tum, j] / n[tum]).mean() * 1e3
    return r
if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: df = pd.DataFrame(list(ex.map(slide, sorted(stt.XCONS))))
    df.to_csv(f"/lscratch/{os.environ['SLURM_JOB_ID']}/cs_pass1.csv", index=False)
    G = ["CXCL9"] + CAND
    ratio = pd.Series({x: df[f"mac_{x}"].median() / max(df[f"tum_{x}"].median(), 1e-9) for x in G})
    print(ratio.round(2).to_string())
    pd.DataFrame({"r_scrna": pd.read_csv(f"{HERE}/scrna_spp1_correlation_panel_genes.csv", index_col=0).iloc[:50, 0],
                  "xenium_mac_to_cancer_ratio": ratio[CAND]}).to_csv(f"{HERE}/spp1_proxy_candidates.csv")
    df[["slide", "n_mac", "cxcl9_any", "cxcl9_ge2", "mac_median_transcripts"]].to_csv(f"{HERE}/cxcl9_counts_per_slide.csv", index=False)
    print(df[["slide", "n_mac", "cxcl9_any", "cxcl9_ge2", "mac_median_transcripts"]].assign(pct_any=lambda d: (100*d.cxcl9_any/d.n_mac).round(1)).to_string())

"""Label shuffle (S3 check) for the strict version; same test as colocalisation_tests.py (radius 50 um graph, labels shuffled
among the non-tumour cells only, cancer cells and their quarters fixed, 1,000 permutations, z of type -> quarter edge counts).
Quarters come from the per-cell percentiles (pct_main or pct_strict). 'main' is run on a few slides only, to check that this
script reproduces ../../data/tables/label_shuffle_per_slide.csv.
Writes ../../data/tables/label_shuffle_per_slide_strict.csv.  Usage: python label_shuffle_strict.py NWORKERS"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("NUMBA_NUM_THREADS", "1")
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import colocalisation_tests as ct_
PCELL = ".../projects/breast_sc_models/navin_mac_cna/per_cell_amp"
TB = os.path.join(HERE, "..", "..", "data", "tables")
NAMES = {"Mac": "Macrophages", "T": "T cells", "B": "B cells", "Fibro": "Fibroblasts", "Endo": "Endothelial",
         "OtherMye": "Other myeloid", "Peri": "Pericytes"}


def task(args):
    s, col = args
    import anndata as ad, squidpy as sq
    m = pd.read_parquet(f"{ct_.CACHE}/x_{s}_meta.parquet", columns=["cellname", "cell_type", "cell_state"])
    xy = pd.read_parquet(f"{ct_.CACHE}/x_{s}_xy.parquet")
    lab = m.cell_type.notna().values; m = m[lab].reset_index(drop=True); P = xy.values[lab].astype(float)
    c = m.cell_type.astype(str).values; mac = m.cell_state.astype(str).str.startswith("mac-").values
    g = np.where(mac, "Mac", np.where(c == "Mye", "OtherMye", c)).astype(object); T = np.where(c == "Tumor")[0]
    pc = pd.read_parquet(f"{PCELL}/{s}.parquet"); assert (pc.cellname.values == m.cellname.values[T]).all()
    g[T] = ct_.QN[pd.qcut(stats.rankdata(pc[col].values), 4, labels=False)]; g = g.astype(str)
    A = ad.AnnData(obs=pd.DataFrame({"g": pd.Categorical(g)}, index=np.arange(len(g)).astype(str)), obsm={"spatial": P})
    cats = list(A.obs.g.cat.categories); codes = A.obs.g.cat.codes.values.astype(np.int64)
    sq.gr.spatial_neighbors(A, coord_type="generic", radius=50.0)
    z = ct_.perm_z(A.obsp["spatial_connectivities"].tocsr(), codes, len(cats), ~np.isin(g, ct_.QN), int(s[1:]) * 10 + 1)
    print(s, col, flush=True)
    return [dict(slide=s, version=col[4:], cell_type=NAMES[t], quarter=q, z=z[cats.index(t), cats.index(q)])
            for t in cats if t in NAMES for q in ct_.QN]


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    slides = sorted(f[:-8] for f in os.listdir(PCELL) if f.endswith(".parquet"))
    jobs = [(s, "pct_strict") for s in slides] + [(s, "pct_main") for s in slides[:3]]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = pd.DataFrame([r for rr in ex.map(task, jobs) for r in rr])
    old = pd.read_csv(f"{TB}/label_shuffle_per_slide.csv")
    chk = res[res.version == "main"].merge(old, on=["slide", "cell_type", "quarter"])
    print("main check vs label_shuffle_per_slide.csv: rows", len(chk), "max |z diff|", float((chk.z_x - chk.z_y).abs().max()))
    res[res.version == "strict"].drop(columns="version").to_csv(f"{TB}/label_shuffle_per_slide_strict.csv", index=False)
    print("written")

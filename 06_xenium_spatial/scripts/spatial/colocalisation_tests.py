"""Check 5 (c2l env: squidpy 1.6.5): standard co-localisation tests. Writes only to this folder.

Per slide, cancer cells are relabelled Q1..Q4 by their aneuploidy percentile (quarters as in test 1); every other cell keeps
its type (macrophages = 'mac-' states, other myeloid cells = 'OtherMye', the rest by cell_type).
  labels  main    percentile of the notebooks' main version (percell/, written by slide_variants.py)
          cut600  percentile with pools built only from cancer cells with >= 600 transcripts (percell_cut600/; 39 slides)
5a  squidpy.gr.spatial_neighbors (generic coordinates; radius 50 um, or 10 nearest neighbours) and
    squidpy.gr.nhood_enrichment (1000 permutations of all labels). z[A, B] = edges from cells of A to neighbours in B;
    symmetric for the radius graph; for the kNN graph both directions are kept.
    Extra null, not squidpy (same edge counts, own numba loop): labels shuffled among non-tumour cells only, cancer cells and
    their quarters fixed (asks whether the non-tumour neighbours of Q4 cells are more often macrophages than chance).
5b  Ripley cross-K, border edge correction (spatstat 'border'): window = tissue mask (10-um grid of cell positions, closed
    with a 30-um disk); a focal cell counts at radius r only if it lies >= r inside the window;
    K(r) = area / n_other x mean number of other cells within r of the eligible focal cells; L = sqrt(K / pi).
    Both directions: focal = cancer quarter (others = macrophages / T cells) and focal = macrophages / T cells.
Usage: python colocalisation_tests.py NWORKERS            (all slides)
       python colocalisation_tests.py test SLIDE         (one slide; also compares the own loop with squidpy)
"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("NUMBA_NUM_THREADS", "1")
import numpy as np, pandas as pd
from scipy import ndimage, stats
from scipy.spatial import cKDTree
import numba

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = "/lscratch/38018755/cna/cache"
QN = np.array(["Q1", "Q2", "Q3", "Q4"])
NPERM, RADII, GRID, CLOSE_PX = 1000, (25, 50, 100), 10.0, 3
LABELSETS = {"main": "percell", "cut600": "percell_cut600"}


def load(s, labelset):
    m = pd.read_parquet(f"{CACHE}/x_{s}_meta.parquet", columns=["cellname", "cell_type", "cell_state"])
    xy = pd.read_parquet(f"{CACHE}/x_{s}_xy.parquet")
    lab = m.cell_type.notna().values                       # same cells as slide_variants.load
    m = m[lab].reset_index(drop=True); P = xy.values[lab].astype(float)
    ct = m.cell_type.astype(str).values
    mac = m.cell_state.astype(str).str.startswith("mac-").values
    g = np.where(mac, "Mac", np.where(ct == "Mye", "OtherMye", ct)).astype(object)
    T = np.where(ct == "Tumor")[0]
    pc = pd.read_parquet(f"{HERE}/{LABELSETS[labelset]}/{s}.parquet")
    assert len(pc) == len(T) and (pc.cellname.values == m.cellname.values[T]).all()
    g[T] = QN[pd.qcut(stats.rankdata(pc.pct.values), 4, labels=False)]
    return P, g.astype(str)


@numba.njit(cache=False)
def pair_counts(indptr, indices, lab, K):
    out = np.zeros((K, K), np.int64)
    for i in range(len(indptr) - 1):
        a = lab[i]
        for p in range(indptr[i], indptr[i + 1]):
            out[a, lab[indices[p]]] += 1
    return out


def perm_z(adj, codes, K, movable, seed):
    """z of the edge counts against shuffling the labels of the cells in `movable` (all cells = squidpy's null)."""
    rng = np.random.default_rng(seed)
    obs = pair_counts(adj.indptr, adj.indices, codes, K)
    idx = np.where(movable)[0]; base = codes[idx]
    perms = np.empty((NPERM, K, K))
    lab = codes.copy()
    for i in range(NPERM):
        lab[idx] = rng.permutation(base)
        perms[i] = pair_counts(adj.indptr, adj.indices, lab, K)
    return (obs - perms.mean(0)) / perms.std(0)


def nhood(P, g, seed, check_own=False):
    import anndata as ad, squidpy as sq
    A = ad.AnnData(obs=pd.DataFrame({"g": pd.Categorical(g)}, index=np.arange(len(g)).astype(str)), obsm={"spatial": P})
    cats = list(A.obs.g.cat.categories); K = len(cats); codes = A.obs.g.cat.codes.values.astype(np.int64)
    types = [c for c in cats if c not in QN]
    nontum = ~np.isin(g, QN)
    rows = []
    for graph, kw in (("radius50", dict(radius=50.0)), ("knn10", dict(n_neighs=10))):
        sq.gr.spatial_neighbors(A, coord_type="generic", **kw)
        adj = A.obsp["spatial_connectivities"].tocsr()
        z_sq, cnt = sq.gr.nhood_enrichment(A, cluster_key="g", n_perms=NPERM, seed=seed, n_jobs=1, copy=True,
                                           show_progress_bar=False)
        z_nt = perm_z(adj, codes, K, nontum, seed + 1)
        extra = {}
        if check_own:
            extra["z_own_all"] = perm_z(adj, codes, K, np.ones(len(g), bool), seed + 2)
        for t in types:
            a = cats.index(t)
            for q in QN:
                b = cats.index(q)
                r = dict(graph=graph, type=t, quarter=q, n_type=int((g == t).sum()), mean_degree=adj.nnz / len(g),
                         z_sq_type_row=z_sq[a, b], z_sq_q_row=z_sq[b, a], z_nt_type_row=z_nt[a, b], z_nt_q_row=z_nt[b, a],
                         count_type_row=int(cnt[a, b]), count_q_row=int(cnt[b, a]))
                for k, v in extra.items():
                    r[f"{k}_type_row"] = v[a, b]
                rows.append(r)
    return rows


def window_depth(P):
    """Tissue mask and, per cell, its distance to the mask boundary (um)."""
    mn = P.min(0) - GRID * (CLOSE_PX + 2)
    ij = np.floor((P - mn) / GRID).astype(int)
    occ = np.zeros(ij.max(0) + CLOSE_PX + 3, bool); occ[ij[:, 0], ij[:, 1]] = True
    k = np.arange(-CLOSE_PX, CLOSE_PX + 1)
    disk = np.add.outer(k ** 2, k ** 2) <= CLOSE_PX ** 2
    mask = ndimage.binary_closing(occ, structure=disk)
    edt = ndimage.distance_transform_edt(mask)
    return mask.sum() * GRID ** 2, (edt[ij[:, 0], ij[:, 1]] - 0.5) * GRID


def ripley(P, g):
    area, depth = window_depth(P)
    rows = []
    for t in ("Mac", "T"):
        for q in ("Q1", "Q4"):
            for focal, other in ((q, t), (t, q)):
                f, o = g == focal, g == other
                tree = cKDTree(P[o])
                for r in RADII:
                    e = f & (depth >= r)
                    L = np.nan
                    if e.sum() >= 10 and o.sum() >= 10:
                        K = area / o.sum() * tree.query_ball_point(P[e], r, return_length=True).mean()
                        L = np.sqrt(K / np.pi)
                    rows.append(dict(type=t, quarter=q, focal="cancer" if focal == q else "type", r=r, L=L,
                                     n_focal_eligible=int(e.sum()), n_focal=int(f.sum()), n_other=int(o.sum()),
                                     area_mm2=area / 1e6))
    return rows


def task(args):
    s, labelset = args
    t0 = time.time()
    P, g = load(s, labelset)
    seed = int(s[1:]) * 10 + (0 if labelset == "main" else 5)
    nh = [dict(slide=s, labelset=labelset, **r) for r in nhood(P, g, seed)]
    rp = [dict(slide=s, labelset=labelset, **r) for r in ripley(P, g)]
    print(s, labelset, len(g), f"{time.time() - t0:.0f} s", flush=True)
    return nh, rp


if __name__ == "__main__":
    if sys.argv[1] == "test":
        s = sys.argv[2]; t0 = time.time()
        P, g = load(s, "main")
        nh = pd.DataFrame(nhood(P, g, 1, check_own=True)); t1 = time.time()
        rp = pd.DataFrame(ripley(P, g)); t2 = time.time()
        pd.set_option("display.width", 250)
        print(f"{len(g)} cells; nhood {t1 - t0:.0f} s; ripley {t2 - t1:.0f} s")
        print(nh[nh.type.isin(["Mac", "T"])].round(2).to_string())
        print("own all-label loop vs squidpy z (type row): r =",
              np.corrcoef(nh.z_sq_type_row, nh.z_own_all_type_row)[0, 1].round(4),
              "median |diff|", np.median(np.abs(nh.z_sq_type_row - nh.z_own_all_type_row)).round(3))
        print(rp.round(2).to_string())
        sys.exit()
    from concurrent.futures import ProcessPoolExecutor
    sizes = {f.split("x_")[1].split("_meta")[0]: len(pd.read_parquet(f, columns=["cell_type"]).dropna())
             for f in [f"{CACHE}/x_{s}_meta.parquet" for s in [p[:-8] for p in os.listdir(f"{HERE}/percell")]]}
    jobs = [(s, "main") for s in sizes] + [(p[:-8], "cut600") for p in os.listdir(f"{HERE}/percell_cut600")]
    jobs.sort(key=lambda j: -sizes[j[0]])
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = list(ex.map(task, jobs))
    pd.DataFrame([r for a, _ in res for r in a]).to_csv(f"{HERE}/colocalisation_nhood_per_slide.csv", index=False)
    pd.DataFrame([r for _, b in res for r in b]).to_csv(f"{HERE}/colocalisation_ripley_per_slide.csv", index=False)

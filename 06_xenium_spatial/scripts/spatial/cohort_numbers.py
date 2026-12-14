"""Counts and distances stated in the Methods, from the full cohort.
cohort_per_slide.csv           one row per slide: panel features, cells with and without a cell-type label, cancer cells,
                               interior cancer cells, source of the clonal profile, genes used by the score, and the distance
                               from each cancer cell to the 30th cancer cell of its pool (median over all cancer cells, and over
                               the non-interior ones)
cohort_numbers.csv             the same distances over the cancer cells of all slides together, and the scRNA-seq counts
cohort_cell_types.csv          Yan et al.'s cell types and states against the groups used here (labelled Xenium cells)
sim_cells_per_patient.csv      the 20 patients of the simulation: cancer cells, immune and stromal cells, panel genes
P49_cells.parquet, P49_arm_counts.parquet, P49_gene_means.csv, P49_clonal_profile.csv (in ../../data)
                               inputs of the worked example in notebooks 2 and 3: one row per labelled cell; transcripts per
                               chromosome arm of each cancer cell (genes of the score); mean normalised expression of each
                               gene per cell type; clonal profile per arm
Usage: MODE=strict python cohort_numbers.py NWORKERS
"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import slide_variants as sv
stt, ar, xc = sv.stt, sv.ar, sv.xc
DATA = os.path.normpath(f"{HERE}/../../data"); TB = f"{DATA}/tables"
TYPES = ("Mye", "T", "B", "Fibro", "Endo", "Peri")
EXAMPLE = "P49"


def strict_genes(D):
    k = D["arm"] != ""
    for t in TYPES: k &= ar.mac_gene_mask(D["X"], D["tum"], D["ct"] == t, thr=1.0)
    return k


def slide(s):
    allm = pd.read_parquet(f"{stt.XC}/x_{s}_meta.parquet", columns=["cell_type"])
    D = sv.load(s); P, T = D["P"], D["T"]; Pt = P[T]
    keep = strict_genes(D)
    inner = cKDTree(P[D["non"]]).query(Pt)[0] > stt.R_CLEAN
    Ti = T[inner]; d, I = cKDTree(P[Ti]).query(Pt, k=30); d30 = d[:, -1]
    row = dict(slide=s, panel_features=len(xc.slide_feats(s)), cells=len(allm), cells_unlabelled=int(allm.cell_type.isna().sum()),
               cancer_cells=len(T), interior_cancer_cells=int(inner.sum()),
               clonal_profile="scRNA-seq" if s in stt.SCONS else "Xenium", genes_in_score=int(keep.sum()),
               median_um_to_30th_cell=float(np.median(d30)), median_um_to_30th_cell_non_interior=float(np.median(d30[~inner])))
    m = D["m"]
    grp = np.where(D["mac"], "Macrophages", pd.Series(D["ct"]).map({"Tumor": "Cancer cells", "Mye": "Other myeloid", "T": "T cells",
                   "B": "B cells", "Fibro": "Fibroblasts", "Endo": "Endothelial", "Peri": "Pericytes"}).values)
    ty = pd.DataFrame(dict(group=grp, state=D["st"])).value_counts().rename("cells").reset_index()
    if s == EXAMPLE:
        c = stt.SCONS.get(s, stt.XCONS[s]); g = pd.read_csv(f"{xc.OUT}/gene_set_used.csv")
        tot = np.asarray(D["X"].sum(1)).ravel(); N = sp.diags(1 / np.maximum(tot, 1)) @ D["X"]
        gm = pd.DataFrame({"gene": g.gene, "arm": D["arm"]})
        for t in ("Tumor",) + TYPES: gm[t] = np.asarray(N[D["ct"] == t].mean(0)).ravel()
        gm.to_csv(f"{DATA}/{s}_gene_means.csv", index=False, float_format="%.6g")
        arms = [a for a in dict.fromkeys(D["arm"][keep]) if a in c]
        A = pd.DataFrame({a: np.asarray(D["X"][T][:, (D["arm"] == a) & keep].sum(1)).ravel().astype(np.int16) for a in arms})
        A.to_parquet(f"{DATA}/{s}_arm_counts.parquet", index=False)
        pd.DataFrame({"arm": list(c), "clonal_profile": list(c.values())}).to_csv(f"{DATA}/{s}_clonal_profile.csv", index=False)
        pd.DataFrame(dict(cellname=m.cellname, x=P[:, 0], y=P[:, 1], cell_type=D["ct"], cell_state=D["st"],
                          niche=m.Niche.astype(str), is_macrophage=D["mac"])).to_parquet(f"{DATA}/{s}_cells.parquet", index=False)
    print(s, flush=True)
    return row, d30, inner, ty


def sim(p):
    import scsim as ss
    meta = pd.read_parquet(f"{ss.SCR}/pat/{p}_meta.parquet")
    n = sum(1 for _ in open(f"{ss.SCR}/ck/{p}/panel/genes.txt")) if os.path.exists(f"{ss.SCR}/ck/{p}/panel/genes.txt") else np.nan
    return dict(patient=p, cancer_cells=int((meta.cell_type == "Tumor").sum()),
                immune_stromal_cells=int(meta.cell_type.isin(ss.TME).sum()), panel_genes_in_scrna=n)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    OUT = sys.argv[2] if len(sys.argv) > 2 else TB
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        res = list(ex.map(slide, sorted(stt.XCONS)))
    pd.DataFrame([r[0] for r in res]).round(1).to_csv(f"{OUT}/cohort_per_slide.csv", index=False)
    pd.concat([r[3] for r in res]).groupby(["group", "state"]).cells.sum().reset_index().to_csv(f"{OUT}/cohort_cell_types.csv", index=False)
    d, i = np.concatenate([r[1] for r in res]), np.concatenate([r[2] for r in res])
    sys.path.insert(0, f"{sv.B}/navin_scrna_downsample"); import scsim as ss, h5py
    pd.DataFrame([sim(p) for p in ss.PATIENTS]).to_csv(f"{OUT}/sim_cells_per_patient.csv", index=False)
    f = h5py.File(f"{xc.SRC}/data/scRNA/single_cell.h5ad", "r")["obs"]
    def cat(k):
        o = f[k]; return np.array([x.decode() for x in o["categories"][:]])[o["codes"][:]]
    donor, st = cat("donor_id"), cat("cell_state"); mac = np.char.startswith(st, "mac-")
    pd.DataFrame([("median distance to the 30th pooled cell, all cancer cells (um)", np.median(d)),
                  ("median distance to the 30th pooled cell, non-interior cancer cells (um)", np.median(d[~i])),
                  ("patients with scRNA-seq", len(set(donor))), ("patients with scRNA-seq macrophages", len(set(donor[mac]))),
                  ("scRNA-seq macrophages", int(mac.sum())),
                  ("Xenium patients without scRNA-seq", len(set(stt.XCONS) - set(donor))),
                  ("Xenium patients with fewer than 30 scRNA-seq cancer cells", len(set(stt.XCONS) & set(donor) - set(stt.SCONS)))],
                 columns=["quantity", "value"]).round(1).to_csv(f"{OUT}/cohort_numbers.csv", index=False)

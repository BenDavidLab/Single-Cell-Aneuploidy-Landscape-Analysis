# 06 — Aneuploidy and macrophages in TNBC Xenium slides

Code by Eldad Shulman. Navin TNBC cohort: 44 Xenium 5K slides and patient-matched scRNA-seq (Yan et al., *Nature* 2026,
doi:10.1038/s41586-026-10469-9; GEO GSE348499). Input data are not included; paths are shown as `.../`.

| Folder | What is in it |
|---|---|
| `scripts/spatial/` | Copy-number (aneuploidy) calling on Xenium (`xenium_cna.py`, `armratio.py`); macrophages and other non-tumour cells near more vs less aneuploid cancer cells (`spatial_test.py`, `neighbours_by_quarter.py`, `macro_centric.py`, `nearby_percentile_by_type*.py`); macrophage states (`macrophage_states.py`); checks and simulations |
| `scripts/scrna_simulation/` | scRNA cells thinned to the Xenium panel and depth: how well single cells and 10-cell pools are called aneuploid (CopyKAT and the in-house call) |
| `scripts/spp1_classifier/` | SPP1+ macrophages from Xenium panel genes (SPP1 is not on the panel): classifiers compared on scRNA, the final L2 logistic model, and SPP1+ / CXCL9+ macrophages per patient |
| `scripts/cs_macrophages/` | CXCL9 and SPP1 in scRNA and Xenium macrophages (exploratory and input tables) |
| `R/` | Yan et al.'s single-cell aneuploidy calling (CopyKAT rules) as R functions |

Python 3 (numpy, pandas, scipy, statsmodels, scikit-learn, numba, pyarrow, h5py, anndata, igraph, leidenalg, umap-learn; squidpy for `colocalisation_tests.py`); R with Seurat and copykat v1.0.8 for the CopyKAT steps.
The per-patient tables these scripts produce are drawn as Figure 5G-J and Immune Supp 5 by `04_immune_main.R`.

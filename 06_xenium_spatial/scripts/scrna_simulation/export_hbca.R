suppressPackageStartupMessages({library(Matrix); library(Seurat)})
s <- readRDS(".../komen/TNBC_nic_navin/tnbc-chemo/other/hbca_ref.sr3.rds")
s <- UpdateSeuratObject(s)
print(s); m <- s@meta.data; print(colnames(m)); print(head(m, 3))
for (k in colnames(m)) if (is.character(m[[k]]) || is.factor(m[[k]])) if (length(unique(m[[k]])) < 40) {cat("==", k, "\n"); print(table(m[[k]]))}
cnt <- LayerData(s, assay="RNA", layer="counts"); cnt <- as(cnt, "CsparseMatrix"); cat(dim(cnt), sum(cnt), "\n")
writeMM(cnt, "ref/hbca_counts.mtx"); writeLines(rownames(cnt), "ref/hbca_genes.txt")
m$cellname <- colnames(cnt); write.csv(m, "ref/hbca_meta.csv", row.names=FALSE)

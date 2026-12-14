# Real CopyKAT v1.0.8 with the paper's settings (copykat_mix.R): id.type Symbol, ngene.chr 1, win.size 25, KS.cut 0.2,
# no known-normal cells given (HBCA cells are mixed in as 'ref*'). plot.genes off (plots only).
# Usage: Rscript copykat_real.R <dir with counts.mtx genes.txt cells.txt> <n.cores>
suppressPackageStartupMessages({library(Matrix); library(copykat)})
a <- commandArgs(TRUE); d <- a[1]; nc <- as.integer(a[2])
m <- readMM(file.path(d, "counts.mtx")); rownames(m) <- readLines(file.path(d, "genes.txt")); colnames(m) <- readLines(file.path(d, "cells.txt"))
mat <- as.matrix(m); rm(m)
setwd(d)
t0 <- Sys.time()
res <- tryCatch(copykat(rawmat = mat, id.type = "Symbol", cell.line = "no", ngene.chr = 1, win.size = 25, KS.cut = 0.2,
                        sam.name = "ck", n.cores = nc, plot.genes = "FALSE"), error = function(e) e)
cat("copykat time", format(Sys.time() - t0), "\n")
if (inherits(res, "error")) { writeLines(conditionMessage(res), "ERROR.txt"); quit(status = 0) }
write.table(as.data.frame(res$prediction), "prediction.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cm <- res$CNAmat; write.table(cm[, 1:3], "bins.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
X <- as.matrix(cm[, 4:ncol(cm)]); writeLines(colnames(X), "cna_cells.txt"); writeLines(as.character(dim(X)), "cna_dim.txt")
con <- file("cna.f32", "wb"); writeBin(as.vector(X), con, size = 4); close(con)

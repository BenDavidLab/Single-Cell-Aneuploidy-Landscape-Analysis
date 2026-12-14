# Yan et al.'s single-cell aneuploidy calling (CopyKAT + Tirosh AND Leiden rules), as functions.
# Used by notebook 1 and supplement S1. Needs: Matrix, copykat, irlba, uwot, RANN, igraph.
# call_cells() reads three globals set in the notebook: CACHE (results folder), WORK (CopyKAT temp folder), N_CORES.

# ---- Tirosh rule: decide_aneuploid() from Yan et al.'s copykat_mix.R ----
decide_aneuploid <- function(X, idx_ref, idx_obs) {
  mat_obs <- X[, idx_obs, drop = FALSE]; mat_ref <- X[, idx_ref, drop = FALSE]
  # CNV score: size of the cell's copy-number profile, scaled to the 0.5-99.5% range of the reference cells
  cnv_score_ref <- sqrt(colSums(mat_ref^2, na.rm = TRUE)); cnv_score_obs <- sqrt(colSums(mat_obs^2, na.rm = TRUE))
  w <- quantile(cnv_score_ref, c(0.5 / 100, 99.5 / 100))
  cnv_score_ref <- (cnv_score_ref - w[1]) / diff(w); cnv_score_obs <- (cnv_score_obs - w[1]) / diff(w)
  # CNV correlation: with the mean profile of the 1% of observed cells with the highest score
  mat_ref[mat_ref == log2(1)] <- log2(1 + 1e-4); mat_obs[mat_obs == log2(1)] <- log2(1 + 1e-4)
  idx_top_obs <- head(order(cnv_score_obs, decreasing = TRUE), ceiling(ncol(mat_obs) / 100))
  cnv_model_obs <- rowMeans(mat_obs[, idx_top_obs, drop = FALSE], na.rm = TRUE); cnv_model_obs[is.na(cnv_model_obs)] <- 0
  cor_ref_obs   <- as.vector(cor(mat_ref, cnv_model_obs))
  cnvcor_on_obs <- as.vector(cor(mat_obs, cnv_model_obs))
  # Aneuploid if both are above the 99th percentile of the reference cells (score threshold at least 1)
  thr_score <- max(quantile(cnv_score_ref, 0.99, na.rm = TRUE), 1)
  thr_cor   <- quantile(cor_ref_obs, 0.99, na.rm = TRUE); if (is.na(thr_cor)) thr_cor <- 0.5
  is_an <- cnv_score_obs > thr_score & cnvcor_on_obs > thr_cor; is_an[is.na(is_an)] <- FALSE
  list(is_aneuploid = is_an, cnv_score = cnv_score_obs, cnv_cor = cnvcor_on_obs,
       cnv_score_ref = cnv_score_ref, cnv_cor_ref = cor_ref_obs, thr_score = unname(thr_score), thr_cor = unname(thr_cor))
}

# ---- Leiden rule: clusters of copy-number profiles with (almost) no HBCA cells ----
leiden_rule <- function(X, is_ref, seed = 1, k = 50) {
  set.seed(seed)
  pcs <- irlba::prcomp_irlba(t(X), n = 30, center = TRUE)$x
  emb <- uwot::umap(pcs, n_neighbors = 15, min_dist = 0.1, n_threads = 1, seed = seed, verbose = FALSE)
  n <- nrow(emb); nn <- RANN::nn2(emb, k = k + 1)$nn.idx[, -1]
  A <- sparseMatrix(i = rep(seq_len(n), k), j = as.vector(nn), x = 1, dims = c(n, n))
  S <- (A %*% t(A)) * A                              # shared neighbours on each nearest-neighbour edge
  S@x <- S@x / (2 * k - S@x)                         # Jaccard weight
  g <- graph_from_adjacency_matrix(S + t(S), mode = "upper", weighted = TRUE, diag = FALSE)
  res <- 0.1
  repeat {
    set.seed(seed)
    lab <- membership(cluster_leiden(g, objective_function = "modularity", resolution = res,
                                     weights = E(g)$weight, n_iterations = 2))
    if (length(unique(lab)) >= 5 || res >= 2) break
    res <- round(res + 0.1, 1)
  }
  tab <- table(lab, factor(is_ref, levels = c(FALSE, TRUE)))
  aneuploid_clusters <- rownames(tab)[tab[, "TRUE"] < 10 & tab[, "TRUE"] / rowSums(tab) <= 0.01]
  list(is_aneuploid = as.character(lab) %in% aneuploid_clusters, cluster = as.integer(lab), resolution = res)
}

# ---- CopyKAT with Yan et al.'s settings, then both rules. counts: genes x cells; HBCA columns named 'ref*' ----
call_cells <- function(counts, name) {
  f <- file.path(CACHE, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  wd <- file.path(WORK, name); dir.create(wd, recursive = TRUE, showWarnings = FALSE)
  old <- setwd(wd); on.exit(setwd(old))
  t0 <- Sys.time()
  log <- capture.output(ck <- copykat(rawmat = as.matrix(counts), id.type = "Symbol", cell.line = "no", ngene.chr = 1,
                                       win.size = 25, KS.cut = 0.2, sam.name = name, n.cores = N_CORES, plot.genes = "FALSE"))
  writeLines(grep("filtered out|genes, .* cells|WARNING|too few", log, value = TRUE))   # CopyKAT's own filter messages
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  X <- as.matrix(ck$CNAmat[, -(1:3)]); cn <- colnames(X); is_ref <- startsWith(cn, "ref")
  tir <- decide_aneuploid(X, which(is_ref), which(!is_ref))
  lei <- leiden_rule(X, is_ref)
  pred <- as.data.frame(ck$prediction); pred <- pred[pred$copykat.pred != "not.defined", ]
  cells <- data.frame(cell = cn, is_ref = is_ref, cnv_score = NA_real_, cnv_cor = NA_real_, tirosh = FALSE,
                      leiden = lei$is_aneuploid, leiden_cluster = lei$cluster,
                      copykat_own = cn %in% pred$cell.names[pred$copykat.pred == "aneuploid"])
  cells$cnv_score[!is_ref] <- tir$cnv_score; cells$cnv_cor[!is_ref] <- tir$cnv_cor
  cells$cnv_score[is_ref]  <- tir$cnv_score_ref; cells$cnv_cor[is_ref] <- tir$cnv_cor_ref
  cells$tirosh[!is_ref] <- tir$is_aneuploid
  cells$paper_call <- cells$tirosh & cells$leiden
  # a small copy of the profiles for the heat map: up to 120 cells per class, 20 bins (~4.4 Mb) per block
  chrom <- ck$CNAmat[, 1]; block <- paste(chrom, ave(seq_along(chrom), chrom, FUN = function(v) (seq_along(v) - 1) %/% 20))
  block <- factor(block, levels = unique(block))
  Xb <- t(rowsum(X, as.integer(block)) / as.vector(table(block)))
  out <- list(cells = cells, minutes = minutes, thr = c(score = tir$thr_score, cor = tir$thr_cor),
              leiden_resolution = lei$resolution, heat = Xb, heat_chrom = sub(" .*", "", levels(block)))
  saveRDS(out, f)
  unlink(wd, recursive = TRUE)
  out
}

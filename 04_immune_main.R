# =============================================================================
# Aneuploidy and the tumour microenvironment: main cohort
#
# 1. Cell-type composition; LM per immune cell type ~ AS + cancer type
# 2. Macrophages: Harmony by study, clustering, M1-like / M2-like-TAM labels vs AS
# 3. CXCL9+ / SPP1+ macrophages and the CXCL9:SPP1 ratio vs AS (Bill et al. 2023)
# 4. T-cell states vs AS
# 5. Figure 5, Figure 6 A-D and Immune Supp 1-3, 5 (Supp 4: 05_immune_validation.R;
#    spatial panels from the tables of 06_xenium_spatial)
#
# Each section is self-contained and reads the outputs of the sections before it.
# Paths are shown as ".../". Requires awk (section 3) and ghostscript (section 5).
# =============================================================================

# =============================================================================
# 1. CELL-TYPE COMPOSITION
# =============================================================================
local({
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(RColorBrewer)
library(patchwork)
library(gridExtra)
library(cowplot)
library(ragg)

options(bitmapType = "cairo")
set.seed(42)

# =============================================================================
# THEME & DIMENSIONS
# =============================================================================

graph_theme <- theme_minimal() + theme(
  axis.text        = element_text(size = 17),
  axis.title       = element_text(size = 22),
  plot.title       = element_text(hjust = 0.5, face = "bold", size = 24),
  axis.text.x      = element_text(angle = 0, size = 17),
  axis.text.y      = element_text(size = 17),
  legend.key.size  = unit(1, 'cm'),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  legend.title     = element_text(size = 17),
  legend.text      = element_text(size = 15),
  panel.border     = element_blank(),
  axis.line        = element_line(color = "black"),
  strip.text       = element_text(size = 18)
)

# =============================================================================
# TOGGLES & CONSTANTS
# =============================================================================

SOLID_TUMORS_ONLY              <- TRUE
SKIP_FILTERS                   <- FALSE
MIN_TME_CELLS_PER_SAMPLE       <- 0
MIN_MALIGNANT_CELLS_PER_SAMPLE <- 0
MAX_OTHER_PCT                  <- 40
EXCLUDE_STUDIES                <- c()
CELLTYPE_COL                   <- "cell_type_full"
SAMPLE_COL                     <- "match_id"
MALIGNANT_VAL                  <- "Malignant"
width_rec                      <- 8
height_rec                     <- 5

# =============================================================================
# CANCER TYPE COLOR PALETTE
# =============================================================================

cancer_cols <- c(
  "Brain"          = "dodgerblue4",
  "Breast"         = "deeppink3",
  "Colorectal"     = "forestgreen",
  "HN"             = "orange",
  "Head and Neck"  = "orange",
  "Hematologic"    = "red3",
  "Kidney"         = "yellow",
  "Liver"          = "bisque3",
  "Lung"           = "purple",
  "Neuroendocrine" = "lightblue",
  "Ovarian"        = "lightpink",
  "Pancreas"       = "lightgreen",
  "Pituitary"      = "darkcyan",
  "Prostate"       = "darkred",
  "Sarcoma"        = "darkorange",
  "Skin"           = "chocolate4"
)

# =============================================================================
# PATHS
# =============================================================================

merged_rds <- ".../Single_Cell/Tirosh_Analysis/All_Cells_Malignant_Clustering_1/guy_filtering_obj/results_UNFILTERED/merged_seurat.rds"

samples_file <- ".../Single_Cell/Tirosh_Data/samples_metadata_2025_06_26.csv"

meta_bulk_file <- ".../Tirosh_SC_run/pseudo_bulk_analysis_files/PseusoBulkWithoutCenterMetadata_withHighLowData.csv"

# =============================================================================
# LOAD DATA
# =============================================================================

message("\n=== Loading data ===")
if (!file.exists(merged_rds)) stop("File not found: ", merged_rds)

seu      <- readRDS(merged_rds)
all_meta <- seu@meta.data
rm(seu)
gc()

all_meta <- all_meta %>%
  mutate(
    !!sym(CELLTYPE_COL) := case_when(
      .data[[CELLTYPE_COL]] %in% c("Granulocyte", "Granulocytes", "Neutrophil") ~ "Granulocyte",
      .data[[CELLTYPE_COL]] %in% c("Lymphoid", "Lymphiod", "Myeloid", "TIL")   ~ "Immune_Other",   # "Lymphiod": typo in the Pal 2021 annotation
      .data[[CELLTYPE_COL]] %in% c("Other", "Unknown", "Unassigned")            ~ "Unassigned",
      .data[[CELLTYPE_COL]] %in% c("Dendritic", "pDC")                          ~ "Dendritic",
      TRUE ~ .data[[CELLTYPE_COL]]
    )
  )

samples_metadata <- read.csv(
  samples_file, sep = ",", stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM", check.names = FALSE
)

if (colnames(samples_metadata)[1] %in% c("", NA_character_)) {
  if (all(grepl("^\\d+$", head(samples_metadata[[1]], 10)))) {
    samples_metadata <- samples_metadata[, -1]
  } else {
    colnames(samples_metadata)[1] <- "row_id"
  }
}

samples_metadata <- samples_metadata %>%
  mutate(
    Paper    = trimws(Paper),
    Sample   = trimws(Sample),
    match_id = gsub("\\.", "_", paste(Paper, Sample, sep = "_"))
  )

meta_bulk         <- NULL
mean_as_available <- FALSE
if (file.exists(meta_bulk_file)) {
  try({
    meta_bulk <- read.csv(meta_bulk_file, row.names = 1) %>%
      mutate(
        Paper         = trimws(Paper),
        Sample        = trimws(Sample),
        underscore_id = gsub("\\.", "_", paste(Paper, Sample, sep = "_"))
      ) %>%
      select(underscore_id, Mean_AS) %>%
      distinct()
    mean_as_available <- TRUE
  }, silent = TRUE)
}

# =============================================================================
# OUTPUT DIRECTORY
# =============================================================================

if (SOLID_TUMORS_ONLY) {
  base_dir <- ".../Single_Cell/Tirosh_Analysis/All_Cells_Malignant_Clustering_2/TME_Comprehensive_Analysis_1.7_SolidOnly/"
} else {
  base_dir <- ".../Single_Cell/Tirosh_Analysis/All_Cells_Malignant_Clustering_2/TME_Comprehensive_Analysis_1.7/"
}

filter_tag <- if (SKIP_FILTERS) "unfiltered" else "filtered"
output_dir <- paste0(base_dir, "Publication_Figures_", filter_tag, "/")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("Output directory: ", output_dir)

save_publication_png <- function(plot, stem, w = width_rec, h = height_rec) {
  agg_png(paste0(output_dir, stem, ".png"), width = w, height = h, units = "in", res = 300, scaling = 1)
  print(plot)
  dev.off()
  pdf(paste0(output_dir, stem, ".pdf"), width = w, height = h)
  print(plot)
  dev.off()
}

# =============================================================================
# METADATA & BULK INTEGRATION
# =============================================================================

if (SOLID_TUMORS_ONLY) {
  message("  Filtering out Hematologic cancers...")
  samples_metadata <- samples_metadata %>%
    filter(!grepl("(?i)hematologic", Cancer_type))
}

keep_cols <- intersect(
  c("match_id", "Malignant_Mean_AS", "high_vs_low_comp"),
  colnames(samples_metadata)
)

metadata_to_merge <- samples_metadata %>%
  select(all_of(keep_cols)) %>%
  distinct(match_id, .keep_all = TRUE) %>%
  rename(sample = match_id)

if (mean_as_available && !is.null(meta_bulk)) {
  metadata_to_merge <- metadata_to_merge %>%
    left_join(meta_bulk, by = c("sample" = "underscore_id"))
  mean_as_available <- sum(!is.na(metadata_to_merge$Mean_AS)) >= 10
}

# =============================================================================
# COMPUTE CELL TYPE PERCENTAGES
# =============================================================================

all_cell_types <- unique(all_meta[[CELLTYPE_COL]][all_meta$is_malignant != MALIGNANT_VAL])
all_samples    <- unique(metadata_to_merge$sample)

malignant_counts <- all_meta %>%
  filter(is_malignant == MALIGNANT_VAL) %>%
  group_by(.data[[SAMPLE_COL]]) %>%
  summarise(n_malignant = n(), .groups = "drop") %>%
  rename(sample = all_of(SAMPLE_COL))

nonmal_counts <- all_meta %>%
  filter(is_malignant != MALIGNANT_VAL) %>%
  group_by(.data[[SAMPLE_COL]], .data[[CELLTYPE_COL]]) %>%
  summarise(n = n(), .groups = "drop") %>%
  rename(sample = all_of(SAMPLE_COL), cell_type = all_of(CELLTYPE_COL))

nonmal_totals <- all_meta %>%
  filter(is_malignant != MALIGNANT_VAL) %>%
  group_by(.data[[SAMPLE_COL]]) %>%
  summarise(n_nonmalignant = n(), .groups = "drop") %>%
  rename(sample = all_of(SAMPLE_COL))

sample_summary <- nonmal_totals %>%
  left_join(malignant_counts, by = "sample") %>%
  mutate(
    n_malignant       = ifelse(is.na(n_malignant), 0, n_malignant),
    n_total           = n_nonmalignant + n_malignant,
    percent_malignant = (n_malignant / n_total) * 100
  )

full_grid <- expand.grid(
  sample    = all_samples,
  cell_type = all_cell_types,
  stringsAsFactors = FALSE
)

nonmal_counts_complete <- full_grid %>%
  left_join(nonmal_counts, by = c("sample", "cell_type")) %>%
  mutate(n = ifelse(is.na(n), 0, n)) %>%
  left_join(sample_summary, by = "sample") %>%
  mutate(
    percent_of_nonmalignant = (n / n_nonmalignant) * 100,
    percent_of_all_cells    = (n / n_total)        * 100
  )

percent_all_cells_wide <- nonmal_counts_complete %>%
  select(sample, cell_type, percent_of_all_cells) %>%
  pivot_wider(
    names_from   = cell_type,
    values_from  = percent_of_all_cells,
    names_prefix = "pct_"
  ) %>%
  left_join(
    sample_summary %>%
      select(sample, n_nonmalignant, n_malignant, n_total, percent_malignant),
    by = "sample"
  )

sample_cancer_type <- all_meta %>%
  select(sample = all_of(SAMPLE_COL), cancer_type) %>%
  distinct()

pct_raw <- percent_all_cells_wide %>%
  left_join(sample_cancer_type, by = "sample") %>%
  left_join(metadata_to_merge,  by = "sample") %>%
  select(
    sample, cancer_type,
    n_nonmalignant, n_malignant, n_total, percent_malignant,
    Malignant_Mean_AS,
    everything()
  )

write.csv(pct_raw,
          paste0(output_dir, "cell_type_percent_of_all_cells.csv"),
          row.names = FALSE)

# =============================================================================
# APPLY FILTERS
# =============================================================================

immune_cell_names <- c(
  "B_cell", "Dendritic", "Granulocyte", "Immune_Other", "Macrophage",
  "Mast", "Monocyte", "NK_cell", "Plasma", "T_cell"
)

immune_cols <- paste0("pct_", immune_cell_names)
immune_cols <- immune_cols[immune_cols %in% colnames(pct_raw)]

data <- pct_raw %>%
  filter(!is.na(Malignant_Mean_AS)) %>%
  rowwise() %>%
  mutate(total_immune_pct = sum(c_across(all_of(immune_cols)), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(cancer_type = ifelse(cancer_type == "HN", "Head and Neck", cancer_type))

if (!SKIP_FILTERS) {
  if (length(EXCLUDE_STUDIES) > 0) {
    exclude_pattern <- paste0("^", EXCLUDE_STUDIES, collapse = "|")
    data <- data %>% filter(!grepl(exclude_pattern, sample))
  }
  data <- data %>%
    filter(n_nonmalignant >= MIN_TME_CELLS_PER_SAMPLE) %>%
    filter(n_malignant    >= MIN_MALIGNANT_CELLS_PER_SAMPLE)

  if ("pct_Unassigned" %in% colnames(data)) {
    data <- data %>% filter(pct_Unassigned <= MAX_OTHER_PCT)
  }
}

# =============================================================================
# PLOT 2 — CELL COMPOSITION BY CANCER TYPE
# =============================================================================

message("\n--- Plot 2: full composition ---")

all_pct_cols <- colnames(data)[grep("^pct_", colnames(data))]

all_pct_incl_mal <- c(
  all_pct_cols,
  if ("percent_malignant" %in% colnames(data)) "percent_malignant" else NULL
)

cancer_type_n <- data %>%
  group_by(cancer_type) %>%
  summarise(n_samples = n(), .groups = "drop")

full_long <- data %>%
  select(sample, cancer_type, all_of(all_pct_incl_mal)) %>%
  pivot_longer(cols = all_of(all_pct_incl_mal),
               names_to = "cell_type", values_to = "pct") %>%
  mutate(
    cell_type = gsub("^pct_", "", cell_type),
    cell_type = gsub("^percent_malignant$", "Malignant", cell_type),
    cell_type = case_when(
      cell_type %in% c("Ductal_1", "Ductal_2")                               ~ "Ductal",
      grepl("(?i)non[-_ ]?malignant", cell_type) | cell_type == "Unassigned" ~ "Unassigned",
      TRUE ~ cell_type
    ),
    cell_type = gsub("_", " ", cell_type)
  ) %>%
  group_by(cancer_type, sample, cell_type) %>%
  summarise(pct = sum(pct, na.rm = TRUE), .groups = "drop") %>%
  group_by(cancer_type, cell_type) %>%
  summarise(mean_pct = mean(pct, na.rm = TRUE), .groups = "drop")

bar_totals <- full_long %>%
  group_by(cancer_type) %>%
  summarise(bar_total = sum(mean_pct, na.rm = TRUE), .groups = "drop") %>%
  left_join(cancer_type_n, by = "cancer_type") %>%
  mutate(label = paste0("n=", n_samples))

# Stacking order: Malignant on top, Unassigned on bottom, rest ranked by abundance
abundance_ranking <- full_long %>%
  group_by(cell_type) %>%
  summarise(overall_mean = mean(mean_pct, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(overall_mean)) %>%
  pull(cell_type)

dynamic_cells       <- setdiff(abundance_ranking, c("Malignant", "Unassigned"))
final_order         <- c("Unassigned", rev(dynamic_cells), "Malignant")
final_order         <- intersect(final_order, unique(full_long$cell_type))
full_long$cell_type <- factor(full_long$cell_type, levels = final_order)

base_palette <- c(
  "#E31A1C", "#1F78B4", "#33A02C", "#FF7F00", "#6A3D9A",
  "#B15928", "#A6CEE3", "#FB9A99", "#FDBF6F", "#CAB2D6",
  "#FFFF33", "#01665E", "#D95F02", "#E7298A", "#66A61E",
  "#E6AB02", "#A6761D", "#666666", "#0000CD", "#DC143C",
  "#006400", "#4B0082", "#00CED1", "#8B4513", "#C71585",
  "#2E8B57", "#FF1493", "#DAA520", "#4169E1", "#8B0000",
  "#00FA9A", "#FF6347", "#9400D3", "#3CB371", "#CD853F",
  "#1E90FF", "#FF4500", "#228B22", "#DA70D6", "#B8860B"
)

color_map_plot2 <- setNames(base_palette[seq_along(dynamic_cells)], dynamic_cells)
color_map_plot2["Malignant"]  <- "#000000"
color_map_plot2["Unassigned"] <- "#CCCCCC"

cancer_order <- full_long %>%
  group_by(cancer_type) %>%
  summarise(total = sum(mean_pct, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(cancer_type)

bar_totals <- bar_totals %>%
  mutate(cancer_type = factor(cancer_type, levels = cancer_order))

p_full <- ggplot(full_long, aes(x = reorder(cancer_type, -mean_pct), y = mean_pct, fill = cell_type)) +
  geom_bar(stat = "identity", position = "stack") +
  geom_text(
    data        = bar_totals,
    aes(x = cancer_type, y = bar_total, label = label),
    inherit.aes = FALSE,
    vjust       = -0.4,
    size        = 3.25,
    fontface    = "plain"
  ) +
  scale_fill_manual(values = color_map_plot2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  graph_theme +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 11),
    legend.key.size = unit(0.3, 'cm'),
    legend.text     = element_text(size = 9),
    legend.title    = element_text(size = 10)
  ) +
  guides(fill = guide_legend(ncol = 2, reverse = TRUE)) +
  labs(x = "Cancer Type", y = "Mean % of All Cells", fill = "Cell Type")

save_publication_png(p_full, "02_composition_full_by_cancer", w = 10)

# =============================================================================
# PLOT 3 — PAN-CANCER SCATTER (pseudo-bulk Mean_AS)
# =============================================================================

message("\n--- Plot 3: pan-cancer scatter ---")

cor_total <- cor.test(data$Mean_AS, data$total_immune_pct, method = "spearman")
message("  Pan-cancer rho = ", round(cor_total$estimate, 4),
        "  p = ", signif(cor_total$p.value, 4))

present_cancer_types_p3 <- unique(data$cancer_type)
cancer_cols_p3 <- cancer_cols[names(cancer_cols) %in% present_cancer_types_p3]
missing_p3     <- setdiff(present_cancer_types_p3, names(cancer_cols_p3))
if (length(missing_p3) > 0) {
  cancer_cols_p3 <- c(cancer_cols_p3, setNames(rep("grey50", length(missing_p3)), missing_p3))
}

p_pan <- ggplot(data, aes(x = Mean_AS, y = total_immune_pct)) +
  geom_point(aes(color = cancer_type), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", col = alpha('blue', 0.5), level = 0.95) +
  stat_cor(
    method      = "spearman",
    size        = 5,
    label.y.npc = 0.95,
    label.x.npc = "right",
    hjust       = 1,
    output.type = "text",
    aes(label = paste0("rho = ", round(after_stat(r), 2), "\np ",
                       ifelse(after_stat(p) < 2.2e-16, "< 2.2e-16",
                              paste0("= ", signif(after_stat(p), 3)))))
  ) +
  scale_color_manual(values = cancer_cols_p3) +
  graph_theme +
  labs(
    x     = "Pseudo-Bulk Aneuploidy Score",
    y     = "Immune Cell Infiltration ",
    color = "Cancer Type"
  ) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    legend.key.size = unit(0.4, 'cm'),
    legend.text     = element_text(size = 9),
    legend.title    = element_text(size = 10)
  )

save_publication_png(p_pan, "03_pancancer_scatter")

# =============================================================================
# HELPERS — CORRELATION / LM FOR PLOT 5
# =============================================================================

get_cor_results <- function(columns, run_controlled = FALSE, as_col = "Malignant_Mean_AS") {
  res_df <- data.frame()
  for (col in columns) {
    cell_name <- gsub("_", " ", gsub("pct_", "", col))

    if (run_controlled) {
      try({
        fit   <- lm(as.formula(paste(col, "~", as_col, "+ cancer_type")), data = data)
        coefs <- summary(fit)$coefficients[as_col, ]
        res_df <- rbind(res_df, data.frame(
          cell_type = cell_name,
          val       = coefs["Estimate"],
          p_value   = coefs["Pr(>|t|)"],
          type      = "Controlled (LM Estimate)"
        ))
      }, silent = TRUE)
    } else {
      test <- cor.test(data[[as_col]], data[[col]], method = "spearman")
      res_df <- rbind(res_df, data.frame(
        cell_type = cell_name,
        val       = as.numeric(test$estimate),
        p_value   = test$p.value,
        type      = "spearman Rho"
      ))
    }
  }
  res_df$p_adj <- p.adjust(res_df$p_value, method = "BH")
  res_df <- res_df %>% mutate(
    sig = case_when(
      p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
      p_adj < 0.05  ~ "*",   TRUE          ~ "ns"
    )
  )
  return(res_df)
}

make_bar_plot <- function(df, ytitle, w = 10, h = 6, fname) {
  p <- ggplot(df, aes(x = reorder(cell_type, val), y = val)) +
    geom_bar(stat = "identity", aes(fill = val < 0), width = 0.7) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    coord_flip() +
    scale_fill_manual(
      values = c("TRUE" = "steelblue", "FALSE" = "firebrick"),
      guide  = "none"
    ) +
    graph_theme +
    labs(x = "Cell Type", y = ytitle) +
    theme(
      plot.title   = element_text(hjust = 0.5, face = "bold"),
      axis.title.x = element_text(hjust = 1)
    ) +
    geom_text(
      aes(label = ifelse(sig == "ns", "", sig),
          hjust = ifelse(val < 0, 1.1, -0.1)),
      size = 6
    )
  save_publication_png(p, fname, w = w, h = h)
  invisible(p)
}

# =============================================================================
# PLOT 5a — IMMUNE CELLS vs ANEUPLOIDY (cancer-type controlled, malignant-cell AS)
# =============================================================================

message("\n--- Plot 5a: immune barplot - Malignant_Mean_AS ---")

res_immune_mal <- get_cor_results(immune_cols, run_controlled = TRUE, as_col = "Malignant_Mean_AS")

make_bar_plot(
  df     = res_immune_mal,
  ytitle = "Association between Immune Cell Infiltration and\nMalignant-Cell Aneuploidy Score (LM coefficient)",
  fname  = "05a_immune_controlled_barplot_malignant_AS"
)

write.csv(res_immune_mal,
          paste0(output_dir, "05a_immune_lm_malignant_AS.csv"),
          row.names = FALSE)

# =============================================================================
# PLOT 5b — IMMUNE CELLS vs ANEUPLOIDY (cancer-type controlled, pseudo-bulk AS)
# =============================================================================

message("\n--- Plot 5b: immune barplot - pseudo-bulk Mean_AS ---")

if (mean_as_available && "Mean_AS" %in% colnames(data) &&
    sum(!is.na(data$Mean_AS)) >= 10) {

  res_immune_bulk <- get_cor_results(immune_cols, run_controlled = TRUE, as_col = "Mean_AS")

  make_bar_plot(
    df     = res_immune_bulk,
    ytitle = "Association between Immune Cell Infiltration and\nPseudo-Bulk Aneuploidy Score (LM coefficient)",
    fname  = "05b_immune_controlled_barplot_bulk_AS"
  )

  write.csv(res_immune_bulk,
            paste0(output_dir, "05b_immune_lm_bulk_AS.csv"),
            row.names = FALSE)

} else {
  message("  Skipped: Mean_AS not available or insufficient values")
}

# =============================================================================
# PLOT 6 — PSEUDO-BULK AS vs TUMOR PURITY
# =============================================================================

message("\n--- Plot 6: pseudo-bulk AS vs Purity ---")

if (mean_as_available && "Mean_AS" %in% colnames(data) &&
    sum(!is.na(data$Mean_AS) & !is.na(data$percent_malignant)) >= 10) {

  present_cancer_types_p6 <- unique(
    data$cancer_type[!is.na(data$Mean_AS) & !is.na(data$percent_malignant)]
  )
  cancer_cols_p6 <- cancer_cols[names(cancer_cols) %in% present_cancer_types_p6]
  missing_p6     <- setdiff(present_cancer_types_p6, names(cancer_cols_p6))
  if (length(missing_p6) > 0) {
    cancer_cols_p6 <- c(cancer_cols_p6, setNames(rep("grey50", length(missing_p6)), missing_p6))
  }

  p_purity_bulk <- ggplot(
    data %>% filter(!is.na(Mean_AS), !is.na(percent_malignant)),
    aes(x = percent_malignant, y = Mean_AS)
  ) +
    geom_point(aes(color = cancer_type), alpha = 0.55, size = 2) +
    geom_smooth(method = "lm", col = alpha('blue', 0.5), level = 0.95) +
    stat_cor(
      method      = "spearman",
      size        = 5,
      label.y.npc = 0.95,
      label.x.npc = "right",
      hjust       = 1,
      output.type = "text",
      aes(label = paste0("rho = ", round(after_stat(r), 2), "\np ",
                         ifelse(after_stat(p) < 2.2e-16, "< 2.2e-16",
                                paste0("= ", signif(after_stat(p), 3)))))
    ) +
    scale_color_manual(values = cancer_cols_p6, name = "Cancer Type") +
    graph_theme +
    labs(x = "Tumor Purity", y = "Pseudo-Bulk Aneuploidy Score") +
    theme(
      plot.title      = element_text(face = "bold"),
      plot.subtitle   = element_text(size = 9, color = "grey40"),
      legend.position = "right",
      legend.key.size = unit(0.4, 'cm'),
      legend.text     = element_text(size = 9),
      legend.title    = element_text(size = 10),
      axis.title.y    = element_text(hjust = 0.85)
    )

  save_publication_png(p_purity_bulk, "06_AS_vs_purity_bulk")
} else {
  message("  Skipped: Mean_AS not available or insufficient values")
}

# =============================================================================
# SUMMARY TABLES
# =============================================================================

message("\n--- Summary tables ---")

pancancer_results <- data.frame()
for (col in immune_cols) {
  test <- cor.test(data$Malignant_Mean_AS, data[[col]], method = "spearman")
  pancancer_results <- rbind(pancancer_results, data.frame(
    cell_type = gsub("pct_", "", col),
    rho       = as.numeric(test$estimate),
    p_value   = test$p.value,
    n         = nrow(data)
  ))
}
pancancer_results$p_adj <- p.adjust(pancancer_results$p_value, method = "BH")
pancancer_results       <- pancancer_results %>% arrange(rho)

write.csv(pancancer_results,
          paste0(output_dir, "pancancer_correlations_malignant_AS.csv"),
          row.names = FALSE)

lm_model <- lm(total_immune_pct ~ Malignant_Mean_AS + cancer_type, data = data)
lm_sum   <- summary(lm_model)
as_coef  <- lm_sum$coefficients["Malignant_Mean_AS", ]

write.csv(
  data.frame(
    term      = "Malignant_Mean_AS",
    estimate  = as_coef["Estimate"],
    std_error = as_coef["Std. Error"],
    t_value   = as_coef["t value"],
    p_value   = as_coef["Pr(>|t|)"],
    r_squared = lm_sum$r.squared,
    n_samples = nrow(data)
  ),
  paste0(output_dir, "lm_results_malignant_AS.csv"),
  row.names = FALSE
)

message("\n", strrep("=", 65))
message("DONE — results written to: ", output_dir)
message(strrep("=", 65), "\n")
})

# =============================================================================
# 2. MACROPHAGES: M1-LIKE / M2-LIKE-TAM
# =============================================================================
local({
# =============================================================================
# Macrophage subtype analysis vs. aneuploidy score
#
# Core question: In high-aneuploidy tumors, which macrophage subtypes
# (M1-like, M2-like/TAM) are enriched?
#
# Unit of analysis throughout: ONE ROW = ONE SAMPLE
#   - Each sample gets a subtype composition: % M1-like, % M2_like_TAM, etc.
#   - Proportions are calculated out of TOTAL CELLS per sample.
#   - These proportions are compared between High vs Low aneuploidy samples
#   - Aneuploidy = Malignant_Mean_AS from samples_metadata CSV (per sample)
#
# Follows conventions of TME_Comprehensive_Analysis pipeline:
#   - Malignant_Mean_AS only
#   - merged_seurat.rds, CELLTYPE_COL = "cell_type_full", SAMPLE_COL = "match_id"
#   - save_publication_png() PNG, filter_tag output dir
# =============================================================================

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(ggbeeswarm)
library(RColorBrewer)
library(scales)
library(pheatmap)
library(ragg)

options(bitmapType = "cairo")
options(future.globals.maxSize = 8000 * 1024^2) # Increase future limit to 8GB
set.seed(42)

# =============================================================================
# TOGGLES & SETTINGS
# =============================================================================

SOLID_TUMORS_ONLY              <- TRUE
SKIP_FILTERS                   <- FALSE
MIN_TME_CELLS_PER_SAMPLE       <- 0
MIN_MALIGNANT_CELLS_PER_SAMPLE <- 0
MAX_OTHER_PCT                  <- 40
MIN_SAMPLES_PER_CANCER_TYPE    <- 10
EXCLUDE_STUDIES                <- c()
PLOT_UMAP                      <- TRUE   # 5-panel UMAP (clusters / labels / subtype / AS group / AS)

# Minimum score margin for confident annotation.
# A cluster is "Uncertain" if:
#   (a) the winning score is <= 0  (no gene set upregulated above background), OR
#   (b) the gap between 1st and 2nd score < ANN_MIN_MARGIN
# Keep this value small so Uncertain is rare — only genuinely ambiguous clusters.
ANN_MIN_MARGIN <- 0.0

# Which annotation labels (canonical_markers names) should be collapsed into a
# single subtype for the proportion analysis / stats / plots.
# Labels absent from this map keep their original name.
# To disable collapsing entirely, set SUBTYPE_COLLAPSE <- c()
SUBTYPE_COLLAPSE <- c(
  "M2_like"   = "M2_like_TAM",
  "TAM_C1Q"   = "M2_like_TAM",
  "TAM_SPP1"  = "M2_like_TAM",
  "TAM_ISG15" = "M2_like_TAM",
  "TAM_FN1"   = "M2_like_TAM"
)

# =============================================================================
# COLUMN NAMES  (identical to main pipeline)
# =============================================================================

CELLTYPE_COL  <- "cell_type_full"
SAMPLE_COL    <- "match_id"
MALIGNANT_VAL <- "Malignant"

# =============================================================================
# PATHS
# =============================================================================

if (SOLID_TUMORS_ONLY) {
  base_dir <- paste0(
    ".../Single_Cell/Tirosh_Analysis/",
    "All_Cells_Malignant_Clustering_2/",
    "TME_Comprehensive_Analysis_1.7_SolidOnly/"
  )
} else {
  base_dir <- paste0(
    ".../Single_Cell/Tirosh_Analysis/",
    "All_Cells_Malignant_Clustering_2/",
    "TME_Comprehensive_Analysis_1.7/"
  )
}

merged_rds <- paste0(
  ".../Single_Cell/Tirosh_Analysis/",
  "All_Cells_Malignant_Clustering_1/guy_filtering_obj/",
  "results_UNFILTERED/merged_seurat.rds"
)

samples_file <- paste0(
  ".../Single_Cell/Tirosh_Data/",
  "samples_metadata_2025_06_26.csv"
)

filter_tag <- if (SKIP_FILTERS) "unfiltered" else "filtered"
# Clustering resolution. 0.3 = published analysis. Override with SUBTYPE_RES=0.5 (env var);
# any value other than 0.3 writes to a separate "_res<value>" folder and reuses the
# clustered object cached by the 0.3 run (both resolutions are stored in it).
DEFAULT_RES <- as.numeric("0.5")
# Harmony batch variable(s). Published analysis = "cancer_type". SUBTYPE_HARMONY=study
# integrates by study instead (robustness check: 9/18 published clusters are single-study);
# it re-clusters into its own tagged folder with its own cache, published outputs untouched.
HARMONY_VARS <- strsplit("study", ",")[[1]]
harm_tag    <- if (identical(HARMONY_VARS, "cancer_type")) "" else
  paste0("_harmony_", paste(HARMONY_VARS, collapse = "_"))
res_tag     <- paste0(harm_tag, if (DEFAULT_RES == 0.3) "" else paste0("_res", DEFAULT_RES))
mac_dir     <- paste0(base_dir, "Macrophages/")   # all macrophage analyses live here
output_dir  <- paste0(mac_dir, "Macrophage_Subtype_Analysis_", filter_tag, res_tag, "_onesided/")
# clustered-object cache: shared across resolutions, separate per Harmony variable
cache_dir   <- paste0(mac_dir, "Macrophage_Subtype_Analysis_", filter_tag, harm_tag, "/")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Composition table from publication_figures_comb (used for pct_Unassigned filter)
composition_file <- paste0(base_dir, "Publication_Figures_", filter_tag, "",
                           "/cell_type_percent_of_all_cells.csv")

message("Output directory : ", output_dir)

# =============================================================================
# THEME & DIMENSIONS  — identical to the composition section
# =============================================================================

guy_graph = theme_minimal() + theme(axis.text=element_text(size=17),
                                    axis.title=element_text(size=22),
                                    plot.title = element_text(hjust=0.5, face="bold", size=24),
                                    axis.text.x = element_text(angle = 0, size = 17),
                                    axis.text.y = element_text(size = 17),
                                    legend.key.size = unit(1, 'cm'),
                                    panel.grid.major = element_blank(),
                                    panel.grid.minor = element_blank(),
                                    legend.title = element_text(size=17), # 13 the legend title size
                                    legend.text = element_text(size = 15),
                                    panel.border = element_blank(), # add Axes lines after theme_minimal
                                    axis.line = element_line(color = "black"),
                                    strip.text = element_text(size = 18)) # for stratified boxploT

width_square <- 6
height_square <- 6
width_rec  <- 8
height_rec <- 5

# =============================================================================
# HELPER — save plot as PNG + PDF  (matches the composition section)
# =============================================================================

save_publication_png <- function(plot, stem, w = width_rec, h = height_rec) {
  filename <- paste0(output_dir, stem, ".png")
  agg_png(filename, width = w, height = h, units = "in", res = 300, scaling = 1)
  print(plot)
  dev.off()
  message("Saved: ", stem)
}

make_bar_plot <- function(df, ytitle, title, w = 10, h = 6, fname) {
  p <- ggplot(df, aes(x = reorder(cell_type, val), y = val)) +
    geom_bar(stat = "identity", aes(fill = val < 0), width = 0.7) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    coord_flip() +
    scale_fill_manual(
      values = c("TRUE" = "steelblue", "FALSE" = "firebrick"),
      guide  = "none"
    ) +
    guy_graph +
    labs(x = "Macrophage Subtype", y = ytitle) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold")) +
    geom_text(
      aes(label = ifelse(sig == "ns", "", sig),
          hjust = ifelse(val < 0, 1.1, -0.1)),
      size = 6
    )
  save_publication_png(p, fname, w = w, h = h)
  invisible(p)
}

# =============================================================================
# STEP 1 — LOAD DATA
# =============================================================================

message("\n=== Step 1: Loading data ===")

seu <- readRDS(merged_rds)
DefaultAssay(seu) <- "RNA"
message("  Total cells: ", ncol(seu))

# Load sample metadata — extract Malignant_Mean_AS per sample
samples_metadata <- read.csv(
  samples_file, sep = ",", stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM", check.names = FALSE
)
if (colnames(samples_metadata)[1] %in% c("", NA_character_)) {
  samples_metadata <- samples_metadata[, -1]
}

samples_metadata <- samples_metadata %>%
  mutate(
    Paper    = trimws(Paper),
    Sample   = trimws(Sample),
    match_id = gsub("\\.", "_", paste(Paper, Sample, sep = "_"))
  )

if (SOLID_TUMORS_ONLY) {
  samples_metadata <- samples_metadata %>%
    filter(!grepl("(?i)hematologic", Cancer_type, perl = TRUE))
}

# One AS value per sample
as_per_sample <- samples_metadata %>%
  select(match_id, Malignant_Mean_AS) %>%
  filter(!is.na(Malignant_Mean_AS)) %>%
  distinct(match_id, .keep_all = TRUE)

message("  Samples with Malignant_Mean_AS: ", nrow(as_per_sample))

# Filter: drop samples with >MAX_OTHER_PCT% unassigned cells (mirrors publication_figures_comb)
if (!SKIP_FILTERS && file.exists(composition_file)) {
  pct_table <- read.csv(composition_file, stringsAsFactors = FALSE, check.names = FALSE)
  if ("pct_Unassigned" %in% colnames(pct_table)) {
    keep_samples <- pct_table %>%
      filter(pct_Unassigned <= MAX_OTHER_PCT) %>%
      pull(sample)
    n_before <- nrow(as_per_sample)
    as_per_sample <- as_per_sample %>% filter(match_id %in% keep_samples)
    message("  Unassigned filter (<=", MAX_OTHER_PCT, "%): kept ",
            nrow(as_per_sample), " of ", n_before, " samples")
  } else {
    warning("composition_file found but has no pct_Unassigned column — skipping filter")
  }
} else if (!SKIP_FILTERS) {
  warning("composition_file not found — skipping Unassigned filter: ", composition_file)
}

# =============================================================================
# STEP 2 — ATTACH AS TO SEURAT, SUBSET TO MACROPHAGES
# =============================================================================

message("\n=== Step 2: Subsetting to macrophages ===")

# Attach AS to cells via match() — avoids rownames round-trip
idx <- match(seu@meta.data[[SAMPLE_COL]], as_per_sample$match_id)
seu@meta.data$Malignant_Mean_AS <- as_per_sample$Malignant_Mean_AS[idx]

message("  Cells with Malignant_Mean_AS: ",
        sum(!is.na(seu@meta.data$Malignant_Mean_AS)))

mac <- subset(seu, subset = cell_type_full == "Macrophage")

# Save total cells per sample before removing full object
total_cells_per_sample <- seu@meta.data %>%
  group_by(sample = .data[[SAMPLE_COL]]) %>%
  summarise(total_cells = n(), .groups = "drop")

rm(seu); gc()

message("  Macrophage cells: ", ncol(mac))

# Drop cells from samples without an AS score
keep_cells <- rownames(mac@meta.data)[!is.na(mac@meta.data$Malignant_Mean_AS)]
mac        <- subset(mac, cells = keep_cells)
message("  Macrophages with AS score: ", ncol(mac))

mac@meta.data$cancer_type <- ifelse(
  mac@meta.data$cancer_type == "HN", "Head and Neck", mac@meta.data$cancer_type
)
if (!"study" %in% colnames(mac@meta.data)) {
  mac@meta.data$study <- sub("^([A-Za-z]+_[0-9]{4}_[A-Za-z]+).*$", "\\1", mac@meta.data[[SAMPLE_COL]])
  message("  'study' column missing — derived from match_id prefix")
}


# =============================================================================
# STEP 3 — HARMONY INTEGRATION + UNSUPERVISED CLUSTERING
#
# Group.by cancer_type removes tissue-of-origin batch effects while
# preserving shared macrophage biology across tissues.
# Clustering is done before any marker scoring — labels are assigned
# post-hoc so clusters are not defined by the genes we will test.
# =============================================================================

library(harmony)

CLUSTER_RESOLUTIONS <- c(0.3, 0.5)  # inspect both; pick after dotplot review
# DEFAULT_RES is set in the PATHS block (SUBTYPE_RES env var, default 0.3)

mac_rds <- paste0(cache_dir, "mac_clustered.rds")

message("\n=== Step 3: Harmony integration + clustering ===")

res_col_needed <- paste0("cluster_res", DEFAULT_RES)
cache_ok <- file.exists(mac_rds) &&
  (res_col_needed %in% colnames(readRDS(mac_rds)@meta.data))

if (cache_ok) {
  message("  Found cached object with res=", DEFAULT_RES, " — loading: ", mac_rds)
  mac <- readRDS(mac_rds)
} else {
  if (file.exists(mac_rds))
    message("  Cache missing resolution ", DEFAULT_RES, " — re-clustering")
  mac <- mac %>%
    NormalizeData(verbose = FALSE) %>%
    FindVariableFeatures(nfeatures = 2000, verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(npcs = 30, verbose = FALSE)
  
  message("  Running Harmony (group.by.vars = ", paste(HARMONY_VARS, collapse = " + "), ")...")
  mac <- RunHarmony(
    mac,
    group.by.vars  = HARMONY_VARS,
    reduction      = "pca",
    reduction.save = "harmony",
    verbose        = FALSE
  )
  
  mac <- FindNeighbors(mac, reduction = "harmony", dims = 1:20, verbose = FALSE)
  
  for (res in CLUSTER_RESOLUTIONS) {
    mac <- FindClusters(mac, resolution = res, verbose = FALSE)
    col <- paste0("cluster_res", res)
    mac@meta.data[[col]] <- mac@meta.data$seurat_clusters
    message("  Resolution ", res, ": ",
            length(unique(mac@meta.data$seurat_clusters)), " clusters")
  }
  
  mac <- RunUMAP(mac, reduction = "harmony", dims = 1:20, verbose = FALSE)
  
  message("  Saving clustered object to: ", mac_rds)
  saveRDS(mac, mac_rds)
}

# Default resolution used for all downstream steps
Idents(mac) <- paste0("cluster_res", DEFAULT_RES)
mac@meta.data$mac_cluster <- mac@meta.data[[paste0("cluster_res", DEFAULT_RES)]]
all_clusters <- levels(mac@meta.data$mac_cluster)
n_clusters   <- length(all_clusters)

message("  Using resolution ", DEFAULT_RES, " (", n_clusters, " clusters) for downstream analysis")
message("  Cell counts per cluster:")
print(table(mac@meta.data$mac_cluster))

# =============================================================================
# STEP 4 — POST-HOC CLUSTER ANNOTATION
#
# Canonical marker gene sets scored AFTER clustering.
# Each cluster receives the label of the canonical type with the highest
# mean module score — this is annotation evidence, not the clustering basis.
# =============================================================================

message("\n=== Step 4: Post-hoc cluster annotation ===")

canonical_markers <- list(

  # Azizi 2018 + Cheng 2021 — M1/M2 from Table S5
  M1_like = c(
    "CXCL9",   "CXCL10",  "CXCL11",
    "IL1A",    "IL1B",    "IL6",     "TNF",
    "CD80",    "CD86",    "CD40",
    "IRF5",    "IRF1",    "IDO1",    "CCL5",
    "HLA-DRA", "HLA-DRB1"
  ),

  M2_like = c(
    "CD163",   "MRC1",    "MSR1",    "CSF1R",
    "CD274",   "PDCD1LG2","CD276",   "VTCN1",
    "IL4R",    "IL1RN",   "IL1R2",   "CD200R1",
    "CCL4",    "CCL13",   "CCL17",   "CCL18",   "CCL22",
    "VEGFA",   "CTSA",    "CTSB",    "CTSD",
    "TGFB1",   "MMP9",    "MMP14",   "MMP19",   "FN1",
    "CLEC7A",  "LYVE1",   "IRF4",    "TNFSF12"
  ),

  # TAM subpopulations — Cheng 2021 Cell main text
  TAM_C1Q   = c("C1QA",  "C1QB",   "C1QC"),
  TAM_SPP1  = c("SPP1",  "GPNMB",  "FABP5"),
  TAM_ISG15 = c("ISG15", "IFIT1",  "IFITM1", "CXCL10", "CASP1", "TNFSF10"),
  TAM_FN1   = c("FN1")   # single-gene; score will be noisy
)



# Deduplicate each list (duplicate genes get double-weighted in AddModuleScore)
canonical_markers <- lapply(canonical_markers,
                            function(g) unique(intersect(g, rownames(mac))))

mac <- AddModuleScore(mac, features = canonical_markers, name = "AnnScore_")
ann_cols <- grep("^AnnScore_", colnames(mac@meta.data), value = TRUE)
ann_cols <- ann_cols[seq_along(canonical_markers)]
names(ann_cols) <- names(canonical_markers)

# Mean score per cluster for each marker set
cluster_scores <- mac@meta.data %>%
  group_by(cluster = mac_cluster) %>%
  summarise(across(all_of(unname(ann_cols)), mean, na.rm = TRUE),
            .groups = "drop")
colnames(cluster_scores)[-1] <- names(canonical_markers)

write.csv(cluster_scores,
          paste0(output_dir, "cluster_annotation_scores.csv"),
          row.names = FALSE)

message("  Cluster annotation scores (review to verify labels):")
print(cluster_scores)

# Assign label = type with highest mean score per cluster.
# Label is "Uncertain" if:
#   - winning score <= 0  (no gene set upregulated), OR
#   - margin between 1st and 2nd score < ANN_MIN_MARGIN  (nearly tied)
cluster_labels <- cluster_scores %>%
  pivot_longer(-cluster, names_to = "type", values_to = "score") %>%
  group_by(cluster) %>%
  arrange(desc(score), .by_group = TRUE) %>%
  summarise(
    top_type   = first(type),
    top_score  = first(score),
    sec_score  = nth(score, 2),
    margin     = top_score - sec_score,
    .groups    = "drop"
  ) %>%
  mutate(label = case_when(
    top_score <= 0        ~ "Uncertain",
    margin < ANN_MIN_MARGIN ~ "Uncertain",
    TRUE                  ~ top_type
  ))

message("  Cluster annotation (margin threshold = ", ANN_MIN_MARGIN, "):")
print(cluster_labels %>% select(cluster, label, top_score, margin))

message("  Cluster label assignments:")
print(cluster_labels)
label_map <- setNames(cluster_labels$label, as.character(cluster_labels$cluster))
mac@meta.data$mac_label <- label_map[as.character(mac@meta.data$mac_cluster)]

# Study mixing per cluster (batch diagnostic)
study_mix <- mac@meta.data %>% count(cluster = mac_cluster, study, name = "n_cs") %>%
  group_by(cluster) %>%
  summarise(n = sum(n_cs), n_studies = n(), top_study = study[which.max(n_cs)],
            top_study_pct = round(100 * max(n_cs) / sum(n_cs), 1), .groups = "drop") %>%
  left_join(cluster_labels %>% select(cluster, label), by = "cluster")
write.csv(study_mix, paste0(output_dir, "cluster_study_mixing.csv"), row.names = FALSE)
message("  Study mixing per cluster:"); print(as.data.frame(study_mix))

# Initialize subtype as label
mac@meta.data$mac_subtype <- mac@meta.data$mac_label

# Collapse subtypes based on TOGGLES & SETTINGS
if (length(SUBTYPE_COLLAPSE) > 0) {
  for (st in names(SUBTYPE_COLLAPSE)) {
    mac@meta.data$mac_subtype[mac@meta.data$mac_subtype == st] <- SUBTYPE_COLLAPSE[[st]]
  }
}

# per-cell labels, read by the CXCL9/SPP1 section
write.csv(data.frame(cell = colnames(mac), mac_label = mac@meta.data$mac_label, mac_subtype = mac@meta.data$mac_subtype),
          paste0(output_dir, "per_cell_subtype_labels.csv"), row.names = FALSE)

all_subtypes <- sort(unique(na.omit(mac@meta.data$mac_subtype)))
n_subtypes   <- length(all_subtypes)
message("  Subtypes present (", n_subtypes, "): ",
        paste(all_subtypes, collapse = ", "))

# =============================================================================
# STEP 5 — BUILD SAMPLE-LEVEL PROPORTION TABLE (one row per sample x subtype)
# =============================================================================

message("\n=== Step 5: Building sample-level proportion table ===")

# Full sample universe: all samples with an AS score (including those with 0 macrophages)
all_samples_meta <- as_per_sample %>%
  rename(sample = match_id) %>%
  left_join(
    samples_metadata %>%
      mutate(sample = gsub("\\.", "_", paste(Paper, Sample, sep = "_"))) %>%
      distinct(sample, Cancer_type) %>%
      rename(cancer_type = Cancer_type),
    by = "sample"
  )

# Aggregate by subtype
cell_counts <- mac@meta.data %>%
  filter(!is.na(mac_subtype)) %>%
  group_by(sample = .data[[SAMPLE_COL]], mac_subtype) %>%
  summarise(n_cells = n(), .groups = "drop")

sample_totals <- cell_counts %>%
  group_by(sample) %>%
  summarise(total_mac = sum(n_cells), .groups = "drop")

sample_props <- expand.grid(
  sample      = all_samples_meta$sample,   # full universe, including 0-mac samples
  mac_subtype = factor(all_subtypes, levels = all_subtypes),
  stringsAsFactors = FALSE
) %>%
  left_join(cell_counts,            by = c("sample", "mac_subtype")) %>%
  left_join(sample_totals,          by = "sample") %>%
  left_join(total_cells_per_sample, by = "sample") %>%
  mutate(
    n_cells     = replace_na(n_cells, 0),
    total_mac   = replace_na(total_mac, 0),
    total_cells = replace_na(total_cells, 0),
    prop        = ifelse(total_cells == 0, 0, n_cells / total_cells)
  ) %>%
  left_join(all_samples_meta, by = "sample") %>%
  filter(!is.na(cancer_type)) %>%   # drop samples missing cancer type metadata
  group_by(cancer_type) %>%
  mutate(
    as_q30 = quantile(Malignant_Mean_AS, 0.30, na.rm = TRUE),
    as_q70 = quantile(Malignant_Mean_AS, 0.70, na.rm = TRUE),
    aneuploidy_group = factor(case_when(
      Malignant_Mean_AS >= as_q70 ~ "High",
      Malignant_Mean_AS <= as_q30 ~ "Low",
      TRUE                        ~ "Intermediate"
    ), levels = c("Low", "Intermediate", "High"))
  ) %>%
  ungroup()

n_samples <- length(unique(sample_props$sample))
message("  Samples in table: ", n_samples)
message("  High aneuploidy: ",
        length(unique(sample_props$sample[sample_props$aneuploidy_group == "High"])))
message("  Intermediate aneuploidy: ",
        length(unique(sample_props$sample[sample_props$aneuploidy_group == "Intermediate"])))
message("  Low aneuploidy: ",
        length(unique(sample_props$sample[sample_props$aneuploidy_group == "Low"])))

# Create a wide version of the table specifically for exporting
sample_props_wide <- sample_props %>%
  
  # Standardize the subtype names for cleaner column headers
  mutate(
    mac_subtype = case_when(
      mac_subtype == "M1_like" ~ "M1",
      mac_subtype == "M2_like_TAM" ~ "M2_Tam",
      mac_subtype == "Uncertain" ~ "Uncertain",
      TRUE ~ mac_subtype
    )
  ) %>%
  
  # Pivot the table to have one row per sample
  pivot_wider(
    names_from = mac_subtype,
    values_from = c(n_cells, prop),
    values_fill = list(n_cells = 0, prop = 0)
  ) %>%
  
  # Rename columns to match the requested format
  rename(
    n_M1 = n_cells_M1,
    n_M2_Tam = n_cells_M2_Tam,
    n_Uncertain = n_cells_Uncertain,
    `%M1` = prop_M1,
    `%M2_Tam` = prop_M2_Tam,
    `%Uncertain` = prop_Uncertain
  ) %>%
  
  # Reorder columns: sample, then the new subtype columns, then everything else
  select(sample, starts_with("n_"), starts_with("%"), everything())

# Save the wide format to CSV
write.csv(sample_props_wide,
          paste0(output_dir, "sample_subtype_proportions.csv"),
          row.names = FALSE)

# =============================================================================
# STEP 6 — STATISTICAL ANALYSIS
# =============================================================================

message("\n=== Step 6: Statistical analysis ===")

# Wilcoxon: High vs Low per subtype
wilcox_res <- sample_props %>%
  filter(aneuploidy_group %in% c("High", "Low")) %>%
  group_by(mac_subtype) %>%
  summarise(
    n_high    = sum(aneuploidy_group == "High"),
    n_low     = sum(aneuploidy_group == "Low"),
    mean_high = mean(prop[aneuploidy_group == "High"], na.rm = TRUE),
    mean_low  = mean(prop[aneuploidy_group == "Low"],  na.rm = TRUE),
    p_value   = tryCatch(
      wilcox.test(prop[aneuploidy_group == "High"], prop[aneuploidy_group == "Low"], alternative = "greater")$p.value,  # one-sided: High > Low
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    sig   = case_when(
      p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
      p_adj < 0.05  ~ "*",   TRUE         ~ "ns"
    )
  )

write.csv(wilcox_res,
          paste0(output_dir, "wilcoxon_subtype_high_vs_low.csv"),
          row.names = FALSE)

message("  Wilcoxon results:")
print(wilcox_res %>% select(mac_subtype, mean_high, mean_low, p_adj, sig))

# Cancer-type-controlled LM per subtype
lm_res <- lapply(all_subtypes, function(st) {
  df_s <- sample_props %>%
    filter(mac_subtype == st,
           !is.na(Malignant_Mean_AS),
           !is.na(cancer_type))
  if (nrow(df_s) < 10) return(NULL)
  tryCatch({
    fit   <- lm(prop ~ Malignant_Mean_AS + cancer_type, data = df_s)
    coefs <- summary(fit)$coefficients["Malignant_Mean_AS", ]
    data.frame(
      subtype  = st,
      estimate = coefs[["Estimate"]],
      p_value  = coefs[["Pr(>|t|)"]]
    )
  }, error = function(e) NULL)
}) %>%
  bind_rows() %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    sig   = case_when(
      p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
      p_adj < 0.05  ~ "*",   TRUE         ~ "ns"
    )
  )

write.csv(lm_res,
          paste0(output_dir, "lm_subtype_cancer_controlled.csv"),
          row.names = FALSE)

message("  LM results:")
print(lm_res %>% select(subtype, estimate, p_adj, sig))

# =============================================================================
# RECODE SUBTYPE DISPLAY NAMES
# =============================================================================

display_names <- c("M1_like" = "M1-like", "M2_like_TAM" = "M2-like/TAM")
recode_subtype <- function(x) ifelse(x %in% names(display_names), display_names[x], x)

sample_props$mac_subtype  <- recode_subtype(sample_props$mac_subtype)
wilcox_res$mac_subtype    <- recode_subtype(wilcox_res$mac_subtype)
lm_res$subtype            <- recode_subtype(lm_res$subtype)
all_subtypes              <- recode_subtype(all_subtypes)
mac@meta.data$mac_subtype <- recode_subtype(mac@meta.data$mac_subtype)
mac@meta.data$mac_label   <- recode_subtype(mac@meta.data$mac_label)

# =============================================================================
# COLOURS
# =============================================================================

cluster_pal <- setNames(
  colorRampPalette(brewer.pal(min(n_clusters, 12), "Paired"))(n_clusters),
  all_clusters
)

# General subtype palette (UMAP labels, boxplots)
subtype_colors <- setNames(scales::hue_pal()(length(all_subtypes)), all_subtypes)
subtype_colors["Uncertain"] <- "#AAAAAA"
label_colors <- subtype_colors  # alias for UMAP plot 1b

# Specific colors for plots 03a and 04
subtype_colors_034 <- c("M1-like" = "#e2a150", "M2-like/TAM" = "#dfa9df", "Uncertain" = "#AAAAAA")
for (s in setdiff(all_subtypes, names(subtype_colors_034))) {
  subtype_colors_034[s] <- subtype_colors[s]
}

group_colors <- c("High" = "#004D40", "Low" = "#B2DFDB", "Intermediate" = "#26A69A")

# =============================================================================
# PLOT 1 — UMAP (5 panels)   (set PLOT_UMAP <- FALSE in TOGGLES to skip)
#   1a: clusters (data-driven)
#   1b: post-hoc annotation labels (fine)
#   1c: collapsed subtype (M1-like vs M2-like/TAM)
#   1d: aneuploidy group (High / Low)
#   1e: continuous Malignant_Mean_AS
# =============================================================================

if (PLOT_UMAP) {
  message("\n--- Plot 1: UMAP combined ---")
  library(patchwork)

  group_per_sample <- sample_props %>% distinct(sample, aneuploidy_group)
  idx2 <- match(mac@meta.data[[SAMPLE_COL]], group_per_sample$sample)
  mac@meta.data$aneuploidy_group <- group_per_sample$aneuploidy_group[idx2]

  # Palette covering every fine label actually present (TAM_* are not in label_colors)
  fine_labels <- sort(unique(mac@meta.data$mac_label))
  fine_pal <- c("M1-like" = "#e2a150", "M2_like" = "#dfa9df", "TAM_C1Q" = "#7570b3",
                "TAM_SPP1" = "#e7298a", "TAM_ISG15" = "#66a61e", "TAM_FN1" = "#a6761d",
                "Uncertain" = "#AAAAAA")
  for (l in setdiff(fine_labels, names(fine_pal))) fine_pal[l] <- "#1b9e77"

  umap_theme <- guy_graph + theme(
    axis.text  = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    axis.line  = element_blank(),
    panel.border = element_blank()
  )

  p1a <- DimPlot(mac, group.by = "mac_cluster", cols = cluster_pal, pt.size = 0.3,
                 label = TRUE, label.size = 6, repel = TRUE) +
    labs(title = paste0("Clusters (res ", DEFAULT_RES, ")"), subtitle = NULL) + umap_theme +
    theme(legend.position = "none")

  p1b <- DimPlot(mac, group.by = "mac_label", cols = fine_pal[fine_labels],
                 pt.size = 0.3, na.value = "grey85") +
    labs(title = "Annotation (fine)", subtitle = NULL) + umap_theme

  p1c <- DimPlot(mac, group.by = "mac_subtype", cols = subtype_colors_034,
                 pt.size = 0.3, na.value = "grey85") +
    labs(title = "Subtype (collapsed)", subtitle = NULL) + umap_theme

  p1d <- DimPlot(mac, group.by = "aneuploidy_group", cols = group_colors,
                 pt.size = 0.3, na.value = "grey85") +
    labs(title = "Aneuploidy Group", subtitle = NULL) + umap_theme

  p1e <- FeaturePlot(mac, features = "Malignant_Mean_AS", pt.size = 0.3) +
    scale_color_gradient2(
      low      = "#1F77B4", mid = "white", high = "#D62728",
      midpoint = median(mac@meta.data$Malignant_Mean_AS, na.rm = TRUE),
      name = "AS"
    ) +
    labs(title = "Aneuploidy Score", subtitle = NULL) + umap_theme

  p1f <- DimPlot(mac, group.by = "study", pt.size = 0.3, shuffle = TRUE) +
    labs(title = "Study", subtitle = NULL) + umap_theme +
    theme(legend.text = element_text(size = 11)) +
    guides(color = guide_legend(override.aes = list(size = 5), ncol = 1))
  save_publication_png((p1a | p1b | p1c) / (p1d | p1e | p1f),
                       "01_umap_combined", w = 24, h = 13)
}

# =============================================================================
# PLOT 3a — STACKED BAR
# =============================================================================

message("\n--- Plot 3a: stacked bar ---")

stack_df <- sample_props %>%
  filter(aneuploidy_group %in% c("High", "Low"), total_cells > 0) %>%
  group_by(aneuploidy_group, mac_subtype) %>%
  summarise(mean_prop = mean(prop, na.rm = TRUE), .groups = "drop")

p3a <- ggplot(stack_df,
              aes(x = aneuploidy_group, y = mean_prop, fill = mac_subtype)) +
  geom_bar(stat = "identity", width = 0.55,
           color = "white", linewidth = 0.3) +
  scale_fill_manual(values = subtype_colors_034, name = "Macrophage Subtype") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.03))) +
  labs(title = NULL, x = "Aneuploidy Group", y = "Mean % of All Cells") +
  guy_graph

save_publication_png(p3a, "03a_subtype_stacked_bar")

# =============================================================================
# PLOT 3b — BOXPLOTS
# =============================================================================

message("\n--- Plot 3b: violin+boxplot ---")

p3b <- ggplot(
  sample_props %>% filter(aneuploidy_group %in% c("High", "Low"), total_cells > 0, mac_subtype != "Uncertain"),
  aes(x = aneuploidy_group, y = prop, fill = aneuploidy_group)
) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.1, color = "black", outlier.shape = NA) +
  geom_beeswarm(aes(color = aneuploidy_group), size = 1.2, alpha = 0.5, cex = 2) +
  stat_compare_means(
    method      = "wilcox.test",
    comparisons = list(c("Low", "High")),
    label       = "p.format",
    method.args = list(alternative = "less"),  # one-sided: comparison is (Low, High), so "less" = High > Low
    size        = 5
  ) +
  facet_wrap(~ mac_subtype, scales = "free_y") +
  scale_fill_manual(
    values = group_colors,
    breaks = c("High", "Low"),
    labels = c("High AS", "Low AS"),
    name   = "Sample AS"
  ) +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_x_discrete(labels = c("Low" = "Low AS", "High" = "High AS")) +
  scale_y_continuous(labels = label_percent()) +
  labs(title = NULL, x = "Aneuploidy Group", y = "% of All Cells") +
  guy_graph +
  theme(legend.position = "right")

save_publication_png(p3b, "03b_subtype_boxplots", w = 10, h = 5.5)

# =============================================================================
# PLOT 4 — SCATTER
# =============================================================================

message("\n--- Plot 4: scatter ---")

cor_labels_04 <- sample_props %>%
  filter(total_cells > 0, mac_subtype != "Uncertain", !is.na(Malignant_Mean_AS)) %>%
  group_by(mac_subtype) %>%
  summarise(
    r = cor(Malignant_Mean_AS, prop, use = "complete.obs"),
    p = cor.test(Malignant_Mean_AS, prop)$p.value,
    .groups = "drop"
  ) %>%
  mutate(label = paste0("rho = ", round(r, 2), "\np ", ifelse(p < 2.2e-16, "< 2.2e-16", paste0("= ", signif(p, 3)))))

p4 <- ggplot(
  sample_props %>% filter(total_cells > 0, mac_subtype != "Uncertain"),
  aes(x = Malignant_Mean_AS, y = prop, color = mac_subtype)
) +
  geom_point(alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", col = alpha("blue", 0.5), level = 0.95) +
  geom_text(data = cor_labels_04,
            aes(x = Inf, y = Inf, label = label),
            hjust = 1.05, vjust = 1.5,
            inherit.aes = FALSE, size = 5) +
  facet_wrap(~ mac_subtype, scales = "free_y") +
  scale_color_manual(values = subtype_colors_034, guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = NULL, x = "Malignant-Cell Aneuploidy Score", y = "% of All Cells") +
  guy_graph

save_publication_png(p4, "04_subtype_proportion_vs_AS")

# =============================================================================
# PLOT 5 — LM BARPLOT
# =============================================================================

message("\n--- Plot 5: LM barplot ---")

p5 <- ggplot(lm_res %>% filter(subtype != "Uncertain"),
             aes(x = reorder(subtype, estimate), y = estimate,
                 fill = estimate > 0)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(aes(label = ifelse(sig == "ns", "", sig),
                hjust = ifelse(estimate < 0, 1.1, -0.1)),
            size = 6) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"),
                    guide  = "none") +
  labs(
    title = NULL,
    x     = "Macrophage Subtype",
    y     = "Association between Macrophage Subtype Infiltration\nand Malignant-Cell Aneuploidy Score (LM coefficient)"
  ) +
  guy_graph +
  theme(axis.title.x = element_text(hjust = 1, size = 20))

save_publication_png(p5, "05_lm_subtype_barplot")

# =============================================================================
# PLOT 6 — ALL IMMUNE CELLS + MACROPHAGE SUBTYPES (05a style, Macrophage expanded)
# Identical to publication_figures_comb Plot 05a but replaces the broad
# "Macrophage" bar with M1-like / M2-like/TAM subtypes.
# =============================================================================

message("\n--- Plot 6: immune + macrophage subtypes LM barplot ---")

immune_cell_names_06 <- c(
  "B_cell", "Dendritic", "Granulocyte", "Immune_Other",
  "Mast", "Monocyte", "NK_cell", "Plasma", "T_cell"
)

if (file.exists(composition_file)) {
  pct_data <- read.csv(composition_file, stringsAsFactors = FALSE,
                       check.names = FALSE) %>%
    filter(!is.na(Malignant_Mean_AS)) %>%
    mutate(cancer_type = ifelse(cancer_type == "HN", "Head and Neck", cancer_type))

  if (!SKIP_FILTERS) {
    if (length(EXCLUDE_STUDIES) > 0) {
      exclude_pattern <- paste0("^", EXCLUDE_STUDIES, collapse = "|")
      pct_data <- pct_data %>% filter(!grepl(exclude_pattern, sample))
    }
    pct_data <- pct_data %>%
      filter(n_nonmalignant >= MIN_TME_CELLS_PER_SAMPLE,
             n_malignant    >= MIN_MALIGNANT_CELLS_PER_SAMPLE)
    if ("pct_Unassigned" %in% colnames(pct_data))
      pct_data <- pct_data %>% filter(pct_Unassigned <= MAX_OTHER_PCT)
  }

  immune_cols_06 <- paste0("pct_", immune_cell_names_06)
  immune_cols_06 <- immune_cols_06[immune_cols_06 %in% colnames(pct_data)]

  lm_immune_06 <- lapply(immune_cols_06, function(col) {
    cell_name <- gsub("_", " ", gsub("^pct_", "", col))
    tryCatch({
      fit   <- lm(as.formula(paste(col, "~ Malignant_Mean_AS + cancer_type")),
                  data = pct_data)
      coefs <- summary(fit)$coefficients["Malignant_Mean_AS", ]
      data.frame(cell_type = cell_name,
                 val       = coefs[["Estimate"]],
                 p_value   = coefs[["Pr(>|t|)"]])
    }, error = function(e) NULL)
  }) %>% bind_rows()

  lm_mac_sub_06 <- lm_res %>%
    filter(subtype != "Uncertain") %>%
    select(cell_type = subtype, val = estimate, p_value)

  lm_combined_06 <- bind_rows(lm_immune_06, lm_mac_sub_06) %>%
    mutate(
      p_adj = p.adjust(p_value, method = "BH"),
      sig   = case_when(
        p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
        p_adj < 0.05  ~ "*",   TRUE          ~ "ns"
      )
    )

  write.csv(lm_combined_06,
            paste0(output_dir, "06_immune_mac_subtypes_lm_malignant_AS.csv"),
            row.names = FALSE)

  make_bar_plot(
    df     = lm_combined_06,
    ytitle = "Association between Immune Cell Infiltration\nand Malignant-Cell Aneuploidy Score (LM coefficient)",
    title  = "Immune Infiltration vs Aneuploidy Score (Macrophage Expanded)\nControlled for Cancer Type",
    fname  = "06_immune_mac_subtypes_lm_barplot"
  )
} else {
  message("  Skipped: composition file not found at ", composition_file)
}

# =============================================================================
# DONE
# =============================================================================

message("\n", strrep("=", 65))
message("DONE — all files written to: ", output_dir)
message("")
message("Key outputs:")
message("  cluster_annotation_scores.csv   — mean marker score per cluster")
message("  sample_subtype_proportions.csv  — one row per sample x subtype")
message("  wilcoxon_subtype_high_vs_low.csv")
message("  lm_subtype_cancer_controlled.csv")
message("")
message("Plots:")
message("  01_umap_combined        — UMAP: clusters / labels / aneuploidy / AS score")
message("  03a_subtype_stacked_bar — stacked bar: mean % of all cells, High vs Low")
message("  03b_subtype_boxplots    — boxplots: per subtype, High vs Low")
message("  04_subtype_proportion_vs_AS — scatter: % of all cells vs continuous AS")
message("  05_lm_subtype_barplot        — LM barplot: cancer-type-controlled effect per subtype")
message("  06_immune_mac_subtypes_lm_barplot — all immune types + mac subtypes (05a style, Macrophage expanded)")
message(strrep("=", 65))
})

# =============================================================================
# 3. CXCL9+ / SPP1+ MACROPHAGES
# =============================================================================
local({
# =============================================================================
# CXCL9:SPP1 (CS) macrophage polarity vs. aneuploidy score
#
# Re-does the M1-like / M2-like-TAM analysis (the M1/M2 section)
# with the macrophage polarity definition of Bill et al., Science 2023
# ("CXCL9:SPP1 macrophage polarity identifies a network of cellular programs
# that control human cancers"):
#   - per cell   : CXCL9+ / SPP1+ if UMI count > 3 (their Fig. 1F / 4A rule)
#   - per tumour : CS ratio = mean CXCL9 / mean SPP1 over all macrophages of
#                  the sample (their Fig. 2A; tumours, not cells, are the unit)
#
# Same cells, samples, AS groups and statistics as the settled M1/M2 analysis
# (Harmony by study, res 0.5): the sample universe, total cells per sample,
# Malignant_Mean_AS and the High/Low groups are read from that run's
# sample_subtype_proportions.csv. No re-clustering is done here.
#
# CXCL9 / SPP1 values are NOT taken from the merged Seurat object: the lab's
# per-sample normalised files keep only 5-9k genes and CXCL9 is missing from most
# of them. Raw values come from the 3CA matrices (extract_raw below).
#
# Positive if count > UMI_MIN; MIN_MAC macrophages are needed for a per-tumour CS ratio.
# Wilcoxon tests are one-sided (class proportions and SPP1: High > Low; CS ratio and CXCL9: High < Low).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr); library(ggbeeswarm)
  library(scales); library(ragg); library(jsonlite); library(data.table); library(patchwork)
})
options(bitmapType = "cairo"); set.seed(42)

UMI_MIN    <- 3
MIN_MAC    <- 20
PSEUDO     <- 0.01          # pseudocount (counts per 10k) inside the log2 CS ratio
MIN_SAMPLES_PER_CANCER_TYPE <- 10
MAX_OTHER_PCT <- 40

base_dir <- ".../Single_Cell/Tirosh_Analysis/All_Cells_Malignant_Clustering_2/TME_Comprehensive_Analysis_1.7_SolidOnly/"
mac_dir    <- paste0(base_dir, "Macrophages/")
# CS_ONE_SIDED=1: one-sided Wilcoxon tests, written to a separate "_onesided" folder (cache is shared with the main folder).
#   class proportions: High > Low (as in the one-sided M1/M2 run); CS ratio, CXCL9, M1 markers: High < Low;
#   SPP1, M2 markers: High > Low. Spearman and LM p-values stay two-sided.
ONE_SIDED  <- TRUE
main_dir   <- paste0(mac_dir, "Macrophage_CS_Polarity_filtered/")
output_dir <- if (ONE_SIDED) paste0(mac_dir, "Macrophage_CS_Polarity_filtered_onesided/") else main_dir
cache_dir  <- paste0(main_dir, "cache/")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE); dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ALT_UP   <- if (ONE_SIDED) "greater" else "two.sided"   # High > Low
ALT_DOWN <- if (ONE_SIDED) "less" else "two.sided"      # High < Low

# settled M1/M2 run (Harmony by study, res 0.5) - sample universe, groups, per-cell labels
settled_dir   <- paste0(mac_dir, "Macrophage_Subtype_Analysis_filtered_harmony_study_res0.5_onesided/")
mac_rds       <- paste0(mac_dir, "Macrophage_Subtype_Analysis_filtered_harmony_study/mac_clustered.rds")
settled_props <- paste0(settled_dir, "sample_subtype_proportions.csv")
settled_cells <- paste0(settled_dir, "per_cell_subtype_labels.csv")
# current composition table (Pal "Lymphiod" counted as Immune_Other)
composition_file <- ".../Single_Cell/Tirosh_Analysis/All_Cells_Malignant_Clustering_2/TME_Comprehensive_Analysis_1.7_SolidOnly/Publication_Figures_filtered/cell_type_percent_of_all_cells.csv"

GENES <- c("CXCL9", "SPP1", "ITGAX", "CD80", "CD163", "MRC1", "CD68")

# Raw counts of GENES and per-cell library sizes, streamed from each study's 3CA matrix with awk
# (the merged object misses CXCL9 in most samples). Writes <cache_dir>/raw/<tag>.{hdr,genes.tsv,cols.tsv} + blocks.rds
extract_raw <- function(cache_dir, file_map, data_base, cores = 6) {
  out <- paste0(cache_dir, "raw/"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  studies <- unique(fread(paste0(cache_dir, "mac_meta.csv"), select = "study")$study)
  fm <- read.csv(file_map, check.names = FALSE, colClasses = "character", fileEncoding = "UTF-8-BOM")
  fm <- unique(fm[fm$Study %in% studies, c("Study", "Expression_path", "Genes_path", "Cells_path", "Expression_file_type")])
  fm <- fm[do.call(order, c(unname(as.list(fm)), method = "radix")), ]
  path <- function(x) paste0(data_base, sub("^[./]+", "", x))
  awk <- 'BEGIN{n=split(rows,a,",");for(i=1;i<=n;i++)w[a[i]]=1}
/^%/{next} !h{h=1;print $0 > hdr;next}
{s[$2]+=$3;c[$2]++; if($1 in w) print $1"\t"$2"\t"$3 > gout}
END{for(k in s) print k"\t"s[k]"\t"c[k] > cout}'
  res <- parallel::mclapply(seq_len(nrow(fm)), function(i) {
    r <- fm[i, ]; tag <- sprintf("%02d_%s", i - 1, r$Study)
    gl <- gsub('^"+|"+$', "", trimws(sub(".*\t", "", readLines(path(r$Genes_path), warn = FALSE))))
    rows <- lapply(setNames(GENES, GENES), function(g) which(gl == g | gl == paste0("X.", g)))
    st <- system2("awk", c("-v", paste0("rows=", paste(unlist(rows), collapse = ",")),
                           "-v", shQuote(paste0("hdr=", out, tag, ".hdr")),
                           "-v", shQuote(paste0("gout=", out, tag, ".genes.tsv")),
                           "-v", shQuote(paste0("cout=", out, tag, ".cols.tsv")),
                           shQuote(awk), shQuote(path(r$Expression_path))))
    stopifnot(st == 0)
    list(tag = tag, study = r$Study, cells = path(r$Cells_path), ftype = r$Expression_file_type, gene_rows = rows)
  }, mc.cores = cores)
  stopifnot(!any(sapply(res, inherits, "try-error")))
  saveRDS(res, paste0(out, "blocks.rds"))
}

# =============================================================================
# STEP meta - cell list, UMAP and object values of the macrophages
# =============================================================================
{   # macrophages of the M1/M2 run: cell list, UMAP and object values
  suppressPackageStartupMessages({library(Seurat); library(Matrix)})
  mac <- readRDS(mac_rds)
  cn  <- GetAssayData(mac, assay = "RNA", layer = "counts")
  md  <- mac@meta.data[, c("cell_name", "sample", "match_id", "study", "cancer_type",
                           "Malignant_Mean_AS", "complexity", "cluster_res0.5")]
  md$cell <- colnames(mac)
  for (g in GENES) md[[paste0("obj_", g)]] <- as.numeric(cn[g, ])
  um <- Embeddings(mac, "umap"); md$UMAP_1 <- um[, 1]; md$UMAP_2 <- um[, 2]
  write.csv(md, paste0(cache_dir, "mac_meta.csv"), row.names = FALSE)
  message("Wrote ", nrow(md), " macrophages to cache/mac_meta.csv")
}
extract_raw(cache_dir, ".../Uri_Ben_David_Lab/Single_cell_project/files_location_map_with_names_2026_02_02_changed_cells.csv", ".../Tirosh_SC_data/")

# =============================================================================
# THEME (identical to the M1/M2 section) and helpers
# =============================================================================
guy_graph <- theme_minimal() + theme(
  axis.text = element_text(size = 17), axis.title = element_text(size = 22),
  plot.title = element_text(hjust = 0.5, face = "bold", size = 24),
  axis.text.x = element_text(angle = 0, size = 17), axis.text.y = element_text(size = 17),
  legend.key.size = unit(1, "cm"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
  legend.title = element_text(size = 17), legend.text = element_text(size = 15),
  panel.border = element_blank(), axis.line = element_line(color = "black"),
  strip.text = element_text(size = 18))
width_rec <- 8; height_rec <- 5

save_fig <- function(plot, stem, w = width_rec, h = height_rec, dir = output_dir) {
  agg_png(paste0(dir, stem, ".png"), width = w, height = h, units = "in", res = 300, scaling = 1); print(plot); dev.off()
  pdf(paste0(dir, stem, ".pdf"), width = w, height = h); print(plot); dev.off()
  message("Saved: ", stem)
}
stars <- function(p) case_when(is.na(p) ~ "ns", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))

CLASS_LEVELS <- c("CXCL9+", "SPP1+", "Double positive", "Double negative")
CLASS_LABELS <- c("CXCL9+" = "CXCL9+", "SPP1+" = "SPP1+",
                  "Double positive" = "CXCL9+ SPP1+", "Double negative" = "CXCL9- SPP1-")
class_colors <- c("CXCL9+" = "#2166AC", "SPP1+" = "#D6604D",
                  "CXCL9+ SPP1+" = "#7B3294", "CXCL9- SPP1-" = "#BDBDBD")
group_colors <- c("High" = "#004D40", "Low" = "#B2DFDB", "Intermediate" = "#26A69A")

# =============================================================================
# STEP 1 - JOIN RAW VALUES TO THE MACROPHAGES, VERIFY ALIGNMENT
# =============================================================================
message("\n=== Step 1: raw CXCL9 / SPP1 values for the macrophages ===")

md     <- fread(paste0(cache_dir, "mac_meta.csv"), data.table = FALSE)
blocks <- readRDS(paste0(cache_dir, "raw/blocks.rds"))
norm_name <- function(x) gsub("[-:]", ".", x)   # same substitution as the merged-object build

joined <- list(); align <- list()
for (b in blocks) {
  cells <- read.csv(b$cells, stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8")
  hdr   <- scan(paste0(cache_dir, "raw/", b$tag, ".hdr"), quiet = TRUE)
  stopifnot(hdr[2] == nrow(cells))                      # matrix columns = rows of Cells.csv
  cols <- fread(paste0(cache_dir, "raw/", b$tag, ".cols.tsv"), col.names = c("col", "total", "nnz"), data.table = FALSE)
  g    <- fread(paste0(cache_dir, "raw/", b$tag, ".genes.tsv"), col.names = c("row", "col", "val"), data.table = FALSE)
  row2gene <- unlist(lapply(names(b$gene_rows), function(n)
    setNames(rep(n, length(b$gene_rows[[n]])), unlist(b$gene_rows[[n]]))))
  g$gene <- row2gene[as.character(g$row)]
  gw <- g %>% group_by(col, gene) %>% summarise(val = sum(val), .groups = "drop") %>%
    pivot_wider(names_from = gene, values_from = val, values_fill = 0)
  cells$col <- seq_len(nrow(cells))
  cells <- cells %>% left_join(cols, by = "col") %>% left_join(gw, by = "col")
  for (gn in GENES) {                                   # gene in annotation but no entry -> 0; not in annotation -> NA
    present <- length(b$gene_rows[[gn]]) > 0
    if (!gn %in% names(cells)) cells[[gn]] <- if (present) 0 else NA_real_
    if (present) cells[[gn]][is.na(cells[[gn]])] <- 0
  }
  m <- md[md$study == b$study, ]
  cells$key <- paste(cells$sample, norm_name(cells$cell_name)); m$key <- paste(m$sample, norm_name(m$cell_name))
  stopifnot(!anyDuplicated(cells$key))
  j <- m %>% inner_join(cells[, c("key", "total", GENES)], by = "key")   # a study can span several matrices: keep this block's cells
  if (!nrow(j)) next
  j$platform <- ifelse(b$ftype == "0", "UMI", "TPM")
  # alignment check: Guy's formula on the raw value must reproduce the object value wherever the gene was kept
  chk <- j %>% filter(!is.na(total), obj_SPP1 > 0)
  align[[b$tag]] <- data.frame(study = b$study, platform = j$platform[1], n_mac = nrow(j),
    matched = sum(!is.na(j$total)), median_library = median(j$total, na.rm = TRUE),
    SPP1_max_abs_diff_vs_object = if (nrow(chk)) max(abs(log2(chk$SPP1 / chk$total * 1e5 + 1) - chk$obj_SPP1)) else NA)
  joined[[b$tag]] <- j
}
cells <- bind_rows(joined); align <- bind_rows(align)
write.csv(align, paste0(output_dir, "qc_raw_alignment_per_study.csv"), row.names = FALSE)
message("  macrophages: ", nrow(md), " ; matched to raw matrices: ", sum(!is.na(cells$total)))
stopifnot(nrow(cells) == nrow(md), !anyDuplicated(cells$cell), all(!is.na(cells$total)),
          max(align$SPP1_max_abs_diff_vs_object, na.rm = TRUE) < 0.2)

# settled M1/M2 labels per cell
lab <- fread(settled_cells, select = c("cell", "mac_label", "mac_subtype"), data.table = FALSE)
cells <- cells %>% left_join(lab, by = "cell")
stopifnot(all(!is.na(cells$mac_label)))

# =============================================================================
# STEP 2 - PER-CELL CALLS
# UMI studies : positive if count > UMI_MIN (paper: > 3).
# TPM studies (Smart-seq2, no UMIs): positive if the gene's share of the cell's library exceeds
#   UMI_MIN / (median library size of the UMI macrophages), i.e. the same expression level.
# =============================================================================
med_lib_umi <- median(cells$total[cells$platform == "UMI"])
call_pos <- function(x, total, platform, thr) {
  if (thr == 0) return(x > 0)
  ifelse(platform == "UMI", x > thr, x / total > thr / med_lib_umi)
}
classify <- function(d, thr) {
  cp <- call_pos(d$CXCL9, d$total, d$platform, thr); sp <- call_pos(d$SPP1, d$total, d$platform, thr)
  factor(case_when(cp & !sp ~ "CXCL9+", sp & !cp ~ "SPP1+", cp & sp ~ "Double positive", TRUE ~ "Double negative"),
         levels = CLASS_LEVELS)
}
cells$cs_class <- classify(cells, UMI_MIN)
for (g in GENES) cells[[paste0("cp10k_", g)]] <- cells[[g]] / cells$total * 1e4
message("  median library (UMI macrophages): ", med_lib_umi,
        " -> TPM-study cutoff: ", round(UMI_MIN / med_lib_umi * 1e6), " TPM")
message("  class counts:"); print(table(cells$cs_class, cells$platform))

fwrite(cells %>% select(cell, match_id, study, cancer_type, platform, total, all_of(GENES), cs_class,
                        mac_label, mac_subtype, UMAP_1, UMAP_2),
       paste0(output_dir, "per_cell_cs_calls.csv"))

# mutual exclusion (paper Fig. 1F): 2x2 on UMI macrophages
umi <- cells %>% filter(platform == "UMI")
tab <- table(CXCL9pos = umi$CXCL9 > UMI_MIN, SPP1pos = umi$SPP1 > UMI_MIN)
ft  <- fisher.test(tab)
excl <- data.frame(scope = "UMI studies pooled", n = nrow(umi), CXCL9neg_SPP1neg = tab[1, 1], CXCL9neg_SPP1pos = tab[1, 2],
                   CXCL9pos_SPP1neg = tab[2, 1], CXCL9pos_SPP1pos = tab[2, 2], odds_ratio = unname(ft$estimate), p_value = ft$p.value)
excl_study <- umi %>% group_by(study) %>% group_modify(~{
  t2 <- table(factor(.x$CXCL9 > UMI_MIN, c(FALSE, TRUE)), factor(.x$SPP1 > UMI_MIN, c(FALSE, TRUE)))
  f2 <- tryCatch(fisher.test(t2), error = function(e) NULL)
  data.frame(n = nrow(.x), CXCL9neg_SPP1neg = t2[1, 1], CXCL9neg_SPP1pos = t2[1, 2], CXCL9pos_SPP1neg = t2[2, 1],
             CXCL9pos_SPP1pos = t2[2, 2], odds_ratio = if (is.null(f2)) NA else unname(f2$estimate),
             p_value = if (is.null(f2)) NA else f2$p.value) }) %>% ungroup() %>% rename(scope = study)
write.csv(bind_rows(excl, excl_study), paste0(output_dir, "mutual_exclusion_fisher.csv"), row.names = FALSE)
message("  mutual exclusion (UMI, >", UMI_MIN, "): OR = ", round(ft$estimate, 3), ", p = ", signif(ft$p.value, 3))

# per-study detection
write.csv(cells %>% group_by(study, platform) %>% summarise(
  n_mac = n(), n_samples = n_distinct(match_id), median_library = median(total),
  pct_CXCL9_detected = 100 * mean(CXCL9 > 0), pct_SPP1_detected = 100 * mean(SPP1 > 0),
  pct_CXCL9_class = 100 * mean(cs_class == "CXCL9+"), pct_SPP1_class = 100 * mean(cs_class == "SPP1+"),
  pct_double_pos = 100 * mean(cs_class == "Double positive"), .groups = "drop"),
  paste0(output_dir, "qc_detection_per_study.csv"), row.names = FALSE)

# CS class x settled M1/M2 label
xt <- cells %>% count(mac_label, cs_class) %>% group_by(mac_label) %>% mutate(pct_of_label = 100 * n / sum(n)) %>% ungroup()
write.csv(xt, paste0(output_dir, "crosstab_cs_class_x_mac_label.csv"), row.names = FALSE)
xt2 <- cells %>% count(mac_subtype, cs_class) %>% group_by(mac_subtype) %>% mutate(pct_of_subtype = 100 * n / sum(n)) %>% ungroup()
write.csv(xt2, paste0(output_dir, "crosstab_cs_class_x_mac_subtype.csv"), row.names = FALSE)

# =============================================================================
# STEP 3 - SAMPLE-LEVEL TABLES (one row per sample)
# =============================================================================
message("\n=== Step 3: sample-level tables ===")
univ <- read.csv(settled_props, check.names = FALSE, stringsAsFactors = FALSE) %>%
  select(sample, n_M1, n_M2_Tam, n_Uncertain, total_mac, total_cells, Malignant_Mean_AS, cancer_type, aneuploidy_group) %>%
  mutate(aneuploidy_group = factor(aneuploidy_group, levels = c("Low", "Intermediate", "High")),
         study = sub("^([A-Za-z]+_[0-9]{4}_[A-Za-z]+).*$", "\\1", sample))
study_map <- cells %>% distinct(match_id, study)
univ$study <- ifelse(univ$sample %in% study_map$match_id, study_map$study[match(univ$sample, study_map$match_id)], univ$study)
n_mac_chk <- cells %>% count(match_id, name = "n_mac_raw")
chk <- univ %>% left_join(n_mac_chk, by = c("sample" = "match_id")) %>% mutate(n_mac_raw = replace_na(n_mac_raw, 0))
stopifnot(all(chk$n_mac_raw == chk$total_mac))          # same macrophages as the settled M1/M2 table
message("  samples: ", nrow(univ), " (High ", sum(univ$aneuploidy_group == "High"), ", Low ", sum(univ$aneuploidy_group == "Low"),
        "); with >= ", MIN_MAC, " macrophages: ", sum(univ$total_mac >= MIN_MAC))

build_props <- function(d) {       # d: per-cell table with cs_class; returns sample x class
  cnt <- d %>% count(sample = match_id, cs_class, name = "n_cells", .drop = FALSE)
  expand.grid(sample = univ$sample, cs_class = factor(CLASS_LEVELS, levels = CLASS_LEVELS), stringsAsFactors = FALSE) %>%
    left_join(cnt, by = c("sample", "cs_class")) %>% mutate(n_cells = replace_na(n_cells, 0)) %>%
    left_join(univ, by = "sample") %>%
    mutate(prop     = ifelse(total_cells == 0, 0, n_cells / total_cells),                 # of ALL cells (as M1/M2 analysis)
           prop_mac = ifelse(total_mac >= MIN_MAC, n_cells / total_mac, NA_real_),          # of macrophages
           class = factor(CLASS_LABELS[as.character(cs_class)], levels = unname(CLASS_LABELS)))
}
sample_props <- build_props(cells)

# per-tumour CS ratio and marker means (mean over macrophages of counts per 10k)
sample_cs <- cells %>% group_by(sample = match_id) %>%
  summarise(n_mac = n(), across(all_of(paste0("cp10k_", GENES)), ~ mean(.x), .names = "mean_{.col}"),
            sum_CXCL9 = sum(CXCL9), sum_SPP1 = sum(SPP1), .groups = "drop")
sample_cs <- univ %>% left_join(sample_cs, by = "sample") %>%
  mutate(cs_ok = !is.na(n_mac) & n_mac >= MIN_MAC,
         CS_ratio      = ifelse(cs_ok, log2((mean_cp10k_CXCL9 + PSEUDO) / (mean_cp10k_SPP1 + PSEUDO)), NA_real_),
         log2_CXCL9    = ifelse(cs_ok, log2(mean_cp10k_CXCL9 + PSEUDO), NA_real_),
         log2_SPP1     = ifelse(cs_ok, log2(mean_cp10k_SPP1 + PSEUDO), NA_real_),
         log2_ITGAX    = ifelse(cs_ok, log2(mean_cp10k_ITGAX + PSEUDO), NA_real_),
         log2_CD80     = ifelse(cs_ok, log2(mean_cp10k_CD80 + PSEUDO), NA_real_),
         log2_CD163    = ifelse(cs_ok, log2(mean_cp10k_CD163 + PSEUDO), NA_real_),
         log2_MRC1     = ifelse(cs_ok, log2(mean_cp10k_MRC1 + PSEUDO), NA_real_))

wide <- sample_props %>% select(sample, class, n_cells, prop, prop_mac) %>%
  pivot_wider(names_from = class, values_from = c(n_cells, prop, prop_mac), names_sep = " | ")
write.csv(sample_cs %>% left_join(wide, by = "sample"), paste0(output_dir, "sample_cs_polarity.csv"), row.names = FALSE)

# =============================================================================
# STEP 4 - STATISTICS (same tests as the M1/M2 section, plus Spearman and a study-adjusted LM)
# =============================================================================
message("\n=== Step 4: statistics ===")
test_one <- function(df, y, alt = ALT_UP) {      # df: one row per sample with column y, AS, cancer_type, study, aneuploidy_group
  df <- df[!is.na(df[[y]]) & !is.na(df$Malignant_Mean_AS) & !is.na(df$cancer_type), ]
  hi <- df[[y]][df$aneuploidy_group == "High"]; lo <- df[[y]][df$aneuploidy_group == "Low"]
  sp <- suppressWarnings(cor.test(df$Malignant_Mean_AS, df[[y]], method = "spearman"))
  lm_get <- function(f) tryCatch({ s <- summary(lm(as.formula(f), data = df))$coefficients["Malignant_Mean_AS", ]
    c(s[["Estimate"]], s[["Pr(>|t|)"]]) }, error = function(e) c(NA, NA))
  l1 <- lm_get(paste0("`", y, "` ~ Malignant_Mean_AS + cancer_type")); l2 <- lm_get(paste0("`", y, "` ~ Malignant_Mean_AS + study"))
  data.frame(n = nrow(df), n_high = length(hi), n_low = length(lo), mean_high = mean(hi), mean_low = mean(lo),
             median_high = median(hi), median_low = median(lo),
             wilcox_alternative = if (alt == "two.sided") alt else paste("High", alt, "than Low"),
             wilcox_p = tryCatch(wilcox.test(hi, lo, alternative = alt)$p.value, error = function(e) NA_real_),
             spearman_rho = unname(sp$estimate), spearman_p = sp$p.value,
             lm_estimate = l1[1], lm_p = l1[2], lm_study_estimate = l2[1], lm_study_p = l2[2])
}
adjust <- function(d) d %>% mutate(wilcox_p_adj = p.adjust(wilcox_p, "BH"), lm_p_adj = p.adjust(lm_p, "BH"),
                                   lm_study_p_adj = p.adjust(lm_study_p, "BH"),
                                   wilcox_sig = stars(wilcox_p_adj), lm_sig = stars(lm_p_adj))
class_stats <- function(sp_tbl, metric) {
  sp_tbl %>% group_by(class) %>% group_modify(~ test_one(.x, metric)) %>% ungroup() %>% adjust() %>%
    mutate(metric = ifelse(metric == "prop", "pct_of_all_cells", "pct_of_macrophages"), .after = class)
}
stats_all <- class_stats(sample_props, "prop")
stats_mac <- class_stats(sample_props, "prop_mac")
write.csv(stats_all, paste0(output_dir, "stats_cs_class_pct_of_all_cells.csv"), row.names = FALSE)
write.csv(stats_mac, paste0(output_dir, "stats_cs_class_pct_of_macrophages.csv"), row.names = FALSE)
message("  % of all cells:");  print(as.data.frame(stats_all %>% select(class, n, mean_high, mean_low, wilcox_p, spearman_rho, spearman_p, lm_estimate, lm_p, lm_p_adj, lm_study_p)))
message("  % of macrophages:"); print(as.data.frame(stats_mac %>% select(class, n, mean_high, mean_low, wilcox_p, spearman_rho, spearman_p, lm_estimate, lm_p, lm_p_adj, lm_study_p)))

# per-tumour CS ratio, its two arms, and the M1/M2 markers Bill et al. contrast it with
expr_vars <- c(CS_ratio = "CS ratio (log2 CXCL9:SPP1)", log2_CXCL9 = "CXCL9", log2_SPP1 = "SPP1",
               log2_ITGAX = "ITGAX (M1)", log2_CD80 = "CD80 (M1)", log2_CD163 = "CD163 (M2)", log2_MRC1 = "MRC1 (M2)")
expr_alt <- c(CS_ratio = ALT_DOWN, log2_CXCL9 = ALT_DOWN, log2_SPP1 = ALT_UP, log2_ITGAX = ALT_DOWN, log2_CD80 = ALT_DOWN,
              log2_CD163 = ALT_UP, log2_MRC1 = ALT_UP)
stats_cs <- bind_rows(lapply(names(expr_vars), function(v)
  cbind(variable = expr_vars[[v]], test_one(sample_cs %>% filter(cs_ok), v, alt = expr_alt[[v]])))) %>%
  mutate(wilcox_sig = stars(wilcox_p), lm_sig = stars(lm_p))
write.csv(stats_cs, paste0(output_dir, "stats_cs_ratio_and_markers_vs_AS.csv"), row.names = FALSE)
message("  per-tumour expression in macrophages (samples with >= ", MIN_MAC, " macrophages):")
print(as.data.frame(stats_cs %>% select(variable, n, median_high, median_low, wilcox_p, spearman_rho, spearman_p, lm_estimate, lm_p, lm_study_p)))

# CS ratio within cancer type
within <- sample_cs %>% filter(cs_ok) %>% group_by(cancer_type) %>% filter(n() >= MIN_SAMPLES_PER_CANCER_TYPE) %>%
  summarise(n = n(), spearman_rho = suppressWarnings(cor(Malignant_Mean_AS, CS_ratio, method = "spearman")),
            spearman_p = suppressWarnings(cor.test(Malignant_Mean_AS, CS_ratio, method = "spearman")$p.value),
            median_CS = median(CS_ratio), .groups = "drop") %>%
  mutate(p_adj = p.adjust(spearman_p, "BH"), sig = stars(p_adj))
write.csv(within, paste0(output_dir, "stats_cs_ratio_within_cancer_type.csv"), row.names = FALSE)
message("  CS ratio vs AS within cancer type:"); print(as.data.frame(within))

# side by side with the settled M1/M2 result, computed with the same function on the same samples
m12 <- univ %>% mutate(`M1-like` = n_M1 / total_cells, `M2-like/TAM` = n_M2_Tam / total_cells) %>%
  pivot_longer(c(`M1-like`, `M2-like/TAM`), names_to = "class", values_to = "prop")
cmp <- bind_rows(
  m12 %>% group_by(class) %>% group_modify(~ test_one(.x, "prop")) %>% ungroup() %>% mutate(definition = "M1/M2 clusters (settled)"),
  stats_all %>% filter(class %in% c("CXCL9+", "SPP1+")) %>% select(-metric) %>% mutate(definition = "CXCL9/SPP1 (Bill 2023)")) %>%
  select(definition, class, n, mean_high, mean_low, wilcox_p, spearman_rho, spearman_p, lm_estimate, lm_p, lm_study_estimate, lm_study_p)
write.csv(cmp, paste0(output_dir, "comparison_M1M2_vs_CS_pct_of_all_cells.csv"), row.names = FALSE)
message("  M1/M2 vs CS (% of all cells):"); print(as.data.frame(cmp))

# sensitivity: threshold and platform
sens <- bind_rows(
  class_stats(sample_props, "prop") %>% mutate(scenario = paste0("main: > ", UMI_MIN, " UMI, all studies")),
  class_stats(build_props(cells %>% mutate(cs_class = classify(cells, 0))), "prop") %>% mutate(scenario = "detected (> 0), all studies"),
  class_stats(build_props(cells %>% mutate(cs_class = classify(cells, 1))), "prop") %>% mutate(scenario = "> 1 UMI, all studies"),
  { keep <- univ$sample[!univ$study %in% unique(cells$study[cells$platform == "TPM"])]
    class_stats(sample_props %>% filter(sample %in% keep), "prop") %>% mutate(scenario = paste0("> ", UMI_MIN, " UMI, UMI studies only")) },
  class_stats(sample_props %>% filter(total_mac >= MIN_MAC), "prop") %>% mutate(scenario = paste0("> ", UMI_MIN, " UMI, samples with >= ", MIN_MAC, " macrophages"))
) %>% filter(class %in% c("CXCL9+", "SPP1+")) %>%
  select(scenario, class, n, mean_high, mean_low, wilcox_p, spearman_rho, spearman_p, lm_estimate, lm_p, lm_study_p)
write.csv(sens, paste0(output_dir, "sensitivity_cs_class_pct_of_all_cells.csv"), row.names = FALSE)
message("  sensitivity:"); print(as.data.frame(sens))

# =============================================================================
# PLOTS
# =============================================================================
message("\n=== Plots ===")
main2 <- c("CXCL9+", "SPP1+")

# 01 - CXCL9 vs SPP1 per macrophage with the 2x2 table (paper Fig. 1F)
lab01 <- sprintf("CXCL9+ only: %s\nSPP1+ only: %s\nBoth: %s\nNeither: %s\nOdds ratio = %.2f\np %s",
                 comma(tab[2, 1]), comma(tab[1, 2]), comma(tab[2, 2]), comma(tab[1, 1]), ft$estimate,
                 ifelse(ft$p.value < 1e-6, "< 1e-06", paste("=", signif(ft$p.value, 2))))
p01 <- ggplot(umi %>% mutate(class = factor(CLASS_LABELS[as.character(cs_class)], levels = rev(unname(CLASS_LABELS)))) %>% arrange(class),
              aes(CXCL9, SPP1, color = class)) +
  geom_point(size = 0.6, alpha = 0.5) +
  geom_vline(xintercept = UMI_MIN + 0.5, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = UMI_MIN + 0.5, linetype = "dashed", color = "grey40") +
  scale_x_continuous(trans = pseudo_log_trans(base = 10), breaks = c(0, 3, 10, 100, 1000)) +
  scale_y_continuous(trans = pseudo_log_trans(base = 10), breaks = c(0, 3, 10, 100, 1000, 10000)) +
  scale_color_manual(values = class_colors, name = NULL, guide = guide_legend(override.aes = list(size = 4, alpha = 1), reverse = TRUE)) +
  annotate("text", x = Inf, y = Inf, label = lab01, hjust = 1.05, vjust = 1.1, size = 5.5) +
  labs(x = "CXCL9 (UMI per cell)", y = "SPP1 (UMI per cell)", title = "CXCL9 vs SPP1 in macrophages") + guy_graph
save_fig(p01, "01_cxcl9_vs_spp1_per_cell", w = 10, h = 7)

# 01b - UMAP coloured by CS class
umap_theme <- guy_graph + theme(axis.text = element_blank(), axis.text.x = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(), axis.line = element_blank())
ud <- cells %>% mutate(class = factor(CLASS_LABELS[as.character(cs_class)], levels = unname(CLASS_LABELS)))
ud <- ud[order(ud$class != "CXCL9- SPP1-", runif(nrow(ud))), ]
p01b <- ggplot(ud, aes(UMAP_1, UMAP_2, color = class)) + geom_point(size = 0.3) +
  scale_color_manual(values = class_colors, name = NULL, guide = guide_legend(override.aes = list(size = 5))) +
  labs(title = "CS class") + umap_theme
lab_cols <- c("M1_like" = "#e2a150", "M2_like" = "#dfa9df", "TAM_C1Q" = "#7570b3", "TAM_SPP1" = "#e7298a",
              "TAM_ISG15" = "#66a61e", "TAM_FN1" = "#a6761d", "Uncertain" = "#AAAAAA")
p01c <- ggplot(cells[sample.int(nrow(cells)), ], aes(UMAP_1, UMAP_2, color = mac_label)) + geom_point(size = 0.3) +
  scale_color_manual(values = lab_cols, name = NULL, guide = guide_legend(override.aes = list(size = 5))) +
  labs(title = "M1/M2 cluster label") + umap_theme
save_fig(p01b | p01c, "01b_umap_cs_class_vs_m1m2_label", w = 18, h = 7)

# 02 - CS class within each settled M1/M2 label
xt_plot <- xt %>% mutate(class = factor(CLASS_LABELS[as.character(cs_class)], levels = rev(unname(CLASS_LABELS))),
                         mac_label = gsub("_", "\\n", mac_label))
nlab <- xt_plot %>% group_by(mac_label) %>% summarise(n = sum(n), .groups = "drop")
p02 <- ggplot(xt_plot, aes(mac_label, pct_of_label / 100, fill = class)) + geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(data = nlab, aes(mac_label, 1.04, label = comma(n)), inherit.aes = FALSE, size = 5) +
  scale_fill_manual(values = class_colors, name = NULL, guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.06))) +
  labs(x = "M1/M2 cluster label", y = "% of macrophages", title = "CS class by M1/M2 label") + guy_graph
save_fig(p02, "02_cs_class_within_m1m2_label", w = 11, h = 6)

# 02b - CS class composition per cancer type (pooled macrophages)
ct <- cells %>% count(cancer_type, cs_class) %>% group_by(cancer_type) %>% mutate(pct = n / sum(n), tot = sum(n)) %>% ungroup() %>%
  mutate(class = factor(CLASS_LABELS[as.character(cs_class)], levels = rev(unname(CLASS_LABELS))))
ord <- ct %>% filter(cs_class == "CXCL9+") %>% arrange(pct) %>% pull(cancer_type)
ct$cancer_type <- factor(ct$cancer_type, levels = union(ord, unique(ct$cancer_type)))
p02b <- ggplot(ct, aes(cancer_type, pct, fill = class)) + geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(data = ct %>% distinct(cancer_type, tot), aes(cancer_type, 1.02, label = comma(tot)), inherit.aes = FALSE, size = 4.5, hjust = 0) +
  scale_fill_manual(values = class_colors, name = NULL, guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.12))) +
  coord_flip() + labs(x = NULL, y = "% of macrophages", title = "CS class by cancer type") + guy_graph
save_fig(p02b, "02b_cs_class_by_cancer_type", w = 11, h = 7)

# 03a - stacked bar, High vs Low AS
stack_df <- sample_props %>% filter(aneuploidy_group %in% c("High", "Low"), total_cells > 0) %>%
  group_by(aneuploidy_group, class) %>% summarise(mean_prop = mean(prop), .groups = "drop") %>%
  mutate(class = factor(class, levels = rev(unname(CLASS_LABELS))))
p3a <- ggplot(stack_df, aes(aneuploidy_group, mean_prop, fill = class)) +
  geom_bar(stat = "identity", width = 0.55, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = class_colors, name = "Macrophage class", guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.03))) +
  labs(title = NULL, x = "Aneuploidy Group", y = "Mean % of All Cells") + guy_graph
save_fig(p3a, "03a_cs_class_stacked_bar")

# 03b - violins, High vs Low AS (two-sided Wilcoxon, as in the M1/M2 figure)
violin_classes <- function(classes) ggplot(sample_props %>% filter(aneuploidy_group %in% c("High", "Low"), total_cells > 0, class %in% classes) %>% droplevels(),
              aes(aneuploidy_group, prop, fill = aneuploidy_group)) +
  geom_violin(trim = FALSE, alpha = 0.6) + geom_boxplot(width = 0.1, color = "black", outlier.shape = NA) +
  geom_quasirandom(aes(color = aneuploidy_group), size = 1.2, alpha = 0.5, width = 0.25) +   # many samples at 0: keep points inside the panel
  stat_compare_means(method = "wilcox.test", comparisons = list(c("Low", "High")), label = "p.format",
                     method.args = list(alternative = if (ONE_SIDED) "less" else "two.sided"), size = 5) +   # comparison is (Low, High): "less" = High > Low
  facet_wrap(~ class, scales = "free_y") +
  scale_fill_manual(values = group_colors, breaks = c("High", "Low"), labels = c("High AS", "Low AS"), name = "Sample AS") +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_x_discrete(labels = c("Low" = "Low AS", "High" = "High AS")) + scale_y_continuous(labels = label_percent()) +   # automatic accuracy: 2.5% is not printed as 2%
  labs(title = NULL, x = "Aneuploidy Group", y = "% of All Cells") + guy_graph + theme(legend.position = "right")
p3b <- violin_classes(main2)
save_fig(p3b, "03b_cs_class_violins", w = 10, h = 5.5)
# 03c - same panel for the two remaining classes
save_fig(violin_classes(c("CXCL9+ SPP1+", "CXCL9- SPP1-")), "03c_cs_class_violins_double_pos_neg", w = 10, h = 5.5)

# 04 - scatter vs continuous AS
lab04 <- stats_all %>% filter(class %in% main2) %>% droplevels() %>%
  mutate(label = paste0("Spearman rho = ", round(spearman_rho, 2), "\np = ", fmt_p(spearman_p)))
p4 <- ggplot(sample_props %>% filter(total_cells > 0, class %in% main2) %>% droplevels(), aes(Malignant_Mean_AS, prop, color = class)) +
  geom_point(alpha = 0.6, size = 2) + geom_smooth(method = "lm", col = alpha("blue", 0.5), level = 0.95) +
  geom_text(data = lab04, aes(x = Inf, y = Inf, label = label), hjust = 1.05, vjust = 1.5, inherit.aes = FALSE, size = 5) +
  facet_wrap(~ class, scales = "free_y") + scale_color_manual(values = class_colors, guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 0.1)) +
  labs(title = NULL, x = "Malignant-Cell Aneuploidy Score", y = "% of All Cells") + guy_graph
save_fig(p4, "04_cs_class_proportion_vs_AS", w = 10, h = 5.5)

# 05 - LM barplot (cancer-type controlled)
p5 <- ggplot(stats_all %>% filter(class %in% main2) %>% mutate(lm_estimate = 100 * lm_estimate),   # percentage points per AS unit
             aes(reorder(class, lm_estimate), lm_estimate, fill = lm_estimate > 0)) +
  geom_bar(stat = "identity", width = 0.7) + geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(aes(label = ifelse(lm_sig == "ns", "", lm_sig), hjust = ifelse(lm_estimate < 0, 1.1, -0.1)), size = 6) +
  coord_flip() + scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(title = NULL, x = "Macrophage class",
       y = "Association between Macrophage Class Infiltration\nand Malignant-Cell Aneuploidy Score (LM coefficient, % points)") +
  guy_graph + theme(axis.title.x = element_text(hjust = 1, size = 20))
save_fig(p5, "05_lm_cs_class_barplot", w = 10, h = 5)

# 06 - all immune cell types + CS classes (05a style, Macrophage expanded)
# NOTE: the composition table is in PERCENT (0-100) while `prop` is a fraction (0-1). The CS-class coefficients are
# multiplied by 100 so every bar is in percentage points per AS unit. (Plot 06 of the M1/M2 section
# does not do this, so its M1-like / M2-like/TAM bars are 100x shorter than the immune bars.)
immune_cols <- paste0("pct_", c("B_cell", "Dendritic", "Granulocyte", "Immune_Other", "Mast", "Monocyte", "NK_cell", "Plasma", "T_cell"))
plot06 <- function(comp_file, suffix = "") {
  pct_data <- read.csv(comp_file, stringsAsFactors = FALSE, check.names = FALSE) %>%
    filter(!is.na(Malignant_Mean_AS)) %>% mutate(cancer_type = ifelse(cancer_type == "HN", "Head and Neck", cancer_type)) %>%
    filter(pct_Unassigned <= MAX_OTHER_PCT)
  lm_immune <- bind_rows(lapply(intersect(immune_cols, colnames(pct_data)), function(col) {
    s <- summary(lm(as.formula(paste(col, "~ Malignant_Mean_AS + cancer_type")), data = pct_data))$coefficients["Malignant_Mean_AS", ]
    data.frame(cell_type = gsub("_", " ", sub("^pct_", "", col)), val = s[["Estimate"]], p_value = s[["Pr(>|t|)"]]) }))
  lm06 <- bind_rows(lm_immune, stats_all %>% filter(class %in% main2) %>% transmute(cell_type = as.character(class), val = 100 * lm_estimate, p_value = lm_p)) %>%
    mutate(p_adj = p.adjust(p_value, "BH"), sig = stars(p_adj))
  write.csv(lm06, paste0(output_dir, "06_immune_cs_classes_lm_malignant_AS", suffix, ".csv"), row.names = FALSE)
  p6 <- ggplot(lm06, aes(reorder(cell_type, val), val)) + geom_bar(stat = "identity", aes(fill = val < 0), width = 0.7) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) + coord_flip() +
    scale_fill_manual(values = c("TRUE" = "steelblue", "FALSE" = "firebrick"), guide = "none") + guy_graph +
    labs(x = NULL, y = "Association between Immune Cell Infiltration\nand Malignant-Cell Aneuploidy Score (LM coefficient)") +
    geom_text(aes(label = ifelse(sig == "ns", "", sig), hjust = ifelse(val < 0, 1.1, -0.1)), size = 6)
  save_fig(p6, paste0("06_immune_cs_classes_lm_barplot", suffix), w = 10, h = 6)
}
plot06(composition_file)

# 07 - per-tumour CS ratio vs AS: scatter + High/Low
cs_df <- sample_cs %>% filter(cs_ok)
r7 <- stats_cs %>% filter(variable == expr_vars[["CS_ratio"]])
p7a <- ggplot(cs_df, aes(Malignant_Mean_AS, CS_ratio)) + geom_point(alpha = 0.6, size = 2.2, color = "#4D4D4D") +
  geom_smooth(method = "lm", col = alpha("blue", 0.5), level = 0.95) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = 5.5,
           label = paste0("Spearman rho = ", round(r7$spearman_rho, 2), "\np = ", fmt_p(r7$spearman_p))) +
  labs(x = "Malignant-Cell Aneuploidy Score", y = "CS ratio (log2 CXCL9:SPP1)") + guy_graph
p7b <- ggplot(cs_df %>% filter(aneuploidy_group %in% c("High", "Low")), aes(aneuploidy_group, CS_ratio, fill = aneuploidy_group)) +
  geom_violin(trim = FALSE, alpha = 0.6) + geom_boxplot(width = 0.1, color = "black", outlier.shape = NA) +
  geom_beeswarm(aes(color = aneuploidy_group), size = 1.4, alpha = 0.5, cex = 2) +
  stat_compare_means(method = "wilcox.test", comparisons = list(c("Low", "High")), label = "p.format", size = 5,
                     method.args = list(alternative = if (ONE_SIDED) "greater" else "two.sided")) +   # (Low, High): "greater" = High < Low
  scale_fill_manual(values = group_colors, guide = "none") + scale_color_manual(values = group_colors, guide = "none") +
  scale_x_discrete(labels = c("Low" = "Low AS", "High" = "High AS")) +
  labs(x = "Aneuploidy Group", y = "CS ratio (log2 CXCL9:SPP1)") + guy_graph
save_fig((p7a | p7b) + plot_layout(widths = c(1.3, 1)), "07_cs_ratio_vs_AS", w = 14, h = 6)

# 08 - CS ratio vs AS within cancer type
p8 <- ggplot(within, aes(reorder(cancer_type, spearman_rho), spearman_rho, fill = spearman_rho > 0)) +
  geom_bar(stat = "identity", width = 0.7) + geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(aes(label = paste0("n=", n, ifelse(spearman_p < 0.05, " *", "")), hjust = ifelse(spearman_rho < 0, 1.1, -0.1)), size = 5) +
  coord_flip() + scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = 0.25)) +
  labs(x = NULL, y = "Spearman rho, CS ratio vs Aneuploidy Score", title = "CS ratio vs AS by cancer type") + guy_graph
save_fig(p8, "08_cs_ratio_vs_AS_within_cancer_type", w = 10, h = 6)

# 09 - CS ratio and the conventional markers: LM coefficient (cancer-type controlled), paper's Fig. 1I contrast
p9d <- stats_cs %>% mutate(variable = factor(variable, levels = rev(unname(expr_vars))))
p9 <- ggplot(p9d, aes(variable, lm_estimate, fill = lm_estimate > 0)) + geom_bar(stat = "identity", width = 0.7) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(aes(label = ifelse(lm_sig == "ns", "", lm_sig), hjust = ifelse(lm_estimate < 0, 1.1, -0.1)), size = 6) +
  coord_flip() + scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(x = NULL, y = "Change in log2 mean expression in macrophages\nper unit of Aneuploidy Score (LM coefficient)") + guy_graph
save_fig(p9, "09_cs_ratio_and_markers_lm_barplot", w = 11, h = 6)

message("\nDONE - outputs in ", output_dir)
})

# =============================================================================
# 4. T-CELL STATES
# =============================================================================
local({
# =============================================================================
# T-cell exhaustion vs. malignant-cell aneuploidy score
#
# Question: do high-aneuploidy tumours carry more exhausted T cells?
#
# Signature: Tex (Zheng et al., Science 2021, pan-cancer T-cell atlas)
#   CXCL13, HAVCR2, ENTPD1, LAYN, TOX, PDCD1, CTLA4, TIGIT
#
# Follows the M1/M2 section step for step:
#   - merged_seurat.rds, CELLTYPE_COL = "cell_type_full", SAMPLE_COL = "match_id"
#   - ALL T cells (cell_type_full == "T_cell") from samples with Malignant_Mean_AS
#   - Harmony integration (group.by cancer_type) + Louvain clustering, UMAP
#   - POST-HOC cluster annotation: competing T-cell state signatures (Zheng 2021)
#     scored with AddModuleScore; each cluster = state with the highest mean score
#     (label "Uncertain" if top score <= 0 or margin < ANN_MIN_MARGIN)
#   - "Exhausted" T cell = cell in a cluster labelled Tex   (cluster-level call)
#   - ONE ROW = ONE SAMPLE; High / Low AS = per-cancer-type 30/70 quantiles
#   - Wilcoxon High vs Low + LM (metric ~ AS + cancer_type)
#
# Sample-level read-outs:
#   pct_Tex_of_Tcells  % of T cells in Tex clusters   (exhaustion *within* T cells)
#   pct_Tex_of_all     Tex-cluster T cells as % of all cells (also scales with T-cell load)
#   mean_Tex_score     mean Tex module score over the sample's T cells (threshold-free)
#   pct_TexHigh_of_Tcells  per-cell score > 0  (kept for comparison with the cluster call)
#
# Output: <base_dir>/T_cells/T_cell_Exhaustion_Analysis_<filter_tag>/
# =============================================================================

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(ggbeeswarm)
library(scales)
library(patchwork)
library(ragg)

options(bitmapType = "cairo")
options(future.globals.maxSize = 8000 * 1024^2)
set.seed(42)

# =============================================================================
# TOGGLES & SETTINGS
# =============================================================================

SOLID_TUMORS_ONLY <- TRUE
SKIP_FILTERS      <- FALSE
MAX_OTHER_PCT     <- 40

TEX_THRESHOLD     <- 0     # per-cell comparison only: AddModuleScore > 0
MIN_T_CELLS       <- 20    # samples with fewer T cells are dropped from the
                           # "within T cells" metrics (% of T cells, mean score)

CLUSTER_RESOLUTIONS <- c(0.3, 0.5, 1.0)
DEFAULT_RES         <- 0.5
ANN_MIN_MARGIN      <- 0.0   # same rule as the macrophage cluster annotation

# Harmony batch variable(s). The macrophage scripts used "cancer_type", but for T cells
# that left most clusters >70% from a single study (and the Smart-seq2 studies formed
# their own "Tex" clusters), so the default here is "study". Comma-separated env var,
# e.g. TEX_HARMONY=study,cancer_type. The clustered cache is named after it.
HARMONY_VARS <- "study"

# Studies to drop from the T-cell analysis (env TEX_EXCLUDE, comma-separated study
# names, or "smartseq2" for the three full-length studies whose T cells form their own
# island that scores Tex wholesale: Tirosh 2016 / Jerby-Arnon 2018 melanoma, Puram 2017
# HNSCC). Their samples are removed from the sample universe too. Default: none.
SMARTSEQ2_STUDIES <- c("Tirosh_2016_Melanoma", "JerbyArnon_2018_Melanoma", "Puram_2017_HNSCC")
EXCLUDE_STUDIES <- "smartseq2"
EXCLUDE_STUDIES <- if (EXCLUDE_STUDIES == "") character(0) else
  if (EXCLUDE_STUDIES == "smartseq2") SMARTSEQ2_STUDIES else strsplit(EXCLUDE_STUDIES, ",")[[1]]
excl_tag <- if (length(EXCLUDE_STUDIES) == 0) "" else
  if (identical(sort(EXCLUDE_STUDIES), sort(SMARTSEQ2_STUDIES))) "_noSmartseq2" else paste0("_excl", length(EXCLUDE_STUDIES))

CELLTYPE_COL  <- "cell_type_full"
SAMPLE_COL    <- "match_id"
TCELL_VAL     <- "T_cell"

tex_markers <- c("CXCL13", "HAVCR2", "ENTPD1", "LAYN", "TOX", "PDCD1", "CTLA4", "TIGIT")

# Competing T-cell state signatures (Zheng et al. 2021 pan-cancer atlas meta-clusters;
# short canonical lists so that a cluster is labelled by its dominant programme).
# Tex is the user's list above. Treg carries CTLA4/TIGIT too, so it must compete,
# otherwise Treg clusters would be called exhausted.
canonical_markers <- list(
  Tex        = tex_markers,
  Naive      = c("CCR7", "SELL", "LEF1", "TCF7"),
  Memory     = c("IL7R", "GZMK", "CD69", "CXCR4", "ANXA1"),
  Cytotoxic  = c("GZMB", "GNLY", "PRF1", "NKG7", "FGFBP2", "CX3CR1", "GZMH"),
  Trm        = c("ZNF683", "ITGAE", "CXCR6", "ITGA1"),
  Treg       = c("FOXP3", "IL2RA", "IKZF2", "TNFRSF4", "TNFRSF18", "BATF"),
  ISG        = c("ISG15", "IFIT1", "IFIT3", "MX1", "IFI6"),
  Cycling    = c("MKI67", "TOP2A", "STMN1", "TUBA1B"),
  MAIT_gdT   = c("SLC4A10", "KLRB1", "TRDC", "TRGC1")
)

# =============================================================================
# PATHS
# =============================================================================

if (SOLID_TUMORS_ONLY) {
  base_dir <- paste0(
    ".../Single_Cell/Tirosh_Analysis/",
    "All_Cells_Malignant_Clustering_2/",
    "TME_Comprehensive_Analysis_1.7_SolidOnly/"
  )
} else {
  base_dir <- paste0(
    ".../Single_Cell/Tirosh_Analysis/",
    "All_Cells_Malignant_Clustering_2/",
    "TME_Comprehensive_Analysis_1.7/"
  )
}

merged_rds <- paste0(
  ".../Single_Cell/Tirosh_Analysis/",
  "All_Cells_Malignant_Clustering_1/guy_filtering_obj/",
  "results_UNFILTERED/merged_seurat.rds"
)

samples_file <- paste0(
  ".../Single_Cell/Tirosh_Data/",
  "samples_metadata_2025_06_26.csv"
)

filter_tag <- if (SKIP_FILTERS) "unfiltered" else "filtered"
res_tag    <- paste0(excl_tag,
                     if (DEFAULT_RES == 0.3) "" else paste0("_res", DEFAULT_RES),
                     if (identical(HARMONY_VARS, "study")) "" else paste0("_harmony_", paste(HARMONY_VARS, collapse = "_")))
tcell_dir  <- paste0(base_dir, "T_cells/")        # all T-cell analyses live here
cache_dir  <- paste0(tcell_dir, "T_cell_Exhaustion_Analysis_", filter_tag, "/")
output_dir <- paste0(tcell_dir, "T_cell_Exhaustion_Analysis_", filter_tag, res_tag, "/")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

composition_file <- paste0(base_dir, "Publication_Figures_", filter_tag,
                           "/cell_type_percent_of_all_cells.csv")
tcell_rds <- paste0(cache_dir, "tcells.rds")             # cached T-cell subset
tc_clust_rds <- paste0(cache_dir, "tcells_clustered_by_", paste(HARMONY_VARS, collapse = "_"), excl_tag, ".rds")

message("Output directory : ", output_dir)

# =============================================================================
# THEME & HELPERS  (identical to the macrophage scripts)
# =============================================================================

guy_graph = theme_minimal() + theme(axis.text=element_text(size=17),
                                    axis.title=element_text(size=22),
                                    plot.title = element_text(hjust=0.5, face="bold", size=24),
                                    axis.text.x = element_text(angle = 0, size = 17),
                                    axis.text.y = element_text(size = 17),
                                    legend.key.size = unit(1, 'cm'),
                                    panel.grid.major = element_blank(),
                                    panel.grid.minor = element_blank(),
                                    legend.title = element_text(size=17),
                                    legend.text = element_text(size = 15),
                                    panel.border = element_blank(),
                                    axis.line = element_line(color = "black"),
                                    strip.text = element_text(size = 18))

save_publication_png <- function(plot, stem, w = 8, h = 5) {
  filename <- paste0(output_dir, stem, ".png")
  agg_png(filename, width = w, height = h, units = "in", res = 300, scaling = 1)
  print(plot)
  dev.off()
  message("Saved: ", stem)
}

group_colors <- c("High" = "#004D40", "Low" = "#B2DFDB", "Intermediate" = "#26A69A")

# =============================================================================
# STEP 1 — SAMPLE UNIVERSE (same filters as the macrophage scripts)
# =============================================================================

message("\n=== Step 1: Sample universe ===")

stopifnot(file.exists(composition_file))
pct_table <- read.csv(composition_file, stringsAsFactors = FALSE, check.names = FALSE) %>%
  mutate(cancer_type = ifelse(cancer_type == "HN", "Head and Neck", cancer_type))
if (SOLID_TUMORS_ONLY)
  pct_table <- pct_table %>% filter(!grepl("(?i)hematologic", cancer_type, perl = TRUE))
if (!SKIP_FILTERS && "pct_Unassigned" %in% colnames(pct_table))
  pct_table <- pct_table %>% filter(pct_Unassigned <= MAX_OTHER_PCT)

sample_universe <- pct_table %>%
  filter(!is.na(Malignant_Mean_AS)) %>%
  select(sample, cancer_type, Malignant_Mean_AS, total_cells = n_total, pct_T_cell) %>%
  distinct(sample, .keep_all = TRUE) %>%
  group_by(cancer_type) %>%
  mutate(as_q30 = quantile(Malignant_Mean_AS, 0.30, na.rm = TRUE),
         as_q70 = quantile(Malignant_Mean_AS, 0.70, na.rm = TRUE),
         aneuploidy_group = factor(case_when(
           Malignant_Mean_AS >= as_q70 ~ "High",
           Malignant_Mean_AS <= as_q30 ~ "Low",
           TRUE ~ "Intermediate"), levels = c("Low", "Intermediate", "High"))) %>%
  ungroup()
message("  Samples: ", nrow(sample_universe),
        "  (High ", sum(sample_universe$aneuploidy_group == "High"),
        ", Low ", sum(sample_universe$aneuploidy_group == "Low"), ")")

# =============================================================================
# STEP 2 — T CELLS (cached subset)
# =============================================================================

message("\n=== Step 2: T cells ===")

if (file.exists(tcell_rds)) {
  message("  Loading cached T-cell object: ", tcell_rds)
  tc <- readRDS(tcell_rds)
} else {
  message("  Loading merged object (slow): ", merged_rds)
  seu <- readRDS(merged_rds)
  DefaultAssay(seu) <- "RNA"
  message("  Total cells: ", ncol(seu))
  message("  cell_type_full counts (top 15):")
  print(head(sort(table(seu@meta.data[[CELLTYPE_COL]]), decreasing = TRUE), 15))

  tc <- subset(seu, subset = cell_type_full == TCELL_VAL)
  rm(seu); gc()
  tc <- NormalizeData(tc, verbose = FALSE)
  saveRDS(tc, tcell_rds)
  message("  Cached T-cell object: ", tcell_rds)
}
message("  T cells (all samples): ", ncol(tc))

tc@meta.data$cancer_type <- ifelse(tc@meta.data$cancer_type == "HN", "Head and Neck",
                                   tc@meta.data$cancer_type)
idx <- match(tc@meta.data[[SAMPLE_COL]], sample_universe$sample)
tc@meta.data$Malignant_Mean_AS <- sample_universe$Malignant_Mean_AS[idx]
tc@meta.data$aneuploidy_group  <- sample_universe$aneuploidy_group[idx]
tc <- subset(tc, cells = rownames(tc@meta.data)[!is.na(tc@meta.data$Malignant_Mean_AS)])
message("  T cells in the sample universe: ", ncol(tc))
if (!"study" %in% colnames(tc@meta.data)) {
  # fall back: study = "<Author>_<year>_<Cancer>" prefix of match_id
  tc@meta.data$study <- sub("^([A-Za-z]+_[0-9]{4}_[A-Za-z]+).*$", "\\1", tc@meta.data[[SAMPLE_COL]])
  message("  'study' column missing — derived from match_id prefix")
}
message("  Studies: ", length(unique(tc@meta.data$study)))
if (length(EXCLUDE_STUDIES) > 0) {
  missing_st <- setdiff(EXCLUDE_STUDIES, unique(tc@meta.data$study))
  if (length(missing_st) > 0) warning("TEX_EXCLUDE names not found in 'study': ", paste(missing_st, collapse = ", "))
  excl_samples <- unique(tc@meta.data[[SAMPLE_COL]][tc@meta.data$study %in% EXCLUDE_STUDIES])
  tc <- subset(tc, cells = rownames(tc@meta.data)[!tc@meta.data$study %in% EXCLUDE_STUDIES])
  sample_universe <- sample_universe %>% filter(!sample %in% excl_samples)
  message("  Excluded studies: ", paste(EXCLUDE_STUDIES, collapse = ", "),
          " -> ", length(excl_samples), " samples removed; T cells now ", ncol(tc),
          "; samples now ", nrow(sample_universe))
}

# =============================================================================
# STEP 3 — HARMONY INTEGRATION + CLUSTERING  (as the M1/M2 section)
# =============================================================================

library(harmony)
message("\n=== Step 3: Harmony integration + clustering ===")

res_col_needed <- paste0("cluster_res", DEFAULT_RES)
cache_ok <- file.exists(tc_clust_rds) &&
  (res_col_needed %in% colnames(readRDS(tc_clust_rds)@meta.data))

if (cache_ok) {
  message("  Found cached clustered object — loading: ", tc_clust_rds)
  tc <- readRDS(tc_clust_rds)
} else {
  tc <- tc %>%
    FindVariableFeatures(nfeatures = 2000, verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(npcs = 30, verbose = FALSE)
  message("  Running Harmony (group.by.vars = ", paste(HARMONY_VARS, collapse = " + "), ")...")
  tc <- RunHarmony(tc, group.by.vars = HARMONY_VARS, reduction = "pca",
                   reduction.save = "harmony", verbose = FALSE)
  tc <- FindNeighbors(tc, reduction = "harmony", dims = 1:20, verbose = FALSE)
  for (res in CLUSTER_RESOLUTIONS) {
    tc <- FindClusters(tc, resolution = res, verbose = FALSE)
    tc@meta.data[[paste0("cluster_res", res)]] <- tc@meta.data$seurat_clusters
    message("  Resolution ", res, ": ", length(unique(tc@meta.data$seurat_clusters)), " clusters")
  }
  tc <- RunUMAP(tc, reduction = "harmony", dims = 1:20, verbose = FALSE)
  saveRDS(tc, tc_clust_rds)
  message("  Saved clustered object: ", tc_clust_rds)
}

Idents(tc) <- res_col_needed
tc@meta.data$t_cluster <- tc@meta.data[[res_col_needed]]
all_clusters <- levels(tc@meta.data$t_cluster)
message("  Using resolution ", DEFAULT_RES, " (", length(all_clusters), " clusters)")
print(table(tc@meta.data$t_cluster))

# =============================================================================
# STEP 3b — POST-HOC CLUSTER ANNOTATION (competing signatures, highest mean score)
# =============================================================================

message("\n=== Step 3b: Post-hoc cluster annotation ===")

gene_check <- bind_rows(lapply(names(canonical_markers), function(sig)
  data.frame(signature = sig, gene = canonical_markers[[sig]],
             present_in_data = canonical_markers[[sig]] %in% rownames(tc))))
write.csv(gene_check, paste0(output_dir, "tex_marker_gene_check.csv"), row.names = FALSE)
if (any(!gene_check$present_in_data))
  message("  MISSING from matrix: ",
          paste(gene_check$gene[!gene_check$present_in_data], collapse = ", "))

canonical_markers <- lapply(canonical_markers, function(g) unique(intersect(g, rownames(tc))))
tex_use <- canonical_markers$Tex

tc <- AddModuleScore(tc, features = canonical_markers, name = "AnnScore_")
ann_cols <- grep("^AnnScore_", colnames(tc@meta.data), value = TRUE)[seq_along(canonical_markers)]
names(ann_cols) <- names(canonical_markers)
tc@meta.data$Tex_score <- tc@meta.data[[ann_cols[["Tex"]]]]
tc@meta.data$Tex_high  <- tc@meta.data$Tex_score > TEX_THRESHOLD   # per-cell comparison only

cluster_scores <- tc@meta.data %>%
  group_by(cluster = t_cluster) %>%
  summarise(across(all_of(unname(ann_cols)), mean), .groups = "drop")
colnames(cluster_scores)[-1] <- names(canonical_markers)

cluster_labels <- cluster_scores %>%
  pivot_longer(-cluster, names_to = "type", values_to = "score") %>%
  group_by(cluster) %>% arrange(desc(score), .by_group = TRUE) %>%
  summarise(top_type = first(type), top_score = first(score),
            sec_type = nth(type, 2), margin = top_score - nth(score, 2), .groups = "drop") %>%
  mutate(label = case_when(top_score <= 0 ~ "Uncertain",
                           margin < ANN_MIN_MARGIN ~ "Uncertain",
                           TRUE ~ top_type)) %>%
  left_join(tc@meta.data %>% count(cluster = t_cluster, name = "n_cells"), by = "cluster")
write.csv(cluster_scores %>% left_join(cluster_labels, by = "cluster"),
          paste0(output_dir, "cluster_annotation_scores.csv"), row.names = FALSE)
message("  Cluster labels:")
print(as.data.frame(cluster_labels %>% select(cluster, n_cells, label, top_score, sec_type, margin)), digits = 3)

label_map <- setNames(cluster_labels$label, as.character(cluster_labels$cluster))
tc@meta.data$t_label <- label_map[as.character(tc@meta.data$t_cluster)]
tc@meta.data$Tex_cluster <- tc@meta.data$t_label == "Tex"
message("  T cells in Tex clusters: ", sum(tc@meta.data$Tex_cluster), " of ", ncol(tc),
        " (", round(100 * mean(tc@meta.data$Tex_cluster), 1), "%)")
message("  Cells by label:"); print(table(tc@meta.data$t_label))
study_mix <- tc@meta.data %>% count(cluster = t_cluster, study, name = "n_cs") %>%
  group_by(cluster) %>% summarise(n = sum(n_cs), n_studies = n(),
                                  top_study = study[which.max(n_cs)],
                                  top_study_pct = round(100 * max(n_cs) / sum(n_cs), 1),
                                  .groups = "drop") %>%
  left_join(cluster_labels %>% select(cluster, label), by = "cluster")
write.csv(study_mix, paste0(output_dir, "cluster_study_mixing.csv"), row.names = FALSE)
message("  Study mixing per cluster (share of the dominant study):")
print(as.data.frame(study_mix))
message("  Agreement of cluster call with per-cell score > 0:")
print(table(cluster_Tex = tc@meta.data$Tex_cluster, cell_TexHigh = tc@meta.data$Tex_high))

# Per-gene detection (% of T cells with any count)
expr <- GetAssayData(tc, assay = "RNA", layer = "counts")[tex_use, , drop = FALSE]
detected <- as.data.frame(t(as.matrix(expr > 0)))
detected$sample <- tc@meta.data[[SAMPLE_COL]]

# =============================================================================
# STEP 4 — SAMPLE-LEVEL TABLE
# =============================================================================

message("\n=== Step 4: Sample-level table ===")

per_sample_T <- tc@meta.data %>%
  group_by(sample = .data[[SAMPLE_COL]]) %>%
  summarise(n_T = n(), n_Tex = sum(Tex_cluster), n_TexHigh = sum(Tex_high),
            mean_Tex_score = mean(Tex_score), .groups = "drop")

# Per-sample composition over ALL T-cell states (for the stacked bar / CSV)
per_sample_states <- tc@meta.data %>%
  count(sample = .data[[SAMPLE_COL]], t_label) %>%
  complete(sample, t_label, fill = list(n = 0L)) %>%   # absent states count as 0
  group_by(sample) %>% mutate(pct_of_T = 100 * n / sum(n)) %>% ungroup()
write.csv(per_sample_states %>% select(sample, t_label, n, pct_of_T) %>%
            pivot_wider(names_from = t_label, values_from = c(n, pct_of_T), values_fill = 0),
          paste0(output_dir, "sample_tcell_state_composition.csv"), row.names = FALSE)

per_sample_genes <- detected %>%
  group_by(sample) %>%
  summarise(across(all_of(tex_use), ~ 100 * mean(.x)), n_T = n(), .groups = "drop")

sample_tbl <- sample_universe %>%
  left_join(per_sample_T, by = "sample") %>%
  mutate(n_T  = replace_na(n_T, 0L),
         n_Tex = replace_na(n_Tex, 0L),
         n_TexHigh = replace_na(n_TexHigh, 0L),
         pct_Tex_of_all    = 100 * n_Tex / total_cells,
         pct_T_of_all      = 100 * n_T / total_cells,
         pct_Tex_of_Tcells = ifelse(n_T >= MIN_T_CELLS, 100 * n_Tex / n_T, NA_real_),
         pct_TexHigh_of_Tcells = ifelse(n_T >= MIN_T_CELLS, 100 * n_TexHigh / n_T, NA_real_),
         mean_Tex_score    = ifelse(n_T >= MIN_T_CELLS, mean_Tex_score, NA_real_))
write.csv(sample_tbl, paste0(output_dir, "sample_tex_metrics.csv"), row.names = FALSE)
write.csv(per_sample_genes %>% filter(n_T >= MIN_T_CELLS),
          paste0(output_dir, "sample_tex_gene_detection_pct.csv"), row.names = FALSE)
message("  Samples with >= ", MIN_T_CELLS, " T cells: ", sum(sample_tbl$n_T >= MIN_T_CELLS),
        " of ", nrow(sample_tbl))

# =============================================================================
# STEP 5 — STATISTICS
# =============================================================================

message("\n=== Step 5: High vs Low AS ===")

metrics <- c(pct_Tex_of_Tcells = "% Tex (cluster) of T cells",
             pct_Tex_of_all = "% Tex (cluster) of all cells",
             mean_Tex_score = "Mean Tex score (T cells)",
             pct_TexHigh_of_Tcells = "% Tex-high (cell score > 0) of T cells",
             pct_T_of_all = "% T cells of all cells")

stat_tbl <- bind_rows(lapply(names(metrics), function(m) {
  d  <- sample_tbl %>% filter(!is.na(.data[[m]]))
  hl <- d %>% filter(aneuploidy_group %in% c("High", "Low"))
  w  <- tryCatch(wilcox.test(hl[[m]][hl$aneuploidy_group == "High"],
                             hl[[m]][hl$aneuploidy_group == "Low"])$p.value, error = function(e) NA_real_)
  fit <- lm(as.formula(paste(m, "~ Malignant_Mean_AS + cancer_type")), data = d)
  co  <- summary(fit)$coefficients["Malignant_Mean_AS", ]
  ct  <- cor.test(d[[m]], d$Malignant_Mean_AS, method = "spearman", exact = FALSE)
  data.frame(metric = m, label = metrics[[m]], n = nrow(d),
             n_high = sum(hl$aneuploidy_group == "High"), n_low = sum(hl$aneuploidy_group == "Low"),
             median_high = median(hl[[m]][hl$aneuploidy_group == "High"]),
             median_low  = median(hl[[m]][hl$aneuploidy_group == "Low"]),
             wilcox_p = w, spearman_rho = unname(ct$estimate), spearman_p = ct$p.value,
             lm_estimate = co[["Estimate"]], lm_p = co[["Pr(>|t|)"]])
})) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, "BH"), lm_p_adj = p.adjust(lm_p, "BH"))
write.csv(stat_tbl, paste0(output_dir, "stats_tex_high_vs_low.csv"), row.names = FALSE)
print(as.data.frame(stat_tbl %>% select(label, n, median_low, median_high, wilcox_p, spearman_rho, lm_p)), digits = 3)

# Per-gene: detection % among T cells, High vs Low
gene_stats <- bind_rows(lapply(tex_use, function(g) {
  d <- per_sample_genes %>% filter(n_T >= MIN_T_CELLS) %>%
    inner_join(sample_universe %>% select(sample, cancer_type, Malignant_Mean_AS, aneuploidy_group), by = "sample")
  hl <- d %>% filter(aneuploidy_group %in% c("High", "Low"))
  w  <- wilcox.test(hl[[g]][hl$aneuploidy_group == "High"], hl[[g]][hl$aneuploidy_group == "Low"])$p.value
  fit <- lm(as.formula(paste0("`", g, "` ~ Malignant_Mean_AS + cancer_type")), data = d)
  co  <- summary(fit)$coefficients["Malignant_Mean_AS", ]
  data.frame(gene = g, median_pct_low = median(hl[[g]][hl$aneuploidy_group == "Low"]),
             median_pct_high = median(hl[[g]][hl$aneuploidy_group == "High"]),
             wilcox_p = w, lm_estimate = co[["Estimate"]], lm_p = co[["Pr(>|t|)"]])
})) %>% mutate(wilcox_p_adj = p.adjust(wilcox_p, "BH"), lm_p_adj = p.adjust(lm_p, "BH"))
write.csv(gene_stats, paste0(output_dir, "stats_tex_genes_high_vs_low.csv"), row.names = FALSE)
message("  Per-gene detection (% of T cells), High vs Low:")
print(as.data.frame(gene_stats), digits = 3)

# Per-cancer-type: within-T-cell exhaustion, High vs Low (descriptive)
ct_tbl <- sample_tbl %>%
  filter(!is.na(pct_Tex_of_Tcells), aneuploidy_group %in% c("High", "Low")) %>%
  group_by(cancer_type) %>%
  summarise(n_high = sum(aneuploidy_group == "High"), n_low = sum(aneuploidy_group == "Low"),
            median_high = median(pct_Tex_of_Tcells[aneuploidy_group == "High"]),
            median_low  = median(pct_Tex_of_Tcells[aneuploidy_group == "Low"]),
            wilcox_p = tryCatch(wilcox.test(pct_Tex_of_Tcells[aneuploidy_group == "High"],
                                            pct_Tex_of_Tcells[aneuploidy_group == "Low"])$p.value,
                                error = function(e) NA_real_),
            .groups = "drop") %>%
  filter(n_high >= 3, n_low >= 3) %>% arrange(wilcox_p)
write.csv(ct_tbl, paste0(output_dir, "stats_tex_pct_of_Tcells_by_cancer_type.csv"), row.names = FALSE)

# Save per-cell scores
write.csv(tc@meta.data %>% rownames_to_column("cell") %>%
            select(cell, all_of(SAMPLE_COL), cancer_type, Malignant_Mean_AS, aneuploidy_group,
                   t_cluster, t_label, Tex_cluster, Tex_score, Tex_high, all_of(unname(ann_cols))),
          paste0(output_dir, "per_cell_tex_scores.csv"), row.names = FALSE)

# =============================================================================
# PLOTS
# =============================================================================

violin_hl <- function(df, ycol, ylab, ylabels = waiver()) {
  ggplot(df %>% filter(aneuploidy_group %in% c("High", "Low"), !is.na(.data[[ycol]])),
         aes(x = aneuploidy_group, y = .data[[ycol]], fill = aneuploidy_group)) +
    geom_violin(trim = FALSE, alpha = 0.6) +
    geom_boxplot(width = 0.1, color = "black", outlier.shape = NA) +
    geom_beeswarm(aes(color = aneuploidy_group), size = 1.2, alpha = 0.5, cex = 2) +
    stat_compare_means(method = "wilcox.test", comparisons = list(c("Low", "High")),
                       label = "p.format", size = 5) +
    scale_fill_manual(values = group_colors, breaks = c("High", "Low"),
                      labels = c("High AS", "Low AS"), name = "Sample AS") +
    scale_color_manual(values = group_colors, guide = "none") +
    scale_x_discrete(labels = c("Low" = "Low AS", "High" = "High AS")) +
    scale_y_continuous(labels = ylabels) +
    labs(x = "Aneuploidy Group", y = ylab) +
    guy_graph + theme(legend.position = "none")
}

# =============================================================================
# STEP 6 — EVERY T-CELL STATE vs ANEUPLOIDY  (as the M1/M2 section)
#   per sample: % of T cells (needs >= MIN_T_CELLS) and % of all cells, per state
#   Wilcoxon High vs Low, Spearman vs AS, LM (metric ~ AS + cancer_type), BH within metric
# =============================================================================

message("\n=== Step 6: All T-cell states vs Malignant_Mean_AS ===")

state_colors <- c(Tex = "#d62728", Naive = "#1f77b4", Memory = "#17becf", Cytotoxic = "#9467bd",
                  Trm = "#2ca02c", Treg = "#ff7f0e", ISG = "#bcbd22", Cycling = "#8c564b",
                  MAIT_gdT = "#e377c2", Uncertain = "#AAAAAA")
state_levels <- intersect(names(state_colors), unique(tc@meta.data$t_label))

state_props <- expand.grid(sample = sample_universe$sample, t_label = state_levels,
                           stringsAsFactors = FALSE) %>%
  left_join(per_sample_states %>% select(sample, t_label, n), by = c("sample", "t_label")) %>%
  mutate(n = replace_na(n, 0L)) %>%
  left_join(sample_tbl %>% select(sample, cancer_type, Malignant_Mean_AS, aneuploidy_group,
                                  total_cells, n_T), by = "sample") %>%
  mutate(pct_of_Tcells = ifelse(n_T >= MIN_T_CELLS, 100 * n / n_T, NA_real_),
         pct_of_all    = 100 * n / total_cells,
         t_label       = factor(t_label, levels = state_levels))

write.csv(state_props %>% select(sample, t_label, n, pct_of_Tcells, pct_of_all) %>%
            pivot_wider(names_from = t_label, values_from = c(n, pct_of_Tcells, pct_of_all)) %>%
            left_join(sample_tbl %>% select(sample, cancer_type, Malignant_Mean_AS, aneuploidy_group,
                                            total_cells, n_T), by = "sample"),
          paste0(output_dir, "sample_state_proportions.csv"), row.names = FALSE)

state_stats <- bind_rows(lapply(c("pct_of_Tcells", "pct_of_all"), function(m) {
  bind_rows(lapply(state_levels, function(st) {
    d  <- state_props %>% filter(t_label == st, !is.na(.data[[m]]))
    hl <- d %>% filter(aneuploidy_group %in% c("High", "Low"))
    w  <- tryCatch(wilcox.test(hl[[m]][hl$aneuploidy_group == "High"],
                               hl[[m]][hl$aneuploidy_group == "Low"])$p.value, error = function(e) NA_real_)
    ct <- suppressWarnings(cor.test(d[[m]], d$Malignant_Mean_AS, method = "spearman", exact = FALSE))
    fit <- lm(as.formula(paste(m, "~ Malignant_Mean_AS + cancer_type")), data = d)
    co  <- summary(fit)$coefficients["Malignant_Mean_AS", ]
    data.frame(metric = m, state = st, n = nrow(d),
               n_high = sum(hl$aneuploidy_group == "High"), n_low = sum(hl$aneuploidy_group == "Low"),
               mean_high = mean(hl[[m]][hl$aneuploidy_group == "High"]),
               mean_low  = mean(hl[[m]][hl$aneuploidy_group == "Low"]),
               wilcox_p = w, spearman_rho = unname(ct$estimate), spearman_p = ct$p.value,
               lm_estimate = co[["Estimate"]], lm_p = co[["Pr(>|t|)"]])
  })) %>% mutate(wilcox_p_adj = p.adjust(wilcox_p, "BH"), lm_p_adj = p.adjust(lm_p, "BH"),
                 sig = case_when(lm_p_adj < 0.001 ~ "***", lm_p_adj < 0.01 ~ "**",
                                 lm_p_adj < 0.05 ~ "*", TRUE ~ "ns"))
}))
write.csv(state_stats, paste0(output_dir, "stats_states_vs_AS.csv"), row.names = FALSE)
message("  Per-state results:")
print(as.data.frame(state_stats %>% select(metric, state, mean_low, mean_high, wilcox_p, spearman_rho, lm_p, lm_p_adj, sig)), digits = 3)

# ---- Plot 5: violin High vs Low per state, % of T cells and % of all cells
message("\n--- Plot 5: states High vs Low ---")
state_violin <- function(m, ylab, stem, w = 16, h = 10) {
  d <- state_props %>% filter(aneuploidy_group %in% c("High", "Low"), !is.na(.data[[m]]))
  p <- ggplot(d, aes(x = aneuploidy_group, y = .data[[m]], fill = aneuploidy_group)) +
    geom_violin(trim = FALSE, alpha = 0.6) +
    geom_boxplot(width = 0.1, color = "black", outlier.shape = NA) +
    geom_beeswarm(aes(color = aneuploidy_group), size = 1, alpha = 0.5, cex = 1.5) +
    stat_compare_means(method = "wilcox.test", comparisons = list(c("Low", "High")),
                       label = "p.format", size = 5) +
    facet_wrap(~ t_label, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = group_colors, breaks = c("High", "Low"),
                      labels = c("High AS", "Low AS"), name = "Sample AS") +
    scale_color_manual(values = group_colors, guide = "none") +
    scale_x_discrete(labels = c("Low" = "Low AS", "High" = "High AS")) +
    scale_y_continuous(labels = function(x) paste0(x, "%")) +
    labs(x = "Aneuploidy Group", y = ylab) +
    guy_graph + theme(legend.position = "right")
  save_publication_png(p, stem, w = w, h = h)
}
state_violin("pct_of_Tcells", "% of T cells",   "05_states_high_vs_low_pct_of_Tcells")
state_violin("pct_of_all",    "% of all cells", "06_states_high_vs_low_pct_of_all_cells")

# ---- Plot 7: scatter vs AS per state (% of T cells)
message("\n--- Plot 7: states vs AS scatter ---")
cor_lab <- state_stats %>% filter(metric == "pct_of_Tcells") %>%
  mutate(label = paste0("rho = ", round(spearman_rho, 2), "\np = ", signif(spearman_p, 2)),
         t_label = factor(state, levels = state_levels))
p7 <- ggplot(state_props %>% filter(!is.na(pct_of_Tcells)),
             aes(x = Malignant_Mean_AS, y = pct_of_Tcells, color = t_label)) +
  geom_point(alpha = 0.6, size = 1.8) +
  geom_smooth(method = "lm", color = alpha("blue", 0.5), level = 0.95) +
  geom_text(data = cor_lab, aes(x = Inf, y = Inf, label = label), hjust = 1.05, vjust = 1.4,
            inherit.aes = FALSE, size = 5) +
  facet_wrap(~ t_label, scales = "free_y", nrow = 2) +
  scale_color_manual(values = state_colors, guide = "none") +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  labs(x = "Malignant-Cell Aneuploidy Score", y = "% of T cells") + guy_graph
save_publication_png(p7, "07_states_vs_AS_scatter", w = 16, h = 10)

# ---- Plot 8: LM coefficient bars (both metrics)
message("\n--- Plot 8: states LM barplot ---")
p8 <- ggplot(state_stats %>%
               mutate(metric = recode(metric, pct_of_Tcells = "% of T cells", pct_of_all = "% of all cells"),
                      state = factor(state, levels = rev(state_levels))),
             aes(x = state, y = lm_estimate, fill = lm_estimate > 0)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(aes(label = ifelse(sig == "ns", "", sig),
                hjust = ifelse(lm_estimate < 0, 1.1, -0.1)), size = 7) +
  coord_flip() +
  facet_wrap(~ metric, scales = "free_x") +
  scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = 0.25)) +
  labs(x = "T-cell state", y = "Association with Malignant-Cell AS\n(LM coefficient, cancer-type controlled)") +
  guy_graph
save_publication_png(p8, "08_states_lm_barplot", w = 14, h = 7)

# ---- Plot 0: UMAP (clusters / state labels / Tex score) + cluster score heat map
message("\n--- Plot 0: UMAP + heat map ---")
library(RColorBrewer); library(pheatmap)
state_colors <- c(Tex = "#d62728", Naive = "#1f77b4", Memory = "#17becf", Cytotoxic = "#9467bd",
                  Trm = "#2ca02c", Treg = "#ff7f0e", ISG = "#bcbd22", Cycling = "#8c564b",
                  MAIT_gdT = "#e377c2", Uncertain = "#AAAAAA")
cluster_pal <- setNames(colorRampPalette(brewer.pal(12, "Paired"))(length(all_clusters)), all_clusters)
umap_theme <- guy_graph + theme(axis.text = element_blank(), axis.ticks = element_blank(),
                                axis.title = element_blank(), axis.line = element_blank())
# Point size scaled to cell number: with >100k cells, 0.2 pt at 300 dpi leaves the panel
# mostly white. ~1 pt for 100k cells in an 8-inch panel fills it without smearing.
UMAP_PT <- max(0.4, min(1.5, 1e5 / ncol(tc)))
message("  UMAP point size: ", round(UMAP_PT, 2), " (", ncol(tc), " cells)")
big_legend <- guides(color = guide_legend(override.aes = list(size = 5)))
p0a <- DimPlot(tc, group.by = "t_cluster", cols = cluster_pal, pt.size = UMAP_PT, label = TRUE,
               label.size = 7, repel = TRUE) + labs(title = paste0("Clusters (res ", DEFAULT_RES, ")")) +
  umap_theme + theme(legend.position = "none")
p0b <- DimPlot(tc, group.by = "t_label", cols = state_colors, pt.size = UMAP_PT) +
  labs(title = "Cluster annotation") + umap_theme + big_legend
# Tex score: high cells drawn last, colour scale clipped to the 2nd-98th percentile so the
# bulk of near-zero cells does not wash the scale out
tex_lim <- quantile(tc@meta.data$Tex_score, c(0.02, 0.98))
p0c <- FeaturePlot(tc, features = "Tex_score", pt.size = UMAP_PT, order = TRUE) +
  scale_color_gradientn(colours = c("#2166ac", "#d9d9d9", "#b2182b"), limits = tex_lim,
                        oob = scales::squish, name = "Tex\nscore") +
  labs(title = "Tex score (per cell)") + umap_theme
p0d <- DimPlot(tc, group.by = "aneuploidy_group", cols = group_colors, pt.size = UMAP_PT, na.value = "grey85",
               shuffle = TRUE) +
  labs(title = "Aneuploidy group") + umap_theme + big_legend
p0f <- DimPlot(tc, group.by = "study", pt.size = UMAP_PT, shuffle = TRUE) +
  labs(title = "Study") + umap_theme + theme(legend.text = element_text(size = 11)) + big_legend
save_publication_png((p0a | p0b | p0f) / (p0c | p0d | plot_spacer()), "00_umap_tcells", w = 24, h = 14)

# ---- Plot 0d: per-cell Tex score on its own — score, Tex-high cells, score by state
message("\n--- Plot 0d: Tex score per cell ---")
p0g <- p0c + labs(title = "Tex module score per cell") +
  theme(legend.key.size = unit(1.2, "cm"))
tex_high_cells <- rownames(tc@meta.data)[tc@meta.data$Tex_high]
p0h <- DimPlot(tc, cells.highlight = tex_high_cells, cols.highlight = "#b2182b", cols = "#d9d9d9",
               sizes.highlight = UMAP_PT, pt.size = UMAP_PT) +
  labs(title = paste0("Tex-high cells (score > ", TEX_THRESHOLD, "): ",
                      round(100 * mean(tc@meta.data$Tex_high), 1), "% of T cells")) +
  umap_theme + theme(legend.position = "none")
vln_df <- tc@meta.data %>% mutate(t_label = factor(t_label, levels = names(state_colors)))
p0i <- ggplot(vln_df, aes(x = t_label, y = Tex_score, fill = t_label)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  geom_hline(yintercept = TEX_THRESHOLD, linetype = "dashed") +
  scale_fill_manual(values = state_colors, guide = "none") +
  labs(x = NULL, y = "Tex score", title = "Tex score by cluster label") +
  guy_graph + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_publication_png((p0g | p0h) / p0i + plot_layout(heights = c(1.4, 1)), "00d_umap_tex_score_per_cell", w = 18, h = 16)

hm <- cluster_scores %>% column_to_rownames("cluster") %>% as.matrix()
row_ann <- cluster_labels %>% select(cluster, Label = label) %>% column_to_rownames("cluster")
agg_png(paste0(output_dir, "00b_cluster_score_heatmap.png"), width = 11, height = 11, units = "in", res = 300)
pheatmap(scale(hm), cluster_cols = FALSE, annotation_row = row_ann,
         annotation_colors = list(Label = state_colors[unique(row_ann$Label)]),
         color = colorRampPalette(c("#1F77B4", "white", "#D62728"))(101),
         fontsize = 16, fontsize_row = 16, fontsize_col = 16, angle_col = 45,
         main = "Mean module score per cluster (column z-score)",
         display_numbers = round(hm, 2), number_color = "black", fontsize_number = 11)
dev.off(); message("Saved: 00b_cluster_score_heatmap")

# ---- Plot 0c: T-cell state composition, High vs Low AS (mean % of T cells)
stack_df <- per_sample_states %>%
  inner_join(sample_tbl %>% filter(n_T >= MIN_T_CELLS) %>% select(sample, aneuploidy_group), by = "sample") %>%
  filter(aneuploidy_group %in% c("High", "Low")) %>%
  group_by(aneuploidy_group, t_label) %>% summarise(mean_pct = mean(pct_of_T), .groups = "drop")
p0e <- ggplot(stack_df, aes(x = aneuploidy_group, y = mean_pct, fill = t_label)) +
  geom_bar(stat = "identity", width = 0.55, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = state_colors, name = "T-cell state") +
  scale_x_discrete(labels = c("Low" = "Low AS", "High" = "High AS")) +
  labs(x = "Aneuploidy Group", y = "Mean % of T cells") + guy_graph
save_publication_png(p0e, "00c_tcell_states_stacked_bar", w = 8, h = 7)

# ---- Plot 0c2: same, but as % of ALL cells (bars sum to the mean T-cell share of the tumour)
stack_all <- state_props %>%
  filter(aneuploidy_group %in% c("High", "Low")) %>%
  group_by(aneuploidy_group, t_label) %>% summarise(mean_pct = mean(pct_of_all), .groups = "drop")
p0e2 <- ggplot(stack_all, aes(x = aneuploidy_group, y = mean_pct, fill = t_label)) +
  geom_bar(stat = "identity", width = 0.55, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = state_colors, name = "T-cell state") +
  scale_x_discrete(labels = c("Low" = "Low AS", "High" = "High AS")) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Aneuploidy Group", y = "Mean % of all cells") + guy_graph
save_publication_png(p0e2, "00c2_tcell_states_stacked_bar_pct_of_all_cells", w = 8, h = 7)

# ---- Plot 1: the Tex read-outs, High vs Low
message("\n--- Plot 1: Tex metrics High vs Low ---")
p1a <- violin_hl(sample_tbl, "pct_Tex_of_Tcells", "% of T cells") + labs(title = "Tex clusters, % of T cells")
p1b <- violin_hl(sample_tbl, "pct_Tex_of_all", "% of all cells") + labs(title = "Tex clusters, % of all cells")
p1c <- violin_hl(sample_tbl, "mean_Tex_score", "Mean Tex score (T cells)") + labs(title = "Mean Tex score")
save_publication_png(p1a | p1b | p1c, "01_tex_metrics_high_vs_low", w = 18, h = 6.5)

# ---- Plot 2: scatter vs continuous AS
message("\n--- Plot 2: scatter vs AS ---")
scatter_as <- function(df, ycol, ylab, title) {
  d <- df %>% filter(!is.na(.data[[ycol]]))
  ct <- cor.test(d[[ycol]], d$Malignant_Mean_AS, method = "spearman", exact = FALSE)
  ggplot(d, aes(x = Malignant_Mean_AS, y = .data[[ycol]])) +
    geom_point(alpha = 0.6, size = 2, color = "#004D40") +
    geom_smooth(method = "lm", color = alpha("blue", 0.5), level = 0.95) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 5.5,
             label = paste0("rho = ", round(ct$estimate, 2), "\np = ", signif(ct$p.value, 2))) +
    labs(x = "Malignant-Cell Aneuploidy Score", y = ylab, title = title) + guy_graph
}
p2a <- scatter_as(sample_tbl, "pct_Tex_of_Tcells", "% of T cells", "Tex clusters, % of T cells")
p2b <- scatter_as(sample_tbl, "pct_Tex_of_all", "% of all cells", "Tex clusters, % of all cells")
p2c <- scatter_as(sample_tbl, "mean_Tex_score", "Mean Tex score (T cells)", "Mean Tex score")
save_publication_png(p2a | p2b | p2c, "02_tex_metrics_vs_AS_scatter", w = 18, h = 6.5)

# ---- Plot 3: per-gene detection in T cells, High vs Low
message("\n--- Plot 3: per-gene detection ---")
gene_long <- per_sample_genes %>% filter(n_T >= MIN_T_CELLS) %>%
  inner_join(sample_universe %>% select(sample, aneuploidy_group), by = "sample") %>%
  filter(aneuploidy_group %in% c("High", "Low")) %>%
  pivot_longer(all_of(tex_use), names_to = "gene", values_to = "pct_detected") %>%
  mutate(gene = factor(gene, levels = tex_use))
p3 <- ggplot(gene_long, aes(x = gene, y = pct_detected, fill = aneuploidy_group)) +
  geom_boxplot(outlier.size = 0.8, width = 0.7, position = position_dodge(0.8)) +
  stat_compare_means(aes(group = aneuploidy_group), method = "wilcox.test", label = "p.signif",
                     size = 6, hide.ns = TRUE) +
  scale_fill_manual(values = group_colors, breaks = c("High", "Low"),
                    labels = c("High AS", "Low AS"), name = "Sample AS") +
  labs(x = NULL, y = "% of T cells expressing (per sample)", title = "Tex markers in T cells") +
  guy_graph + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_publication_png(p3, "03_tex_genes_detection_high_vs_low", w = 13, h = 7)

# ---- Plot 4: per cancer type, % Tex-high of T cells
message("\n--- Plot 4: per cancer type ---")
ct_keep <- ct_tbl$cancer_type
p4 <- ggplot(sample_tbl %>% filter(cancer_type %in% ct_keep, !is.na(pct_Tex_of_Tcells),
                                   aneuploidy_group %in% c("High", "Low")),
             aes(x = aneuploidy_group, y = pct_Tex_of_Tcells, fill = aneuploidy_group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_beeswarm(size = 1.3, alpha = 0.6, cex = 2.5) +
  stat_compare_means(method = "wilcox.test", comparisons = list(c("Low", "High")),
                     label = "p.format", size = 4.5) +
  facet_wrap(~ cancer_type, scales = "free_y") +
  scale_fill_manual(values = group_colors, guide = "none") +
  scale_x_discrete(labels = c("Low" = "Low AS", "High" = "High AS")) +
  labs(x = NULL, y = "Tex clusters, % of T cells") +
  guy_graph + theme(axis.text.x = element_text(size = 14))
save_publication_png(p4, "04_tex_pct_of_Tcells_by_cancer_type", w = 16, h = 11)

message("\nDone. Outputs in: ", output_dir)
})

# =============================================================================
# 5. FIGURES
# =============================================================================
local({
# Redraws every panel from the saved tables of the sections above (no re-clustering; the only
# statistics are the tests printed on the plots). Output: <OUT_DIR>/<figure>/<figure>.pdf + .png,
# panels_pdf/, panels_png/

suppressPackageStartupMessages({
  library(grid); library(gridExtra); library(dplyr); library(tidyr); library(ggplot2); library(ggpubr); library(ggbeeswarm)
  library(scales); library(patchwork); library(ragg)
})
options(bitmapType = "cairo"); set.seed(42)
if (!isTRUE(l10n_info()[["UTF-8"]])) suppressWarnings(Sys.setlocale("LC_ALL", "C.UTF-8"))   # arrows, minus signs and \u00b5 need UTF-8

# =============================================================================
# CONFIG
# =============================================================================
ROOT    <- ".../Single_Cell/Tirosh_Analysis/"
ORIG    <- paste0(ROOT, "All_Cells_Malignant_Clustering_2/TME_Comprehensive_Analysis_1.7_SolidOnly/")
XEN     <- ".../06_xenium_spatial/figure_data/"   # per-figure tables of 06_xenium_spatial
OUT_DIR <- paste0(ROOT, "Paper_Final_Immune_Figures/")

COMP_ORIG        <- paste0(ORIG, "Publication_Figures_filtered/cell_type_percent_of_all_cells.csv")
LM_ORIG_DIR      <- paste0(ORIG, "Publication_Figures_filtered/")

SUBTYPE_DIR <- "Macrophages/Macrophage_Subtype_Analysis_filtered_harmony_study_res0.5_onesided/"
CS_DIR      <- "Macrophages/Macrophage_CS_Polarity_filtered_onesided/"
TCELL_DIR   <- "T_cells/T_cell_Exhaustion_Analysis_filtered_noSmartseq2_res0.5/"   # two-sided T-cell run

MAX_OTHER_PCT               <- 40
MIN_SAMPLES_PER_CANCER_TYPE <- 10
FS                          <- 1.1   # font scale: every text size (guy_graph theme, legends, labels) is multiplied by this
XS                          <- 0.8   # extra factor for the text of the spatial (Xenium) panels, which sit three across in Figure 6
XEN2_YLAB_W                 <- 1.6   # y-label column (inches) of the two-row spatial panels, so their axes match
MIN_PER_TYPE_CENTERING      <- 3     # the within-type CS ratio plots
PNG_DPI                     <- 600
PRINT_WIDTH_IN              <- 8.3   # every full figure is saved this wide (A4 width)
MAX_HEIGHT_IN               <- 11.7  # and never taller than this (A4 height)
DESIGN_WIDTH_IN             <- 20    # width the layouts and font sizes are designed at; output = design x SC
SC                          <- PRINT_WIDTH_IN / DESIGN_WIDTH_IN

immune_cell_names <- c("B_cell", "Dendritic", "Granulocyte", "Immune_Other", "Macrophage",
                       "Mast", "Monocyte", "NK_cell", "Plasma", "T_cell")

# =============================================================================
# THEME & COLOURS (Guy Graph Style; identical to the composition section)
# =============================================================================
guy_graph = theme_minimal() + theme(axis.text=element_text(size=17),
                                    axis.title=element_text(size=22),
                                    plot.title = element_text(hjust=0.5, face="bold", size=24),
                                    axis.text.x = element_text(angle = 0, size = 17 * FS),
                                    axis.text.y = element_text(size = 17 * FS),
                                    legend.key.size = unit(1.15, 'cm'),
                                    panel.grid.major = element_blank(),
                                    panel.grid.minor = element_blank(),
                                    legend.title = element_text(size=17),
                                    legend.text = element_text(size = 15 * FS),
                                    panel.border = element_blank(),
                                    axis.line = element_line(color = "black"),
                                    strip.text = element_text(size = 18 * FS))

cancer_cols <- c("Brain" = "dodgerblue4", "Breast" = "deeppink3", "Colorectal" = "forestgreen",
                 "HN" = "orange", "Head and Neck" = "orange", "Hematologic" = "red3", "Kidney" = "yellow",
                 "Liver" = "bisque3", "Lung" = "purple", "Neuroendocrine" = "lightblue", "Ovarian" = "lightpink",
                 "Pancreas" = "lightgreen", "Pituitary" = "darkcyan", "Prostate" = "darkred",
                 "Sarcoma" = "darkorange", "Skin" = "chocolate4")
group_colors       <- c("High" = "#004D40", "Low" = "#B2DFDB", "Intermediate" = "#26A69A")
subtype_colors_034 <- c("M1-like" = "#e2a150", "M2-like/TAM" = "#dfa9df", "Uncertain" = "#AAAAAA")
CLASS_LABELS       <- c("CXCL9+", "SPP1+", "CXCL9+ SPP1+", "CXCL9- SPP1-")
class_colors       <- c("CXCL9+" = "#2166AC", "SPP1+" = "#D6604D", "CXCL9+ SPP1+" = "#7B3294", "CXCL9- SPP1-" = "#BDBDBD")
state_colors       <- c(Tex = "#d62728", Naive = "#1f77b4", Memory = "#17becf", Cytotoxic = "#9467bd",
                        Trm = "#2ca02c", Treg = "#ff7f0e", ISG = "#bcbd22", Cycling = "#8c564b",
                        MAIT_gdT = "#e377c2", Uncertain = "#AAAAAA")
base_palette <- c("#E31A1C", "#1F78B4", "#33A02C", "#FF7F00", "#6A3D9A", "#B15928", "#A6CEE3", "#FB9A99", "#FDBF6F",
                  "#CAB2D6", "#FFFF33", "#01665E", "#D95F02", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666",
                  "#0000CD", "#DC143C", "#006400", "#4B0082", "#00CED1", "#8B4513", "#C71585", "#2E8B57", "#FF1493",
                  "#DAA520", "#4169E1", "#8B0000", "#00FA9A", "#FF6347", "#9400D3", "#3CB371", "#CD853F", "#1E90FF",
                  "#FF4500", "#228B22", "#DA70D6", "#B8860B")
# published cell-type colours of the composition plot (Figure 5A)
COMP_COLORS <- c("T cell" = "#E31A1C", Macrophage = "#1F78B4", Fibroblast = "#33A02C", Endothelial = "#FF7F00", "B cell" = "#6A3D9A",
  Epithelial = "#B15928", "Immune Other" = "#A6CEE3", Mast = "#FB9A99", Lactotroph = "#FDBF6F", "NK cell" = "#CAB2D6",
  Monocyte = "#FFFF33", Stellate = "#01665E", Ductal = "#D95F02", Dendritic = "#E7298A", Plasma = "#66A61E", ESC = "#E6AB02",
  Granulocyte = "#A6761D", Myocyte = "#0000CD", Oligodendrocyte = "#DC143C", Pericyte = "#006400", MSC = "#4B0082",
  Schwann = "#00CED1", Somatotroph = "#8B4513", Gonadotroph = "#C71585", Stem = "#2E8B57", Acinar = "#FF1493",
  Mesenchymal = "#DAA520", Erythroblast = "#4169E1", Alveolar = "#8B0000", "hpc-like" = "#00FA9A", Endocrine = "#FF6347",
  Lymphovascular = "#9400D3", Astrocyte = "#3CB371", Erythrocyte = "#CD853F", Undifferentiated = "#1E90FF",
  Malignant = "#000000", Unassigned = "#CCCCCC")
# spatial panels
xen_cols <- c(focus = "#2B7BDB", control = "#4D4D4D", other = "#BDBDBD")

stars  <- function(p) case_when(is.na(p) ~ "", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "")
fmt_p  <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))

# =============================================================================
# SAVING
# =============================================================================
PANELS <- list()   # figure -> named list of list(plot, w, h)
open_pdf <- function(file, w, h) if (capabilities("cairo")) cairo_pdf(file, width = w, height = h) else pdf(file, width = w, height = h)

#' Draw at design size (w x h inches) and save at print size (design x SC) as vector PDF and PNG.
#' The PDF is drawn at design size and rescaled with ghostscript, so text and lines shrink together.
#' @param draw  function that draws the figure on the open device
#' @param stem  output path without extension
#' @param w,h   design size in inches
save_scaled <- function(draw, stem, w, h) {
  tmp <- tempfile(fileext = ".pdf"); open_pdf(tmp, w, h); draw(); dev.off()
  gs <- Sys.which("gs")
  if (nzchar(gs)) {
    system2(gs, c("-q", "-o", shQuote(paste0(stem, ".pdf")), "-sDEVICE=pdfwrite", "-dFIXEDMEDIA", "-dPDFFitPage",
                  sprintf("-dDEVICEWIDTHPOINTS=%.2f", w * SC * 72), sprintf("-dDEVICEHEIGHTPOINTS=%.2f", h * SC * 72), shQuote(tmp)))
  } else { warning("ghostscript not found: PDF kept at design size"); file.copy(tmp, paste0(stem, ".pdf"), overwrite = TRUE) }
  unlink(tmp)
  agg_png(paste0(stem, ".png"), width = w * SC, height = h * SC, units = "in", res = PNG_DPI, scaling = SC); draw(); dev.off()
}

#' ggplot -> grob. If the plot carries attr "ylab_w" (inches), the y-axis label column is set to that width,
#' so stacked panels with different label lengths get axes of identical length and position.
as_grob <- function(plot) {
  g <- ggplotGrob(plot); w <- attr(plot, "ylab_w")
  if (!is.null(w)) g$widths[g$layout$l[g$layout$name == "axis-l"]] <- unit(w, "in")
  g
}

#' Register one panel and save it as PDF and PNG.
#' @param fig   figure folder name, e.g. "Figure_5"
#' @param id    panel letter, e.g. "A"
#' @param stem  short descriptive file stem
#' @param plot  ggplot object
#' @param w,h   panel size in inches (the size the fonts were designed for)
add_panel <- function(fig, id, stem, plot, w, h) {
  d_pdf <- paste0(OUT_DIR, fig, "/panels_pdf/"); d_png <- paste0(OUT_DIR, fig, "/panels_png/")
  dir.create(d_pdf, recursive = TRUE, showWarnings = FALSE); dir.create(d_png, recursive = TRUE, showWarnings = FALSE)
  f <- paste0(fig, id, "_", stem)
  save_scaled(function() { grid.newpage(); grid.draw(as_grob(plot)) }, paste0(d_pdf, f), w, h)
  file.rename(paste0(d_pdf, f, ".png"), paste0(d_png, f, ".png"))
  PANELS[[fig]][[id]] <<- list(plot = plot, w = w, h = h)
  message("Saved panel: ", f)
}

#' Compose the registered panels of a figure with a patchwork design and save PDF + PNG.
#' Each panel is placed whole (wrap_elements), so it looks exactly like its standalone file.
#' @param fig     figure folder name
#' @param design  patchwork area design string (letters = panel ids, # = empty)
#' @param heights row heights in design inches (figure height = their sum), so twin panels get identical cells
#' @param w       design width in inches
save_figure <- function(fig, design, heights, w = DESIGN_WIDTH_IN) {
  h <- sum(heights)
  ids <- names(PANELS[[fig]])
  if (h * SC > MAX_HEIGHT_IN + 0.01) stop(fig, " is taller than ", MAX_HEIGHT_IN, " in at print size")
  # built after the device is open, so text is measured with the font it is drawn in;
  # panel letter in its own row above the panel, so it never overlaps the plot
  build <- function() {
    plots <- lapply(ids, function(i) wrap_elements(full = gridExtra::arrangeGrob(
      as_grob(PANELS[[fig]][[i]]$plot),
      top = grid::textGrob(i, x = unit(0.004, "npc"), hjust = 0, gp = grid::gpar(fontsize = 34 * FS, fontface = "bold")),
      padding = unit(2.2, "line"))) + theme(plot.margin = margin(6, 10, 10, 10)))
    names(plots) <- ids
    wrap_plots(plots, design = design, heights = heights)
  }
  save_scaled(function() print(build()), paste0(OUT_DIR, fig, "/", fig), w, h)
  message("Saved figure: ", fig, " (", length(ids), " panels; ", round(w * SC, 2), " x ", round(h * SC, 2), " in)")
}

# =============================================================================
# DATA LOADERS
# =============================================================================
#' Composition table with the filters of the composition section.
#' @param csv cell_type_percent_of_all_cells.csv of a cohort
load_comp <- function(csv) {
  d <- read.csv(csv, check.names = FALSE, stringsAsFactors = FALSE) %>%
    filter(!is.na(Malignant_Mean_AS)) %>%
    mutate(cancer_type = ifelse(cancer_type == "HN", "Head and Neck", cancer_type))
  ic <- intersect(paste0("pct_", immune_cell_names), names(d))
  d$total_immune_pct <- rowSums(d[, ic], na.rm = TRUE)
  if ("pct_Unassigned" %in% names(d)) d <- d %>% filter(pct_Unassigned <= MAX_OTHER_PCT)
  d
}

#' Mean composition per cancer type in long form (plot 02 of the composition section).
comp_long <- function(d) {
  cols <- c(grep("^pct_", names(d), value = TRUE), "percent_malignant")
  d %>% select(sample, cancer_type, all_of(cols)) %>%
    pivot_longer(all_of(cols), names_to = "cell_type", values_to = "pct") %>%
    mutate(cell_type = gsub("^pct_", "", cell_type),
           cell_type = gsub("^percent_malignant$", "Malignant", cell_type),
           cell_type = case_when(cell_type %in% c("Ductal_1", "Ductal_2") ~ "Ductal",
                                 grepl("(?i)non[-_ ]?malignant", cell_type) | cell_type == "Unassigned" ~ "Unassigned",
                                 TRUE ~ cell_type),
           cell_type = gsub("_", " ", cell_type)) %>%
    group_by(cancer_type, sample, cell_type) %>% summarise(pct = sum(pct, na.rm = TRUE), .groups = "drop") %>%
    group_by(cancer_type, cell_type) %>% summarise(mean_pct = mean(pct, na.rm = TRUE), .groups = "drop")
}

#' Cell-type colour map of plot 02: colours by overall abundance rank, Malignant black, Unassigned grey.
comp_colors <- function(full_long) {
  rk <- full_long %>% group_by(cell_type) %>% summarise(m = mean(mean_pct, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(m)) %>% pull(cell_type)
  dyn <- setdiff(rk, c("Malignant", "Unassigned"))
  cm <- setNames(base_palette[seq_along(dyn)], dyn); cm["Malignant"] <- "#000000"; cm["Unassigned"] <- "#CCCCCC"
  list(colors = cm, dynamic = dyn)
}

# =============================================================================
# PANEL FUNCTIONS - single-cell cohorts
# =============================================================================
#' Full composition by cancer type; cancer types ordered by mean malignant percentage (descending).
#' @param d         filtered composition table
#' @param colors    fixed cell-type colours in stacking order (NULL = by abundance in d)
p_composition <- function(d, colors = NULL) {
  fl  <- comp_long(d)
  cc  <- if (is.null(colors)) comp_colors(fl) else list(colors = colors, dynamic = setdiff(names(colors), c("Malignant", "Unassigned")))
  ord <- c("Unassigned", rev(intersect(cc$dynamic, unique(fl$cell_type))),
           setdiff(setdiff(unique(fl$cell_type), names(cc$colors)), c("Malignant", "Unassigned")), "Malignant")
  ord <- intersect(ord, unique(fl$cell_type))
  miss <- setdiff(unique(fl$cell_type), names(cc$colors))
  if (length(miss)) cc$colors[miss] <- base_palette[length(cc$dynamic) + seq_along(miss)]
  fl$cell_type <- factor(fl$cell_type, levels = ord)
  ct_order <- fl %>% filter(cell_type == "Malignant") %>% arrange(desc(mean_pct)) %>% pull(cancer_type)   # by malignant %
  fl$cancer_type <- factor(fl$cancer_type, levels = ct_order)
  tot <- fl %>% group_by(cancer_type) %>% summarise(bar_total = sum(mean_pct), .groups = "drop") %>%
    left_join(d %>% count(cancer_type, name = "n_samples"), by = "cancer_type") %>% mutate(label = paste0("n=", n_samples))
  ggplot(fl, aes(x = cancer_type, y = mean_pct, fill = cell_type)) +
    geom_bar(stat = "identity", position = "stack") +
    geom_text(data = tot, aes(x = cancer_type, y = bar_total, label = label), inherit.aes = FALSE,
              vjust = -0.4, size = 3.9, fontface = "plain") +
    scale_fill_manual(values = cc$colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    guy_graph +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 13 * FS), legend.key.size = unit(0.34, 'cm'),
          legend.text = element_text(size = 9 * FS), legend.title = element_text(size = 10 * FS)) +
    guides(fill = guide_legend(ncol = 2, reverse = TRUE)) +
    labs(x = "Cancer Type", y = "Mean % of\nAll Cells", fill = "Cell Type")
}

#' Spearman label "rho = .., p = .." in the top-right corner (as stat_cor in the source plots).
cor_label <- function(x, y) {
  ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
  paste0("rho = ", round(ct$estimate, 2), "\np ", ifelse(ct$p.value < 2.2e-16, "< 2.2e-16", paste0("= ", signif(ct$p.value, 3))))
}

#' Pan-cancer scatter: total immune infiltration vs pseudo-bulk AS (plot 03).
p_pancancer <- function(d) {
  d <- d %>% filter(!is.na(Mean_AS))
  ggplot(d, aes(x = Mean_AS, y = total_immune_pct)) +
    geom_point(aes(color = cancer_type), alpha = 0.6, size = 2.5) +
    geom_smooth(method = "lm", formula = y ~ x, col = alpha('blue', 0.5), level = 0.95) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, size = 5 * FS, label = cor_label(d$Mean_AS, d$total_immune_pct)) +
    scale_color_manual(values = cancer_cols[names(cancer_cols) %in% unique(d$cancer_type)]) +
    guy_graph + labs(x = "Pseudo-Bulk Aneuploidy Score", y = "Immune Cell Infiltration ", color = "Cancer Type") +
    theme(legend.position = "right", legend.key.size = unit(0.5, 'cm'),
          legend.text = element_text(size = 10.5 * FS), legend.title = element_text(size = 12 * FS))
}

#' Pseudo-bulk AS vs tumour purity (plot 06).
p_purity <- function(d) {
  d <- d %>% filter(!is.na(Mean_AS), !is.na(percent_malignant))
  ggplot(d, aes(x = percent_malignant, y = Mean_AS)) +
    geom_point(aes(color = cancer_type), alpha = 0.55, size = 2) +
    geom_smooth(method = "lm", formula = y ~ x, col = alpha('blue', 0.5), level = 0.95) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, size = 5 * FS, label = cor_label(d$percent_malignant, d$Mean_AS)) +
    scale_color_manual(values = cancer_cols[names(cancer_cols) %in% unique(d$cancer_type)], name = "Cancer Type") +
    guy_graph + labs(x = "Tumor Purity", y = "Pseudo-Bulk Aneuploidy Score") +
    theme(legend.position = "right", legend.key.size = unit(0.5, 'cm'),
          legend.text = element_text(size = 10.5 * FS), legend.title = element_text(size = 12 * FS))
}

#' Cancer-type-controlled LM coefficients per immune cell type (plots 05a / 05b), from the saved table.
#' @param csv    05a_immune_lm_malignant_AS.csv or 05b_immune_lm_bulk_AS.csv
#' @param ytitle axis title
p_lm_bar <- function(csv, ytitle) {
  df <- read.csv(csv, stringsAsFactors = FALSE)
  ggplot(df, aes(x = reorder(cell_type, val), y = val)) +
    geom_bar(stat = "identity", aes(fill = val < 0), width = 0.7) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) + coord_flip() +
    scale_fill_manual(values = c("TRUE" = "steelblue", "FALSE" = "firebrick"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = 0.08)) +
    guy_graph + labs(x = "Cell Type", y = ytitle) + theme(axis.title.x = element_text(hjust = 1)) +
    geom_text(aes(label = ifelse(sig == "ns", "", sig), hjust = ifelse(val < 0, 1.1, -0.1)), size = 6 * FS)
}

#' Spearman correlation within each cancer type (>= 10 tumours) as bars (04d / 04f; nominal-p stars).
#' @param d    filtered composition table
#' @param y    column correlated with the AS
#' @param xvar AS column ("Mean_AS" = pseudo-bulk, "Malignant_Mean_AS")
#' @param ylab axis title
p_within_bar <- function(d, y, xvar, ylab) {
  keep <- names(which(table(d$cancer_type) >= MIN_SAMPLES_PER_CANCER_TYPE))
  dd <- d %>% filter(cancer_type %in% keep); dd$AS_x <- dd[[xvar]]; dd <- dd[!is.na(dd$AS_x), ]
  st <- dd %>% group_by(cancer_type) %>% summarise(
    n = n(), r = suppressWarnings(cor(AS_x, .data[[y]], method = "spearman")),
    p = suppressWarnings(cor.test(AS_x, .data[[y]], method = "spearman")$p.value), .groups = "drop") %>%
    arrange(r) %>% mutate(cancer_type = factor(cancer_type, levels = cancer_type),
                          lab = paste0("n=", n, " ", stars(p)), hj = ifelse(r < 0, 1.08, -0.08))
  lim <- max(abs(st$r)) + 0.45
  ggplot(st, aes(cancer_type, r, fill = r > 0)) + geom_col(width = 0.7) +
    geom_hline(yintercept = 0, color = "black") + geom_text(aes(label = lab, hjust = hj), size = 5.5 * FS) + coord_flip() +
    scale_y_continuous(limits = c(-lim, lim), breaks = scales::breaks_pretty(n = 4)) +
    scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"), guide = "none") +
    labs(x = NULL, y = ylab) + guy_graph + theme(axis.title.x = element_text(size = 20 * FS))
}

#' Violin + box + points, High vs Low AS, facetted (macrophage subtype / CS class / T-cell state plots).
#' @param df        long table: aneuploidy_group, value, facet
#' @param ylab      y-axis title
#' @param alt       Wilcoxon alternative for comparison (Low, High): "less" = one-sided High > Low; "two.sided"
#' @param points    "beeswarm" or "quasirandom"
#' @param ylabels   y label function
#' @param legend    FALSE drops the High/Low legend (when the neighbouring panel already shows it)
violin_hl <- function(df, ylab, alt = "less", points = "beeswarm", ylabels = label_percent(), nrow = 1, pt_size = 1.2, cex = 2, legend = TRUE) {
  pts <- if (points == "beeswarm") geom_beeswarm(aes(color = aneuploidy_group), size = pt_size, alpha = 0.5, cex = cex)
         else geom_quasirandom(aes(color = aneuploidy_group), size = pt_size, alpha = 0.5, width = 0.25)
  # p bracket drawn above the top of the violins (violin tails reach 3 bandwidths past the data), so it is always visible
  br <- df %>% group_by(facet) %>% summarise(
    p = suppressWarnings(wilcox.test(value[aneuploidy_group == "Low"], value[aneuploidy_group == "High"], alternative = alt)$p.value),
    top = max(tapply(value, aneuploidy_group, function(v) max(v) + 3 * bw.nrd0(v))),
    bot = min(tapply(value, aneuploidy_group, function(v) min(v) - 3 * bw.nrd0(v))), .groups = "drop") %>%
    mutate(span = top - bot, yb = top + 0.05 * span, tick = yb - 0.025 * span, ytxt = yb + 0.02 * span, ymax = yb + 0.14 * span,
           lab = sapply(p, format.pval, digits = 2))
  message("  [violin] ", paste0(br$facet, ": p = ", br$lab, collapse = " | "))
  ggplot(df, aes(x = aneuploidy_group, y = value, fill = aneuploidy_group)) +
    geom_violin(trim = FALSE, alpha = 0.6) + geom_boxplot(width = 0.1, color = "black", outlier.shape = NA) + pts +
    geom_segment(data = br, aes(x = 1, xend = 2, y = yb, yend = yb), inherit.aes = FALSE, linewidth = 0.5) +
    geom_segment(data = br, aes(x = 1, xend = 1, y = yb, yend = tick), inherit.aes = FALSE, linewidth = 0.5) +
    geom_segment(data = br, aes(x = 2, xend = 2, y = yb, yend = tick), inherit.aes = FALSE, linewidth = 0.5) +
    geom_text(data = br, aes(x = 1.5, y = ytxt, label = lab), vjust = 0, size = 5 * FS, inherit.aes = FALSE) +
    geom_blank(data = br, aes(x = 1.5, y = ymax), inherit.aes = FALSE) +
    facet_wrap(~ facet, scales = "free_y", nrow = nrow) +
    scale_fill_manual(values = group_colors, breaks = c("High", "Low"), labels = c("High AS", "Low AS"), name = "Sample AS") +
    scale_color_manual(values = group_colors, guide = "none") +
    scale_x_discrete(limits = c("Low", "High")) +                      # legend carries "Low AS" / "High AS"
    scale_y_continuous(labels = ylabels) +
    labs(title = NULL, x = "Aneuploidy Group", y = ylab) + guy_graph + theme(legend.position = if (legend) "right" else "none")
}

#' Per-tumour macrophage subtype proportions (of all cells), long form.
load_subtype <- function(base) {
  read.csv(paste0(base, SUBTYPE_DIR, "sample_subtype_proportions.csv"), check.names = FALSE, stringsAsFactors = FALSE) %>%
    mutate(`M1-like` = ifelse(total_cells == 0, 0, n_M1 / total_cells),
           `M2-like/TAM` = ifelse(total_cells == 0, 0, n_M2_Tam / total_cells),
           Uncertain = ifelse(total_cells == 0, 0, n_Uncertain / total_cells)) %>%
    pivot_longer(c(`M1-like`, `M2-like/TAM`, Uncertain), names_to = "mac_subtype", values_to = "prop")
}
p_subtype_violin <- function(base, legend = TRUE) violin_hl(
  load_subtype(base) %>% filter(aneuploidy_group %in% c("High", "Low"), total_cells > 0, mac_subtype != "Uncertain") %>%
    transmute(aneuploidy_group, value = prop, facet = mac_subtype), "% of All Cells", alt = "less", points = "beeswarm", legend = legend)
p_subtype_stack <- function(base) {
  sd <- load_subtype(base) %>% filter(aneuploidy_group %in% c("High", "Low"), total_cells > 0) %>%
    group_by(aneuploidy_group, mac_subtype) %>% summarise(mean_prop = mean(prop, na.rm = TRUE), .groups = "drop")
  ggplot(sd, aes(x = aneuploidy_group, y = mean_prop, fill = mac_subtype)) +
    geom_bar(stat = "identity", width = 0.55, color = "white", linewidth = 0.3) +
    scale_fill_manual(values = subtype_colors_034, name = "Macrophage Subtype") +
    scale_x_discrete(limits = c("Low", "High")) +
    scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.03))) +
    labs(title = NULL, x = "Aneuploidy Group", y = "Mean % of All Cells") + guy_graph
}
p_subtype_lm <- function(base) {
  lm_res <- read.csv(paste0(base, SUBTYPE_DIR, "lm_subtype_cancer_controlled.csv"), stringsAsFactors = FALSE) %>%
    mutate(subtype = recode(subtype, "M1_like" = "M1-like", "M2_like_TAM" = "M2-like/TAM")) %>% filter(subtype != "Uncertain")
  ggplot(lm_res, aes(x = reorder(subtype, estimate), y = estimate, fill = estimate > 0)) +
    geom_bar(stat = "identity", width = 0.7) + geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    geom_text(aes(label = ifelse(sig == "ns", "", sig), hjust = ifelse(estimate < 0, 1.1, -0.1)), size = 6 * FS) + coord_flip() +
    scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(if (min(lm_res$estimate) >= 0) 0 else 0.12, 0.12)),   # axis starts at 0
                       labels = function(b) ifelse(b == 0, "0.0", sapply(b, format, drop0trailing = TRUE, scientific = FALSE))) +
    labs(title = NULL, x = "Macrophage Subtype",
         y = "Association between Macrophage Subtype Infiltration and\nMalignant-Cell Aneuploidy Score (LM coefficient)") +
    guy_graph + theme(axis.title.x = element_text(hjust = 0.5, size = 18.5 * FS))   # long two-line title: slightly smaller so it stays inside the panel
}

#' Per-tumour CXCL9 / SPP1 table and its class proportions (of all cells), long form.
load_cs <- function(base) read.csv(paste0(base, CS_DIR, "sample_cs_polarity.csv"), check.names = FALSE, stringsAsFactors = FALSE)
cs_long <- function(base) load_cs(base) %>%
  pivot_longer(all_of(paste0("prop | ", CLASS_LABELS)), names_to = "class", values_to = "prop") %>%
  mutate(class = factor(sub("^prop \\| ", "", class), levels = CLASS_LABELS))
p_cs_violin <- function(base) violin_hl(
  cs_long(base) %>% filter(aneuploidy_group %in% c("High", "Low"), total_cells > 0, class %in% c("CXCL9+", "SPP1+")) %>% droplevels() %>%
    transmute(aneuploidy_group, value = prop, facet = class), "% of All Cells", alt = "less", points = "quasirandom")
p_cs_stack <- function(base) {
  sd <- cs_long(base) %>% filter(aneuploidy_group %in% c("High", "Low"), total_cells > 0) %>%
    group_by(aneuploidy_group, class) %>% summarise(mean_prop = mean(prop), .groups = "drop") %>%
    mutate(class = factor(class, levels = rev(CLASS_LABELS)))
  ggplot(sd, aes(aneuploidy_group, mean_prop, fill = class)) +
    geom_bar(stat = "identity", width = 0.55, color = "white", linewidth = 0.3) +
    scale_fill_manual(values = class_colors, name = "Macrophage class", guide = guide_legend(reverse = TRUE)) +
    scale_x_discrete(limits = c("Low", "High")) +
    scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.03))) +
    labs(title = NULL, x = "Aneuploidy Group", y = "Mean % of All Cells") + guy_graph
}
p_cs_lm <- function(base) {
  st <- read.csv(paste0(base, CS_DIR, "stats_cs_class_pct_of_all_cells.csv"), stringsAsFactors = FALSE) %>%
    filter(class %in% c("CXCL9+", "SPP1+")) %>% mutate(lm_estimate = 100 * lm_estimate)   # percentage points per AS unit
  ggplot(st, aes(reorder(class, lm_estimate), lm_estimate, fill = lm_estimate > 0)) +
    geom_bar(stat = "identity", width = 0.7) + geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    geom_text(aes(label = ifelse(lm_sig == "ns", "", lm_sig), hjust = ifelse(lm_estimate < 0, 1.1, -0.1)), size = 6 * FS) +
    coord_flip() + scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(if (min(st$lm_estimate) >= 0) 0 else 0.15, 0.15))) +   # axis starts at 0
    labs(title = NULL, x = "Macrophage class",
         y = "Association between Macrophage Class Infiltration and\nMalignant-Cell Aneuploidy Score (LM coefficient, % points)") +
    guy_graph + theme(axis.title.x = element_text(hjust = 0.5, size = 18.5 * FS))   # long two-line title: slightly smaller so it stays inside the panel
}
#' CS ratio vs malignant-cell AS, both centred on the cancer-type mean (07c of the within-type CS ratio plots; one-sided rho < 0).
p_cs_centered <- function(base) {
  d <- load_cs(base) %>% filter(cs_ok, !is.na(CS_ratio), !is.na(Malignant_Mean_AS)) %>%
    group_by(cancer_type) %>% filter(n() >= MIN_PER_TYPE_CENTERING) %>%
    mutate(AS_c = Malignant_Mean_AS - mean(Malignant_Mean_AS), CS_c = CS_ratio - mean(CS_ratio)) %>% ungroup()
  cen <- suppressWarnings(cor.test(d$CS_c, d$AS_c, method = "spearman", alternative = "less"))
  ggplot(d, aes(AS_c, CS_c)) + geom_point(alpha = 0.6, size = 2.2, color = "#4D4D4D") +
    geom_smooth(method = "lm", formula = y ~ x, col = alpha("blue", 0.5), level = 0.95) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, size = 5.5 * FS,
             label = paste0("rho = ", round(cen$estimate, 2), "\np = ", fmt_p(cen$p.value))) +
    labs(x = "Malignant-Cell AS\n(centered within cancer type)", y = "CS ratio, centered\n(log2 CXCL9:SPP1)") + guy_graph
}
#' CS ratio vs malignant-cell AS within each cancer type (plot 08), from the saved table.
p_cs_within <- function(base) {
  within <- read.csv(paste0(base, CS_DIR, "stats_cs_ratio_within_cancer_type.csv"), stringsAsFactors = FALSE)
  ggplot(within, aes(reorder(cancer_type, spearman_rho), spearman_rho, fill = spearman_rho > 0)) +
    geom_bar(stat = "identity", width = 0.7) + geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    geom_text(aes(label = paste0("n=", n, ifelse(spearman_p < 0.05, " *", "")), hjust = ifelse(spearman_rho < 0, 1.1, -0.1)), size = 5 * FS) +
    coord_flip() + scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = 0.25)) +
    labs(x = NULL, y = "Spearman rho, CS ratio vs\nMalignant-Cell Aneuploidy Score") + guy_graph + theme(axis.title.x = element_text(size = 20 * FS))
}

#' T-cell state fractions (% of T cells; tumours with >= 20 T cells), long form.
load_tstates <- function(base) {
  read.csv(paste0(base, TCELL_DIR, "sample_state_proportions.csv"), check.names = FALSE, stringsAsFactors = FALSE) %>%
    pivot_longer(starts_with("pct_of_Tcells_"), names_to = "t_label", values_to = "pct_of_Tcells") %>%
    mutate(t_label = sub("pct_of_Tcells_", "", t_label)) %>% filter(!is.na(pct_of_Tcells))
}
p_t_stack <- function(base) {
  sd <- load_tstates(base) %>% filter(aneuploidy_group %in% c("High", "Low")) %>%
    group_by(aneuploidy_group, t_label) %>% summarise(mean_pct = mean(pct_of_Tcells), .groups = "drop")
  ggplot(sd, aes(x = aneuploidy_group, y = mean_pct, fill = t_label)) +
    geom_bar(stat = "identity", width = 0.55, color = "white", linewidth = 0.3) +
    scale_fill_manual(values = state_colors, name = "T-cell state") +
    scale_x_discrete(limits = c("Low", "High"), labels = c("Low" = "Low AS", "High" = "High AS")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
    labs(x = "Aneuploidy Group", y = "Mean % of T cells") + guy_graph
}
p_t_violin <- function(base) {
  lv <- intersect(names(state_colors), unique(load_tstates(base)$t_label))
  violin_hl(load_tstates(base) %>% filter(aneuploidy_group %in% c("High", "Low")) %>%
              transmute(aneuploidy_group, value = pct_of_Tcells, facet = factor(t_label, levels = lv)),
            "% of T cells", alt = "two.sided", points = "beeswarm", ylabels = function(x) paste0(x, "%"),
            nrow = 2, pt_size = 1, cex = 1.5)
}

# =============================================================================
# PANEL FUNCTIONS - spatial (Xenium; one value per patient)
# =============================================================================
#' Per-patient dot plot: one row per group, dots = patients, thick bar = median, right column = "median * p".
#' p: two-sided Wilcoxon signed-rank test across patients against `ref` (ratios on the log scale).
#' Values outside `xlim` are drawn as arrowheads at the axis edge.
#' @param df     data frame with columns group (factor, top-to-bottom order) and value
#' @param xlim   axis limits
#' @param xlab   axis title
#' @param ref    reference value (0 for differences, 1 for ratios)
#' @param log    TRUE: log10 x axis (ratios)
#' @param cols   named vector group -> colour
#' @param breaks axis breaks (default for differences: the two limits and 0)
#' @param ends   c(left, right) direction labels written above the two ends of the axis, e.g. least / most aneuploid
#' @param bold   group(s) whose "median * p" label is bold (default: none)
#' @param tag    name used in the printed check table
#' @param pt     dot size
#' @param ylab_w fixed width (inches) of the y-label column, to give stacked panels identical axes
xen_dots <- function(df, xlim, xlab, ref = 0, log = FALSE, cols, breaks = NULL, ends = NULL, bold = character(0), tag = "", pt = 2.9, ylab_w = NULL) {
  force(bold)
  df <- df %>% filter(!is.na(value)) %>% droplevels() %>% mutate(group = factor(group, levels = rev(levels(group))))   # first level on top
  ng <- nlevels(df$group)
  fmt_med <- function(m) if (log) sprintf("%.2f", m) else sub("-", "\u2212", sprintf("%+.2f", m))
  st <- df %>% group_by(group) %>% summarise(
    med = median(value), n = n(), n_pos = sum(value > ref),
    p = suppressWarnings(wilcox.test(if (log) log(value) else value, mu = if (log) 0 else ref)$p.value), .groups = "drop") %>%
    mutate(lab = paste0(fmt_med(med), " \u00b7 p ",
                        ifelse(p < 0.001, "< 0.001", paste0("= ", ifelse(p < 0.0095, sprintf("%.3f", p), sprintf("%.2f", p))))),
           gi = as.numeric(group), face = ifelse(group %in% bold, "bold", "plain"))
  message("  [", tag, "] ", paste0(st$group, ": ", st$lab, " (", st$n_pos, "/", st$n, ")", collapse = " | "))
  tr <- if (log) log10 else identity; inv <- if (log) function(z) 10^z else identity
  span <- tr(xlim[2]) - tr(xlim[1])
  inside <- df %>% filter(value >= xlim[1], value <= xlim[2])
  edge <- df %>% filter(value < xlim[1] | value > xlim[2]) %>% mutate(side = ifelse(value > xlim[2], 1, -1)) %>%
    group_by(group, side) %>% mutate(off = (row_number() - (n() + 1) / 2) * 0.2) %>% ungroup() %>%
    mutate(gi = as.numeric(group) + off, y0 = inv(tr(ifelse(side > 0, xlim[2], xlim[1])) + side * 0.030 * span),
           y1 = inv(tr(ifelse(side > 0, xlim[2], xlim[1])) + side * 0.036 * span))   # short shaft: only the arrowhead shows
  x_lab <- inv(tr(xlim[2]) + 0.12 * span)
  out <- ggplot(inside, aes(x = group, y = value, color = group)) +
    geom_hline(yintercept = ref, linetype = "dashed", color = "black", linewidth = 0.5) +
    geom_quasirandom(aes(fill = group), shape = 21, color = "white", stroke = 0.3, size = pt * XS, width = 0.3) +
    geom_segment(data = edge, aes(x = gi, xend = gi, y = y0, yend = y1, color = group), linewidth = 0.2,
                 arrow = arrow(length = unit(2.6, "mm"), type = "closed", angle = 28), arrow.fill = NULL, inherit.aes = FALSE) +
    geom_segment(data = st, aes(x = gi - 0.36, xend = gi + 0.36, y = med, yend = med), color = "black", linewidth = 1.9, inherit.aes = FALSE) +
    geom_text(data = st, aes(x = gi, y = x_lab, label = lab, fontface = face), hjust = 0, size = 5.3 * FS * XS, color = "black", inherit.aes = FALSE) +
    annotate("text", x = ng + 0.95, y = x_lab, label = "median \u00b7 p", hjust = 0, size = 5.3 * FS * XS) +
    (if (!is.null(ends)) list(   # direction labels above the two ends of the axis, on the "median * p" line
      annotate("text", x = ng + 0.95, y = xlim[1], label = paste0("\u2190 ", ends[1]), hjust = 0, size = 5.3 * FS * XS, color = "grey30"),
      annotate("text", x = ng + 0.95, y = xlim[2], label = paste0(ends[2], " \u2192"), hjust = 1, size = 5.3 * FS * XS, color = "grey30"))) +
    scale_fill_manual(values = cols, guide = "none") + scale_color_manual(values = cols, guide = "none") +
    (if (log) scale_y_log10(breaks = breaks, labels = function(b) {
       format(b, drop0trailing = TRUE) })
     else scale_y_continuous(breaks = if (is.null(breaks)) c(xlim[1], 0, xlim[2]) else breaks, labels = function(b) {
       ifelse(b == 0, "0", sub("-", "\u2212", sprintf("%+g", b))) })) +
    coord_flip(ylim = xlim, clip = "off") +
    labs(x = NULL, y = xlab) + guy_graph +
    theme(plot.margin = margin(26, 205 * XS, 6, 6), axis.title.x = element_text(size = 20 * FS * XS),
          axis.text.x = element_text(size = 17 * FS * XS), axis.text.y = element_text(size = 17 * FS * XS))
  attr(out, "ylab_w") <- ylab_w
  out
}

#' Colour vector for the spatial dot plots: focus group(s) blue, control dark grey, the rest light grey.
xen_palette <- function(groups, focus, control = character(0))
  setNames(ifelse(groups %in% focus, xen_cols[["focus"]], ifelse(groups %in% control, xen_cols[["control"]], xen_cols[["other"]])), groups)

CELL_TYPES5  <- c("Macrophages", "T cells", "B cells", "Fibroblasts", "Endothelial")   # names in the figure_data tables
CELL_LABELS5 <- sub("^T cells$", "T/NK cells", CELL_TYPES5)                             # names on the figures
END_LM <- c("least", "most")   # direction labels above the axis ends (the axis title says "aneuploid")
END_LS <- c("less", "more")
ARR_LS <- "\u2190 LESS   MORE aneuploid \u2192\n"

#' 1-mm field of the example patient (P49): macrophages, the most / least aneuploid quarter of cancer cells,
#' and the 50-um circle around one cancer cell that defines "nearby".
p_field <- function() {
  cells <- read.csv(paste0(XEN, "3_fig2_fig5_P49_field_cells.csv"), stringsAsFactors = FALSE)
  circ  <- read.csv(paste0(XEN, "3_fig2_fig5_P49_circles_and_field.csv"), stringsAsFactors = FALSE) %>% filter(figure == 2)
  L <- c("Macrophages", "Cancer cells, most aneuploid", "Cancer cells, least aneuploid", "Other cells")
  cells <- cells %>% mutate(is_mac = as.character(is_macrophage) %in% c("True", "TRUE"),
    cls = factor(case_when(is_mac ~ L[1], !is.na(cancer_quarter) & cancer_quarter == 4 ~ L[2],
                           !is.na(cancer_quarter) & cancer_quarter == 1 ~ L[3], TRUE ~ L[4]), levels = L))
  message("  [field] ", paste(names(table(cells$cls)), table(cells$cls), collapse = " | "))
  x0 <- circ$field_x0_um; y0 <- circ$field_y0_um; fw <- circ$field_width_um
  th <- seq(0, 2 * pi, length.out = 200)
  ring <- data.frame(x = circ$x_um + circ$radius_um * cos(th), y = circ$y_um + circ$radius_um * sin(th))
  ggplot(cells %>% arrange(desc(cls)), aes(x_um, y_um)) +
    geom_point(aes(fill = cls, size = cls), shape = 21, color = "white", stroke = 0.25) +
    geom_path(data = ring, aes(x, y), color = "black", linewidth = 0.9) +
    annotate("segment", x = x0, xend = x0 + 200, y = y0 - 30, yend = y0 - 30, linewidth = 1.8) +
    annotate("text", x = x0 + 215, y = y0 - 30, label = "200 \u00b5m", size = 5.3 * FS * XS, hjust = 0) +
    scale_fill_manual(values = c("#2B7BDB", "#A50F15", "#FC9272", "#DADADA") %>% setNames(L), name = NULL,
                      breaks = L[c(2, 3, 1, 4)]) +   # legend: left column cancer most / least, right column macrophages / other
    scale_size_manual(values = c(1.7, 1.25, 1.25, 0.8) %>% setNames(L), guide = "none") +
    coord_fixed(xlim = c(x0, x0 + fw), ylim = c(y0, y0 + fw), expand = FALSE, clip = "off") +
    guides(fill = guide_legend(override.aes = list(size = 4), ncol = 2)) +
    labs(title = "Example patient (P49)", caption = "Circle: 50 \u00b5m around a cell = \"nearby\"") +
    guy_graph + theme(axis.text = element_blank(), axis.text.x = element_blank(), axis.text.y = element_blank(),
                      axis.title = element_blank(), axis.line = element_blank(),
                      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
                      plot.title = element_text(size = 19 * FS * XS, face = "bold", hjust = 0),
                      plot.caption = element_text(size = 13 * FS * XS, hjust = 0),
                      legend.position = "bottom", legend.direction = "vertical", legend.justification = "left", legend.key.spacing.x = unit(4, "pt"),
                      legend.key.size = unit(0.4, "cm"), legend.text = element_text(size = 12.5 * FS * XS), legend.margin = margin(0, 0, 0, 0),
                      legend.box.margin = margin(14, 0, 0, 0), plot.margin = margin(8, 4, 8, 0))
}

# =============================================================================
# BUILD
# =============================================================================
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
d_orig <- load_comp(COMP_ORIG)
message("Main cohort: ", nrow(d_orig), " tumours")

YT_BULK <- "Association between Immune Cell Infiltration and\nPseudo-Bulk Aneuploidy Score (LM coefficient)"
YT_MAL  <- "Association between Immune Cell Infiltration and\nMalignant-Cell Aneuploidy Score (LM coefficient)"
YL_IMM  <- "Spearman rho, Immune Cell Infiltration\nvs Pseudo-Bulk Aneuploidy Score"
YL_MAC  <- "Spearman rho, Macrophages\nvs Malignant-Cell Aneuploidy Score"

# ---- spatial tables (one row per patient and group)
sh <- read.csv(paste0(XEN, "3_fig1_share_by_quarter_per_patient.csv"), stringsAsFactors = FALSE) %>% filter(version == "strict") %>%
  filter(cell_type %in% CELL_TYPES5) %>%                                               # Other myeloid and Pericytes not shown
  select(slide, quarter, cell_type, share_fraction) %>% pivot_wider(names_from = quarter, values_from = share_fraction) %>%
  transmute(slide, group = factor(cell_type, levels = CELL_TYPES5, labels = CELL_LABELS5), value = 100 * (Q4 - Q1))
rr  <- read.csv(paste0(XEN, "3_fig3_adjusted_rate_ratio_per_patient.csv"), stringsAsFactors = FALSE) %>%
  filter(cell_type %in% CELL_TYPES5) %>% transmute(slide, group = factor(cell_type, levels = CELL_TYPES5, labels = CELL_LABELS5), value = rate_ratio)
nb  <- read.csv(paste0(XEN, "3_fig4_nearby_percentile_per_patient.csv"), stringsAsFactors = FALSE) %>%
  filter(cell_type %in% CELL_TYPES5) %>% transmute(slide, group = factor(cell_type, levels = CELL_TYPES5, labels = CELL_LABELS5), value = difference_points)
adj <- read.csv(paste0(XEN, "3_fig6_adjusted_percentile_per_patient.csv"), stringsAsFactors = FALSE) %>%
  filter(cell_type %in% CELL_TYPES5) %>% transmute(slide, group = factor(cell_type, levels = CELL_TYPES5, labels = CELL_LABELS5), value = adjusted_difference_points)
G_ST <- c("TAM/M2-like", "M1-like"); G_CS <- c("SPP1+", "CXCL9+")   # "All macrophages" is the Macrophages row of the cell-type panels
stt <- read.csv(paste0(XEN, "4_fig1_fig2_states_per_patient.csv"), stringsAsFactors = FALSE) %>% filter(version == "strict") %>%
  mutate(group = ifelse(group == "mac-M1-CCL", "M1-like", group)) %>% filter(group %in% G_ST) %>%
  mutate(group = factor(group, levels = G_ST))
csg <- read.csv(paste0(XEN, "6_fig1_groups_per_patient.csv"), stringsAsFactors = FALSE) %>% filter(version == "strict") %>%
  filter(group %in% c("CS-low", "CS-high")) %>%                      # CS-low shown as SPP1+, CS-high as CXCL9+
  mutate(group = factor(c("CS-low" = "SPP1+", "CS-high" = "CXCL9+")[group], levels = G_CS))

pal5 <- xen_palette(CELL_LABELS5, "Macrophages")   # T/NK cells in the same light grey as the other cell types
palS <- xen_palette(G_ST, G_ST[1], G_ST[2]); palC <- xen_palette(G_CS, G_CS[1], G_CS[2])
XL_SHARE <- "Change in fraction near most vs least\naneuploid cancer cells (percentage points)"
XL_RR    <- "Adjusted rate ratio, most vs least\naneuploid quartile (1 = no difference)"
XL_PCT   <- "Difference in aneuploidy percentile\nof nearby cancer cells"
XL_PCTA  <- "Adjusted difference in aneuploidy\npercentile of nearby cancer cells"
XL_PCTM  <- "Difference in aneuploidy percentile of nearby\ncancer cells vs non-macrophage cells"

# ---- panel sizes (design inches). Twin panels in the main and supplementary figures use the SAME entry,
#      the same column split and the same row height, so they come out identical in size and font.
SZ <- list(comp = c(12, 6.9), scat = c(8, 6.9), lm = c(10, 6.2), vio = c(11, 6.7), vio_nl = c(9, 6.7),      # vio: with legend; vio_nl: left twin without the legend
           field = c(16 / 3, 6.6), xen5 = c(22 / 3, 6.6), xen5s = c(22 / 3, 5), xen2 = c(22 / 3, 3.3),   # 16 + 22 + 22 of 60 columns
           stack = c(9, 5.2), lm2 = c(11, 5.2))
bar_h <- function(n) 1.7 + 0.5 * n                        # by-cancer-type bar panels: same bar thickness everywhere
cols  <- function(ids, n) paste(strrep(ids, 3 * n), collapse = "")   # one design row on a 60-column grid, n in inches of 20: cols(c("A","B"), c(12, 8))
colsr <- function(ids, n) paste(strrep(ids, n), collapse = "")       # same, n given directly in grid columns (of 60)
XEN_COLS <- c(16, 22, 22)                                            # spatial block: narrow field flush left, two wide plot columns
n_types <- function(d) sum(table(d$cancer_type) >= MIN_SAMPLES_PER_CANCER_TYPE)
n_cs    <- function(base) nrow(read.csv(paste0(base, CS_DIR, "stats_cs_ratio_within_cancer_type.csv")))
ROW_AB <- cols(c("A", "B"), c(12, 8))

# ---------------------------------------------------------------- Figure 5
FG <- "Figure_5"
add_panel(FG, "A", "composition_by_cancer_type",  p_composition(d_orig, COMP_COLORS), SZ$comp[1], SZ$comp[2])
add_panel(FG, "B", "immune_vs_pseudobulk_AS",     p_pancancer(d_orig), SZ$scat[1], SZ$scat[2])
add_panel(FG, "C", "lm_immune_pseudobulk_AS",     p_lm_bar(paste0(LM_ORIG_DIR, "05b_immune_lm_bulk_AS.csv"), YT_BULK), SZ$lm[1], SZ$lm[2])
add_panel(FG, "D", "lm_immune_malignant_AS",      p_lm_bar(paste0(LM_ORIG_DIR, "05a_immune_lm_malignant_AS.csv"), YT_MAL), SZ$lm[1], SZ$lm[2])
add_panel(FG, "E", "M1_M2_high_vs_low",           p_subtype_violin(ORIG, legend = FALSE), SZ$vio_nl[1], SZ$vio_nl[2])
add_panel(FG, "F", "CXCL9_SPP1_high_vs_low",      p_cs_violin(ORIG), SZ$vio[1], SZ$vio[2])
# A-F only; the spatial block moved to Figure 6
save_figure(FG, paste(ROW_AB, cols(c("C", "D"), 10), cols(c("E", "F"), c(9, 11)), sep = "\n"),
            heights = c(SZ$comp[2], SZ$lm[2], SZ$vio[2]))

# ---------------------------------------------------------------- Figure 6 A-D: spatial (Xenium)
FG <- "Figure_6"
add_panel(FG, "A", "xenium_P49_field",            p_field(), SZ$field[1], SZ$field[2])
add_panel(FG, "B", "xenium_share_by_cell_type",   xen_dots(sh, c(-15, 15), XL_SHARE, cols = pal5, tag = "6B"), SZ$xen5[1], SZ$xen5[2])
add_panel(FG, "C", "xenium_share_TAM_M2_vs_M1",   xen_dots(stt %>% transmute(group, value = change_in_share_points), c(-20, 20), XL_SHARE, cols = palS, tag = "6C", ylab_w = XEN2_YLAB_W), SZ$xen2[1], SZ$xen2[2])
add_panel(FG, "D", "xenium_share_SPP1_vs_CXCL9",  xen_dots(csg %>% transmute(group, value = change_in_share_points), c(-15, 15), XL_SHARE, cols = palC, tag = "6D", ylab_w = XEN2_YLAB_W), SZ$xen2[1], SZ$xen2[2])
save_figure(FG, paste(colsr(c("A", "B", "C"), XEN_COLS), colsr(c("A", "B", "D"), XEN_COLS), sep = "\n"),
            heights = c(SZ$xen2[2], SZ$xen2[2]))

# ---------------------------------------------------------------- Immune Supp 1: purity and within-cancer-type correlations
FG <- "Supp_1"; hb <- bar_h(n_types(d_orig))
add_panel(FG, "A", "pseudobulk_AS_vs_purity",             p_purity(d_orig) + theme(plot.margin = margin(20, 10, 30, 16)), 12, 7.4)
add_panel(FG, "B", "within_type_immune_pseudobulk_AS",    p_within_bar(d_orig, "total_immune_pct", "Mean_AS", YL_IMM), 10, hb)
add_panel(FG, "C", "within_type_macrophage_malignant_AS", p_within_bar(d_orig, "pct_Macrophage", "Malignant_Mean_AS", YL_MAC), 10, hb)
save_figure(FG, paste(cols(c("#", "A", "#"), c(4, 12, 4)), cols(c("B", "C"), 10), sep = "\n"), heights = c(7.4, hb))

# ---------------------------------------------------------------- Immune Supp 2: T-cell states
FG <- "Supp_2"
add_panel(FG, "A", "tcell_states_stacked_bar",   p_t_stack(ORIG), 6, 9.6)
add_panel(FG, "B", "tcell_states_high_vs_low",   p_t_violin(ORIG), 14, 9.6)
save_figure(FG, cols(c("A", "B"), c(6, 14)), heights = 9.6)

# ---------------------------------------------------------------- Immune Supp 3: macrophage states, CS polarity
FG <- "Supp_3"; hb <- bar_h(n_cs(ORIG))
add_panel(FG, "A", "M1_M2_stacked_bar",          p_subtype_stack(ORIG), SZ$stack[1], SZ$stack[2])
LM2_YLAB_W <- 1.8                                   # same y-label column in B and D, so their axes line up
pB <- p_subtype_lm(ORIG); attr(pB, "ylab_w") <- LM2_YLAB_W
pD <- p_cs_lm(ORIG);      attr(pD, "ylab_w") <- LM2_YLAB_W
add_panel(FG, "B", "lm_M1_M2",                   pB, SZ$lm2[1], SZ$lm2[2])
add_panel(FG, "C", "CXCL9_SPP1_stacked_bar",     p_cs_stack(ORIG), SZ$stack[1], SZ$stack[2])
add_panel(FG, "D", "lm_CXCL9_SPP1",              pD, SZ$lm2[1], SZ$lm2[2])
add_panel(FG, "E", "CS_ratio_centered_scatter",  p_cs_centered(ORIG), 8, hb)
add_panel(FG, "F", "CS_ratio_by_cancer_type",    p_cs_within(ORIG), 10, hb)
save_figure(FG, paste(cols(c("A", "B"), c(9, 11)), cols(c("C", "D"), c(9, 11)), cols(c("E", "#", "F"), c(8, 2, 10)), sep = "\n"),
            heights = c(SZ$stack[2], SZ$stack[2], hb))

# ---------------------------------------------------------------- Immune Supp 5: spatial (Xenium), further analyses (twins of Figure 6 B-D)
FG <- "Supp_5"
add_panel(FG, "A", "xenium_adjusted_rate_ratio",         xen_dots(rr, c(0.5, 2), XL_RR, ref = 1, log = TRUE, cols = pal5, breaks = c(0.5, 0.7, 1, 1.4, 2), tag = "S5A"), SZ$xen5[1], SZ$xen5[2])
add_panel(FG, "B", "xenium_nearby_percentile",           xen_dots(nb, c(-12, 12), XL_PCT, cols = pal5, tag = "S5B"), SZ$xen5[1], SZ$xen5[2])
add_panel(FG, "C", "xenium_adjusted_percentile",         xen_dots(adj, c(-6, 6), XL_PCTA, cols = pal5, tag = "S5C"), SZ$xen5[1], SZ$xen5[2])
add_panel(FG, "D", "xenium_percentile_TAM_M2_vs_M1",     xen_dots(stt %>% transmute(group, value = raw_percentile_difference), c(-15, 15), XL_PCTM, cols = palS, tag = "S5D", ylab_w = XEN2_YLAB_W), SZ$xen2[1], SZ$xen2[2])
add_panel(FG, "E", "xenium_percentile_SPP1_vs_CXCL9",    xen_dots(csg %>% transmute(group, value = raw_percentile_difference), c(-25, 25), XL_PCTM, cols = palC, tag = "S5E", ylab_w = XEN2_YLAB_W), SZ$xen2[1], SZ$xen2[2])
# same plot columns as Figure 6 B-D: C beside D over E repeats the B | C / D arrangement
save_figure(FG, paste(colsr(c("#", "A", "B", "#"), c(8, 22, 22, 8)), colsr(c("#", "C", "D", "#"), c(8, 22, 22, 8)),
                      colsr(c("#", "C", "E", "#"), c(8, 22, 22, 8)), sep = "\n"), heights = c(SZ$xen5[2], SZ$xen2[2], SZ$xen2[2]))

writeLines(capture.output(sessionInfo()), paste0(OUT_DIR, "sessionInfo.txt"))
message("Done. Output: ", OUT_DIR)
})

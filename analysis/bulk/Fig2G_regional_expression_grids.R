# Replicate-level TMM CPM and spatial expression grids of six representative genes.


script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "common.R"))
table_dir <- source_table_dir("Fig2G")

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

set.seed(20260728)

genes_to_plot <- tribble(
  ~gene_symbol, ~gene_id, ~biological_role, ~plot_order,
  "sox3", "ENSDARG00000053569", "Early neural identity", 1,
  "mbpa", "ENSDARG00000036186", "Oligodendrocyte maturation and myelination", 2,
  "six3b", "ENSDARG00000054879", "Anterior forebrain and eye field", 3,
  "hoxb3a", "ENSDARG00000029263", "Posterior hindbrain", 4,
  "lft1", "ENSDARG00000019920", "Left-sided Nodal pathway marker", 5,
  "shha", "ENSDARG00000068567", "Midline patterning marker", 6
)

stage_levels <- c(22, 48, 72)
region_levels <- c("L2", "L1", "R1", "R2")
heatmap_colours <- c("#2166AC", "#67A9CF", "#FFFFBF", "#EF8A62", "#B2182B")

read_counts <- function(path) {
  x <- read_csv(path, show_col_types = FALSE)
  names(x)[1] <- "gene_id"
  x
}

parse_sample <- function(samples) {
  tibble(sample = samples) %>%
    mutate(sample_std = str_replace(sample, "^S72h_", "S72_")) %>%
    extract(
      sample_std,
      into = c("stage_hpf", "embryo_batch", "section", "region"),
      regex = "S(22|48|72)_(\\d+)_(\\d+)_([LR][12])$",
      remove = TRUE,
      convert = TRUE
    ) %>%
    mutate(
      stage_hpf = as.integer(stage_hpf),
      embryo_batch = as.integer(embryo_batch),
      section = as.integer(section),
      region = factor(region, levels = region_levels)
    )
}

read_dge_samples <- function(path) {
  dge <- readRDS(path)
  # Read the stored sample table without dispatching edgeR methods. This keeps
  # the script runnable in the lightweight r_bulk environment.
  sample_df <- as.data.frame(unclass(dge)[["samples"]]) %>%
    rownames_to_column("sample_rowname")
  if (!"sample" %in% names(sample_df)) sample_df$sample <- sample_df$sample_rowname
  if (!"norm.factors" %in% names(sample_df)) sample_df$norm.factors <- 1

  sample_df %>%
    transmute(
      sample,
      tmm_norm_factor = as.numeric(norm.factors)
    )
}

counts_paths <- sort(list.files(
  file.path(input_root, "bulk"),
  pattern = "_counts\\.csv$",
  full.names = TRUE
))
dge_paths <- sort(list.files(
  file.path(input_root, "bulk"),
  pattern = "_dgeList\\.rds$",
  full.names = TRUE
))

if (length(counts_paths) != 6 || length(dge_paths) != 6) {
  stop("Expected six count tables and six DGEList objects under: ", file.path(input_root, "bulk"))
}

message("Reading count matrices and TMM normalization factors...")
counts_tbl <- map(counts_paths, read_counts) %>%
  reduce(full_join, by = "gene_id") %>%
  mutate(across(-gene_id, ~replace_na(.x, 0)))

counts_mat <- as.matrix(counts_tbl[, -1])
rownames(counts_mat) <- counts_tbl$gene_id
storage.mode(counts_mat) <- "numeric"

sample_meta <- parse_sample(colnames(counts_mat)) %>%
  left_join(map_dfr(dge_paths, read_dge_samples), by = "sample") %>%
  group_by(stage_hpf) %>%
  mutate(replicate = dense_rank(embryo_batch)) %>%
  ungroup()

if (anyNA(sample_meta$stage_hpf) || anyNA(sample_meta$section) || anyNA(sample_meta$region)) {
  stop("At least one count-matrix sample name could not be parsed.")
}
if (anyDuplicated(sample_meta$sample)) {
  stop("Sample metadata contain duplicated sample names.")
}

sample_meta$tmm_norm_factor[is.na(sample_meta$tmm_norm_factor)] <- 1
counts_mat <- counts_mat[, sample_meta$sample, drop = FALSE]

missing_ids <- setdiff(genes_to_plot$gene_id, rownames(counts_mat))
if (length(missing_ids) > 0) {
  stop("Selected gene IDs absent from the count matrix: ", paste(missing_ids, collapse = ", "))
}

library_size <- colSums(counts_mat)
effective_library_size <- library_size * sample_meta$tmm_norm_factor
names(effective_library_size) <- sample_meta$sample

if (any(!is.finite(effective_library_size)) || any(effective_library_size <= 0)) {
  stop("Invalid TMM effective library sizes detected.")
}

normalized_cpm <- sweep(
  counts_mat,
  2,
  effective_library_size[colnames(counts_mat)] / 1e6,
  "/"
)

expression_replicates <- as_tibble(
  t(normalized_cpm[genes_to_plot$gene_id, , drop = FALSE]),
  rownames = "sample"
) %>%
  pivot_longer(-sample, names_to = "gene_id", values_to = "tmm_normalized_cpm") %>%
  left_join(sample_meta, by = "sample") %>%
  left_join(genes_to_plot, by = "gene_id") %>%
  mutate(
    raw_library_size = library_size[sample],
    effective_library_size = effective_library_size[sample],
    log2_tmm_cpm_plus_1 = log2(tmm_normalized_cpm + 1)
  )

# Replicates are merged only after sample-level TMM normalization.
expression_mean <- expression_replicates %>%
  group_by(
    gene_symbol, gene_id, biological_role, plot_order,
    stage_hpf, section, region
  ) %>%
  summarise(
    n_replicates = n_distinct(replicate),
    mean_tmm_normalized_cpm = weighted.mean(
      tmm_normalized_cpm,
      w = effective_library_size,
      na.rm = TRUE
    ),
    unweighted_mean_tmm_normalized_cpm = mean(tmm_normalized_cpm, na.rm = TRUE),
    total_effective_library_size = sum(effective_library_size, na.rm = TRUE),
    replicate_sd_cpm = sd(tmm_normalized_cpm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    log2_mean_tmm_cpm_plus_1 = log2(mean_tmm_normalized_cpm + 1),
    stage_label = factor(paste0(stage_hpf, " hpf"), levels = paste0(stage_levels, " hpf")),
    section_label = factor(paste0("S", section), levels = rev(paste0("S", 1:8))),
    region = factor(region, levels = region_levels)
  ) %>%
  group_by(gene_symbol) %>%
  mutate(
    shared_legend_min = min(log2_mean_tmm_cpm_plus_1, na.rm = TRUE),
    shared_legend_max = max(log2_mean_tmm_cpm_plus_1, na.rm = TRUE)
  ) %>%
  ungroup()

if (any(expression_mean$n_replicates != 2)) {
  warning("Some stage-section-region tiles do not contain exactly two biological replicates.")
}

write_csv(expression_replicates, file.path(table_dir, "six_gene_TMM_CPM_replicate_source_data.csv"))
write_csv(expression_mean, file.path(table_dir, "six_gene_TMM_CPM_replicate_mean_source_data.csv"))

theme_spatial_heatmap <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.title.x = element_text(size = base_size),
      axis.title.y = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size + 0.2, face = "bold"),
      panel.spacing.x = unit(0.65, "lines"),
      legend.title = element_text(size = base_size - 0.4),
      legend.text = element_text(size = base_size - 0.7),
      plot.title = element_text(size = base_size + 2, face = "italic", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.2, colour = "#444444", hjust = 0),
      plot.margin = margin(5, 8, 5, 5)
    )
}

plot_gene_heatmap <- function(gene) {
  gene_df <- expression_mean %>%
    filter(gene_symbol == gene)

  limits <- range(gene_df$log2_mean_tmm_cpm_plus_1, na.rm = TRUE)
  if (diff(limits) < 1e-8) limits <- limits + c(-0.5, 0.5)

  ggplot(gene_df, aes(x = region, y = section_label, fill = log2_mean_tmm_cpm_plus_1)) +
    geom_tile(colour = "white", linewidth = 0.35, width = 0.94, height = 0.94) +
    facet_wrap(~stage_label, nrow = 1) +
    scale_fill_gradientn(
      colours = heatmap_colours,
      values = scales::rescale(c(0, 0.25, 0.5, 0.75, 1)),
      limits = limits,
      name = expression("log"[2] * "(weighted mean TMM-CPM + 1)"),
      na.value = "#E5E5E5",
      oob = scales::squish
    ) +
    coord_fixed(ratio = 1) +
    labs(
      x = "L/R compartment",
      y = "AP section",
      title = gene,
      subtitle = unique(gene_df$biological_role)
    ) +
    theme_spatial_heatmap()
}

for (gene in genes_to_plot$gene_symbol) {
  save_panel(plot_gene_heatmap(gene), file.path(figure_dir, paste0("Fig2G_", gene)), 150, 72)
}

legend_ranges <- expression_mean %>%
  distinct(gene_symbol, gene_id, biological_role, shared_legend_min, shared_legend_max) %>%
  arrange(match(gene_symbol, genes_to_plot$gene_symbol))
write_csv(legend_ranges, file.path(table_dir, "six_gene_shared_legend_ranges.csv"))

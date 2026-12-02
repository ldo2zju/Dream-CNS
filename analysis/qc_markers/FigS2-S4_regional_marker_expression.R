#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

# Marker order in Supplementary Figures 2–4.
genes_to_plot <- c(
  "six3a", "six3b", "fezf2", "gnrh3", "foxg1a", "emx2",
  "emx1", "tbr1b", "eomesa", "nkx2.4a", "nkx2.4b", "nkx2.1",
  "tcf7l2", "lhx8a", "atoh7", "rx1", "arxa", "crx",
  "avp", "crhb", "nr2e3", "otx5", "kctd12.1", "kctd12.2",
  "otx2b", "en2a", "en2b", "wnt1", "pax2a", "her5",
  "atoh1a", "hoxb1a", "hoxa2b", "hoxb3a", "egr2b"
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript SCRIPT.R DATA_DIRECTORY OUTPUT_DIRECTORY")
root_dir <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
data_dir <- file.path(root_dir, "bulk")
result_dir <- output_dir
png_dir <- file.path(result_dir, "png")
pdf_dir <- file.path(result_dir, "pdf")
table_dir <- file.path(result_dir, "tables")
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

read_counts <- function(path) {
  read_csv(path, show_col_types = FALSE, name_repair = "unique_quiet") %>%
    rename(gene_id = 1)
}

parse_samples <- function(samples) {
  tibble(sample = samples) %>%
    mutate(
      sample_std = str_replace(sample, "^S72h_", "S72_"),
      stage_hpf = as.integer(str_match(sample_std, "^S(\\d+)_")[, 2]),
      replicate = as.integer(str_match(sample_std, "^S\\d+_(\\d+)_")[, 2]),
      section = as.integer(str_match(sample_std, "^S\\d+_\\d+_(\\d+)_")[, 2]),
      region = str_match(sample_std, "_([LR][12])$")[, 2]
    )
}

read_dge_annotation <- function(path) {
  x <- unclass(readRDS(path))
  as.data.frame(x$genes) %>%
    rownames_to_column("gene_id") %>%
    transmute(gene_id, gene_symbol = na_if(as.character(external_gene_name), ""))
}

read_dge_samples <- function(path) {
  x <- unclass(readRDS(path))
  as.data.frame(x$samples) %>%
    rownames_to_column("sample_rowname") %>%
    as_tibble() %>%
    mutate(sample = if ("sample" %in% names(.)) as.character(sample) else sample_rowname) %>%
    transmute(
      sample,
      dge_library_size = as.numeric(lib.size),
      tmm_norm_factor = as.numeric(norm.factors)
    )
}

count_paths <- list.files(data_dir, pattern = "_counts\\.csv$", full.names = TRUE)
dge_paths <- list.files(data_dir, pattern = "_dgeList\\.rds$", full.names = TRUE)
if (length(count_paths) != 6L || length(dge_paths) != 6L) {
  stop("Count CSV or DGEList RDS files are missing under: ", data_dir)
}

counts_df <- reduce(lapply(count_paths, read_counts), full_join, by = "gene_id")
counts_mat <- counts_df %>% column_to_rownames("gene_id") %>% as.matrix()
storage.mode(counts_mat) <- "numeric"
counts_mat[is.na(counts_mat)] <- 0

metadata <- parse_samples(colnames(counts_mat)) %>%
  arrange(stage_hpf, replicate, section, factor(region, c("L2", "L1", "R1", "R2")))
counts_mat <- counts_mat[, metadata$sample, drop = FALSE]

annotation <- map_dfr(dge_paths, read_dge_annotation) %>%
  distinct(gene_id, .keep_all = TRUE)
sample_metrics <- map_dfr(dge_paths, read_dge_samples) %>%
  distinct(sample, .keep_all = TRUE)

gene_map <- annotation %>%
  filter(!is.na(gene_symbol)) %>%
  mutate(symbol_key = str_to_lower(gene_symbol)) %>%
  semi_join(tibble(symbol_key = str_to_lower(genes_to_plot)), by = "symbol_key") %>%
  mutate(gene_order = match(symbol_key, str_to_lower(genes_to_plot))) %>%
  arrange(gene_order)

missing_genes <- setdiff(str_to_lower(genes_to_plot), gene_map$symbol_key)
duplicated_queries <- gene_map %>% count(symbol_key) %>% filter(n > 1)
if (length(missing_genes)) stop("Missing genes: ", paste(missing_genes, collapse = ", "))
if (nrow(duplicated_queries)) stop("Non-unique gene symbols: ", paste(duplicated_queries$symbol_key, collapse = ", "))

sample_norm <- metadata %>%
  left_join(sample_metrics, by = "sample") %>%
  mutate(
    library_size = as.numeric(colSums(counts_mat)[sample]),
    tmm_norm_factor = replace_na(tmm_norm_factor, 1),
    effective_library_size = library_size * tmm_norm_factor
  )
if (any(!is.finite(sample_norm$effective_library_size)) || any(sample_norm$effective_library_size <= 0)) {
  stop("Invalid effective library sizes detected.")
}

effective_sizes <- setNames(sample_norm$effective_library_size, sample_norm$sample)
normalized_cpm <- sweep(counts_mat, 2, effective_sizes[colnames(counts_mat)] / 1e6, "/")

source_data <- normalized_cpm[gene_map$gene_id, , drop = FALSE] %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  pivot_longer(-gene_id, names_to = "sample", values_to = "tmm_cpm") %>%
  left_join(
    counts_mat[gene_map$gene_id, , drop = FALSE] %>%
      as.data.frame() %>%
      rownames_to_column("gene_id") %>%
      pivot_longer(-gene_id, names_to = "sample", values_to = "raw_count"),
    by = c("gene_id", "sample")
  ) %>%
  left_join(metadata, by = "sample") %>%
  left_join(sample_norm %>% select(sample, library_size, tmm_norm_factor, effective_library_size), by = "sample") %>%
  left_join(gene_map %>% select(gene_id, gene_symbol, gene_order), by = "gene_id") %>%
  group_by(gene_id, gene_symbol, gene_order, stage_hpf, section, region) %>%
  summarise(
    n_replicates = n_distinct(replicate),
    mean_tmm_cpm = weighted.mean(
      tmm_cpm,
      w = effective_library_size,
      na.rm = TRUE
    ),
    unweighted_mean_tmm_cpm = mean(tmm_cpm),
    sd_tmm_cpm = sd(tmm_cpm),
    mean_raw_count = mean(raw_count),
    .groups = "drop"
  ) %>%
  mutate(log2_mean_tmm_cpm_plus_1 = log2(mean_tmm_cpm + 1)) %>%
  arrange(gene_order, stage_hpf, section, factor(region, c("L2", "L1", "R1", "R2")))

stopifnot(nrow(gene_map) == 35L, nrow(source_data) == 3360L, all(source_data$n_replicates == 2L))

write_csv(gene_map %>% select(gene_order, gene_symbol, gene_id), file.path(table_dir, "gene_symbol_to_ensembl_id.csv"))
write_csv(source_data, file.path(table_dir, "neural_marker_heatmap_source_data.csv"))

heatmap_colours <- c("#2166AC", "#67A9CF", "#FFFFBF", "#FDAE61", "#B2182B")

make_stage_plot <- function(gene_data, stage_value, gene_fill_limits) {
  stage_data <- gene_data %>%
    filter(stage_hpf == stage_value) %>%
    mutate(
      region = factor(region, levels = c("L2", "L1", "R1", "R2")),
      section_label = factor(paste0("S", section), levels = paste0("S", 8:1))
    )

  ggplot(stage_data, aes(region, section_label, fill = log2_mean_tmm_cpm_plus_1)) +
    geom_tile(colour = "white", linewidth = 0.45, width = 0.96, height = 0.96) +
    scale_fill_gradientn(
      colours = heatmap_colours,
      name = expression("log"[2] * "(wTMM-CPM + 1)"),
      limits = gene_fill_limits,
      breaks = breaks_pretty(n = 3),
      na.value = "#ECECEC"
    ) +
    coord_fixed(ratio = 1, clip = "off") +
    labs(
      x = NULL,
      y = if (stage_value == 22) "AP section" else NULL,
      title = paste0(stage_value, " hpf")
    ) +
    theme_minimal(base_size = 8, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      axis.title.y = element_text(size = 8, margin = margin(r = 4)),
      axis.text = element_text(size = 7.5, colour = "#222222"),
      axis.text.y = if (stage_value == 22) element_text() else element_blank(),
      axis.ticks = element_blank(),
      plot.title = element_text(size = 11, face = "bold", hjust = 0.5, margin = margin(b = 3)),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_text(size = 6.5, margin = margin(b = 1)),
      legend.text = element_text(size = 6),
      legend.key.width = unit(0.48, "cm"),
      legend.key.height = unit(0.20, "cm"),
      plot.margin = margin(2, 3, 2, 3)
    ) +
    guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5, barwidth = unit(1.75, "cm")))
}

make_gene_plot <- function(gene_symbol_value) {
  gene_data <- source_data %>% filter(gene_symbol == gene_symbol_value)
  gene_fill_limits <- range(gene_data$log2_mean_tmm_cpm_plus_1, na.rm = TRUE)
  if (diff(gene_fill_limits) == 0) gene_fill_limits <- gene_fill_limits + c(-0.5, 0.5)
  stage_plots <- lapply(
    c(22, 48, 72),
    function(stage) make_stage_plot(gene_data, stage, gene_fill_limits)
  )
  wrap_plots(stage_plots, nrow = 1, guides = "collect") +
    plot_annotation(
      title = gene_symbol_value,
      subtitle = "Effective-library-size weighted replicate mean; one shared scale across stages",
      theme = theme(
        plot.title = element_text(size = 12, face = "italic", hjust = 0),
        plot.subtitle = element_text(size = 7.5, colour = "#555555", hjust = 0)
      )
    )
}

plot_list <- setNames(lapply(gene_map$gene_symbol, make_gene_plot), gene_map$gene_symbol)

for (gene_symbol_value in names(plot_list)) {
  file_stem <- paste0(
    sprintf("%02d", match(gene_symbol_value, gene_map$gene_symbol)),
    "_", gene_symbol_value, "_AP_heatmap_shared_scale"
  )
  output_path <- file.path(png_dir, paste0(file_stem, ".png"))
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(output_path, width = 7.2, height = 3.25, units = "in", res = 300)
  } else {
    png(output_path, width = 7.2, height = 3.25, units = "in", res = 300)
  }
  print(plot_list[[gene_symbol_value]])
  dev.off()

  individual_pdf_path <- file.path(pdf_dir, paste0(file_stem, ".pdf"))
  if (capabilities("cairo")) {
    cairo_pdf(individual_pdf_path, width = 7.2, height = 3.25, family = "sans")
  } else {
    pdf(individual_pdf_path, width = 7.2, height = 3.25, family = "sans")
  }
  print(plot_list[[gene_symbol_value]])
  dev.off()
}

pdf_path <- file.path(result_dir, "FigS2-S4_35_regional_markers.pdf")
if (capabilities("cairo")) {
  cairo_pdf(pdf_path, width = 7.2, height = 3.25, family = "sans")
} else {
  pdf(pdf_path, width = 7.2, height = 3.25, family = "sans")
}
walk(plot_list, print)
dev.off()

message("Generated ", length(plot_list), " gene heatmaps.")
message("PNG directory: ", png_dir)
message("Individual PDF directory: ", pdf_dir)
message("Review PDF: ", pdf_path)
message("Source tables: ", table_dir)

# Each gene uses its own colour range, shared between the three stages.
# Collect the three stages separately for manuscript-scale inspection.
for (stage in c(22, 48, 72)) {
  number <- match(stage, c(22, 48, 72)) + 1L
  panels <- lapply(gene_map$gene_symbol, function(marker) {
    gene_data <- filter(source_data, gene_symbol == marker)
    limits <- range(gene_data$log2_mean_tmm_cpm_plus_1)
    if (diff(limits) == 0) limits <- limits + c(-0.5, 0.5)
    make_stage_plot(gene_data, stage, limits) +
      labs(x = NULL, y = NULL, title = marker) +
      guides(fill = guide_colourbar(title = NULL, barwidth = unit(2, "mm"),
                                    barheight = unit(13, "mm"))) +
      theme(
        plot.title = element_text(size = 7, hjust = 0.5, face = "italic"),
        axis.text.x = element_text(size = 4.5),
        axis.text.y = element_text(size = 4.5),
        legend.position = "right", legend.direction = "vertical",
        legend.text = element_text(size = 4.5),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.5, "mm")
      )
  })
  figure <- wrap_plots(panels, ncol = 7, nrow = 5) +
    plot_annotation(title = paste(stage, "hpf"),
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold")))
  filename <- sprintf("FigS%d_%dhpf_regional_markers.svg", number, stage)
  svglite::svglite(file.path(result_dir, filename), width = 11, height = 9)
  print(figure)
  dev.off()
}

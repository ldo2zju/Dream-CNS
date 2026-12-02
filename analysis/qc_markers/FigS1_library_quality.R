#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

set.seed(20260725)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript SCRIPT.R DATA_DIRECTORY OUTPUT_DIRECTORY")
root_dir <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
table_dir <- file.path(output_dir, "tables")
figure_dir <- file.path(output_dir, "figures")
panel_dir <- file.path(figure_dir, "individual_panels")
walk(c(table_dir, figure_dir, panel_dir), dir.create,
     recursive = TRUE, showWarnings = FALSE)


theme_fig1 <- function(base_size = 7.2, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "#252525"),
      axis.ticks = element_line(linewidth = 0.35, colour = "#252525"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, colour = "#252525"),
      legend.title = element_text(size = base_size - 0.2),
      legend.text = element_text(size = base_size - 0.6),
      strip.text = element_text(size = base_size - 0.2, face = "bold"),
      strip.background = element_blank(),
      plot.title = element_text(size = base_size + 0.6, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.6, colour = "#555555", hjust = 0),
      panel.grid = element_blank(),
      legend.key.height = unit(3.5, "mm"),
      plot.margin = margin(4, 5, 4, 5)
    )
}
theme_set(theme_fig1())

save_pub_r <- function(plot, filename, width_mm, height_mm, dpi = 600) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4

  svglite::svglite(
    paste0(filename, ".svg"),
    width = width_in,
    height = height_in
  )
  print(plot)
  dev.off()

  if (capabilities("cairo")) {
    grDevices::cairo_pdf(
      paste0(filename, ".pdf"),
      width = width_in,
      height = height_in,
      family = "Helvetica"
    )
  } else {
    grDevices::pdf(
      paste0(filename, ".pdf"),
      width = width_in,
      height = height_in,
      family = "Helvetica",
      useDingbats = FALSE
    )
  }
  print(plot)
  dev.off()

  ragg::agg_png(
    paste0(filename, ".png"),
    width = width_in,
    height = height_in,
    units = "in",
    res = 300,
    background = "white"
  )
  print(plot)
  dev.off()

  ragg::agg_tiff(
    paste0(filename, ".tiff"),
    width = width_in,
    height = height_in,
    units = "in",
    res = dpi,
    compression = "lzw",
    background = "white"
  )
  print(plot)
  dev.off()
}

parse_sample <- function(sample) {
  tibble(sample = sample) %>%
    mutate(
      sample_std = str_replace(sample, "^S72h_", "S72_"),
      stage_hpf = as.integer(str_match(sample_std, "^S(\\d+)_")[, 2]),
      embryo_batch = as.integer(str_match(sample_std, "^S\\d+_(\\d+)_")[, 2]),
      section = as.integer(str_match(sample_std, "^S\\d+_\\d+_(\\d+)_")[, 2]),
      region = str_match(sample_std, "_([LR][12])$")[, 2],
      side = str_sub(region, 1, 1),
      medial_lateral = as.integer(str_sub(region, 2, 2)),
      stage_batch = paste0("S", stage_hpf, "_", embryo_batch),
      spatial_position = paste0("S", section, "_", region)
    )
}

read_counts <- function(path) {
  read_csv(path, show_col_types = FALSE, name_repair = "unique_quiet") %>%
    rename(gene_id = 1)
}

read_dge_samples <- function(path) {
  x <- unclass(readRDS(path))
  sample_df <- as.data.frame(x$samples) %>%
    rownames_to_column("sample_rowname") %>%
    as_tibble()
  if (!"sample" %in% names(sample_df)) sample_df$sample <- sample_df$sample_rowname
  if (!"norm.factors" %in% names(sample_df)) sample_df$norm.factors <- 1
  if (!"lib.size" %in% names(sample_df)) sample_df$lib.size <- NA_real_

  sample_df %>%
    transmute(
      sample,
      dge_library_size = as.numeric(lib.size),
      tmm_norm_factor = as.numeric(norm.factors),
      dge_file = basename(path)
    )
}

read_dge_genes <- function(path) {
  x <- unclass(readRDS(path))
  genes <- as.data.frame(x$genes) %>%
    rownames_to_column("gene_id") %>%
    as_tibble()
  keep <- intersect(
    names(genes),
    c("gene_id", "external_gene_name", "gene_biotype", "chromosome_name")
  )
  genes %>% select(all_of(keep))
}

safe_fraction <- function(numerator, denominator) {
  ifelse(denominator > 0, numerator / denominator, NA_real_)
}

top_read_fraction <- function(x, n) {
  total <- sum(x)
  if (total <= 0) return(NA_real_)
  sum(sort(x, decreasing = TRUE)[seq_len(min(n, length(x)))]) / total
}

transcript_diversity <- function(x) {
  x <- x[x > 0]
  if (length(x) < 2 || sum(x) <= 0) {
    return(c(shannon_entropy = NA_real_, effective_transcript_diversity = NA_real_, normalized_entropy = NA_real_))
  }
  p <- x / sum(x)
  entropy <- -sum(p * log(p))
  c(
    shannon_entropy = entropy,
    effective_transcript_diversity = exp(entropy),
    normalized_entropy = entropy / log(length(x))
  )
}

counts_paths <- list.files(
  file.path(root_dir, "bulk"),
  pattern = "_counts\\.csv$",
  full.names = TRUE
)
if (length(counts_paths) != 6L) stop("Expected six *_counts.csv files under bulk/.")

message("Reading ", length(counts_paths), " count matrices")
counts_df <- map(counts_paths, read_counts) %>%
  reduce(full_join, by = "gene_id") %>%
  arrange(gene_id)
counts_mat <- counts_df %>%
  column_to_rownames("gene_id") %>%
  as.matrix()
storage.mode(counts_mat) <- "numeric"
counts_mat[is.na(counts_mat)] <- 0

metadata <- parse_sample(colnames(counts_mat)) %>%
  arrange(stage_hpf, embryo_batch, section, factor(region, levels = c("L2", "L1", "R1", "R2")))
counts_mat <- counts_mat[, metadata$sample, drop = FALSE]

dge_paths <- list.files(
  file.path(root_dir, "bulk"),
  pattern = "_dgeList\\.rds$",
  full.names = TRUE
)
stopifnot(length(dge_paths) == 6L)
dge_samples <- map_dfr(dge_paths, read_dge_samples) %>%
  distinct(sample, .keep_all = TRUE)
dge_genes <- map_dfr(dge_paths, read_dge_genes) %>%
  distinct(gene_id, .keep_all = TRUE)

gene_annotation <- tibble(gene_id = rownames(counts_mat)) %>%
  left_join(dge_genes, by = "gene_id") %>%
  mutate(
    external_gene_name = coalesce(na_if(external_gene_name, ""), gene_id),
    chromosome_name = coalesce(as.character(chromosome_name), "unannotated"),
    gene_biotype = coalesce(gene_biotype, "unannotated_or_filtered_out")
  )

is_mito <- toupper(gene_annotation$chromosome_name) %in% c("MT", "M", "MITO", "MITOCHONDRION")
is_ribosomal <- str_detect(
  str_to_lower(gene_annotation$external_gene_name),
  "^(rpl|rps|mrpl|mrps)"
)

library_size <- colSums(counts_mat)
raw_cpm <- sweep(counts_mat, 2, library_size / 1e6, "/")

message("Calculating sample-level QC metrics")
per_library_metrics <- map_dfr(seq_len(ncol(counts_mat)), function(index) {
  x <- counts_mat[, index]
  diversity <- transcript_diversity(x)
  tibble(
    sample = colnames(counts_mat)[index],
    featurecounts_assigned_reads = sum(x),
    assigned_reads_million = sum(x) / 1e6,
    detected_genes_count_gt0 = sum(x > 0),
    detected_genes_cpm_gt_0_25 = sum(raw_cpm[, index] > 0.25),
    detected_genes_cpm_gt_1 = sum(raw_cpm[, index] > 1),
    top_50_gene_read_fraction = top_read_fraction(x, 50),
    top_100_gene_read_fraction = top_read_fraction(x, 100),
    top_500_gene_read_fraction = top_read_fraction(x, 500),
    mitochondrial_read_fraction = safe_fraction(sum(x[is_mito]), sum(x)),
    ribosomal_gene_read_fraction = safe_fraction(sum(x[is_ribosomal]), sum(x)),
    shannon_entropy = diversity[["shannon_entropy"]],
    effective_transcript_diversity = diversity[["effective_transcript_diversity"]],
    normalized_entropy = diversity[["normalized_entropy"]]
  )
})

sample_metrics <- metadata %>%
  left_join(per_library_metrics, by = "sample") %>%
  left_join(dge_samples, by = "sample") %>%
  mutate(
    stage_hpf = factor(stage_hpf, levels = c(22, 48, 72)),
    region = factor(region, levels = c("L2", "L1", "R1", "R2")),
    tmm_norm_factor = coalesce(tmm_norm_factor, 1),
    effective_library_size = featurecounts_assigned_reads * tmm_norm_factor,
    detected_genes_per_million_reads = detected_genes_cpm_gt_0_25 / assigned_reads_million
  )

effective_library_size <- setNames(
  sample_metrics$effective_library_size,
  sample_metrics$sample
)[colnames(counts_mat)]
normalized_cpm <- sweep(counts_mat, 2, effective_library_size / 1e6, "/")
log2_normalized_cpm <- log2(normalized_cpm + 0.5)

stage_summary <- sample_metrics %>%
  group_by(stage_hpf) %>%
  summarise(
    n_libraries = n(),
    n_batches = n_distinct(embryo_batch),
    total_assigned_reads_million = sum(assigned_reads_million),
    median_assigned_reads_million = median(assigned_reads_million),
    q1_assigned_reads_million = quantile(assigned_reads_million, 0.25),
    q3_assigned_reads_million = quantile(assigned_reads_million, 0.75),
    min_assigned_reads_million = min(assigned_reads_million),
    max_assigned_reads_million = max(assigned_reads_million),
    median_detected_genes_count_gt0 = median(detected_genes_count_gt0),
    median_detected_genes_cpm_gt_0_25 = median(detected_genes_cpm_gt_0_25),
    median_detected_genes_cpm_gt_1 = median(detected_genes_cpm_gt_1),
    median_top_50_gene_read_fraction = median(top_50_gene_read_fraction),
    median_top_100_gene_read_fraction = median(top_100_gene_read_fraction),
    median_top_500_gene_read_fraction = median(top_500_gene_read_fraction),
    median_mitochondrial_read_fraction = median(mitochondrial_read_fraction),
    median_ribosomal_gene_read_fraction = median(ribosomal_gene_read_fraction),
    median_tmm_norm_factor = median(tmm_norm_factor),
    median_normalized_entropy = median(normalized_entropy),
    depth_detection_spearman = cor(
      assigned_reads_million,
      detected_genes_cpm_gt_0_25,
      method = "spearman"
    ),
    .groups = "drop"
  )

batch_summary <- sample_metrics %>%
  group_by(stage_hpf, embryo_batch, stage_batch) %>%
  summarise(
    n_libraries = n(),
    total_assigned_reads_million = sum(assigned_reads_million),
    median_assigned_reads_million = median(assigned_reads_million),
    median_detected_genes_cpm_gt_0_25 = median(detected_genes_cpm_gt_0_25),
    median_top_100_gene_read_fraction = median(top_100_gene_read_fraction),
    median_tmm_norm_factor = median(tmm_norm_factor),
    .groups = "drop"
  )

# Expected gene detection after binomial thinning of the assigned gene counts.
rarefaction_fractions <- c(0.01, 0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1)
message("Calculating count-based rarefaction curves")
rarefaction_by_sample <- map_dfr(seq_len(ncol(counts_mat)), function(index) {
  x <- counts_mat[, index]
  x <- x[x > 0]
  lib <- sum(x)
  map_dfr(rarefaction_fractions, function(fraction) {
    expected_detected <- if (fraction == 1) {
      length(x)
    } else {
      sum(1 - exp(x * log1p(-fraction)))
    }
    tibble(
      sample = colnames(counts_mat)[index],
      retained_fraction = fraction,
      expected_assigned_reads_million = lib * fraction / 1e6,
      expected_detected_genes = expected_detected
    )
  })
}) %>%
  left_join(
    sample_metrics %>% select(sample, stage_hpf, embryo_batch, section, region),
    by = "sample"
  )

rarefaction_stage_summary <- rarefaction_by_sample %>%
  group_by(stage_hpf, retained_fraction) %>%
  summarise(
    median_assigned_reads_million = median(expected_assigned_reads_million),
    median_expected_detected_genes = median(expected_detected_genes),
    q1_expected_detected_genes = quantile(expected_detected_genes, 0.25),
    q3_expected_detected_genes = quantile(expected_detected_genes, 0.75),
    .groups = "drop"
  )

message("Calculating matched-replicate and cross-position correlations")
replicate_pair_metrics <- map_dfr(c(22, 48, 72), function(stage_value) {
  stage_metadata <- metadata %>% filter(stage_hpf == stage_value)
  batches <- sort(unique(stage_metadata$embryo_batch))
  stage_samples <- stage_metadata$sample
  keep_genes <- rowSums(normalized_cpm[, stage_samples, drop = FALSE] > 0.25) >= 8

  expand_grid(section = 1:8, region = c("L2", "L1", "R1", "R2")) %>%
    pmap_dfr(function(section, region) {
      sample_a <- stage_metadata %>%
        filter(
          embryo_batch == batches[[1]],
          .data$section == .env$section,
          .data$region == .env$region
        ) %>%
        pull(sample)
      sample_b <- stage_metadata %>%
        filter(
          embryo_batch == batches[[2]],
          .data$section == .env$section,
          .data$region == .env$region
        ) %>%
        pull(sample)
      tibble(
        stage_hpf = stage_value,
        section = section,
        region = region,
        spatial_position = paste0("S", section, "_", region),
        batch_a = batches[[1]],
        batch_b = batches[[2]],
        sample_a = sample_a,
        sample_b = sample_b,
        n_stage_expressed_genes = sum(keep_genes),
        pearson_r = cor(
          log2_normalized_cpm[keep_genes, sample_a],
          log2_normalized_cpm[keep_genes, sample_b],
          method = "pearson"
        ),
        spearman_rho = cor(
          log2_normalized_cpm[keep_genes, sample_a],
          log2_normalized_cpm[keep_genes, sample_b],
          method = "spearman"
        )
      )
    })
}) %>%
  mutate(
    stage_hpf = factor(stage_hpf, levels = c(22, 48, 72)),
    region = factor(region, levels = c("L2", "L1", "R1", "R2"))
  )

cross_batch_correlations <- map_dfr(c(22, 48, 72), function(stage_value) {
  stage_metadata <- metadata %>% filter(stage_hpf == stage_value)
  batches <- sort(unique(stage_metadata$embryo_batch))
  meta_a <- stage_metadata %>% filter(embryo_batch == batches[[1]])
  meta_b <- stage_metadata %>% filter(embryo_batch == batches[[2]])
  keep_genes <- rowSums(normalized_cpm[, stage_metadata$sample, drop = FALSE] > 0.25) >= 8
  correlation_matrix <- cor(
    log2_normalized_cpm[keep_genes, meta_a$sample, drop = FALSE],
    log2_normalized_cpm[keep_genes, meta_b$sample, drop = FALSE],
    method = "pearson"
  )

  as.data.frame(as.table(correlation_matrix), stringsAsFactors = FALSE) %>%
    as_tibble() %>%
    rename(sample_a = Var1, sample_b = Var2, pearson_r = Freq) %>%
    left_join(
      meta_a %>% select(sample_a = sample, section_a = section, region_a = region),
      by = "sample_a"
    ) %>%
    left_join(
      meta_b %>% select(sample_b = sample, section_b = section, region_b = region),
      by = "sample_b"
    ) %>%
    mutate(
      stage_hpf = stage_value,
      comparison = if_else(
        section_a == section_b & region_a == region_b,
        "Matched position",
        "Other position"
      ),
      ap_distance = abs(section_a - section_b),
      same_region = region_a == region_b
    )
}) %>%
  mutate(
    stage_hpf = factor(stage_hpf, levels = c(22, 48, 72)),
    comparison = factor(comparison, levels = c("Other position", "Matched position"))
  )

replicate_stage_summary <- replicate_pair_metrics %>%
  group_by(stage_hpf) %>%
  summarise(
    n_matched_positions = n(),
    median_pearson_r = median(pearson_r),
    q1_pearson_r = quantile(pearson_r, 0.25),
    q3_pearson_r = quantile(pearson_r, 0.75),
    median_spearman_rho = median(spearman_rho),
    .groups = "drop"
  )

write_csv(sample_metrics, file.path(table_dir, "sample_qc_metrics.csv"))
write_csv(stage_summary, file.path(table_dir, "stage_qc_summary.csv"))
write_csv(batch_summary, file.path(table_dir, "batch_qc_summary.csv"))
write_csv(rarefaction_by_sample, file.path(table_dir, "count_based_rarefaction_by_sample.csv"))
write_csv(rarefaction_stage_summary, file.path(table_dir, "count_based_rarefaction_stage_summary.csv"))
write_csv(replicate_pair_metrics, file.path(table_dir, "matched_replicate_correlations.csv"))
write_csv(replicate_stage_summary, file.path(table_dir, "matched_replicate_stage_summary.csv"))
write_csv(cross_batch_correlations, file.path(table_dir, "cross_batch_all_position_correlations.csv"))
ranked_depth <- sample_metrics %>%
  arrange(desc(assigned_reads_million)) %>%
  mutate(sample_rank = row_number())

ranked_detection <- sample_metrics %>%
  arrange(desc(detected_genes_cpm_gt_0_25)) %>%
  mutate(sample_rank = row_number())

ranked_complexity <- sample_metrics %>%
  arrange(desc(top_100_gene_read_fraction)) %>%
  mutate(sample_rank = row_number())

ranked_replicates <- replicate_pair_metrics %>%
  arrange(desc(pearson_r)) %>%
  mutate(pair_rank = row_number())

pooled_rarefaction <- rarefaction_by_sample %>%
  group_by(retained_fraction) %>%
  summarise(
    median_assigned_reads_million = median(expected_assigned_reads_million),
    median_expected_detected_genes = median(expected_detected_genes),
    q1_expected_detected_genes = quantile(expected_detected_genes, 0.25),
    q3_expected_detected_genes = quantile(expected_detected_genes, 0.75),
    .groups = "drop"
  )

pooled_depth_detection_rho <- cor(
  sample_metrics$assigned_reads_million,
  sample_metrics$detected_genes_cpm_gt_0_25,
  method = "spearman"
)

ranked_detection_thousands <- ranked_detection %>%
  mutate(detected_genes_thousand = detected_genes_cpm_gt_0_25 / 1000)

ranked_bar <- function(
    data,
    rank_column,
    value_column,
    median_value,
    low_colour,
    high_colour,
    x_title,
    y_title,
    title,
    subtitle,
    y_labels = waiver(),
    y_breaks = waiver(),
    y_limits = c(0, NA)) {
  ggplot(
    data,
    aes(
      x = .data[[rank_column]],
      y = .data[[value_column]],
      fill = .data[[value_column]]
    )
  ) +
    geom_col(width = 0.8, colour = NA) +
    geom_hline(
      yintercept = median_value,
      colour = "#51485B",
      linetype = "dashed",
      linewidth = 0.48
    ) +
    scale_fill_gradient(low = low_colour, high = high_colour, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.003, 0.003))) +
    scale_y_continuous(
      labels = y_labels,
      breaks = y_breaks,
      limits = y_limits,
      expand = expansion(mult = c(0, 0.07))
    ) +
    labs(
      x = x_title,
      y = y_title,
      title = title,
      subtitle = subtitle
    ) +
    theme(
      axis.ticks.x = element_blank(),
      axis.text.x = element_text(colour = "#555555")
    )
}

p_depth <- ranked_bar(
  ranked_depth,
  "sample_rank",
  "assigned_reads_million",
  median(ranked_depth$assigned_reads_million),
  low_colour = "#DCE7EC",
  high_colour = "#557B91",
  x_title = "Regional libraries (ranked)",
  y_title = "Assigned reads (million)",
  title = "Sequencing depth",
  subtitle = paste0(
    "All 192 libraries; median = ",
    number(median(ranked_depth$assigned_reads_million), accuracy = 0.01),
    " million"
  )
)

p_detection <- ranked_bar(
  ranked_detection_thousands,
  "sample_rank",
  "detected_genes_thousand",
  median(ranked_detection_thousands$detected_genes_thousand),
  low_colour = "#E8DFF0",
  high_colour = "#765294",
  x_title = "Regional libraries (ranked)",
  y_title = "Detected genes (thousand)",
  title = "Gene capture",
  subtitle = paste0(
    "All 192 libraries; median = ",
    number(median(ranked_detection_thousands$detected_genes_thousand), accuracy = 0.1),
    " thousand"
  )
)

p_depth_detection <- ggplot(
  sample_metrics,
  aes(assigned_reads_million, detected_genes_cpm_gt_0_25 / 1000)
) +
  geom_point(
    size = 1.15,
    colour = "#80639B",
    alpha = 0.5
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    colour = "#44384C",
    linewidth = 0.75
  ) +
  labs(
    x = "Assigned reads (million)",
    y = "Detected genes (thousand)",
    title = "Depth and sensitivity",
    subtitle = paste0(
      "All 192 libraries; Spearman rho = ",
      number(pooled_depth_detection_rho, accuracy = 0.01)
    )
  )

p_rarefaction <- ggplot(
  pooled_rarefaction,
  aes(median_assigned_reads_million, median_expected_detected_genes / 1000)
) +
  geom_ribbon(
    aes(
      ymin = q1_expected_detected_genes / 1000,
      ymax = q3_expected_detected_genes / 1000
    ),
    fill = "#BFD8D4",
    alpha = 0.48
  ) +
  geom_line(colour = "#3E7773", linewidth = 0.9) +
  geom_point(
    shape = 21,
    size = 1.45,
    fill = "#D3A32A",
    colour = "white",
    stroke = 0.3
  ) +
  labs(
    x = "Expected assigned reads (million)",
    y = "Expected detected genes (thousand)",
    title = "Count-based rarefaction",
    subtitle = "All 192 libraries; median and interquartile range"
  )

p_complexity <- ranked_bar(
  ranked_complexity,
  "sample_rank",
  "top_100_gene_read_fraction",
  median(ranked_complexity$top_100_gene_read_fraction),
  low_colour = "#F2E8C8",
  high_colour = "#B88C2F",
  x_title = "Regional libraries (ranked)",
  y_title = "Reads in top 100 genes",
  title = "Library complexity",
  subtitle = paste0(
    "All 192 libraries; median = ",
    percent(median(ranked_complexity$top_100_gene_read_fraction), accuracy = 1)
  ),
  y_labels = label_percent(accuracy = 10)
)

p_replicate <- ranked_bar(
  ranked_replicates,
  "pair_rank",
  "pearson_r",
  median(ranked_replicates$pearson_r),
  low_colour = "#D6E8E5",
  high_colour = "#3E7773",
  x_title = "Matched spatial positions (ranked)",
  y_title = "Pearson correlation",
  title = "Matched replicate concordance",
  subtitle = paste0(
    "All 96 pairs; median r = ",
    number(median(ranked_replicates$pearson_r), accuracy = 0.01)
  ),
  y_breaks = c(0, 0.5, 1),
  y_limits = c(0, 1)
)

p_depth <- p_depth +
  labs(
    title = NULL,
    subtitle = NULL,
    y = "Assigned reads (million)"
  ) +
  theme(plot.title = element_blank(), plot.subtitle = element_blank())

p_detection <- p_detection +
  labs(
    title = NULL,
    subtitle = NULL,
    y = "Detected genes (thousand)"
  ) +
  theme(plot.title = element_blank(), plot.subtitle = element_blank())

p_depth_detection <- p_depth_detection +
  labs(
    title = NULL,
    subtitle = NULL,
    y = "Detected genes (thousand)"
  ) +
  theme(plot.title = element_blank(), plot.subtitle = element_blank())

p_rarefaction <- p_rarefaction +
  labs(
    title = NULL,
    subtitle = NULL,
    y = "Expected detected genes (thousand)"
  ) +
  theme(plot.title = element_blank(), plot.subtitle = element_blank())

p_complexity <- p_complexity +
  labs(
    title = NULL,
    subtitle = NULL,
    y = "Reads in top 100 genes"
  ) +
  theme(plot.title = element_blank(), plot.subtitle = element_blank())

p_replicate <- p_replicate +
  labs(
    title = NULL,
    subtitle = NULL,
    y = "Pearson correlation"
  ) +
  theme(plot.title = element_blank(), plot.subtitle = element_blank())

axis_titles_only_figure_b_to_g <- (
  p_depth | p_detection | p_depth_detection
) / (
  p_rarefaction | p_complexity | p_replicate
) +
  plot_annotation(tag_levels = list(LETTERS[2:7])) &
  theme(
    plot.tag = element_text(size = 9, face = "bold", colour = "#252525"),
    plot.margin = margin(2.5, 4, 2.5, 4)
  )

save_pub_r(
  axis_titles_only_figure_b_to_g,
  file.path(figure_dir, "FigS1B-G_library_quality"),
  width_mm = 183,
  height_mm = 82
)

axis_titles_only_panels <- list(
  B_assigned_reads = p_depth,
  C_detected_genes = p_detection,
  D_depth_detection = p_depth_detection,
  E_rarefaction = p_rarefaction,
  F_library_complexity = p_complexity,
  G_replicate_concordance = p_replicate
)
iwalk(axis_titles_only_panels, function(plot, name) {
  save_pub_r(plot, file.path(panel_dir, paste0("FigS1", name)), 61, 44)
})

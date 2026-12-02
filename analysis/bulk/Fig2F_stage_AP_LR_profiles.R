# Developmental stage, AP and LR profiles for six representative markers.


script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "common.R"))
table_dir <- source_table_dir("Fig2F")

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

set.seed(20260727)

theme_gene_trend <- function(base_size = 7.5, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "#252525"),
      axis.ticks = element_line(linewidth = 0.35, colour = "#252525"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.4, colour = "#252525"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.7),
      legend.key.width = unit(4.5, "mm"),
      plot.title = element_text(size = base_size + 0.7, face = "italic", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.5, colour = "#555555", hjust = 0),
      panel.grid = element_blank(),
      plot.margin = margin(4, 5, 4, 5)
    )
}
theme_set(theme_gene_trend())

parse_sample <- function(sample) {
  tibble(sample = sample) %>%
    mutate(
      sample_std = str_replace(sample, "^S72h_", "S72_"),
      stage_hpf = as.integer(str_match(sample_std, "^S(\\d+)_")[, 2]),
      embryo_batch = as.integer(str_match(sample_std, "^S\\d+_(\\d+)_")[, 2]),
      section = as.integer(str_match(sample_std, "^S\\d+_\\d+_(\\d+)_")[, 2]),
      region = str_match(sample_std, "_([LR][12])$")[, 2],
      side = str_sub(region, 1, 1),
      medial_lateral = as.integer(str_sub(region, 2, 2))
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

  sample_df %>%
    transmute(sample, tmm_norm_factor = as.numeric(norm.factors))
}

counts_paths <- sort(list.files(
  file.path(input_root, "bulk"), pattern = "_counts\\.csv$", full.names = TRUE
))
dge_paths <- sort(list.files(
  file.path(input_root, "bulk"), pattern = "_dgeList\\.rds$", full.names = TRUE
))
if (length(counts_paths) != 6 || length(dge_paths) != 6) {
  stop("Expected six count tables and six DGEList objects under bulk/.")
}

message("Reading counts and applying sample-specific TMM effective library sizes...")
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
  ungroup() %>%
  mutate(
    stage_label = factor(paste0(stage_hpf, " hpf"), levels = c("22 hpf", "48 hpf", "72 hpf")),
    section_label = factor(paste0("S", section), levels = paste0("S", 1:8)),
    region = factor(region, levels = c("L2", "L1", "R1", "R2"))
  )

if (anyNA(sample_meta$stage_hpf) || anyNA(sample_meta$section) || anyNA(sample_meta$region)) {
  stop("At least one sample name could not be parsed.")
}
sample_meta$tmm_norm_factor[is.na(sample_meta$tmm_norm_factor)] <- 1
counts_mat <- counts_mat[, sample_meta$sample, drop = FALSE]

library_size <- colSums(counts_mat)
effective_library_size <- library_size * sample_meta$tmm_norm_factor
names(effective_library_size) <- sample_meta$sample
normalized_cpm <- sweep(counts_mat, 2, effective_library_size / 1e6, "/")

gene_catalog <- tribble(
  ~gene_symbol, ~gene_id, ~trend_class, ~expected_direction,
  "sox3",   "ENSDARG00000053569", "Developmental stage", "early neural/progenitor",
  "mbpa",   "ENSDARG00000036186", "Developmental stage", "late myelination",
  "six3b",   "ENSDARG00000054879", "Anterior-posterior",  "anterior enriched",
  "hoxb3a", "ENSDARG00000029263", "Anterior-posterior",  "posterior enriched",
  "lft1",   "ENSDARG00000019920", "Left-right",          "left-sided Nodal pathway marker",

  "shha", "ENSDARG00000068567", "Left-right", "midline patterning marker"
)

missing_genes <- setdiff(gene_catalog$gene_id, rownames(normalized_cpm))
if (length(missing_genes) > 0) {
  stop("Selected gene IDs absent from the count matrix: ", paste(missing_genes, collapse = ", "))
}

expression_long <- as_tibble(
  t(normalized_cpm[gene_catalog$gene_id, , drop = FALSE]),
  rownames = "sample"
) %>%
  pivot_longer(-sample, names_to = "gene_id", values_to = "normalized_cpm") %>%
  left_join(sample_meta, by = "sample") %>%
  left_join(gene_catalog, by = "gene_id") %>%
  mutate(log2_tmm_cpm_plus_0.5 = log2(normalized_cpm + 0.5))

write_csv(gene_catalog, file.path(table_dir, "selected_representative_gene_catalog.csv"))
write_csv(expression_long, file.path(table_dir, "selected_gene_sample_expression.csv"))

# Developmental timing: each replicate is averaged across the full 8 x 4 atlas.
temporal_replicates <- expression_long %>%
  filter(trend_class == "Developmental stage") %>%
  group_by(gene_symbol, gene_id, stage_hpf, stage_label, replicate) %>%
  summarise(
    mean_log_expression = mean(log2_tmm_cpm_plus_0.5),
    mean_cpm = mean(normalized_cpm),
    .groups = "drop"
  )

temporal_summary <- temporal_replicates %>%
  group_by(gene_symbol, gene_id, stage_hpf, stage_label) %>%
  summarise(
    replicate_min = min(mean_log_expression),
    replicate_max = max(mean_log_expression),
    mean_log_expression = mean(mean_log_expression),
    .groups = "drop"
  )

write_csv(temporal_replicates, file.path(table_dir, "temporal_trend_replicate_means.csv"))
write_csv(temporal_summary, file.path(table_dir, "temporal_trend_stage_means.csv"))

# AP position: first average four L/R compartments within each section and replicate,
# then z-score within each gene and stage to emphasize position rather than magnitude.
ap_replicates <- expression_long %>%
  filter(trend_class == "Anterior-posterior") %>%
  group_by(gene_symbol, gene_id, stage_hpf, stage_label, replicate, section, section_label) %>%
  summarise(
    mean_log_expression = mean(log2_tmm_cpm_plus_0.5),
    .groups = "drop"
  ) %>%
  group_by(gene_symbol, stage_hpf) %>%
  mutate(
    within_stage_z = as.numeric(scale(mean_log_expression)),
    within_stage_relative = (mean_log_expression - min(mean_log_expression)) /
      pmax(max(mean_log_expression) - min(mean_log_expression), 1e-8)
  ) %>%
  ungroup()

ap_summary <- ap_replicates %>%
  group_by(gene_symbol, gene_id, stage_hpf, stage_label, section, section_label) %>%
  summarise(
    replicate_min = min(within_stage_z),
    replicate_max = max(within_stage_z),
    mean_z = mean(within_stage_z),
    .groups = "drop"
  )

write_csv(ap_replicates, file.path(table_dir, "AP_trend_replicate_profiles.csv"))
write_csv(ap_summary, file.path(table_dir, "AP_trend_stage_profiles.csv"))


# Compact three-row version: two representative genes share one normalized axis
# in each row. Values are scaled within gene so the panel communicates direction,
# not absolute expression differences between genes.
rescale_01 <- function(x) {
  span <- max(x, na.rm = TRUE) - min(x, na.rm = TRUE)
  if (!is.finite(span) || span < 1e-8) return(rep(0.5, length(x)))
  (x - min(x, na.rm = TRUE)) / span
}

compact_temporal_replicates <- temporal_replicates %>%
  group_by(gene_symbol) %>%
  mutate(mean_scaled_expression = rescale_01(mean_log_expression)) %>%
  ungroup()

compact_temporal <- compact_temporal_replicates %>%
  group_by(gene_symbol, stage_hpf) %>%
  summarise(
    mean_scaled_expression = mean(mean_scaled_expression),
    .groups = "drop"
  )

compact_ap <- ap_replicates %>%
  group_by(gene_symbol, section, section_label) %>%
  summarise(
    mean_scaled_expression = mean(within_stage_relative),
    .groups = "drop"
  )

compact_ap_replicate_profiles <- ap_replicates %>%
  group_by(gene_symbol, replicate, section, section_label) %>%
  summarise(
    mean_scaled_expression = mean(within_stage_relative),
    .groups = "drop"
  )

compact_lr_replicates <- expression_long %>%
  filter(trend_class == "Left-right") %>%
  group_by(gene_symbol, stage_hpf, replicate, region) %>%
  summarise(mean_region_expression = mean(log2_tmm_cpm_plus_0.5), .groups = "drop") %>%
  group_by(gene_symbol, stage_hpf, replicate) %>%
  mutate(scaled_expression = rescale_01(mean_region_expression)) %>%
  ungroup() %>%
  mutate(region_index = match(as.character(region), c("L2", "L1", "R1", "R2")))

compact_lr <- compact_lr_replicates %>%
  group_by(gene_symbol, region, region_index) %>%
  summarise(
    mean_scaled_expression = mean(scaled_expression),
    .groups = "drop"
  )

compact_lr_replicate_profiles <- compact_lr_replicates %>%
  group_by(gene_symbol, replicate, region, region_index) %>%
  summarise(
    mean_scaled_expression = mean(scaled_expression),
    .groups = "drop"
  )

compact_temporal_expanded <- compact_temporal_replicates %>%
  mutate(
    stage_order = match(stage_hpf, c(22, 48, 72)),
    x_index = (stage_order - 1) * 2 + replicate,
    x_label = paste0(stage_hpf, "-", replicate)
  )

compact_ap_expanded <- compact_ap_replicate_profiles %>%
  mutate(
    x_index = (section - 1) * 2 + replicate,
    x_label = paste0("S", section, "-", replicate)
  )

compact_lr_expanded <- compact_lr_replicate_profiles %>%
  mutate(
    x_index = (region_index - 1) * 2 + replicate,
    x_label = paste0(as.character(region), "-", replicate)
  )


compact_gene_colours <- c(
  "sox3" = "#3A9D55", "six3b" = "#3A9D55", "lft1" = "#3A9D55",
  "mbpa" = "#B43A86", "hoxb3a" = "#B43A86", "shha" = "#B43A86"
)

theme_compact_trend <- function(base_size = 7.2) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "#303030"),
      axis.ticks = element_line(linewidth = 0.3, colour = "#303030"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, colour = "#303030"),
      axis.text.x = element_text(size = base_size - 1.4, angle = 45, hjust = 1, vjust = 1),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.margin = margin(2, 24, 3, 3)
    )
}

make_compact_label <- function(label) {
  ggplot() +
    annotate("text", x = 1, y = 1, label = label, hjust = 0,
             size = 3.15, fontface = "bold", family = "Helvetica", colour = "#222222") +
    xlim(1, 2) + ylim(0.5, 1.5) +
    theme_void() +
    theme(plot.margin = margin(2, 2, 3, 0))
}

compact_line_plot <- function(df, x_title, genes) {
  df <- df %>% filter(gene_symbol %in% genes)
  axis_df <- df %>%
    distinct(x_index, x_label) %>%
    arrange(x_index)
  end_df <- df %>%
    filter(x_index == max(x_index, na.rm = TRUE)) %>%
    mutate(label_y = pmin(pmax(mean_scaled_expression, 0.07), 0.93))
  if (nrow(end_df) == 2 && diff(range(end_df$label_y)) < 0.14) {
    label_order <- order(end_df$label_y)
    end_df$label_y[label_order[1]] <- max(0.07, end_df$label_y[label_order[1]] - 0.065)
    end_df$label_y[label_order[2]] <- min(0.93, end_df$label_y[label_order[2]] + 0.065)
  }
  pair_separators <- seq(2.5, max(axis_df$x_index) - 0.5, by = 2)

  ggplot(df, aes(
    x = x_index, y = mean_scaled_expression,
    colour = gene_symbol, group = gene_symbol
  )) +
    geom_vline(
      xintercept = pair_separators,
      linewidth = 0.28, linetype = "dotted", colour = "#D3D3D3"
    ) +
    geom_line(linewidth = 0.82, lineend = "round") +
    geom_point(size = 1.45) +
    geom_text(
      data = end_df,
      aes(y = label_y, label = gene_symbol),
      hjust = -0.12, size = 2.55, fontface = "italic", show.legend = FALSE
    ) +
    scale_colour_manual(values = compact_gene_colours[genes]) +
    scale_x_continuous(
      breaks = axis_df$x_index, labels = axis_df$x_label,
      expand = expansion(mult = c(0.02, 0.19))
    ) +
    scale_y_continuous(
      limits = c(0, 1), breaks = c(0, 0.5, 1),
      expand = expansion(mult = c(0.02, 0.06))
    ) +
    coord_cartesian(clip = "off") +
    labs(x = x_title, y = "Scaled expression") +
    theme_compact_trend()
}

p_compact_temporal <- compact_line_plot(
  compact_temporal_expanded,
  "Stage-replicate", c("sox3", "mbpa")
)
p_compact_ap <- compact_line_plot(
  compact_ap_expanded,
  "AP section-replicate", c("six3b", "hoxb3a")
)
p_compact_lr <- compact_line_plot(
  compact_lr_expanded,
  "Left–right/midline", c("lft1", "shha")
)

# The six displayed curves use individual replicate values in their plotted order.
manuscript_profiles <- bind_rows(
  compact_temporal_expanded %>% filter(gene_symbol %in% c("sox3", "mbpa")) %>% mutate(axis = "Temporal"),
  compact_ap_expanded %>% filter(gene_symbol %in% c("six3b", "hoxb3a")) %>% mutate(axis = "AP"),
  compact_lr_expanded %>% filter(gene_symbol %in% c("lft1", "shha")) %>% mutate(axis = "LR")
) %>% select(axis, gene_symbol, replicate, x_index, x_label, mean_scaled_expression) %>%
  arrange(axis, gene_symbol, x_index)
stopifnot(nrow(manuscript_profiles) == 60L)
write_csv(manuscript_profiles, file.path(table_dir, "Fig2F_displayed_replicate_profiles.csv"))
compact_figure <- p_compact_temporal / p_compact_ap / p_compact_lr
save_panel(compact_figure, file.path(figure_dir, "Fig2F"), 130, 116)

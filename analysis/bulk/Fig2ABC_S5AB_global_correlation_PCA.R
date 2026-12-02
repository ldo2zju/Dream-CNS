# Global spatial correlations, PCA and partial R-squared by experimental axis.


script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "common.R"))
table_dir <- source_table_dir("Fig2ABC_S5AB")

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
  library(ggrepel)
})

set.seed(20260725)

stage_palette <- c("22" = "#2166AC", "48" = "#7A7A7A", "72" = "#B2182B")
red_blue_low <- "#2166AC"
red_blue_mid <- "#F7F7F7"
red_blue_high <- "#B2182B"

region_levels <- c("L2", "L1", "R1", "R2")

theme_fig2 <- function(base_size = 7.4, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "#252525"),
      axis.ticks = element_line(linewidth = 0.35, colour = "#252525"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, colour = "#252525"),
      legend.title = element_text(size = base_size - 0.2),
      legend.text = element_text(size = base_size - 0.6),
      strip.text = element_text(size = base_size - 0.1, face = "bold"),
      strip.background = element_blank(),
      plot.title = element_text(size = base_size + 0.7, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.5, colour = "#555555", hjust = 0),
      panel.grid = element_blank(),
      plot.margin = margin(4, 5, 4, 5)
    )
}
theme_set(theme_fig2())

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
      stage_batch = paste0(stage_hpf, " hpf, batch ", embryo_batch),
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

  sample_df %>%
    transmute(
      sample,
      tmm_norm_factor = as.numeric(norm.factors),
      dge_file = basename(path)
    )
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

message("Reading and merging count matrices...")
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
    region = factor(region, levels = region_levels),
    stage_label = factor(paste0(stage_hpf, " hpf"), levels = c("22 hpf", "48 hpf", "72 hpf"))
  )

if (anyNA(sample_meta$stage_hpf) || anyNA(sample_meta$section) || anyNA(sample_meta$region)) {
  stop("At least one sample name could not be parsed.")
}
sample_meta$tmm_norm_factor[is.na(sample_meta$tmm_norm_factor)] <- 1

sample_meta <- sample_meta %>%
  arrange(stage_hpf, replicate, section, region) %>%
  mutate(sample_order = row_number())
counts_mat <- counts_mat[, sample_meta$sample, drop = FALSE]

library_size <- colSums(counts_mat)
effective_library_size <- library_size * sample_meta$tmm_norm_factor
names(effective_library_size) <- sample_meta$sample
normalized_cpm <- sweep(counts_mat, 2, effective_library_size / 1e6, "/")
logcpm <- log2(normalized_cpm + 0.5)

expressed_global <- rowSums(normalized_cpm >= 0.25) >= 8 & rowSums(counts_mat) >= 50
global_variance <- matrixStats::rowVars(logcpm[expressed_global, , drop = FALSE])
top_global_genes <- names(sort(global_variance, decreasing = TRUE))[
  seq_len(min(3000, length(global_variance)))
]

# Main-text correlation matrices retain the two biological replicates. Only the
# four compartments from the same embryo batch and AP section are averaged.
rep_section_meta <- sample_meta %>%
  distinct(stage_hpf, replicate, embryo_batch, section) %>%
  arrange(stage_hpf, replicate, section) %>%
  mutate(
    profile_id = paste0(stage_hpf, "-Rep", replicate, "-S", section),
    profile_short = paste0("Rep", replicate, "-S", section),
    stage_label = factor(
      paste0(stage_hpf, " hpf"),
      levels = c("22 hpf", "48 hpf", "72 hpf")
    )
  )

rep_section_profile_mat <- map_dfc(seq_len(nrow(rep_section_meta)), function(i) {
  profile_row <- rep_section_meta[i, ]
  profile_samples <- sample_meta %>%
    filter(
      stage_hpf == profile_row$stage_hpf,
      replicate == profile_row$replicate,
      section == profile_row$section
    ) %>%
    pull(sample)
  tibble(!!profile_row$profile_id := rowMeans(logcpm[, profile_samples, drop = FALSE]))
}) %>%
  as.matrix()
rownames(rep_section_profile_mat) <- rownames(logcpm)

# One combined 48 x 48 matrix for the main A panel. The two replicates and all
# three stages remain separate; only the four compartments within a section are
# averaged to define an AP-section transcriptome.
rep_section_all_cor <- cor(
  rep_section_profile_mat[top_global_genes, , drop = FALSE],
  method = "pearson"
)
write_csv(
  as.data.frame(rep_section_all_cor) %>% rownames_to_column("profile_id"),
  file.path(table_dir, "replicate_separated_all_stage_section_profile_correlations.csv")
)

all_profile_axis <- rep_section_meta %>%
  arrange(stage_hpf, replicate, section) %>%
  transmute(
    profile_id,
    axis_label = paste0(stage_hpf, ".", replicate, ".S", section)
  )
all_profile_levels <- all_profile_axis$axis_label
all_profile_label_map <- setNames(all_profile_axis$axis_label, all_profile_axis$profile_id)

rep_section_all_cor_long <- as.data.frame(
  as.table(rep_section_all_cor), responseName = "correlation"
) %>%
  as_tibble() %>%
  transmute(
    profile_x = unname(all_profile_label_map[as.character(Var1)]),
    profile_y = unname(all_profile_label_map[as.character(Var2)]),
    correlation
  ) %>%
  mutate(
    profile_x = factor(profile_x, levels = all_profile_levels),
    profile_y = factor(profile_y, levels = rev(all_profile_levels))
  )

p_cor_all_stages <- ggplot(rep_section_all_cor_long, aes(profile_x, profile_y)) +
  geom_tile(
    aes(fill = correlation),
    colour = "#F2F2F2", linewidth = 0.035
  ) +
  geom_vline(
    xintercept = c(8.5, 24.5, 40.5),
    linewidth = 0.28, colour = "#777777"
  ) +
  geom_hline(
    yintercept = c(8.5, 24.5, 40.5),
    linewidth = 0.28, colour = "#777777"
  ) +
  geom_vline(xintercept = c(16.5, 32.5), linewidth = 0.62, colour = "#202020") +
  geom_hline(yintercept = c(16.5, 32.5), linewidth = 0.62, colour = "#202020") +
  scale_fill_gradient2(
    low = red_blue_low, mid = red_blue_mid, high = red_blue_high,
    midpoint = 0, limits = c(-1, 1), oob = squish,
    breaks = c(-1, -0.5, 0, 0.5, 1), name = "Pearson r"
  ) +
  coord_fixed(clip = "off") +
  labs(
    x = "Stage.replicate.AP section",
    y = "Stage.replicate.AP section",
    title = "Correlation of AP-section transcriptomes"
  ) +
  theme_bw(base_size = 7, base_family = "Helvetica") +
  theme(
    panel.grid = element_line(colour = "#ECECEC", linewidth = 0.12),
    panel.border = element_rect(colour = "#202020", linewidth = 0.42),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 3.7),
    axis.text.y = element_text(size = 3.7),
    axis.title = element_text(size = 6.8),
    plot.title = element_text(size = 8, face = "bold"),
    legend.position = "right",
    plot.margin = margin(4, 5, 4, 4)
  )

p_cor_all_stages_yellow <- p_cor_all_stages +
  scale_fill_gradient2(
    low = "#4575B4", mid = "#FFFFBF", high = "#D73027",
    midpoint = 0, limits = c(-1, 1), oob = squish,
    breaks = c(-1, -0.5, 0, 0.5, 1), name = "Pearson r"
  )

save_panel(p_cor_all_stages_yellow, file.path(figure_dir, "Fig2A"), 158, 150)

pca_global <- prcomp(t(logcpm[top_global_genes, , drop = FALSE]), center = TRUE, scale. = FALSE)
pca_variance <- 100 * pca_global$sdev^2 / sum(pca_global$sdev^2)
pca_export_n <- min(20, ncol(pca_global$x))
pca_tbl <- as_tibble(
  pca_global$x[, seq_len(pca_export_n), drop = FALSE],
  rownames = "sample"
) %>%
  left_join(sample_meta, by = "sample")
write_csv(pca_tbl, file.path(table_dir, "global_PCA_scores.csv"))
write_csv(
  tibble(PC = paste0("PC", seq_along(pca_variance)), variance_percent = pca_variance),
  file.path(table_dir, "global_PCA_variance.csv")
)

pca_x_mid <- mean(range(pca_tbl$PC1))
pca_y_mid <- mean(range(pca_tbl$PC2))
pca_square_span <- 1.08 * max(diff(range(pca_tbl$PC1)), diff(range(pca_tbl$PC2)))

pca_common_layers <- list(
  geom_hline(yintercept = 0, linewidth = 0.25, linetype = 3, colour = "#C2C2C2"),
  geom_vline(xintercept = 0, linewidth = 0.25, linetype = 3, colour = "#C2C2C2")
)

pca_common_labels <- labs(
  x = sprintf("PC1 (%.1f%%)", pca_variance[[1]]),
  y = sprintf("PC2 (%.1f%%)", pca_variance[[2]])
)

pca_common_coord <- coord_fixed(
  ratio = 1,
  xlim = pca_x_mid + c(-0.5, 0.5) * pca_square_span,
  ylim = pca_y_mid + c(-0.5, 0.5) * pca_square_span,
  clip = "off"
)

pca_four_theme <- theme(
  aspect.ratio = 1,
  legend.position = "bottom",
  legend.direction = "horizontal",
  legend.key.width = unit(8, "mm"),
  legend.margin = margin(1, 0, 0, 0),
  panel.border = element_rect(colour = "#252525", fill = NA, linewidth = 0.4),
  axis.line = element_blank(),
  plot.title = element_text(hjust = 0.5, size = 8.1),
  plot.margin = margin(3, 4, 3, 4)
)

p_pca_all <- ggplot(pca_tbl, aes(PC1, PC2)) +
  pca_common_layers +
  geom_point(shape = 16, size = 1.45, alpha = 0.70, colour = "#4A4A4A") +
  pca_common_labels +
  labs(title = "All samples") +
  pca_common_coord +
  pca_four_theme +
  theme(legend.position = "none")

lr_palette <- c(L2 = "#2166AC", L1 = "#92C5DE", R1 = "#F4A582", R2 = "#B2182B")

# Supplementary PCA-axis selection: identify PCs associated with stage, AP and
# LR while controlling the other design variables. Selection is based on the
# incremental fraction of residual variance explained (partial R2).
# -----------------------------------------------------------------------------
n_pcs_screen <- min(20, ncol(pca_global$x))
pca_screen_tbl <- pca_tbl %>%
  mutate(
    stage_factor = factor(stage_hpf),
    replicate_factor = factor(replicate),
    region_factor = factor(region, levels = region_levels),
    side_factor = factor(side, levels = c("L", "R")),
    medial_lateral_factor = factor(medial_lateral, levels = c(1, 2))
  )

incremental_pc_association <- function(data, pc_name, axis_name) {
  response <- paste0("`", pc_name, "`")

  formulas <- switch(
    axis_name,
    stage = list(
      reduced = as.formula(paste(response, "~ section + region_factor + replicate_factor")),
      full = as.formula(paste(response, "~ stage_factor + section + region_factor + replicate_factor"))
    ),
    AP = list(
      reduced = as.formula(paste(response, "~ stage_factor + region_factor + replicate_factor")),
      full = as.formula(paste(response, "~ stage_factor + section + region_factor + replicate_factor"))
    ),
    LR = list(
      reduced = as.formula(paste(
        response,
        "~ stage_factor + section + medial_lateral_factor + replicate_factor"
      )),
      full = as.formula(paste(
        response,
        "~ stage_factor + section + medial_lateral_factor + side_factor + replicate_factor"
      ))
    )
  )

  reduced_fit <- lm(formulas$reduced, data = data)
  full_fit <- lm(formulas$full, data = data)
  comparison <- anova(reduced_fit, full_fit)
  sse_reduced <- deviance(reduced_fit)
  sse_full <- deviance(full_fit)

  tibble(
    PC = pc_name,
    pc_number = as.integer(str_remove(pc_name, "PC")),
    axis = axis_name,
    partial_R2 = max(0, (sse_reduced - sse_full) / sse_reduced),
    p_value = comparison$`Pr(>F)`[[2]]
  )
}

pc_association_tbl <- crossing(
  PC = paste0("PC", seq_len(n_pcs_screen)),
  axis = c("stage", "AP", "LR")
) %>%
  pmap_dfr(~incremental_pc_association(pca_screen_tbl, ..1, ..2)) %>%
  group_by(axis) %>%
  mutate(
    p_adjust_BH = p.adjust(p_value, method = "BH"),
    rank_within_axis = min_rank(desc(partial_R2))
  ) %>%
  ungroup() %>%
  left_join(
    tibble(
      PC = paste0("PC", seq_along(pca_variance)),
      variance_percent = pca_variance
    ),
    by = "PC"
  )

selected_pc_tbl <- pc_association_tbl %>%
  group_by(axis) %>%
  arrange(desc(partial_R2), desc(variance_percent), .by_group = TRUE) %>%
  slice_head(n = 2) %>%
  mutate(selected_dimension = c("x", "y")) %>%
  ungroup()

write_csv(pc_association_tbl, file.path(table_dir, "PCA_PC_stage_AP_LR_association_screen.csv"))
write_csv(selected_pc_tbl, file.path(table_dir, "PCA_selected_PCs_for_stage_AP_LR.csv"))

p_scree <- tibble(
  pc_number = seq_len(n_pcs_screen),
  variance_percent = pca_variance[seq_len(n_pcs_screen)]
) %>%
  ggplot(aes(pc_number, variance_percent)) +
  geom_col(width = 0.72, fill = "#737373") +
  geom_line(linewidth = 0.45, colour = "#252525") +
  geom_point(size = 1.25, colour = "#252525") +
  scale_x_continuous(breaks = seq(1, n_pcs_screen, by = 2)) +
  labs(x = "Principal component", y = "Variance explained (%)", title = "PCA variance")

axis_label_map <- c(
  stage = "Developmental stage",
  AP = "Anterior-posterior",
  LR = "Left-right side"
)
axis_palette <- c(stage = "#B2182B", AP = "#D08B21", LR = "#2166AC")

p_pc_association <- pc_association_tbl %>%
  mutate(
    PC = factor(PC, levels = paste0("PC", rev(seq_len(n_pcs_screen)))),
    axis_label = factor(axis_label_map[axis], levels = unname(axis_label_map))
  ) %>%
  ggplot(aes(axis_label, PC, fill = partial_R2)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(
    aes(label = case_when(
      p_adjust_BH < 0.05 ~ sprintf("%.2f", partial_R2),
      axis == "LR" & rank_within_axis <= 2 & partial_R2 < 0.01 ~ sprintf("%.3f", partial_R2),
      axis == "LR" & rank_within_axis <= 2 ~ sprintf("%.2f", partial_R2),
      TRUE ~ ""
    )),
    size = 1.75, colour = "#202020"
  ) +
  scale_fill_gradient(low = "#F4F4F4", high = "#54278F", limits = c(0, NA), name = "Partial R2") +
  labs(x = NULL, y = NULL, title = "Independent association with experimental axes") +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    panel.border = element_rect(colour = "#252525", fill = NA, linewidth = 0.35),
    axis.line = element_blank()
  )

p_pc_ranking <- pc_association_tbl %>%
  group_by(axis) %>%
  slice_max(partial_R2, n = 6, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    axis_label = factor(axis_label_map[axis], levels = unname(axis_label_map)),
    pc_axis = paste(axis_label, PC, sep = "___")
  ) %>%
  ggplot(aes(partial_R2, reorder(pc_axis, partial_R2), fill = axis)) +
  geom_col(width = 0.68) +
  facet_wrap(~axis_label, scales = "free_y", nrow = 1) +
  scale_y_discrete(labels = function(x) str_remove(x, ".*___")) +
  scale_fill_manual(values = axis_palette, guide = "none") +
  labs(x = "Partial R2", y = NULL, title = "Highest-ranking PCs for each axis") +
  theme(strip.text = element_text(face = "bold"))

selected_pc_pair <- function(axis_name) {
  selected_pc_tbl %>%
    filter(axis == axis_name) %>%
    arrange(match(selected_dimension, c("x", "y"))) %>%
    pull(PC)
}

make_selected_pca <- function(axis_name) {
  pcs <- selected_pc_pair(axis_name)
  x_pc <- pcs[[1]]
  y_pc <- pcs[[2]]
  x_var <- pca_variance[as.integer(str_remove(x_pc, "PC"))]
  y_var <- pca_variance[as.integer(str_remove(y_pc, "PC"))]
  plot_data <- pca_tbl %>% rename(x_value = all_of(x_pc), y_value = all_of(y_pc))
  span <- 1.08 * max(diff(range(plot_data$x_value)), diff(range(plot_data$y_value)))
  x_mid <- mean(range(plot_data$x_value))
  y_mid <- mean(range(plot_data$y_value))

  base_plot <- ggplot(plot_data, aes(x_value, y_value)) +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = 3, colour = "#C2C2C2") +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = 3, colour = "#C2C2C2") +
    coord_fixed(
      ratio = 1,
      xlim = x_mid + c(-0.5, 0.5) * span,
      ylim = y_mid + c(-0.5, 0.5) * span,
      clip = "off"
    ) +
    labs(
      x = sprintf("%s (%.1f%%)", x_pc, x_var),
      y = sprintf("%s (%.1f%%)", y_pc, y_var)
    ) +
    pca_four_theme

  if (axis_name == "stage") {
    base_plot +
      geom_point(aes(colour = factor(stage_hpf)), shape = 16, size = 1.55, alpha = 0.78) +
      scale_colour_manual(
        values = stage_palette, labels = c("22 hpf", "48 hpf", "72 hpf"), name = NULL
      ) +
      labs(title = "Developmental stage")
  } else if (axis_name == "AP") {
    base_plot +
      geom_point(aes(colour = section), shape = 16, size = 1.55, alpha = 0.80) +
      scale_colour_gradientn(
        colours = c("#D95F02", "#F4C95D", "#75AADB", "#1F4E79"),
        values = scales::rescale(c(1, 3, 6, 8)), limits = c(1, 8),
        breaks = c(1, 4, 8), labels = c("S1", "S4", "S8"), name = NULL
      ) +
      labs(title = "Anterior-posterior position") +
      guides(colour = guide_colourbar(
        direction = "horizontal", barwidth = unit(25, "mm"), barheight = unit(2, "mm")
      ))
  } else {
    lr_top_fdr <- selected_pc_tbl %>%
      filter(axis == "LR") %>%
      summarise(best_fdr = min(p_adjust_BH, na.rm = TRUE)) %>%
      pull(best_fdr)
    lr_title <- if (is.finite(lr_top_fdr) && lr_top_fdr < 0.05) {
      "Left-right side"
    } else {
      "Left-right side (not resolved globally)"
    }
    base_plot +
      geom_point(aes(colour = region), shape = 16, size = 1.55, alpha = 0.78) +
      scale_colour_manual(values = lr_palette, drop = FALSE, name = NULL) +
      labs(title = lr_title)
  }
}

p_pca_axis_selected <- (
  p_pca_all + labs(title = "Overall: PC1-PC2") |
    make_selected_pca("stage")
) / (
  make_selected_pca("AP") |
    make_selected_pca("LR")
) +
  plot_layout(guides = "keep")

save_panel(p_pca_axis_selected, file.path(figure_dir, "Fig2C"), 150, 150)
save_panel(p_pc_association, file.path(figure_dir, "Fig2B"), 79, 76)
save_panel(p_scree, file.path(figure_dir, "FigS5A"), 73, 51)
save_panel(p_pc_ranking, file.path(figure_dir, "FigS5B"), 127, 54)

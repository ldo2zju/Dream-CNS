# Ranks gene expression patterns separately in each biological replicate and axis.


script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "common.R"))
table_dir <- source_table_dir("Fig2E_S5D")

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ggrepel)
})

set.seed(20260810)

theme_set(
  theme_classic(base_size = 7.4, base_family = "Helvetica") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "#242424"),
      axis.ticks = element_line(linewidth = 0.35, colour = "#242424"),
      axis.text = element_text(colour = "#242424"),
      legend.title = element_text(size = 6.8),
      legend.text = element_text(size = 6.3),
      plot.title = element_text(size = 8.5, face = "bold"),
      plot.subtitle = element_text(size = 6.7, colour = "#555555"),
      panel.grid = element_blank(),
      plot.margin = margin(4, 5, 4, 5)
    )
)

parse_sample <- function(sample) {
  tibble(sample = sample) %>%
    mutate(
      sample_std = str_replace(sample, "^S72h_", "S72_"),
      stage_hpf = as.integer(str_match(sample_std, "^S(\\d+)_")[, 2]),
      embryo_batch = as.integer(str_match(sample_std, "^S\\d+_(\\d+)_")[, 2]),
      section = as.integer(str_match(sample_std, "^S\\d+_\\d+_(\\d+)_")[, 2]),
      region = str_match(sample_std, "_([LR][12])$")[, 2]
    )
}

read_counts <- function(path) {
  read_csv(path, show_col_types = FALSE, name_repair = "unique_quiet") %>%
    rename(gene_id = 1)
}

read_dge_samples <- function(path) {
  x <- unclass(readRDS(path))
  samples <- as.data.frame(x$samples) %>%
    rownames_to_column("sample_rowname") %>%
    as_tibble()
  if (!"sample" %in% names(samples)) samples$sample <- samples$sample_rowname
  if (!"norm.factors" %in% names(samples)) samples$norm.factors <- 1
  samples %>% transmute(sample, tmm_norm_factor = as.numeric(norm.factors))
}

read_dge_genes <- function(path) {
  x <- unclass(readRDS(path))
  genes <- as.data.frame(x$genes) %>%
    rownames_to_column("gene_id") %>%
    as_tibble()
  symbol_col <- intersect(
    c("external_gene_name", "gene_name", "gene_symbol"), names(genes)
  )
  if (length(symbol_col) == 0) {
    return(tibble(gene_id = genes$gene_id, gene_symbol = NA_character_))
  }
  tibble(
    gene_id = genes$gene_id,
    gene_symbol = as.character(genes[[symbol_col[[1]]]])
  )
}

row_z <- function(x) {
  means <- rowMeans(x)
  sds <- apply(x, 1, sd)
  sds[!is.finite(sds) | sds < 1e-8] <- 1
  sweep(sweep(x, 1, means, "-"), 1, sds, "/")
}

safe_cor <- function(x, template) {
  result <- suppressWarnings(cor(x, template, method = "pearson"))
  ifelse(is.finite(result), result, 0)
}

safe_slope <- function(x, template) {
  if (!all(is.finite(x)) || sd(x) < 1e-8) return(0)
  result <- unname(coef(lm(x ~ template))[[2]])
  ifelse(is.finite(result), result, 0)
}

mean_matrix <- function(expression_matrix, groups) {
  do.call(cbind, map(groups, ~rowMeans(expression_matrix[, .x, drop = FALSE])))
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

message("Reading counts and calculating TMM-normalized log2(CPM + 0.5)...")
counts_tbl <- map(counts_paths, read_counts) %>%
  reduce(full_join, by = "gene_id") %>%
  mutate(across(-gene_id, ~replace_na(.x, 0)))
counts <- as.matrix(counts_tbl[, -1])
rownames(counts) <- counts_tbl$gene_id
storage.mode(counts) <- "numeric"

meta <- parse_sample(colnames(counts)) %>%
  left_join(map_dfr(dge_paths, read_dge_samples), by = "sample") %>%
  group_by(stage_hpf) %>%
  mutate(replicate = dense_rank(embryo_batch)) %>%
  ungroup()
meta$tmm_norm_factor[is.na(meta$tmm_norm_factor)] <- 1
counts <- counts[, meta$sample, drop = FALSE]

effective_library_size <- colSums(counts) * meta$tmm_norm_factor
cpm <- sweep(counts, 2, effective_library_size / 1e6, "/")
log_expr <- log2(cpm + 0.5)

annotation <- map_dfr(dge_paths, read_dge_genes) %>%
  mutate(gene_symbol = na_if(gene_symbol, "")) %>%
  group_by(gene_id) %>%
  summarise(
    gene_symbol = first(na.omit(gene_symbol), default = NA_character_),
    .groups = "drop"
  )
manual_symbols <- tribble(
  ~gene_id, ~manual_symbol,
  "ENSDARG00000053569", "sox3",
  "ENSDARG00000036186", "mbpa",
  "ENSDARG00000054879", "six3b",
  "ENSDARG00000029263", "hoxb3a",
  "ENSDARG00000095675", "ccdc141",
  "ENSDARG00000021195", "st8sia6"
)
lookup <- tibble(gene_id = rownames(counts)) %>%
  left_join(annotation, by = "gene_id") %>%
  left_join(manual_symbols, by = "gene_id") %>%
  mutate(gene_symbol = coalesce(manual_symbol, gene_symbol))

eligible <- rowSums(counts) >= 50 & !is.na(lookup$gene_symbol)
eligible_ids <- lookup$gene_id[eligible]

# Stage profiles and scores: each biological replicate is scored independently
# against a monotonic early-to-late template.
stage_groups <- crossing(stage_hpf = c(22, 48, 72), replicate = 1:2) %>%
  arrange(stage_hpf, replicate) %>%
  mutate(
    label = paste0(stage_hpf, "-", replicate),
    idx = map2(stage_hpf, replicate, ~which(meta$stage_hpf == .x & meta$replicate == .y))
  )
stage_profile <- mean_matrix(log_expr, stage_groups$idx)
colnames(stage_profile) <- stage_groups$label
stage_template <- c(-1, 0, 1)
stage_scores <- map_dfc(1:2, function(rp) {
  cols <- which(stage_groups$replicate == rp)
  tibble(!!paste0("score_rep", rp) := apply(
    stage_profile[, cols, drop = FALSE], 1, safe_slope, template = stage_template
  ))
})

# AP profiles and scores: section profiles are standardized within each
# stage/replicate before scoring, preventing stage abundance from dominating.
ap_group_profiles <- crossing(stage_hpf = c(22, 48, 72), replicate = 1:2) %>%
  arrange(stage_hpf, replicate) %>%
  mutate(profile = map2(stage_hpf, replicate, function(st, rp) {
    groups <- map(1:8, ~which(
      meta$stage_hpf == st & meta$replicate == rp & meta$section == .x
    ))
    mean_matrix(log_expr, groups)
  }))
ap_profile <- Reduce("+", map(ap_group_profiles$profile, row_z)) /
  nrow(ap_group_profiles)
colnames(ap_profile) <- paste0("S", 1:8)
ap_template <- scale(1:8)[, 1]
ap_scores <- map_dfc(1:2, function(rp) {
  profiles <- ap_group_profiles$profile[ap_group_profiles$replicate == rp]
  stage_scores_for_rep <- do.call(cbind, map(
    profiles, ~apply(.x, 1, safe_slope, template = ap_template)
  ))
  tibble(!!paste0("score_rep", rp) := rowMeans(stage_scores_for_rep))
})

# LR profiles and scores: every stage is assessed independently. With columns
# ordered as L2, L1, R1, R2, this template defines the effect as right - left,
# so positive scores are right-high and negative scores are left-high.
region_order <- c("L2", "L1", "R1", "R2")
lr_group_profiles <- crossing(stage_hpf = c(22, 48, 72), replicate = 1:2) %>%
  arrange(stage_hpf, replicate) %>%
  mutate(profile = map2(stage_hpf, replicate, function(st, rp) {
    groups <- map(region_order, ~which(
      meta$stage_hpf == st & meta$replicate == rp & meta$region == .x
    ))
    mean_matrix(log_expr, groups)
  }))
lr_template <- c(-1, -1, 1, 1)
lr_stage_score_list <- map(c(22, 48, 72), function(st) {
  profiles <- lr_group_profiles %>% filter(stage_hpf == st) %>% pull(profile)
  tibble(
    gene_id = rownames(log_expr),
    stage_hpf = st,
    score_rep1 = apply(profiles[[1]], 1, safe_slope, template = lr_template),
    score_rep2 = apply(profiles[[2]], 1, safe_slope, template = lr_template)
  ) %>%
    mutate(
      sign_consistent = score_rep1 * score_rep2 > 0,
      consensus_strength = if_else(
        sign_consistent,
        pmin(abs(score_rep1), abs(score_rep2)),
        0
      )
    )
})
lr_stage_scores <- bind_rows(lr_stage_score_list)
lr_scores <- lr_stage_scores %>%
  group_by(gene_id) %>%
  arrange(desc(consensus_strength), desc(abs((score_rep1 + score_rep2) / 2)), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

lr_display_profile <- map(c(22, 48, 72), function(st) {
  profiles <- lr_group_profiles %>% filter(stage_hpf == st) %>% pull(profile)
  (row_z(profiles[[1]]) + row_z(profiles[[2]])) / 2
}) %>%
  do.call(cbind, .)
colnames(lr_display_profile) <- unlist(map(
  c(22, 48, 72), ~paste0(.x, "_", region_order)
))

write_csv(
  as_tibble(stage_profile, rownames = "gene_id"),
  file.path(table_dir, "stage_profiles_all_genes.csv")
)
write_csv(
  as_tibble(ap_profile, rownames = "gene_id"),
  file.path(table_dir, "AP_profiles_all_genes.csv")
)
write_csv(
  as_tibble(lr_display_profile, rownames = "gene_id"),
  file.path(table_dir, "LR_profiles_all_genes.csv")
)

build_axis_table <- function(axis_name, scores, display_profile, negative_label, positive_label) {
  if (!"gene_id" %in% names(scores)) scores$gene_id <- rownames(log_expr)
  scores %>%
    left_join(lookup, by = "gene_id") %>%
    mutate(
      mean_score = (score_rep1 + score_rep2) / 2,
      sign_consistent = score_rep1 * score_rep2 > 0,
      consensus_strength = if_else(
        sign_consistent,
        pmin(abs(score_rep1), abs(score_rep2)),
        0
      ),
      direction = if_else(mean_score >= 0, positive_label, negative_label),
      axis = axis_name,
      total_raw_count = rowSums(counts)[match(gene_id, rownames(counts))],
      profile_variance = apply(
        display_profile[match(gene_id, rownames(display_profile)), , drop = FALSE],
        1, var
      )
    ) %>%
    filter(gene_id %in% eligible_ids, profile_variance > 1e-8) %>%
    group_by(direction) %>%
    arrange(desc(consensus_strength), desc(abs(mean_score)), .by_group = TRUE) %>%
    mutate(rank_within_direction = row_number()) %>%
    ungroup()
}

stage_table <- build_axis_table(
  "Developmental stage", stage_scores, stage_profile,
  "Early-high", "Late-high"
)
ap_table <- build_axis_table(
  "Anterior-posterior", ap_scores, ap_profile,
  "Anterior-high", "Posterior-high"
)
lr_table <- build_axis_table(
  "Left-right", lr_scores, lr_display_profile,
  "Left-high", "Right-high"
)

all_rankings <- bind_rows(stage_table, ap_table, lr_table)
write_csv(all_rankings, file.path(table_dir, "all_gene_axis_pattern_rankings.csv"))
write_csv(lr_stage_scores, file.path(table_dir, "all_gene_LR_scores_by_stage.csv"))

direction_colours <- c(
  "Early-high" = "#2166AC", "Late-high" = "#B2182B",
  "Anterior-high" = "#1B7837", "Posterior-high" = "#762A83",
  "Right-high" = "#2166AC", "Left-high" = "#B2182B"
)

select_heatmap_genes <- function(axis_table, candidate_symbols, n_per_direction = 45) {
  axis_table %>%
    filter(sign_consistent) %>%
    group_by(direction) %>%
    slice_min(rank_within_direction, n = n_per_direction, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(direction, mean_score) %>%
    mutate(row_index = row_number())
}

make_labeled_heatmap <- function(axis_table, profile, title, x_labels) {
  selected <- select_heatmap_genes(axis_table, character()) %>%
    mutate(
      display_label = gene_symbol,
      display_label = if_else(
        duplicated(gene_symbol) | duplicated(gene_symbol, fromLast = TRUE),
        paste0(gene_symbol, " | ", gene_id),
        display_label
      )
    )
  z <- row_z(profile[selected$gene_id, , drop = FALSE])
  position_levels <- colnames(z)
  heat_df <- as_tibble(z, rownames = "gene_id") %>%
    pivot_longer(-gene_id, names_to = "position", values_to = "z") %>%
    left_join(
      selected %>% select(gene_id, row_index, direction, display_label),
      by = "gene_id"
    ) %>%
    mutate(position = factor(position, levels = .env$position_levels))
  boundary <- selected %>% count(direction) %>% slice(1) %>% pull(n) + 0.5

  ggplot(heat_df, aes(position, row_index, fill = z)) +
    geom_tile(width = 0.98, height = 1) +
    geom_hline(yintercept = boundary, colour = "white", linewidth = 0.65) +
    scale_fill_gradientn(
      colours = c(
        "#4F6F8F", "#7899B5", "#AFC5D3", "#D8E1DF",
        "#F3E7B3", "#E9C394", "#D99A78", "#C87467", "#A94F55"
      ),
      values = scales::rescale(c(-2.5, -1.8, -1.1, -0.45, 0, 0.45, 1.1, 1.8, 2.5)),
      limits = c(-2.5, 2.5), oob = scales::squish,
      name = "Row z-score"
    ) +
    scale_x_discrete(labels = x_labels, drop = FALSE, expand = expansion(add = 0)) +
    scale_y_reverse(
      breaks = selected$row_index,
      labels = selected$display_label,
      position = "right",
      expand = c(0, 0)
    ) +
    coord_cartesian(clip = "off") +
    labs(
      x = NULL, y = NULL,
      title = title,
      subtitle = "Top 45 reproducible genes in each direction"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6.2),
      axis.text.y = element_text(size = 4.7, face = "italic", lineheight = 0.86),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.key.width = unit(11, "mm"),
      legend.key.height = unit(2.2, "mm"),
      plot.title = element_text(size = 9.2, face = "bold"),
      plot.subtitle = element_text(size = 6.7, colour = "#555555"),
      plot.margin = margin(5, 4, 5, 4)
    )
}

make_scatter <- function(axis_table, candidate_symbols, title, negative_label, positive_label, label_seed) {
  candidates <- axis_table %>% filter(gene_symbol %in% candidate_symbols)
  score_limit <- max(
    quantile(abs(c(axis_table$score_rep1, axis_table$score_rep2)), 0.995, na.rm = TRUE),
    abs(c(candidates$score_rep1, candidates$score_rep2)),
    na.rm = TRUE
  ) * 1.06
  ggplot(axis_table, aes(score_rep1, score_rep2)) +
    geom_hline(yintercept = 0, colour = "#B5B5B5", linewidth = 0.32) +
    geom_vline(xintercept = 0, colour = "#B5B5B5", linewidth = 0.32) +
    geom_abline(slope = 1, intercept = 0, colour = "#777777", linetype = 2, linewidth = 0.38) +
    geom_point(colour = "#B8B8B8", alpha = 0.33, size = 0.65) +
    geom_point(
      data = candidates,
      aes(colour = direction), size = 0.65, alpha = 1
    ) +
    geom_text_repel(
      data = candidates,
      aes(label = gene_symbol, colour = direction),
      seed = label_seed, size = 2.35, fontface = "italic", box.padding = 0.60,
      point.padding = 0.35, force = 1.8, max.time = 2,
      min.segment.length = 0, show.legend = FALSE, max.overlaps = Inf
    ) +
    scale_colour_manual(values = direction_colours, drop = FALSE) +
    coord_fixed(
      xlim = c(-score_limit, score_limit),
      ylim = c(-score_limit, score_limit)
    ) +
    labs(
      x = "Pattern score, replicate 1",
      y = "Pattern score, replicate 2",
      title = title,
      subtitle = paste0(negative_label, "  ←  0  →  ", positive_label)
    ) +
    theme(
      legend.position = "none",
      panel.border = element_rect(fill = NA, colour = "#303030", linewidth = 0.35),
      axis.line = element_blank()
    )
}

stage_heat_labeled <- make_labeled_heatmap(
  stage_table, stage_profile,
  "A  Developmental-stage pattern ranking",
  stage_groups$label
)
ap_heat_labeled <- make_labeled_heatmap(
  ap_table, ap_profile,
  "C  Anterior-posterior pattern ranking",
  paste0("S", 1:8)
)
lr_heat_labeled <- make_labeled_heatmap(
  lr_table, lr_display_profile,
  "E  Left-right pattern ranking",
  str_replace(colnames(lr_display_profile), "_", "\n")
)

labeled_heatmap_triptych <-
  (stage_heat_labeled | ap_heat_labeled | lr_heat_labeled) +
  plot_layout(widths = c(1.00, 1.08, 1.20), guides = "collect") +
  plot_annotation(
    title = "Reproducible developmental, anterior-posterior and left-right expression patterns",
    subtitle = paste(
      "Genes were ranked independently in two biological replicates.",
      "All Top 45 genes per direction are labelled beside each heatmap."
    ),
    theme = theme(
      plot.title = element_text(size = 11, face = "bold"),
      plot.subtitle = element_text(size = 7.5, colour = "#4B4B4B")
    )
  ) &
  theme(legend.position = "bottom")

save_panel(
  labeled_heatmap_triptych,
  file.path(figure_dir, "FigS5D"),
  width_mm = 330, height_mm = 210
)

# Labels follow the markers in the final manuscript. The displayed effect values and
# Pearson correlations use the full replicate-specific ranking data for each axis.
shown_genes <- list(
  stage = c("lin28a", "gfap", "sox3", "grin1b", "mbpa", "slc6a1b"),
  AP = c("rx1", "six3b", "foxg1b", "phox2a", "hoxb3a", "pax2a"),
  LR = c("rbfox1l", "slc8a1a", "lft1", "elavl2", "slc7a3b", "lmx1bb", "shha")
)
axes <- list(stage = stage_table, AP = ap_table, LR = lr_table)
axis_names <- c(stage = "Temporal", AP = "AP", LR = "LR")
negative <- c(stage = "Early-high", AP = "Anterior-high", LR = "Left-high")
positive <- c(stage = "Late-high", AP = "Posterior-high", LR = "Right-high")
direction_colours[] <- c("#34875A", "#BF448C", "#34875A", "#BF448C", "#BF448C", "#34875A")
# Fix the three panel-specific ggrepel layouts independently of rendering order.
label_seeds <- c(stage = 497727352L, AP = 440595033L, LR = 126536990L)
plots <- imap(axes, function(dat, axis) {
  r <- cor(dat$score_rep1, dat$score_rep2, use = "complete.obs")
  make_scatter(dat, shown_genes[[axis]], "", negative[[axis]], positive[[axis]], label_seeds[[axis]]) +
    annotate("text", x = Inf, y = -Inf, label = sprintf("Pearson r = %.2f", r),
             hjust = 1.1, vjust = -0.4, size = 2.5) +
    labs(x = paste0(axis_names[[axis]], " effect (rep. 1)"),
         y = paste0(axis_names[[axis]], " effect (rep. 2)"))
})
write_csv(imap_dfr(axes, function(dat, axis) tibble(
  axis = axis, n = nrow(dat), pearson_r = cor(dat$score_rep1, dat$score_rep2)
)), file.path(table_dir, "Fig2E_replicate_correlations.csv"))
labels <- imap_dfr(axes, function(dat, axis_id) filter(dat, gene_symbol %in% shown_genes[[axis_id]]))
stopifnot(nrow(labels) == 19L)
write_csv(labels, file.path(table_dir, "Fig2E_plotted_labels.csv"))
save_panel(wrap_plots(plots, nrow = 1), file.path(figure_dir, "Fig2E"), 183, 68)
# Expose the same ordered rows and standardized values used by the labeled S5D heatmap.
profiles <- list(stage = stage_profile, AP = ap_profile, LR = lr_display_profile)
heatmap_values <- imap_dfr(axes, function(dat, axis_id) {
  genes <- select_heatmap_genes(dat, character())
  Z <- row_z(profiles[[axis_id]][genes$gene_id, , drop = FALSE])
  as_tibble(Z, rownames = "gene_id") %>% pivot_longer(-gene_id, names_to = "column_label", values_to = "row_z_score") %>%
    left_join(genes %>% select(gene_id, gene_symbol, axis, plot_row = row_index), by = "gene_id") %>%
    mutate(plot_column = match(column_label, colnames(Z)))
})
write_csv(heatmap_values, file.path(table_dir, "FigS5D_displayed_row_z.csv"))

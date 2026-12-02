# Three-axis projection of genes with concordant scores across replicates.


script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "common.R"))
table_dir <- source_table_dir("Fig2D")

suppressPackageStartupMessages({
  library(tidyverse)
})

set.seed(20260811)

input_path <- file.path(root_dir, "tables", "Fig2E_S5D", "all_gene_axis_pattern_rankings.csv")

rankings <- read_csv(
  input_path,
  col_types = cols(
    gene_id = col_character(), gene_symbol = col_character(),
    axis = col_character(), direction = col_character(),
    mean_score = col_double(), sign_consistent = col_logical(),
    rank_within_direction = col_integer(), .default = col_guess()
  ),
  show_col_types = FALSE
)

axis_short_map <- c(
  "Developmental stage" = "Temporal",
  "Anterior-posterior" = "AP",
  "Left-right" = "LR"
)

robust_standardize <- function(x, lower = 0.01, upper = 0.99, clamp = 3) {
  bounds <- quantile(x, c(lower, upper), na.rm = TRUE)
  winsorized <- pmin(pmax(x, bounds[[1]]), bounds[[2]])
  z <- as.numeric(scale(winsorized))
  pmin(pmax(z, -clamp), clamp)
}

gene_space <- rankings %>%
  mutate(axis_short = unname(axis_short_map[axis])) %>%
  select(gene_id, gene_symbol, axis_short, mean_score, sign_consistent) %>%
  pivot_wider(names_from = axis_short, values_from = c(mean_score, sign_consistent)) %>%
  filter(sign_consistent_Temporal, sign_consistent_AP, sign_consistent_LR) %>%
  mutate(
    temporal_z = robust_standardize(mean_score_Temporal),
    ap_z = robust_standardize(mean_score_AP),
    lr_z = robust_standardize(mean_score_LR)
  )

top_program_membership <- rankings %>%
  mutate(axis_short = unname(axis_short_map[axis])) %>%
  filter(sign_consistent, rank_within_direction <= 45) %>%
  select(gene_id, axis_short, direction, rank_within_direction) %>%
  left_join(
    gene_space %>% select(gene_id, temporal_z, ap_z, lr_z),
    by = "gene_id"
  ) %>%
  filter(!is.na(temporal_z)) %>%
  mutate(
    axis_strength = case_when(
      axis_short == "Temporal" ~ abs(temporal_z),
      axis_short == "AP" ~ abs(ap_z),
      axis_short == "LR" ~ abs(lr_z)
    )
  ) %>%
  group_by(gene_id) %>%
  arrange(desc(axis_strength), rank_within_direction, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(
    gene_id, program_axis = paste(axis_short, "program"),
    program_direction = direction
  )

gene_space <- gene_space %>%
  left_join(top_program_membership, by = "gene_id") %>%
  mutate(is_program_gene = !is.na(program_axis)) %>%
  filter(if_all(c(ap_z, lr_z, temporal_z), is.finite))

write_csv(gene_space, file.path(table_dir, "Fig2D_displayed_3D_coordinates.csv"))
coords <- gene_space %>% select(ap_z, lr_z, temporal_z) %>% as.matrix()

# Draw the complete cloud in a reproducible random order so no temporal class
# systematically overpaints another class.
draw_order <- sample(seq_len(nrow(gene_space)))
gene_space_draw <- gene_space[draw_order, ]

# Reference-style static 3D scatter: top axis programs are shown as small
# coloured points, while all other reproducible genes form a light-grey cloud.
direction_colours <- c(
  "Early-high" = "#4F78A3",
  "Late-high" = "#C7655F",
  "Anterior-high" = "#5E9270",
  "Posterior-high" = "#8B6A9F",
  "Left-high" = "#D19A4A",
  "Right-high" = "#63A0AD"
)

draw_reference_style <- function(
  theta = 42, phi = 20, panel_title = NULL, show_legend = TRUE
) {
  lim <- 3
  floor_axis <- seq(-lim, lim, length.out = 7)
  pmat <- persp(
    x = floor_axis, y = floor_axis,
    z = matrix(-lim, nrow = length(floor_axis), ncol = length(floor_axis)),
    zlim = c(-lim, lim),
    theta = theta, phi = phi, d = 4.6, expand = 0.76,
    col = "#FBFBFA", border = "#D8D8D5", shade = NA,
    box = TRUE, axes = TRUE, ticktype = "simple", nticks = 3,
    xlab = "AP effect", ylab = "LR effect", zlab = "Temporal effect",
    cex.axis = 0.52, cex.lab = 0.64
  )

  background <- gene_space_draw %>% filter(!is_program_gene)
  background_projected <- trans3d(
    background$ap_z, background$lr_z, background$temporal_z, pmat
  )
  points(
    background_projected$x, background_projected$y,
    pch = 16, cex = 0.25, col = adjustcolor("#B8B8B8", alpha.f = 0.16)
  )

  programs <- gene_space_draw %>% filter(is_program_gene)
  program_projected <- trans3d(
    programs$ap_z, programs$lr_z, programs$temporal_z, pmat
  )
  points(
    program_projected$x, program_projected$y,
    pch = 16, cex = 0.39,
    col = adjustcolor(unname(direction_colours[programs$program_direction]), alpha.f = 0.88)
  )

  if (!is.null(panel_title)) {
    title(main = panel_title, adj = 0.03, line = 0.25, cex.main = 0.88)
  }
  if (show_legend) {
    legend(
      "top",
      legend = names(direction_colours),
      col = unname(direction_colours), pch = 16, pt.cex = 0.72,
      ncol = 3, bty = "o", box.col = "#555555",
      bg = adjustcolor("white", alpha.f = 0.92),
      cex = 0.56, inset = c(0, -0.08), xpd = NA
    )
  }
  invisible(pmat)
}

svglite::svglite(file.path(figure_dir, "Fig2D.svg"), width = 3.55, height = 3.30)
par(mar = c(2.0, 1.6, 3.5, 0.9), mgp = c(1.1, 0.30, 0), family = "Helvetica", xpd = NA)
draw_reference_style(theta = 58, phi = 22)
dev.off()

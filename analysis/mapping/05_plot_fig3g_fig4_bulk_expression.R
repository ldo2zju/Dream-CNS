root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
output_dir <- Sys.getenv("DREAM_PANEL_RESULTS")
bulk_dir <- file.path(model_dir, "bulk_evidence")
support_file <- file.path(output_dir, "source_data/fig4_BC/04_state_marker_original_bulk_support_gene_id.csv")
usage_file <- file.path(output_dir, "source_data/bulk", "display_gene_identity_and_feature_usage.csv")
manifest_file <- file.path(model_dir, "inputs/bulk_sample_manifest.csv")
four_genes <- c("s100z", "or115-1", "fabp10b", "or115-7")
heat_colours <- c("#2166AC", "#67A9CF", "#FFFFBF", "#EF8A62", "#B2182B")
LR_colours <- c("Left-high" = "#527F9C", "Right-high" = "#B86F74")
preview_dpi <- 350

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(ggrepel); library(patchwork); library(scales)
})
for (p in c("fig3", "fig4", "previews", "source_data/fig3_G", "source_data/fig4_bulk", "notes")) {
  dir.create(file.path(output_dir, p), recursive = TRUE, showWarnings = FALSE)
}
stopifnot(all(file.exists(c(support_file, usage_file, manifest_file,
                             file.path(bulk_dir, c("01_TMM_CPM_by_gene_id.rds", "02_bulk_LR_effects_gene_id.csv.gz",
                                                  "04_G_gene_stage_replicate_means.csv"))))))
usage <- read_csv(usage_file, show_col_types = FALSE)
manifest <- read_csv(manifest_file, show_col_types = FALSE)
CPM <- readRDS(file.path(bulk_dir, "01_TMM_CPM_by_gene_id.rds"))
export_manifest <- list()
save_panel <- function(p, name, folder, w, h) {
  svg_file <- file.path(output_dir, folder, paste0(name, ".svg"))
  svglite::svglite(svg_file, width = w/25.4, height = h/25.4, bg = "white", system_fonts = list(sans = "Arial"))
  print(p); grDevices::dev.off()
  ragg::agg_png(file.path(output_dir, "previews", paste0(name, ".png")),
                width = w, height = h, units = "mm", res = preview_dpi, background = "white")
  print(p); grDevices::dev.off()
  export_manifest[[name]] <<- tibble(panel = name, file = svg_file, width_mm = w, height_mm = h)
}

# ---- Fig3 G: unchanged biological gene selection, corrected gene-ID counts. ----
phase_key <- tibble(gene_symbol = c("sox3", "sox2", "pcna", "mki67", "ascl1a", "tubb5", "gad1b", "gad2", "slc17a6a", "slc17a6b"),
                phase = c(rep("Progenitor /\ncycling", 4), "Early\nneurogenic", "Neuronal\ndifferentiation",
                          rep("GABA\nmaturation", 2), rep("Glutamate\nmaturation", 2)))
g <- read_csv(file.path(bulk_dir, "04_G_gene_stage_replicate_means.csv"), show_col_types = FALSE) %>%
  left_join(phase_key, by = "gene_symbol") %>%
  left_join(usage %>% select(gene_id, eligible_for_G_feature_unused_star), by = "gene_id") %>%
  mutate(gene = factor(gene_symbol, levels = rev(phase_key$gene_symbol)),
         phase = factor(phase, levels = unique(phase_key$phase)),
         stage = factor(paste0(stage_hpf, " hpf"), levels = paste0(c(22, 48, 72), " hpf")),
         replicate = factor(paste0("R", replicate_id), levels = c("R1", "R2")))
stopifnot(nrow(g) == 60L, !anyNA(g$phase), !anyNA(g$eligible_for_G_feature_unused_star),
          all(is.finite(g$gene_z)), max(abs(g$gene_z)) <= 2.2)
star_genes <- unique(g$gene_symbol[g$eligible_for_G_feature_unused_star])
p_g <- ggplot(g, aes(replicate, gene, fill = gene_z)) +
  geom_tile(colour = "white", linewidth = .16) +
  facet_grid(phase ~ stage, scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(z) ifelse(z %in% star_genes, paste0(z, " *"), z), expand = c(0, 0)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_fill_gradient2(low = "#507E9B", mid = "#F4F3EE", high = "#B96D69", midpoint = 0,
                        limits = c(-2.2, 2.2), breaks = c(-2, 0, 2), name = "Gene z-score") +
  labs(x = NULL, y = NULL, tag = "G") + theme_minimal(base_size = 5.2, base_family = "Arial") +
  theme(panel.grid = element_blank(), axis.text.x = element_text(size = 5, colour = "#30383E"),
        axis.text.y = element_text(size = 5, face = "italic", colour = "#30383E"),
        strip.text.x = element_text(size = 5.1, face = "bold"),
        strip.text.y = element_text(angle = 0, size = 5, hjust = 0),
        panel.spacing.x = grid::unit(.8, "mm"), panel.spacing.y = grid::unit(.7, "mm"),
        legend.position = "bottom", legend.title = element_text(size = 5), legend.text = element_text(size = 5),
        plot.tag = element_text(size = 7.2, face = "bold"), plot.margin = margin(2, 1.5, 2, 2)) +
  guides(fill = guide_colourbar(display = "rectangles", title.position = "top", title.hjust = .5,
                                 barwidth = grid::unit(26, "mm"), barheight = grid::unit(2, "mm")))
save_panel(p_g, "Fig3_G_bulk_gene_heatmap", "fig3", 49, 68)
write_csv(g, file.path(output_dir, "source_data/fig3_G/G_gene_z_scores_and_feature_usage.csv"))

# ---- Fig4 D: newly supported olfactory markers in the original-bulk landscape. ----
support <- read_csv(support_file, show_col_types = FALSE) %>%
  filter(stage_hpf == 72, section == 1, pair == "Inner", raj2020_assigned_cell_type == "olfactory bulb") %>%
  distinct(gene_id, gene_symbol)
stopifnot(nrow(support) > 0L, !anyDuplicated(support$gene_id))
bulk_lr <- read_csv(file.path(bulk_dir, "02_bulk_LR_effects_gene_id.csv.gz"), show_col_types = FALSE)
ma <- bulk_lr %>% filter(stage_hpf == 72, section == 1, pair == "Inner") %>%
  mutate(A = log2(mean_cpm + 1), M = log2fc_R_minus_L,
         candidate = gene_id %in% support$gene_id, imaged = gene_symbol %in% four_genes,
         plotted = mean_cpm >= 1, side = if_else(M >= 0, "Right-high", "Left-high"))
stopifnot(!anyDuplicated(ma$gene_id), all(is.finite(ma$A)), all(is.finite(ma$M)),
          sum(ma$candidate) == nrow(support), all(ma$plotted[ma$candidate]),
          all(four_genes %in% ma$gene_symbol[ma$candidate]))
pd <- filter(ma, plotted)
yrange <- ceiling(max(abs(pd$M)))
p_ma <- ggplot(pd, aes(A, M)) +
  geom_hline(yintercept = 0, linewidth = .35, colour = "#7A858D") +
  geom_point(data = filter(pd, !candidate), size = .65, alpha = .30, colour = "#AEB8BF") +
  geom_point(data = filter(pd, candidate), aes(colour = side), size = 2.1) +
  geom_point(data = filter(pd, imaged), shape = 21, fill = NA, colour = "#C49A3A", stroke = .6, size = 3.1) +
  geom_text_repel(data = filter(pd, candidate), aes(label = gene_symbol),
                   fontface = "italic", family = "Arial", size = 2.5, colour = "#6F3333", seed = 23,
                   box.padding = .6, point.padding = .6, force = 4, max.overlaps = Inf,
                   min.segment.length = 0, segment.color = "#9A7774", segment.size = .3,
                   max.iter = 20000, max.time = 10, nudge_y = 1.25, bg.color = "white", bg.r = .1) +
  scale_colour_manual(values = LR_colours, guide = "none") +
  scale_y_continuous(limits = c(-yrange, yrange), expand = expansion(mult = .03)) +
  scale_x_continuous(expand = expansion(mult = c(.04, .07))) +
  labs(tag = "D", title = "Olfactory markers in the bulk LR landscape",
       subtitle = paste0("72 hpf | S1 inner | ", nrow(support), " supported markers"),
       x = "Mean expression: log2(mean TMM-CPM + 1)",
       y = "LR expression effect: log2[(R1 + 0.5)/(L1 + 0.5)]") +
  theme_classic(base_size = 7.2, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = .3, colour = "#39434A"),
        axis.ticks = element_line(linewidth = .3), axis.text = element_text(colour = "#39434A"),
        axis.title = element_text(size = 6.6), plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 6.3, colour = "#63717A"),
        plot.tag = element_text(size = 8, face = "bold"), plot.margin = margin(5, 6, 5, 5))
save_panel(p_ma, "Fig4_D_olfactory_marker_MA", "fig4", 110, 98)
write_csv(ma, file.path(output_dir, "source_data/fig4_bulk/D_MA_all_gene_values.csv"))
write_csv(filter(pd, candidate), file.path(output_dir, "source_data/fig4_bulk/D_MA_supported_markers.csv"))

# ---- Four individual spatial heatmaps, matching the user's gene-header format. ----
gene_key <- usage %>% filter(gene_symbol %in% four_genes) %>% select(gene_symbol, gene_id)
stopifnot(nrow(gene_key) == 4L, !anyDuplicated(gene_key$gene_symbol), all(gene_key$gene_id %in% rownames(CPM)))
expression <- as_tibble(CPM[gene_key$gene_id, manifest$sample, drop = FALSE], rownames = "gene_id") %>%
  pivot_longer(-gene_id, names_to = "sample", values_to = "cpm") %>%
  left_join(gene_key, by = "gene_id") %>% left_join(manifest, by = "sample")
tiles <- expression %>% group_by(gene_id, gene_symbol, stage_hpf, section, region) %>%
  summarise(n_replicates = n_distinct(replicate_id), mean_cpm = mean(cpm), .groups = "drop") %>%
  mutate(expression = log2(mean_cpm + 1),
         stage = factor(paste0(stage_hpf, " hpf"), levels = paste0(c(22, 48, 72), " hpf")),
         section_label = factor(paste0("S", section), levels = paste0("S", 8:1)),
         region = factor(region, levels = c("L2", "L1", "R1", "R2")))
stopifnot(nrow(tiles) == 384L, all(tiles$n_replicates == 2L), all(is.finite(tiles$expression)))
file_names <- c(s100z = "Fig4_E_s100z_spatial_expression", `or115-1` = "Fig4_G_or115-1_spatial_expression",
                 fabp10b = "Fig4_I_fabp10b_spatial_expression", `or115-7` = "Fig4_K_or115-7_spatial_expression")
for (symbol in four_genes) {
  dd <- filter(tiles, gene_symbol == symbol)
  upper <- ceiling(max(dd$expression))
  header <- ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "white", colour = "#302C2A", linewidth = .4) +
    annotate("text", x = .5, y = .5, label = symbol, fontface = "italic", family = "Arial", size = 4) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  heat <- ggplot(dd, aes(region, section_label, fill = expression)) +
    geom_tile(width = .94, height = .94, colour = "white", linewidth = .25) +
    facet_grid(. ~ stage) + coord_fixed() +
    scale_fill_gradientn(colours = heat_colours, limits = c(0, upper), breaks = breaks_pretty(n = 4),
                           name = "log2\n(TMM-CPM + 1)") +
    scale_x_discrete(expand = expansion(add = .03)) + scale_y_discrete(expand = expansion(add = .03)) +
    labs(x = NULL, y = "AP section") +
    guides(fill = guide_colourbar(display = "rectangles", barheight = grid::unit(24, "mm"), barwidth = grid::unit(3, "mm"))) +
    theme_void(base_size = 8, base_family = "Arial") +
    theme(axis.text.x = element_text(size = 7, colour = "black", margin = margin(t = 3)),
          axis.text.y = element_text(size = 7, colour = "black", margin = margin(r = 3)),
          axis.title.y = element_text(size = 8, angle = 90, margin = margin(r = 4)),
          strip.text = element_text(size = 10, margin = margin(b = 4)),
          panel.spacing.x = grid::unit(3.5, "mm"), legend.position = "right",
          legend.title = element_text(size = 6), legend.text = element_text(size = 6),
          legend.margin = margin(0, 0, 0, 0), plot.margin = margin(3, 0, 0, 0))
  save_panel(header / heat + plot_layout(heights = c(.12, 1)), file_names[[symbol]], "fig4", 110, 78)
}
write_csv(expression, file.path(output_dir, "source_data/fig4_bulk/four_genes_per_replicate_CPM.csv"))
write_csv(tiles, file.path(output_dir, "source_data/fig4_bulk/four_gene_spatial_heatmap_values.csv"))

# Explicit reconciliation: the S1 inner tiles recover the same CPM and M as MA.
tile_check <- tiles %>% filter(stage_hpf == 72, section == 1, region %in% c("L1", "R1")) %>%
  select(gene_id, gene_symbol, region, mean_cpm) %>% pivot_wider(names_from = region, values_from = mean_cpm) %>%
  mutate(M_from_tiles = log2(R1 + .5) - log2(L1 + .5)) %>%
  left_join(select(ma, gene_id, M, mean_left_cpm, mean_right_cpm), by = "gene_id") %>%
  mutate(effect_difference = M_from_tiles - M, left_difference = L1 - mean_left_cpm,
         right_difference = R1 - mean_right_cpm)
stopifnot(max(abs(tile_check$effect_difference)) < 1e-12,
          max(abs(tile_check$left_difference)) < 1e-10, max(abs(tile_check$right_difference)) < 1e-10)
write_csv(tile_check, file.path(output_dir, "source_data/fig4_bulk/MA_heatmap_reconciliation.csv"))
write_csv(bind_rows(export_manifest), file.path(output_dir, "source_data/bulk_panel_export_manifest.csv"))
writeLines(c(
  "Fig3 G: each tile is the mean global-TMM logCPM of 32 spatial compartments for one biological replicate, standardized within gene over six replicate-stage means.",
  paste("G starred genes:", paste(star_genes, collapse = ", ")),
  "* = not selected as a fitting feature by either revised MuSiC or mapping. These genes can still contribute to normalization totals; they are not independent samples.",
  "Fig4 D: mean expression versus R-L log ratio at 72 hpf S1 Inner; background includes meanCPM>=1. All newly supported olfactory markers are labelled.",
  "Gold rings identify the four imaged follow-up genes; no p-value or significance colouring is implied.",
  "Bulk direction was used during candidate selection; MA is descriptive original-bulk support, not independent validation.",
  "Fig4 E/G/I/K: arithmetic mean of the two biological replicate CPM values, then log2(CPM+1).",
  "Each spatial gene shares a colour scale across three stages; scales differ between genes. S1 top, L2/L1/R1/R2 columns.",
  "HCR image panels and conceptual schematic are untouched. No combined figure page is exported.",
  capture.output(sessionInfo())), file.path(output_dir, "notes/bulk_panel_legends_and_QA.txt"))
message("Saved six individual bulk panels: Fig3 G, Fig4 D and four spatial gene heatmaps.")

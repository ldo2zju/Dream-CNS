root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
publication_dir <- Sys.getenv("DREAM_PANEL_RESULTS")
figure_dir <- file.path(publication_dir, "fig3")
preview_dir <- file.path(publication_dir, "previews")
source_dir <- file.path(publication_dir, "source_data/fig3")
notes_dir <- file.path(publication_dir, "notes")
music_file <- file.path(model_dir, "music/music_deconvolution_all_samples_long.csv")
broad_file <- file.path(model_dir, "annotation_corrected/program_to_broad_family_corrected.csv")
metadata_file <- file.path(model_dir, "annotation_corrected/reference_cell_metadata_corrected.csv.gz")
atlas_metadata_file <- file.path(model_dir, "annotation_corrected/atlas_cell_metadata_corrected.csv.gz")
weight_file <- file.path(model_dir, "mapping/tables/continuous_reference_cell_mapping/03_region_reference_cell_mapping_weights.csv.gz")
atlas_file <- file.path(root_dir, "reference/00_stage_matched_reference_UMAP.csv.gz")
trajectory_dir <- file.path(Sys.getenv("DREAM_PANEL_RESULTS"), "trajectory/tables")
cell_file <- file.path(trajectory_dir, "neuronal_01_cells_with_pseudotime.csv.gz")
graph_file <- file.path(trajectory_dir, "neuronal_07_principal_graph_edges.csv")
marker_file <- file.path(file.path(Sys.getenv("DREAM_PANEL_RESULTS"), "trajectory/tables"), "neuronal_03_heldout_marker_trends.csv")
panel_sizes <- data.frame(panel = c("B", "C1", "C2", "D", "E", "F"),
                         width_mm = c(72, 46, 52, 78, 51, 51),
                         height_mm = c(43, 39, 39, 70, 36, 27))
preview_dpi <- 450
stage_levels <- c("22 hpf", "48 hpf", "72 hpf")
stage_colours <- c("22 hpf" = "#527F9C", "48 hpf" = "#C79A49", "72 hpf" = "#B96D78")
state_levels <- c("Progenitor", "Transition", "Immature neuron", "Mature neuron")
state_colours <- c("Progenitor" = "#527F9C", "Transition" = "#91ADB8",
                   "Immature neuron" = "#D0A04B", "Mature neuron" = "#CE8049")
family_levels <- c("CNS/neural", "Eye/retina", "Surface/endoderm", "Peripheral neural/crest",
                   "Craniofacial/pharyngeal", "Mesoderm/axial", "Pigment", "Blood/immune", "Other/non-neural")
# Distinguish the craniofacial/pharyngeal family from the other eight broad classes.
family_colours <- c("CNS/neural" = "#B97B7E", "Eye/retina" = "#D4AB80",
                    "Surface/endoderm" = "#AD9878", "Peripheral neural/crest" = "#80A6A2",
                    "Craniofacial/pharyngeal" = "#A29AB3", "Mesoderm/axial" = "#94A889",
                    "Pigment" = "#C3B3C1", "Blood/immune" = "#7094A4", "Other/non-neural" = "#E4E7E8")
atlas_highlight_colour <- "#E48B5D"

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(scales); library(igraph); library(svglite); library(ragg)
})
inputs <- c(music_file, broad_file, metadata_file, atlas_metadata_file, weight_file,
             atlas_file, cell_file, graph_file, marker_file)
stopifnot(all(file.exists(inputs)))
for (d in c(figure_dir, preview_dir, source_dir, notes_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
input_md5 <- tools::md5sum(inputs)
qa <- list()
check <- function(name, pass, detail = "") {
  qa[[length(qa) + 1L]] <<- data.frame(check = name, pass = isTRUE(pass), detail = detail)
  if (!isTRUE(pass)) stop("Figure QA failed: ", name, "; ", detail)
}
theme_pub <- function(base_size = 6.7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.32, colour = "#30383E"),
          axis.ticks = element_line(linewidth = 0.30, colour = "#30383E"),
          axis.text = element_text(size = base_size - 0.6, colour = "#30383E"),
          axis.title = element_text(size = base_size - 0.1, colour = "#30383E"),
          plot.tag = element_text(size = 8.2, face = "bold"),
          legend.title = element_text(size = base_size - 0.5),
          legend.text = element_text(size = base_size - 0.8),
          plot.margin = margin(4, 5, 4, 4), panel.grid = element_blank())
}
save_panel <- function(plot, panel, stem) {
  size <- panel_sizes[panel_sizes$panel == panel, ]
  svg <- file.path(figure_dir, paste0(stem, ".svg"))
  svglite::svglite(svg, width = size$width_mm / 25.4, height = size$height_mm / 25.4,
                   bg = "white", system_fonts = list(sans = "Arial"))
  print(plot); dev.off()
  ragg::agg_png(file.path(preview_dir, paste0(stem, ".png")), width = size$width_mm,
                height = size$height_mm, units = "mm", res = preview_dpi, background = "white")
  print(plot); dev.off()
  contents <- readLines(svg, warn = FALSE)
  check(paste(panel, "SVG contains editable text"), any(grepl("<text", contents, fixed = TRUE)))
  check(paste(panel, "SVG is vector-only"), !any(grepl("<image", contents, fixed = TRUE)))
  check(paste(panel, "SVG created"), file.info(svg)$size > 1000)
}

# Figure contract: revised composition and reference-state localization provide
# a bridge to a biologically interpretable reference-only neuronal ordering.
# These panels do not prove mapping improves resolution beyond a uniform baseline.
# Archetype: separate components of a schematic-led composite, no assembly here.
# Biological n: 2 replicates/stage; 32 compartments/replicate are spatial samples.

# ---- B: per-sample MuSiC composition -> mean within each biological replicate. ----
music <- read_csv(music_file, show_col_types = FALSE)
broad_map <- read_csv(broad_file, show_col_types = FALSE) %>% distinct(cell_group, broad_family)
check("B every program has one corrected family", !anyDuplicated(broad_map$cell_group) &&
        all(unique(music$cell_group) %in% broad_map$cell_group))
sample_qc <- music %>% group_by(sample, stage_hpf, replicate_id) %>%
  summarise(fraction_sum = sum(estimated_fraction), .groups = "drop")
check("B 192 samples each sum to one", nrow(sample_qc) == 192 && max(abs(sample_qc$fraction_sum - 1)) < 1e-8)
broad_sample <- music %>% left_join(broad_map, by = "cell_group") %>%
  group_by(sample, stage_hpf, replicate_id, broad_family) %>%
  summarise(fraction = sum(estimated_fraction), .groups = "drop") %>%
  complete(nesting(sample, stage_hpf, replicate_id), broad_family = family_levels, fill = list(fraction = 0))
check("B exactly nine explicit classes", setequal(unique(broad_sample$broad_family), family_levels))
broad_rep <- broad_sample %>% group_by(stage_hpf, replicate_id, broad_family) %>%
  summarise(mean_fraction = mean(fraction), n_spatial_samples = n_distinct(sample), .groups = "drop") %>%
  mutate(stage = factor(paste(stage_hpf, "hpf"), levels = stage_levels),
         replicate = factor(paste0("R", replicate_id), levels = c("R1", "R2")),
         broad_family = factor(broad_family, levels = family_levels))
check("B each biological replicate averages 32 compartments", all(broad_rep$n_spatial_samples == 32))
rep_sums <- broad_rep %>% group_by(stage_hpf, replicate_id) %>% summarise(total = sum(mean_fraction), .groups = "drop")
check("B six columns sum to one", nrow(rep_sums) == 6 && max(abs(rep_sums$total - 1)) < 1e-8)
labels_b <- broad_rep %>% select(stage, replicate, broad_family, mean_fraction) %>%
  pivot_wider(names_from = broad_family, values_from = mean_fraction) %>%
  mutate(cns_y = `CNS/neural` / 2, eye_y = `CNS/neural` + `Eye/retina` / 2,
         cns_label = percent(`CNS/neural`, accuracy = 1), eye_label = percent(`Eye/retina`, accuracy = 1))
p_b <- ggplot(broad_rep, aes(replicate, mean_fraction, fill = broad_family)) +
  geom_col(width = 0.68, position = position_stack(reverse = TRUE), colour = "white", linewidth = 0.22) +
  geom_text(data = labels_b, aes(replicate, cns_y, label = cns_label), inherit.aes = FALSE,
            family = "Arial", fontface = "bold", size = 2.05, colour = "white") +
  geom_text(data = labels_b, aes(replicate, eye_y, label = eye_label), inherit.aes = FALSE,
            family = "Arial", fontface = "bold", size = 1.90, colour = "#3D3325") +
  facet_grid(. ~ stage) +
  scale_fill_manual(values = family_colours, breaks = family_levels,
                    labels = gsub("/", " / ", family_levels), drop = FALSE) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), labels = label_percent(accuracy = 1),
                     expand = c(0, 0)) + coord_cartesian(ylim = c(0, 1)) +
  labs(tag = "B", x = NULL, y = "Mean estimated composition", fill = NULL) +
  theme_pub(6.6) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 6.5),
    axis.ticks.x = element_blank(), axis.title.y = element_text(size = 5.7), panel.spacing.x = grid::unit(2.5, "mm"),
    legend.position = "bottom", legend.justification = "left", legend.text = element_text(size = 4.5),
    legend.key.height = grid::unit(1.6, "mm"), legend.key.width = grid::unit(2.8, "mm"),
    legend.spacing.x = grid::unit(1, "mm"), legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(.5, "mm"), plot.margin = margin(2, 2, 2, 2)) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE))
write_csv(broad_map, file.path(source_dir, "B_program_to_broad_family_mapping.csv"))
write_csv(broad_sample, file.path(source_dir, "B_composition_by_sample.csv"))
write_csv(broad_rep, file.path(source_dir, "B_composition_by_replicate.csv"))
write_csv(sample_qc, file.path(source_dir, "B_sample_sum_QC.csv"))
save_panel(p_b, "B", "Fig3B_broad_composition")

# ---- Retain geometry and validation state; explicitly refresh program metadata. ----
fit_cells <- read_csv(cell_file, show_col_types = FALSE)
metadata <- read_csv(metadata_file, show_col_types = FALSE)
states <- c("progenitors", "committed progenitors", "cycling cells", "progenitors/neurons (differentiating)",
             "neurons", "neurons, gabaergic", "neurons (not gabaergic)", "neurons (gabaergic ++)",
             "neurons (glutamatergic +)", "neurons (glutamatergic ++)")
parents <- c("Neural progenitor/proliferative", "Other neuron", "GABAergic neuron", "Glutamatergic neuron")
selected <- metadata %>% filter(raj2020_assigned_cell_type %in% states, raj2020_deconvolution_group %in% parents)
check("Trajectory subset unchanged", nrow(selected) == 6989 && setequal(selected$cell, fit_cells$cell))
cells <- fit_cells %>% rename(original_program = program) %>%
  left_join(metadata %>% select(cell, program = raj2020_deconvolution_group,
                 raj2020_stage_cluster_id, raj2020_anatomical_group, broad_family), by = "cell") %>%
  mutate(validation_state = factor(validation_state, levels = state_levels))
check("Exactly 419 trajectory program annotations refreshed", sum(cells$program != cells$original_program) == 419)
check("Retained coordinates and pseudotime", identical(cells$UMAP_1, fit_cells$UMAP_1) &&
        identical(cells$UMAP_2, fit_cells$UMAP_2) && identical(cells$monocle_pseudotime, fit_cells$monocle_pseudotime))
write_csv(cells, file.path(source_dir, "retained_neuronal_trajectory_corrected_metadata.csv.gz"))

# ---- C1: fixed atlas coordinates for the three matched stages with the same 6989 selected IDs. ----
atlas <- read_csv(atlas_file, show_col_types = FALSE) %>% select(cell, UMAP_1, UMAP_2) %>% distinct(cell, .keep_all = TRUE)
atlas_meta <- read_csv(atlas_metadata_file, show_col_types = FALSE) %>%
  select(cell, ref_stage, raj2020_assigned_cell_type, raj2020_stage_cluster_id,
         raj2020_anatomical_group, raj2020_deconvolution_group, broad_family)
atlas <- atlas %>% left_join(atlas_meta, by = "cell") %>% mutate(selected_neuronal = cell %in% cells$cell)
check("C1 41953 atlas cells and 6989 selected", nrow(atlas) == 41953 && sum(atlas$selected_neuronal) == 6989 && !anyNA(atlas$broad_family))
p_c1 <- ggplot(atlas, aes(UMAP_1, UMAP_2)) +
  geom_point(colour = "#D7D9DC", size = .080, alpha = .50, stroke = 0) +
  geom_point(data = filter(atlas, selected_neuronal), colour = atlas_highlight_colour, size = .15, alpha = .78, stroke = 0) +
  coord_equal() + labs(tag = "C1", x = "Atlas UMAP 1", y = "Atlas UMAP 2") + theme_pub() +
  theme(axis.text = element_text(size = 5), axis.title = element_text(size = 5.4),
        plot.tag = element_text(size = 7.2), plot.margin = margin(2, 2, 2, 2))
write_csv(atlas, file.path(source_dir, "C1_stage_matched_atlas_corrected_metadata_and_highlight.csv.gz"))
save_panel(p_c1, "C1", "Fig3C1_reference_atlas_neuronal_subset")

# ---- New weight aggregation. No conditional-probability or capacity confusion. ----
weights <- read_csv(weight_file, col_select = c(cell, mapping_weight, stage_hpf, replicate_id), show_col_types = FALSE)
weight_cell <- weights %>% group_by(stage_hpf, replicate_id, cell) %>%
  summarise(mapping_weight = mean(mapping_weight), .groups = "drop")
rm(weights); invisible(gc())
check("New weights cover two replicas of the preserved reference cells", nrow(weight_cell) == 2L * 41953L &&
        all(weight_cell$mapping_weight >= 0) && all(is.finite(weight_cell$mapping_weight)))
c_weights <- weight_cell %>% semi_join(cells, by = "cell") %>%
  group_by(stage_hpf, replicate_id) %>% mutate(relative_weight = mapping_weight / sum(mapping_weight)) %>%
  ungroup() %>% group_by(stage_hpf, cell) %>% summarise(relative_weight = mean(relative_weight), .groups = "drop") %>%
  group_by(stage_hpf) %>% mutate(weight_percentile = percent_rank(relative_weight)) %>% ungroup() %>%
  left_join(cells, by = "cell") %>% mutate(bulk_stage = factor(paste(stage_hpf, "hpf"), levels = stage_levels)) %>%
  arrange(weight_percentile)
# D intentionally retains its original full-stage reference percentile definition.
d_weights <- weight_cell %>% group_by(stage_hpf, replicate_id) %>%
  mutate(stage_relative_weight = mapping_weight / mean(mapping_weight)) %>% ungroup() %>%
  group_by(stage_hpf, cell) %>% summarise(stage_relative_weight = mean(stage_relative_weight), .groups = "drop") %>%
  group_by(stage_hpf) %>% mutate(stage_weight_percentile = percent_rank(stage_relative_weight)) %>% ungroup() %>%
  inner_join(cells, by = "cell") %>% mutate(stage_label = factor(paste(stage_hpf, "hpf"), levels = stage_levels)) %>%
  arrange(stage_weight_percentile)
check("C2 and D cover exactly 6989 unique cells", nrow(c_weights) == 6989 && nrow(d_weights) == 6989 &&
        !anyDuplicated(c_weights$cell) && !anyDuplicated(d_weights$cell))
write_csv(c_weights, file.path(source_dir, "C2_revised_stage_weights.csv.gz"))
write_csv(d_weights, file.path(source_dir, "D_revised_stage_weights.csv.gz"))
p_c2 <- ggplot() +
  geom_point(data = cells, aes(UMAP_1, UMAP_2), colour = "#DDE2E5", size = .22, alpha = .48, stroke = 0) +
  geom_point(data = c_weights, aes(UMAP_1, UMAP_2, colour = bulk_stage, alpha = weight_percentile), size = .43, stroke = 0) +
  scale_colour_manual(values = stage_colours, drop = FALSE, name = NULL) +
  scale_alpha_continuous(range = c(.05, .96), limits = c(0, 1), guide = "none") +
  coord_equal() + labs(tag = "C2", x = "Neuronal UMAP 1", y = "Neuronal UMAP 2", caption = "Opacity = within-stage weight") +
  theme_pub() + theme(axis.text = element_text(size = 5), axis.title = element_text(size = 5.4),
    plot.tag = element_text(size = 7.2), legend.position = "top", legend.justification = "left",
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(.3, "mm"),
    legend.text = element_text(size = 4.5), legend.key.width = grid::unit(1.6, "mm"),
    legend.spacing.x = grid::unit(.4, "mm"), plot.caption = element_text(size = 4, colour = "#65727B", hjust = 1),
    plot.margin = margin(2, 2, 2, 2)) + guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 1.4)))
save_panel(p_c2, "C2", "Fig3C2_neuronal_stage_weights")

# ---- D: retained principal graph, same branch annotation rule, new weights. ----
graph_edges <- read_csv(graph_file, show_col_types = FALSE)
vertices <- bind_rows(select(graph_edges, node = from, x, y), select(graph_edges, node = to, x = xend, y = yend)) %>% distinct(node, .keep_all = TRUE)
graph <- graph_from_data_frame(select(graph_edges, from, to), directed = FALSE, vertices = select(vertices, name = node))
branches <- tibble(node = V(graph)$name, degree = degree(graph), betweenness = betweenness(graph, normalized = TRUE)) %>%
  left_join(vertices, by = "node") %>% filter(degree >= 3)
branches$local_pseudotime <- vapply(seq_len(nrow(branches)), function(i) {
  nearest <- order((cells$UMAP_1 - branches$x[i])^2 + (cells$UMAP_2 - branches$y[i])^2)[1:50]
  median(cells$monocle_pseudotime[nearest])
}, numeric(1))
used <- character(); branch_labels <- list()
for (i in 1:3) {
  chosen <- branches %>% filter(!node %in% used) %>% mutate(target_pseudotime = c(.25, .5, .75)[i],
    target_distance = abs(local_pseudotime - target_pseudotime)) %>% arrange(target_distance, desc(betweenness)) %>% slice_head(n = 1)
  used <- c(used, chosen$node)
  branch_labels[[i]] <- chosen %>% mutate(branch_label = as.character(i))
}
branch_labels <- bind_rows(branch_labels)
check("Three unique junctions selected from fourteen graph candidates", nrow(branches) == 14 && nrow(branch_labels) == 3 && !anyDuplicated(branch_labels$node))
write_csv(graph_edges, file.path(source_dir, "D_retained_principal_graph_edges.csv"))
write_csv(branches, file.path(source_dir, "D_all_branch_candidates.csv"))
write_csv(branch_labels, file.path(source_dir, "D_labelled_branch_points.csv"))
p_d <- ggplot() + geom_point(data = d_weights, aes(UMAP_1, UMAP_2, colour = stage_label, alpha = stage_weight_percentile), size = .34, stroke = 0) +
  geom_segment(data = graph_edges, aes(x, y, xend = xend, yend = yend), colour = "#20272C", linewidth = .56, lineend = "round", linejoin = "round") +
  geom_point(data = branch_labels, aes(x, y), shape = 21, size = 3, stroke = .45, colour = "#20272C", fill = "white") +
  geom_text(data = branch_labels, aes(x, y, label = branch_label), size = 2.2, family = "Arial", fontface = "bold", colour = "#20272C") +
  scale_colour_manual(values = stage_colours, drop = FALSE, name = NULL) +
  scale_alpha_continuous(range = c(.08, .90), limits = c(0, 1), guide = "none") + coord_equal() +
  labs(tag = "D", x = "Neuronal UMAP 1", y = "Neuronal UMAP 2") + theme_pub() +
  theme(legend.position = "bottom", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(1, "mm")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 1.8)))
save_panel(p_d, "D", "Fig3D_weighted_reference_trajectory")

# ---- E: unchanged violin estimator; rebuild from individual reference cells. ----
p_e <- ggplot(cells, aes(validation_state, monocle_pseudotime, fill = validation_state)) +
  geom_violin(scale = "width", width = .88, trim = FALSE, adjust = .6, colour = NA, alpha = .82) +
  geom_boxplot(width = .14, outlier.shape = NA, fill = "white", colour = "#30383E", linewidth = .32) +
  scale_fill_manual(values = state_colours, guide = "none") + scale_y_continuous(breaks = c(0, .5, 1)) +
  coord_cartesian(ylim = c(-.14, 1.16), expand = FALSE) + labs(tag = "E", x = NULL, y = "Monocle3 pseudotime") +
  theme_pub(6.6) + theme(axis.text = element_text(size = 4.9), axis.text.x = element_text(angle = 25, hjust = 1),
    axis.title.y = element_text(size = 5.3), plot.tag = element_text(size = 7.2), plot.margin = margin(2, 2, 2, 2))
write_csv(cells %>% select(cell, stage, program, fine_state, validation_state, known_rank, monocle_pseudotime),
          file.path(source_dir, "E_known_state_pseudotime_cells.csv.gz"))
write_csv(cells %>% group_by(validation_state) %>% summarise(n = n(), median = median(monocle_pseudotime),
           q25 = quantile(monocle_pseudotime, .25), q75 = quantile(monocle_pseudotime, .75), .groups = "drop"),
          file.path(source_dir, "E_known_state_summary.csv"))
save_panel(p_e, "E", "Fig3E_known_state_pseudotime_violin")

# ---- F: rebuild z-scores from retained reference-only marker bin means. ----
marker_order <- c("sox2", "sox3", "pcna", "mki67", "neurod1", "elavl3", "slc17a6a", "slc17a6b")
marker_data <- read_csv(marker_file, show_col_types = FALSE) %>% filter(gene %in% marker_order) %>%
  rename(original_scaled_expression = scaled_expression) %>% group_by(gene) %>%
  mutate(scaled_expression = (mean_expression - mean(mean_expression)) / pmax(sd(mean_expression), 1e-8)) %>% ungroup() %>%
  mutate(gene = factor(gene, levels = rev(marker_order)))
check("F reconstructed reference z-scores equal retained values", n_distinct(marker_data$gene) == 8 &&
        max(abs(marker_data$scaled_expression - marker_data$original_scaled_expression)) < 1e-12)
write_csv(marker_data, file.path(source_dir, "F_reference_marker_pseudotime_bins.csv"))
p_f <- ggplot(marker_data, aes(bin_center, gene, fill = scaled_expression)) + geom_tile(height = .92) +
  scale_fill_gradient2(low = "#547F9E", mid = "#F3F1EB", high = "#BD7067", midpoint = 0,
                       limits = c(-2.5, 2.5), oob = squish, breaks = c(-2, 0, 2), name = "Row z-score") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1), expand = c(0, 0)) +
  labs(tag = "F", x = "Monocle3 pseudotime", y = NULL) + theme_pub() +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text = element_text(size = 4.8),
    axis.text.y = element_text(face = "italic", size = 4.8), axis.title.x = element_text(size = 5.2),
    plot.tag = element_text(size = 7.2), plot.margin = margin(2, 4, 2, 2), legend.position = "none")
save_panel(p_f, "F", "Fig3F_reference_marker_pseudotime_heatmap")

# ---- Export receipt, source integrity and scientific reading limits. ----
check("All input files unchanged", identical(unname(tools::md5sum(inputs)), unname(input_md5)))
write_csv(bind_rows(qa), file.path(notes_dir, "Fig3_B_to_F_QA.csv"))
write_csv(panel_sizes, file.path(notes_dir, "Fig3_B_to_F_native_sizes_mm.csv"))
write_csv(tibble(file = inputs, md5 = unname(input_md5)), file.path(source_dir, "input_provenance.csv"))
write_lines(c(
  "Fig3 revised B/C1/C2/D/E/F: individual editable SVGs; no montage or model refitting.",
  "B: raw per-sample MuSiC fractions summed into nine corrected families; 32 compartments averaged within each of two biological replicates per stage. Spatial samples are not independent biological replicates.",
  "Pharyngeal arch/craniofacial remains a separate Craniofacial/pharyngeal family; no forced reassignment to endoderm, mesoderm or crest.",
  "C1: 41,953 original atlas coordinates; 6,989 selected neuronal-reference IDs highlighted. Highlighting is not a mapping threshold and is not the entire CNS family.",
  "C2: same retained neuronal UMAP; colour denotes matched developmental stage, opacity ranks mean relative mapping support within the neuronal subset and stage.",
  "D: same reference-only Monocle3 graph, root and pseudotime; opacity uses newly calculated whole-stage reference-weight percentiles, as in the original D definition.",
  "D numbered nodes are three selected principal-graph junctions ordered by local pseudotime near 0.25/0.50/0.75. They are not three experimentally demonstrated lineage bifurcations.",
  "E: 6,989 reference cells. Violin scale=width, trim=FALSE, adjust=0.6; white boxes show median/IQR with standard 1.5-IQR whiskers, outlier points hidden. No new hypothesis test.",
  "E state distributions overlap; Transition median need not exceed Progenitor. Biological root information was used to orient pseudotime.",
  "F: eight predefined graph-excluded marker genes; retained reference expression is averaged in 30 pseudotime bins and each gene is z-scaled across bins. z-scores recomputed and confirmed unchanged.",
  "F uses a fixed -2.5 to 2.5 blue-neutral-red range; its legend remains omitted to match the current compact panel. State the range in the figure legend if no shared legend is added.",
  "Graph-excluded markers are not automatically excluded from MuSiC or mapping. These panels establish biological consistency, not independent proof of mapping-resolution gain.",
  "All 419 neurons(not gabaergic) retain their IDs/known state but their parent-program metadata is corrected to Other neuron. No epidermis-progenitor cells are in the 6,989-cell subset.",
  "Original full reference count values remain unchanged. E/F numeric inputs are reference-only and have not been replaced by revised mapped counts.",
  "SVGs contain editable text. PNG previews use ragg."
), file.path(notes_dir, "Fig3_B_to_F_figure_notes.txt"))
writeLines(capture.output(sessionInfo()), file.path(notes_dir, "Fig3_B_to_F_sessionInfo.txt"))
message("Six separate Fig3 panels exported: ", figure_dir)

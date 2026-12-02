model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
publication_dir <- Sys.getenv("DREAM_PANEL_RESULTS")
figure_dir <- file.path(publication_dir, "fig4")
source_dir <- file.path(publication_dir, "source_data/fig4_BC")
reference_file <- file.path(model_dir, "inputs/reference_identity_preserved.rds")
crosswalk_file <- file.path(model_dir, "inputs/gene_crosswalk.csv")
fine_mapping_file <- file.path(model_dir, "mapping/tables/01_sample_fine_state_weighted_cell_equivalents.csv.gz")
bulk_lr_file <- file.path(model_dir, "bulk_evidence/02_bulk_LR_effects_gene_id.csv.gz")
stage_reference_map <- c(`22` = "24hpf", `48` = "2dpf", `72` = "3dpf")
colours <- c("Left-associated" = "#527F9C", "Right-associated" = "#B86F74")
gold <- "#C49A3A"
panel_B_size_mm <- c(125, 125)
panel_C_size_mm <- c(160, 118)
marker_settings <- list(minimum_cells = 20L, donor_cap = 100L, cluster_cap = 450L,
                        markers_per_cluster = 70L, specificity = 0.25,
                        minimum_log2_cpm = 1, seed = 20260722L)
neural_groups <- c(
  "Telencephalon/forebrain", "Diencephalon/hypothalamus", "Midbrain/optic tectum",
  "MHB/anterior hindbrain", "Hindbrain/rhombomere", "Cerebellum/rhombic lip",
  "GABAergic neuron", "Glutamatergic neuron", "Other neuron", "Glia/oligodendrocyte",
  "Neural progenitor/proliferative", "Neural tube/floor plate", "Habenula/epithalamus"
)
suppressPackageStartupMessages({
  library(Matrix); library(dplyr); library(tidyr); library(readr)
  library(tibble); library(ggplot2); library(ggrepel)
})
stopifnot(all(vapply(c("svglite", "ragg", "matrixStats"), requireNamespace, TRUE, quietly = TRUE)))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(all(file.exists(c(reference_file, crosswalk_file, fine_mapping_file))))

# Whole prepared feature libraries define pseudobulk CPM. Only uniquely matched
# Ensembl IDs may become fitting/support markers; no symbol cleaning or merging.
build_fine_markers <- function() {
  cache_file <- file.path(source_dir, "fine_reference_markers_cache.rds")
  contract <- list(md5 = tools::md5sum(c(reference_file, crosswalk_file)), settings = marker_settings)
  if (file.exists(cache_file)) {
    cache <- readRDS(cache_file)
    if (identical(cache$contract, contract)) return(cache)
  }
  reference <- readRDS(reference_file)
  metadata <- as_tibble(reference$metadata)
  crosswalk <- read_csv(crosswalk_file, show_col_types = FALSE)
  stopifnot(identical(colnames(reference$counts), metadata$cell),
            identical(rownames(reference$counts), crosswalk$matrix_feature),
            !anyDuplicated(rownames(reference$counts)), !anyDuplicated(metadata$cell),
            !anyNA(metadata$raj2020_stage_cluster_id),
            !anyNA(metadata$raj2020_assigned_cell_type))
  common_genes <- crosswalk$matrix_feature[!is.na(crosswalk$bulk_gene_id) &
                                           crosswalk$matrix_feature == crosswalk$bulk_gene_id]
  audit <- metadata %>%
    count(ref_stage, raj2020_stage_cluster_id, raj2020_assigned_cell_type,
          raj2020_anatomical_group, name = "n_cells_available") %>%
    mutate(eligible = n_cells_available >= marker_settings$minimum_cells)
  all_markers <- selected_cells <- list()
  for (bulk_stage in as.integer(names(stage_reference_map))) {
    ref_stage_value <- unname(stage_reference_map[as.character(bulk_stage)])
    eligible_ids <- audit %>% filter(ref_stage == .env$ref_stage_value, eligible) %>%
      pull(raj2020_stage_cluster_id)
    stage_meta <- metadata %>%
      filter(ref_stage == .env$ref_stage_value, raj2020_stage_cluster_id %in% eligible_ids) %>%
      mutate(fine_cluster = raj2020_stage_cluster_id)
    set.seed(marker_settings$seed + bulk_stage)
    selected <- stage_meta %>% group_by(fine_cluster, reference_donor) %>%
      group_modify(~slice_sample(.x, n = min(nrow(.x), marker_settings$donor_cap))) %>%
      ungroup() %>% group_by(fine_cluster) %>%
      group_modify(~slice_sample(.x, n = min(nrow(.x), marker_settings$cluster_cap))) %>% ungroup()
    counts <- reference$counts[, selected$cell, drop = FALSE]
    labels <- factor(selected$fine_cluster)
    design <- sparse.model.matrix(~0 + labels)
    colnames(design) <- levels(labels)
    pseudobulk <- counts %*% design
    library_size <- Matrix::colSums(pseudobulk)
    stopifnot(all(library_size > 0))
    signature <- log2(as.matrix(t(t(pseudobulk) / (library_size / 1e6))) + 1)
    signature <- signature[intersect(rownames(signature), common_genes), , drop = FALSE]
    # Max-versus-all-other-clusters, computed once from the two largest values.
    winner <- max.col(signature, ties.method = "first")
    maximum <- matrixStats::rowMaxs(signature)
    runner_matrix <- signature
    runner_matrix[cbind(seq_len(nrow(signature)), winner)] <- -Inf
    runner_up <- matrixStats::rowMaxs(runner_matrix)
    rm(runner_matrix)
    markers <- bind_rows(lapply(seq_len(ncol(signature)), function(i) {
      other_max <- ifelse(winner == i, runner_up, maximum)
      tibble(fine_cluster = colnames(signature)[i], gene_id = rownames(signature),
             cluster_log2_cpm = signature[, i], max_other_log2_cpm = other_max,
             specificity_delta = signature[, i] - other_max) %>%
        filter(cluster_log2_cpm >= marker_settings$minimum_log2_cpm,
               specificity_delta >= marker_settings$specificity) %>%
        arrange(desc(specificity_delta), desc(cluster_log2_cpm)) %>%
        slice_head(n = marker_settings$markers_per_cluster) %>% mutate(marker_rank = row_number())
    }))
    label_map <- selected %>% distinct(fine_cluster, raj2020_assigned_cell_type, raj2020_anatomical_group)
    stopifnot(!anyDuplicated(label_map$fine_cluster))
    all_markers[[as.character(bulk_stage)]] <- markers %>%
      left_join(label_map, by = "fine_cluster", relationship = "many-to-one") %>%
      left_join(crosswalk %>% select(matrix_feature, gene_symbol = display_symbol),
                by = c("gene_id" = "matrix_feature"), relationship = "many-to-one") %>%
      mutate(stage_hpf = bulk_stage, ref_stage = ref_stage_value, .before = 1)
    selected_cells[[as.character(bulk_stage)]] <- selected %>%
      select(cell, ref_stage, reference_donor, fine_cluster, raj2020_assigned_cell_type,
             raj2020_anatomical_group) %>% mutate(stage_hpf = bulk_stage, .before = 1)
    message("Fine markers ", bulk_stage, " hpf: ", nrow(selected), " cells, ",
            ncol(signature), " eligible clusters, ", nrow(markers), " markers.")
    rm(counts, pseudobulk, signature, design)
    gc(verbose = FALSE)
  }
  cache <- list(contract = contract, markers = bind_rows(all_markers),
                selected_cells = bind_rows(selected_cells), audit = audit)
  saveRDS(cache, cache_file, compress = TRUE)
  cache
}

effect_summary <- function(long, keys) {
  stopifnot(!anyDuplicated(long[c(keys, "replicate_id")]))
  long %>% pivot_wider(id_cols = all_of(keys), names_from = replicate_id,
                       values_from = c(delta, abundance), names_sep = "_") %>%
    mutate(mean_R_minus_L = (delta_1 + delta_2) / 2,
           mean_abundance = (abundance_1 + abundance_2) / 2,
           direction_consistent = sign(delta_1) == sign(delta_2) & sign(delta_1) != 0,
           effect_balance = if_else(pmax(abs(delta_1), abs(delta_2)) > 0,
             pmin(abs(delta_1), abs(delta_2)) / pmax(abs(delta_1), abs(delta_2)), 0),
           effect_pass = direction_consistent & pmin(abs(delta_1), abs(delta_2)) >= 0.01 &
             mean_abundance >= 0.02 & effect_balance >= 0.25)
}

markers <- build_fine_markers()
write_csv(markers$markers, file.path(source_dir, "01_fine_reference_cluster_markers_gene_id.csv"))
write_csv(markers$selected_cells, file.path(source_dir, "01_marker_reference_selected_cells.csv.gz"))
write_csv(markers$audit, file.path(source_dir, "01_fine_reference_cluster_eligibility.csv"))
if ("--markers-only" %in% commandArgs(trailingOnly = TRUE)) {
  message("Fine reference markers rebuilt; no candidate selection or plotting requested in this run.")
} else {
  stopifnot(file.exists(bulk_lr_file))
  mapping <- read_csv(fine_mapping_file, show_col_types = FALSE)
  stopifnot(all(is.finite(mapping$weighted_cell_equivalents)),
            all(mapping$weighted_cell_equivalents >= 0),
            !anyDuplicated(mapping[c("sample", "raj2020_stage_cluster_id")]))
  mapping <- mapping %>% group_by(sample) %>%
    mutate(sample_total = sum(weighted_cell_equivalents),
           sample_fraction = weighted_cell_equivalents / sample_total) %>% ungroup() %>%
    mutate(side = substr(region, 1, 1), pair = if_else(region %in% c("L1", "R1"), "Inner", "Outer"))
  stopifnot(all(mapping$sample_total > 0), all(is.finite(mapping$sample_fraction)))
  parent_keys <- c("stage_hpf", "section", "pair", "raj2020_anatomical_group")
  state_keys <- c(parent_keys, "raj2020_assigned_cell_type")
  parent_rep <- mapping %>% filter(raj2020_anatomical_group %in% neural_groups) %>%
    group_by(stage_hpf, replicate_id, section, pair, side, raj2020_anatomical_group) %>%
    summarise(parent_fraction = sum(sample_fraction), .groups = "drop") %>%
    pivot_wider(names_from = side, values_from = parent_fraction) %>%
    mutate(delta = R - L, abundance = (R + L) / 2)
  parents <- effect_summary(parent_rep, parent_keys) %>% rename(parent_program_pass = effect_pass)
  state_rep <- mapping %>%
    semi_join(parents %>% filter(parent_program_pass), by = parent_keys) %>%
    group_by(sample, stage_hpf, replicate_id, section, pair, side,
             raj2020_anatomical_group, raj2020_assigned_cell_type) %>%
    summarise(state_mass = sum(weighted_cell_equivalents), .groups = "drop") %>%
    group_by(sample, raj2020_anatomical_group) %>%
    mutate(parent_mass = sum(state_mass),
           within_parent_fraction = if_else(parent_mass > 0, state_mass / parent_mass, 0)) %>%
    ungroup() %>% select(-sample, -state_mass, -parent_mass) %>%
    pivot_wider(names_from = side, values_from = within_parent_fraction) %>%
    mutate(delta = R - L, abundance = (R + L) / 2)
  states <- effect_summary(state_rep, state_keys) %>% rename(state_pass = effect_pass)
  stopifnot(!anyNA(states$delta_1), !anyNA(states$delta_2))
  # Top 20 per eligible original stage-cluster; votes are unique Ensembl genes,
  # not duplicated clusters, aliases, or number of single cells.
  fine_markers <- markers$markers %>% filter(marker_rank <= 20L) %>%
    select(stage_hpf, raj2020_assigned_cell_type, gene_id) %>% distinct()
  bulk_lr <- read_csv(bulk_lr_file, show_col_types = FALSE)
  stopifnot(!anyDuplicated(bulk_lr[c("stage_hpf", "section", "pair", "gene_id")]))
  support <- states %>% filter(state_pass) %>%
    inner_join(fine_markers, by = c("stage_hpf", "raj2020_assigned_cell_type"),
               relationship = "many-to-many") %>%
    inner_join(bulk_lr, by = c("stage_hpf", "section", "pair", "gene_id"),
               relationship = "many-to-one") %>%
    filter(mean_cpm >= 1, abs(log2fc_R_minus_L) >= 1,
           pmin(abs(replicate_1_log2fc_R_minus_L), abs(replicate_2_log2fc_R_minus_L)) >= 0.5,
           sign(log2fc_R_minus_L) == sign(mean_R_minus_L),
           sign(replicate_1_log2fc_R_minus_L) == sign(mean_R_minus_L),
           sign(replicate_2_log2fc_R_minus_L) == sign(mean_R_minus_L))
  votes <- support %>% group_by(across(all_of(state_keys))) %>%
    summarise(n_bulk_supported_state_markers = n_distinct(gene_id),
              bulk_supported_gene_ids = paste(sort(unique(gene_id)), collapse = ";"),
              bulk_supported_state_markers = paste(sort(unique(gene_symbol)), collapse = ";"),
              median_marker_log2fc_R_minus_L = median(log2fc_R_minus_L), .groups = "drop")
  states <- states %>% left_join(votes, by = state_keys) %>%
    mutate(n_bulk_supported_state_markers = replace_na(n_bulk_supported_state_markers, 0L),
           bulk_supported_gene_ids = replace_na(bulk_supported_gene_ids, ""),
           bulk_supported_state_markers = replace_na(bulk_supported_state_markers, ""),
           final_state_candidate = state_pass & n_bulk_supported_state_markers >= 1L,
           absolute_state_LR_effect = abs(mean_R_minus_L)) %>%
    arrange(desc(final_state_candidate), desc(n_bulk_supported_state_markers),
             desc(absolute_state_LR_effect), desc(effect_balance), desc(mean_abundance)) %>%
    mutate(state_evidence_rank = row_number(),
           side = if_else(mean_R_minus_L > 0, "Right-associated", "Left-associated"),
           x = 100 * delta_1, y = 100 * delta_2,
           target = stage_hpf == 72 & section == 1 & pair == "Inner" &
             raj2020_assigned_cell_type == "olfactory bulb" & final_state_candidate)
  selected <- states %>% filter(final_state_candidate) %>% arrange(desc(mean_R_minus_L))
  attrition <- tibble(step = c("Evaluable neural parent combinations", "Reproducible parent combinations",
                               "Evaluated within-parent states", "Reproducible within-parent states",
                               "Bulk-marker-supported state candidates"),
                      n = c(nrow(parents), sum(parents$parent_program_pass), nrow(states),
                             sum(states$state_pass), nrow(selected)))
  write_csv(parents, file.path(source_dir, "02_neural_parent_program_screen.csv"))
  write_csv(states, file.path(source_dir, "03_all_evaluated_states_with_rebuilt_marker_support.csv"))
  write_csv(support, file.path(source_dir, "04_state_marker_original_bulk_support_gene_id.csv"))
  write_csv(selected, file.path(source_dir, "05_final_selected_candidates_signed_effect_order.csv"))
  write_csv(attrition, file.path(source_dir, "06_candidate_attrition.csv"))
  stopifnot(nrow(states) > 0L, nrow(selected) > 0L)

  display_names <- c(
    "telencephalon (pallium), glutamatergic" = "Pallial glutamatergic",
    "olfactory bulb (neurons, glutamatergic)" = "Olfactory bulb (glutamatergic)",
    "progenitors/neurons (differentiating)" = "Differentiating progenitors / neurons"
  )
  shorten <- function(x) {
    hit <- match(x, names(display_names))
    x[!is.na(hit)] <- unname(display_names[hit[!is.na(hit)]])
    x
  }
  labels <- states %>% mutate(distance_from_zero = sqrt(x^2 + y^2)) %>%
    arrange(desc(distance_from_zero)) %>% slice_head(n = 7L) %>%
    mutate(display_name = shorten(raj2020_assigned_cell_type),
           point_label = paste0(vapply(display_name, function(z) paste(strwrap(z, 28), collapse = "\n"), ""),
                                "\n", stage_hpf, " hpf | S", section, " ", tolower(pair)),
           # Put low-concordance labels in the empty off-diagonal quadrants.
           label_nudge_x = if_else(x > 0, -2, 2),
           label_nudge_y = case_when(
             x > 0 & abs(y) < 0.5 ~ -8,
             x > 0 & y < 0 ~ -3,
             x < 0 & y > 0 & y < 2 ~ -3.5,
             y > 0 ~ 2,
             TRUE ~ -2
           ))
  write_csv(labels, file.path(source_dir, "07_B_labelled_points.csv"))
  lim <- max(5, ceiling(max(abs(c(states$x, states$y))) / 5) * 5)
  theme_set(theme_classic(base_size = 7, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.3, colour = "#3B454B"),
          axis.ticks = element_line(linewidth = 0.3), axis.text = element_text(colour = "#3B454B"),
          plot.title = element_text(size = 8, face = "bold"),
          plot.subtitle = element_text(size = 6.2, colour = "#697780"),
          plot.caption = element_text(size = 5.8, hjust = 0, colour = "#697780"),
          legend.title = element_blank(), legend.position = "bottom", legend.text = element_text(size = 6.2),
          plot.margin = margin(5, 6, 5, 5)))
  p_b <- ggplot(states, aes(x, y)) +
    annotate("rect", xmin = 0, xmax = lim, ymin = 0, ymax = lim, fill = "#FAF1F1") +
    annotate("rect", xmin = -lim, xmax = 0, ymin = -lim, ymax = 0, fill = "#F0F5F8") +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", linewidth = 0.3, colour = "#C5CCD0") +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "#9BA6AD") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "#9BA6AD") +
    geom_point(data = states %>% filter(!final_state_candidate), colour = "#B8BFC4", size = 1.4, alpha = 0.75) +
    geom_point(data = selected, aes(colour = side), size = 2, alpha = 0.95) +
    geom_point(data = selected %>% filter(target), shape = 21, size = 3.3,
                stroke = 0.75, fill = NA, colour = gold) +
    ggrepel::geom_text_repel(data = labels, aes(label = point_label), seed = 22,
      size = 2.15, colour = "#39434A", bg.color = "white", bg.r = 0.06,
      box.padding = 0.65, point.padding = 0.4, min.segment.length = 0,
      segment.color = "#8B979E", segment.size = 0.3, max.overlaps = Inf,
      max.iter = 20000, max.time = 3, force = 3, xlim = c(-lim, lim), ylim = c(-lim, lim),
      nudge_x = labels$label_nudge_x, nudge_y = labels$label_nudge_y) +
    scale_colour_manual(values = colours) +
    scale_x_continuous(limits = c(-lim, lim), expand = expansion(mult = 0.035)) +
    scale_y_continuous(limits = c(-lim, lim), expand = expansion(mult = 0.035)) + coord_equal() +
    labs(title = "B  Replicate concordance across reference states",
         subtitle = sprintf("%d evaluated combinations | %d right- and %d left-associated candidates", nrow(states),
                             sum(selected$side == "Right-associated"), sum(selected$side == "Left-associated")),
         x = "Replicate 1: within-program R - L (pp)", y = "Replicate 2: within-program R - L (pp)")
  selected <- selected %>%
    mutate(label = paste0(shorten(raj2020_assigned_cell_type), " | ", stage_hpf,
                          " hpf S", section, " ", tolower(pair)),
           label = factor(label, levels = rev(unique(label))))
  bar_lim <- max(5, ceiling((max(abs(selected$mean_R_minus_L)) * 100 + 3) / 5) * 5)
  p_c <- ggplot(selected, aes(100 * mean_R_minus_L, label, fill = side)) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "#7D8A92") + geom_col(width = 0.62) +
    geom_col(data = selected %>% filter(target), fill = NA, colour = gold, linewidth = 0.8, width = 0.77) +
    geom_text(aes(x = 100 * mean_R_minus_L + ifelse(mean_R_minus_L > 0, 0.3, -0.3),
                  hjust = ifelse(mean_R_minus_L > 0, 0, 1),
                  label = paste0(n_bulk_supported_state_markers, ifelse(n_bulk_supported_state_markers == 1, " marker", " markers"))),
                size = 2.1, colour = "#3B454B") +
    scale_fill_manual(values = colours) +
    scale_x_continuous(limits = c(-bar_lim, bar_lim), breaks = seq(-bar_lim, bar_lim, 5)) +
    labs(title = "C  Prioritized LR-state candidates",
         subtitle = "Selected candidates ordered by signed mean LR effect",
         x = "Mean within-program R - L (pp)", y = NULL) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 6.2))
  save_panel <- function(plot, name, dimensions) {
    stem <- file.path(figure_dir, name)
    svglite::svglite(paste0(stem, ".svg"), width = dimensions[1] / 25.4, height = dimensions[2] / 25.4)
    print(plot); dev.off()
    ragg::agg_png(paste0(stem, ".png"), width = dimensions[1], height = dimensions[2],
                  units = "mm", res = 300, background = "white")
    print(plot); dev.off()
  }
  save_panel(p_b, "Fig4_B_replicate_concordance", panel_B_size_mm)
  save_panel(p_c, "Fig4_C_candidate_ranking", panel_C_size_mm)
  write_csv(tibble(file = c(reference_file, crosswalk_file, fine_mapping_file, bulk_lr_file),
                   md5 = unname(tools::md5sum(c(reference_file, crosswalk_file, fine_mapping_file, bulk_lr_file)))),
            file.path(source_dir, "input_checksums.csv"))
  writeLines(c(
    "FIGURE CONTRACT: quantitative discovery panels, not a P-value volcano.",
    "Claim: revised reference-state weights identify reproducible within-parent LR redistribution candidates.",
    "B displays all states within neural parents passing the original parent effect screen; C displays the marker-supported subset.",
    "Two biological bulk replicates; each point is a state x stage x section x inner/outer combination, not a biological replicate.",
    "Parent and state filters: same nonzero replicate sign, >=1 percentage point in each replicate, >=2% mean abundance, balance >=0.25.",
    "Reference markers: unchanged cluster sampling/thresholds, rebuilt from all prepared reference features; unique matching Ensembl IDs only.",
    "Support: top20 marker per fine cluster, collapsed to unique gene IDs per author cell-state label; mean bulk CPM>=1, |mean log2FC|>=1, both replicates |log2FC|>=0.5 and same sign as state.",
    "C order is signed mean LR effect, not evidence rank. Gold marks 72hpf S1 inner olfactory only if it passes the newly rebuilt screen.",
    "Bulk marker support contributes to selection; it is not independent validation. No P values or confidence intervals calculated.",
    "Complementary states in one parent can give mirrored effects; these are not independent discoveries.",
    "B labels seven combinations farthest from zero; this is a display rule, not a statistical outlier criterion.",
    "Labels in source data retain author terminology. Minor display shortening is recorded in labelled-point data.",
    "Panels are exported as editable SVGs with PNG previews.",
    capture.output(print(attrition)), capture.output(sessionInfo())
  ), file.path(source_dir, "README_Fig4_BC_scope_and_methods.txt"))
  print(attrition)
  print(selected %>% select(stage_hpf, section, pair, raj2020_assigned_cell_type,
                            mean_R_minus_L, n_bulk_supported_state_markers, bulk_supported_state_markers))
}

root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
output_dir <- Sys.getenv("DREAM_PANEL_RESULTS")
source_dir <- file.path(output_dir, "source_data")
qa_dir <- file.path(output_dir, "QA")
suppressPackageStartupMessages({ library(readr); library(dplyr); library(tidyr); library(xml2); library(tibble) })
dir.create(qa_dir, showWarnings = FALSE, recursive = TRUE)
csv <- function(path) read_csv(path, show_col_types = FALSE, guess_max = Inf, progress = FALSE)
checks <- list()
add_check <- function(name, passed, detail = "") {
  checks[[length(checks) + 1L]] <<- tibble(check = name, passed = isTRUE(passed), detail = as.character(detail))
}
max_error <- function(x) if (length(x) && all(is.finite(x))) max(abs(x)) else Inf

panels <- tribble(
  ~panel, ~subdir, ~stem, ~expected_width_mm, ~expected_height_mm, ~source_file,
  "Fig3 B", "fig3", "Fig3B_broad_composition", 72, 43, "fig3/B_composition_by_replicate.csv",
  "Fig3 C1", "fig3", "Fig3C1_reference_atlas_neuronal_subset", 46, 39, "fig3/C1_stage_matched_atlas_corrected_metadata_and_highlight.csv.gz",
  "Fig3 C2", "fig3", "Fig3C2_neuronal_stage_weights", 52, 39, "fig3/C2_revised_stage_weights.csv.gz",
  "Fig3 D", "fig3", "Fig3D_weighted_reference_trajectory", 78, 70, "fig3/D_revised_stage_weights.csv.gz",
  "Fig3 E", "fig3", "Fig3E_known_state_pseudotime_violin", 51, 36, "fig3/E_known_state_pseudotime_cells.csv.gz",
  "Fig3 F", "fig3", "Fig3F_reference_marker_pseudotime_heatmap", 51, 27, "fig3/F_reference_marker_pseudotime_bins.csv",
  "Fig3 G", "fig3", "Fig3_G_bulk_gene_heatmap", 49, 68, "fig3_G/G_gene_z_scores_and_feature_usage.csv",
  "Fig4 B", "fig4", "Fig4_B_replicate_concordance", 125, 125, "fig4_BC/03_all_evaluated_states_with_rebuilt_marker_support.csv",
  "Fig4 C", "fig4", "Fig4_C_candidate_ranking", 160, 118, "fig4_BC/05_final_selected_candidates_signed_effect_order.csv",
  "Fig4 D", "fig4", "Fig4_D_olfactory_marker_MA", 110, 98, "fig4_bulk/D_MA_supported_markers.csv",
  "Fig4 E", "fig4", "Fig4_E_s100z_spatial_expression", 110, 78, "fig4_bulk/four_gene_spatial_heatmap_values.csv",
  "Fig4 G", "fig4", "Fig4_G_or115-1_spatial_expression", 110, 78, "fig4_bulk/four_gene_spatial_heatmap_values.csv",
  "Fig4 I", "fig4", "Fig4_I_fabp10b_spatial_expression", 110, 78, "fig4_bulk/four_gene_spatial_heatmap_values.csv",
  "Fig4 K", "fig4", "Fig4_K_or115-7_spatial_expression", 110, 78, "fig4_bulk/four_gene_spatial_heatmap_values.csv"
) %>% mutate(svg_path = file.path(output_dir, subdir, paste0(stem, ".svg")),
             source_data_path = file.path(source_dir, source_file))
add_check("all_14_expected_SVGs_exist", all(file.exists(panels$svg_path)))
add_check("all_14_panels_have_nonempty_source_data", all(file.exists(panels$source_data_path)) &&
            all(file.info(panels$source_data_path)$size > 0))
stopifnot(all(file.exists(panels$svg_path)), all(file.exists(panels$source_data_path)))
svg_text <- list()
inventory <- bind_rows(lapply(seq_len(nrow(panels)), function(i) {
  p <- panels[i, ]
  doc <- tryCatch(read_xml(p$svg_path, options = "NONET"), error = function(e) NULL)
  parsed <- !is.null(doc)
  add_check(paste0(p$panel, "_valid_XML"), parsed)
  if (!parsed) return(tibble(panel = p$panel, svg_path = p$svg_path, valid_XML = FALSE))
  root <- xml_root(doc)
  width_raw <- xml_attr(root, "width"); height_raw <- xml_attr(root, "height")
  # svglite dimensions are points; the XML header rounds to 0.01 pt.
  valid_units <- grepl("^[0-9.]+pt$", width_raw) && grepl("^[0-9.]+pt$", height_raw)
  width_mm <- as.numeric(sub("pt$", "", width_raw)) * 25.4 / 72
  height_mm <- as.numeric(sub("pt$", "", height_raw)) * 25.4 / 72
  text_nodes <- xml_find_all(doc, "//*[local-name()='text']")
  text <- trimws(xml_text(text_nodes))
  svg_text[[p$panel]] <<- text
  image_nodes <- xml_find_all(doc, "//*[local-name()='image']")
  hrefs <- xml_find_all(doc, "//@*[local-name()='href']") %>% xml_text()
  external_hrefs <- hrefs[!grepl("^(#|data:)", hrefs)]
  style <- paste(xml_text(xml_find_all(doc, "//*[local-name()='style']")), collapse = "\n")
  external_css <- grepl("@import|url\\(['\"]?(https?:|file:|/)", style)
  add_check(paste0(p$panel, "_editable_text_present"), length(text_nodes) > 0,
            paste(length(text_nodes), "SVG text elements; not outlined-only text"))
  add_check(paste0(p$panel, "_self_contained_no_external_images_or_links"),
            length(external_hrefs) == 0L && !external_css,
            paste(length(image_nodes), "image nodes;", length(external_hrefs), "external hrefs"))
  add_check(paste0(p$panel, "_native_size_matches_contract"), valid_units &&
              abs(width_mm - p$expected_width_mm) < 0.003 && abs(height_mm - p$expected_height_mm) < 0.003,
            sprintf("XML %.4f x %.4f mm; nominal %.1f x %.1f mm", width_mm, height_mm, p$expected_width_mm, p$expected_height_mm))
  tibble(panel = p$panel, svg_path = p$svg_path, source_data_path = p$source_data_path,
         width_mm = p$expected_width_mm, height_mm = p$expected_height_mm,
         XML_width_mm = width_mm, XML_height_mm = height_mm,
         file_bytes = file.info(p$svg_path)$size, svg_text_elements = length(text_nodes),
         embedded_image_elements = length(image_nodes), external_dependencies = length(external_hrefs),
         valid_XML = TRUE, editable_text = length(text_nodes) > 0L,
         md5 = unname(tools::md5sum(p$svg_path)))
}))
write_csv(inventory, file.path(output_dir, "all_14_SVG_panel_paths_and_sizes.csv"))

# Figure 4D highlights the olfactory marker IDs supported by the paired screen.
support <- csv(file.path(source_dir, "fig4_BC/04_state_marker_original_bulk_support_gene_id.csv")) %>%
  filter(stage_hpf == 72, section == 1, pair == "Inner", raj2020_assigned_cell_type == "olfactory bulb") %>%
  distinct(gene_id, gene_symbol)
ma_markers <- csv(file.path(source_dir, "fig4_bulk/D_MA_supported_markers.csv"))
ma_all <- csv(file.path(source_dir, "fig4_bulk/D_MA_all_gene_values.csv"))
add_check("Fig4D_support_gene_IDs_match_olfactory_screen_support", nrow(support) > 0L &&
            !anyDuplicated(ma_markers$gene_id) && setequal(ma_markers$gene_id, support$gene_id),
          paste(nrow(support), "newly supported gene IDs"))
add_check("Fig4D_all_supported_genes_are_labelled_in_SVG", all(support$gene_symbol %in% svg_text[["Fig4 D"]]))
add_check("Fig4D_highlight_flags_match_new_support", setequal(ma_all$gene_id[ma_all$candidate], support$gene_id) &&
            all(ma_markers$plotted) && all(ma_markers$M >= 0))

# Only source-table arithmetic is checked here; no TMM or gene-expression recalculation.
tiles <- csv(file.path(source_dir, "fig4_bulk/four_gene_spatial_heatmap_values.csv"))
replicate_cpm <- csv(file.path(source_dir, "fig4_bulk/four_genes_per_replicate_CPM.csv"))
imaged <- c("s100z", "or115-1", "fabp10b", "or115-7")
add_check("four_heatmaps_complete_384_tiles_two_replicates", nrow(tiles) == 384L &&
            setequal(tiles$gene_symbol, imaged) && all(tiles$n_replicates == 2L) &&
            !anyDuplicated(tiles[c("gene_id", "stage_hpf", "section", "region")]))
mean_check <- replicate_cpm %>% group_by(gene_id, stage_hpf, section, region) %>%
  summarise(mean_from_two_replicates = mean(cpm), .groups = "drop") %>%
  inner_join(tiles, by = c("gene_id", "stage_hpf", "section", "region"))
add_check("four_heatmaps_arithmetic_CPM_means_verified", nrow(mean_check) == 384L &&
            max_error(mean_check$mean_from_two_replicates - mean_check$mean_cpm) < 1e-12,
          paste("maximum CPM difference", max_error(mean_check$mean_from_two_replicates - mean_check$mean_cpm)))
add_check("four_heatmaps_log_transform_verified", max_error(tiles$expression - log2(tiles$mean_cpm + 1)) < 1e-12)
tile_ma <- tiles %>% filter(stage_hpf == 72, section == 1, region %in% c("L1", "R1")) %>%
  select(gene_id, gene_symbol, region, mean_cpm) %>% pivot_wider(names_from = region, values_from = mean_cpm) %>%
  inner_join(ma_all %>% select(gene_id, M, mean_left_cpm, mean_right_cpm), by = "gene_id") %>%
  mutate(left_difference = L1 - mean_left_cpm, right_difference = R1 - mean_right_cpm,
         effect_difference = log2(R1 + .5) - log2(L1 + .5) - M)
write_csv(tile_ma, file.path(qa_dir, "independent_MA_heatmap_reconciliation.csv"))
add_check("four_heatmaps_and_MA_same_side_CPM", nrow(tile_ma) == 4L &&
            max_error(c(tile_ma$left_difference, tile_ma$right_difference)) == 0,
          paste("maximum side-CPM difference", max_error(c(tile_ma$left_difference, tile_ma$right_difference))))
add_check("four_heatmaps_and_MA_same_R_minus_L_effect", max_error(tile_ma$effect_difference) < 1e-12,
          paste("maximum log2 effect difference", max_error(tile_ma$effect_difference), "(floating-point tolerance 1e-12)"))

# Recompute G star eligibility from the revised feature lists, independently of the marker-identity preparation step.
g <- csv(file.path(source_dir, "fig3_G/G_gene_z_scores_and_feature_usage.csv"))
usage <- csv(file.path(source_dir, "bulk/display_gene_identity_and_feature_usage.csv"))
music_features <- csv(file.path(model_dir, "music/music_features_used_by_stage.csv"))$gene
mapping_features <- csv(file.path(model_dir, "mapping/tables/05_mapping_feature_identity_keys.csv"))$gene
g_expected <- g %>% distinct(gene_id, gene_symbol) %>%
  mutate(expected_star = !gene_id %in% music_features & !gene_id %in% mapping_features)
g_check <- g %>% left_join(g_expected, by = c("gene_id", "gene_symbol"))
expected_stars <- g_expected$gene_symbol[g_expected$expected_star]
svg_stars <- sub("[[:space:]]*\\*$", "", svg_text[["Fig3 G"]][grepl("\\*$", svg_text[["Fig3 G"]])])
add_check("Fig3G_60_gene_stage_replicate_cells", nrow(g) == 60L &&
            !anyDuplicated(g[c("gene_id", "stage_hpf", "replicate_id")]) && all(g$n_compartments == 32))
add_check("Fig3G_star_source_flags_match_new_music_mapping_features",
          all(g_check$eligible_for_G_feature_unused_star == g_check$expected_star))
add_check("Fig3G_rendered_star_labels_match_new_feature_usage", setequal(svg_stars, expected_stars),
          paste("starred:", paste(expected_stars, collapse = ", ")))
add_check("Fig3G_star_preparation_table_agrees", setequal(expected_stars,
          usage$gene_symbol[usage$eligible_for_G_feature_unused_star]))
add_check("Fig3G_gene_z_transform_matches_source_means", max_error(g$gene_z - (g$logCPM - g$center) / g$spread) < 1e-12)

result <- bind_rows(checks)
write_csv(result, file.path(qa_dir, "exported_panel_delivery_checks.csv"))
write_lines(c(paste(sum(result$passed), "of", nrow(result), "delivery checks passed."),
              "Scope: XML, editable text elements, self-contained resources, dimensions, file completeness, and specified source-data reconciliation.",
              "These checks do not establish readability, overlap-free labels or biological validation; visual review is separate.",
              "CPM comparisons are exact where stated; log effect comparisons permit machine-rounding error up to 1e-12.",
              "Stars mean not selected as fitting features, not complete exclusion from library normalization or independent-sample validation."),
            file.path(qa_dir, "exported_panel_delivery_checks.txt"))
print(result, n = Inf)
message(sum(result$passed), "/", nrow(result), " delivery checks passed.")
stopifnot(all(result$passed))

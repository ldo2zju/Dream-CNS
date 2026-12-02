root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
output_dir <- Sys.getenv("DREAM_PANEL_RESULTS")
source_dir <- file.path(output_dir, "source_data/bulk")
qa_dir <- file.path(output_dir, "QA")
annotation_file <- file.path(model_dir, "inputs/bulk_gene_annotation_provenance.csv")
crosswalk_file <- file.path(model_dir, "inputs/gene_crosswalk.csv")
music_feature_file <- file.path(model_dir, "music/music_features_used_by_stage.csv")
mapping_feature_file <- file.path(model_dir, "mapping/tables/05_mapping_feature_identity_keys.csv")
genes <- c("s100z", "or115-1", "fabp10b", "or115-7", "cnga4", "ompb", "plscr3a",
           "pvalb5", "si:dkey-110k5.10", "sox3", "sox2", "pcna", "mki67", "ascl1a",
           "tubb5", "gad1b", "gad2", "slc17a6a", "slc17a6b")
g_genes <- c("sox3", "sox2", "pcna", "mki67", "ascl1a", "tubb5", "gad1b", "gad2", "slc17a6a", "slc17a6b")

suppressPackageStartupMessages({ library(readr); library(dplyr); library(tibble) })
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
csv <- function(path) read_csv(path, show_col_types = FALSE, guess_max = Inf, progress = FALSE)
annotation <- csv(annotation_file)
crosswalk <- csv(crosswalk_file)
music <- csv(music_feature_file)
mapping <- csv(mapping_feature_file)
stopifnot(!anyDuplicated(annotation$gene_id), !anyDuplicated(crosswalk$matrix_feature),
          !anyDuplicated(music[c("bulk_stage_hpf", "gene")]),
          !anyDuplicated(mapping[c("stage_hpf", "replicate_id", "gene")]))
collapse <- function(x) paste(unique(x[!is.na(x)]), collapse = ";")

identity <- bind_rows(lapply(genes, function(symbol) {
  a <- annotation[!is.na(annotation$preferred_symbol) & annotation$preferred_symbol == symbol, ]
  r <- crosswalk[crosswalk$original_symbol == symbol, ]
  # No lowercasing, aliases, suffix removal, manual ID choices or duplicate collapse.
  gene_id <- if (nrow(a) == 1L) a$gene_id else NA_character_
  in_music <- !is.na(gene_id) & music$gene == gene_id
  in_mapping <- !is.na(gene_id) & mapping$gene == gene_id
  tibble(gene_symbol = symbol, panel = ifelse(symbol %in% g_genes, "Fig3_G", "Fig4_D_or_spatial_heatmaps"),
         gene_id = gene_id, n_exact_bulk_symbol_matches = nrow(a),
         bulk_symbol_source = collapse(a$preferred_symbol_source),
         bulk_external_gene_name = collapse(a$external_gene_name),
         n_exact_reference_symbol_rows = nrow(r), reference_feature = collapse(r$reference_feature),
         original_reference_symbol = collapse(r$original_symbol), reference_matrix_feature = collapse(r$matrix_feature),
         reference_match_status = collapse(r$match_status), reference_bulk_gene_id = collapse(r$bulk_gene_id),
         reference_ID_evidence = collapse(r$match_evidence),
         reference_and_bulk_ID_agree = if (nrow(r) == 1L && !is.na(r$bulk_gene_id)) identical(r$bulk_gene_id, gene_id) else NA,
         in_revised_music_fitting_features = any(in_music),
         revised_music_stages_hpf = collapse(sort(unique(music$bulk_stage_hpf[in_music]))),
         in_revised_mapping_fitting_features = any(in_mapping),
         revised_mapping_stage_replicate_pools = collapse(paste(mapping$stage_hpf[in_mapping], mapping$replicate_id[in_mapping], sep = "_")),
         not_selected_as_fitting_feature_in_either = !any(in_music) && !any(in_mapping),
         eligible_for_G_feature_unused_star = symbol %in% g_genes && !any(in_music) && !any(in_mapping),
         interpretation = "Unused means not selected as a fitting feature. Full-reference counts/common-gene totals can still enter normalization; not an independent-sample validation.")
}))
write_csv(identity, file.path(source_dir, "display_gene_identity_and_feature_usage.csv"))

stopifnot(
  nrow(identity) == length(genes),
  identical(identity$gene_symbol, genes),
  all(identity$n_exact_bulk_symbol_matches == 1L), !anyNA(identity$gene_id), !anyDuplicated(identity$gene_id),
  all(identity$n_exact_reference_symbol_rows == 1L), all(identity$reference_and_bulk_ID_agree),
  all(c(music$gene, mapping$gene) %in% crosswalk$bulk_gene_id[!is.na(crosswalk$bulk_gene_id)])
)

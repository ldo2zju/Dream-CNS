root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
reference_file <- file.path(model_dir, "annotation_corrected/Raj2020_24hpf_2dpf_3dpf_annotation_corrected_reference.rds")
feature_map_file <- file.path(root_dir, "reference/GSE158142_zf_head_Seurat_v5_feature_name_map.csv")
annotation_file <- file.path(root_dir, "reference/gene_annotation_from_dgelist_and_manual_markers.csv")
count_dir <- file.path(root_dir, "bulk")
sample_manifest_file <- file.path(root_dir, "bulk/bulk_sample_manifest.csv")
output_dir <- file.path(model_dir, "inputs")

suppressPackageStartupMessages({library(Matrix); library(readr); library(dplyr); library(stringr)})
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
count_files <- sort(list.files(count_dir, pattern = "_counts[.]csv$", full.names = TRUE))
stopifnot(length(count_files) == 6L, all(file.exists(c(reference_file, feature_map_file, annotation_file, sample_manifest_file))))
input_files <- c(reference_file, feature_map_file, annotation_file, sample_manifest_file, count_files)
input_md5 <- tools::md5sum(input_files)

# ---- Read the six original bulk matrices without symbol collapsing. ----
tables <- lapply(count_files, function(path) {
  x <- read_csv(path, show_col_types = FALSE, name_repair = "minimal")
  names(x)[1] <- "gene_id"
  stopifnot(!anyNA(x$gene_id), all(nzchar(x$gene_id)), !anyDuplicated(x$gene_id), !anyDuplicated(names(x)))
  values <- as.matrix(x[, -1]); storage.mode(values) <- "double"
  stopifnot(all(is.finite(values)), all(values >= 0), all(values == round(values)))
  list(ids = x$gene_id, values = values, source_file = path)
})
bulk_ids <- sort(unique(unlist(lapply(tables, `[[`, "ids"), use.names = FALSE)))
bulk_samples <- unlist(lapply(tables, function(x) colnames(x$values)), use.names = FALSE)
stopifnot(length(bulk_samples) == 192L, !anyDuplicated(bulk_samples), all(grepl("^ENSDARG[0-9]+$", bulk_ids)))
bulk_counts <- matrix(0, nrow = length(bulk_ids), ncol = length(bulk_samples), dimnames = list(bulk_ids, bulk_samples))
bulk_file_qc <- lapply(tables, function(x) {
  bulk_counts[match(x$ids, bulk_ids), colnames(x$values)] <<- x$values
  data.frame(source_file = x$source_file, genes = length(x$ids), samples = ncol(x$values), counts = sum(x$values), missing_union_rows_filled_zero = length(setdiff(bulk_ids, x$ids)))
})
stopifnot(sum(bulk_counts) == sum(vapply(tables, function(x) sum(x$values), numeric(1))))
rm(tables)

# ---- Same explicit sample parser and replicate assignment as the old workflow. ----
manifest <- tibble(sample = colnames(bulk_counts)) %>%
  mutate(sample_std = str_replace(sample, "^S72h_", "S72_"),
         stage_hpf = as.integer(str_match(sample_std, "^S([0-9]+)_")[, 2]),
         embryo_batch = as.integer(str_match(sample_std, "^S[0-9]+_([0-9]+)_")[, 2]),
         section = as.integer(str_match(sample_std, "^S[0-9]+_[0-9]+_([0-9]+)_")[, 2]),
         region = str_match(sample_std, "_([LR][12])$")[, 2],
         side = str_sub(region, 1, 1),
         medial_lateral = if_else(str_sub(region, 2, 2) == "1", "inner", "outer")) %>%
  group_by(stage_hpf) %>%
  mutate(replicate_id = match(embryo_batch, sort(unique(embryo_batch))),
         spatial_position = paste0("S", section, "_", region),
         sample_label = paste0(stage_hpf, " hpf S", section, " ", region, " replicate ", replicate_id)) %>%
  ungroup() %>% arrange(stage_hpf, replicate_id, section, factor(region, levels = c("L2", "L1", "R1", "R2")))
stopifnot(!anyNA(manifest), identical(sort(unique(manifest$stage_hpf)), c(22L, 48L, 72L)),
          all(table(manifest$stage_hpf) == 64L), all(table(manifest$stage_hpf, manifest$replicate_id) == 32L),
          all(table(manifest$stage_hpf, manifest$section) == 8L), !anyDuplicated(manifest$sample))
sample_manifest <- read_csv(sample_manifest_file, show_col_types = FALSE)
stopifnot(identical(manifest$sample, sample_manifest$sample),
          all(manifest$stage_hpf == sample_manifest$stage_hpf), all(manifest$replicate_id == sample_manifest$replicate_id),
          all(manifest$section == sample_manifest$section), identical(manifest$region, sample_manifest$region))
bulk_counts <- bulk_counts[, manifest$sample, drop = FALSE]

# ---- Exact original-symbol match; explicitly record manual symbol provenance. ----
annotation <- read_csv(annotation_file, show_col_types = FALSE, col_types = cols(.default = col_character())) %>%
  mutate(across(everything(), ~na_if(.x, "")))
stopifnot(!anyDuplicated(annotation$gene_id), !anyNA(annotation$gene_id))
annotation <- annotation %>%
  mutate(preferred_symbol = coalesce(manual_symbol, external_gene_name, gene_label, gene_id),
         preferred_symbol_source = case_when(!is.na(manual_symbol) ~ "manual_symbol", !is.na(external_gene_name) ~ "external_gene_name", !is.na(gene_label) ~ "gene_label", TRUE ~ "gene_id"),
         manual_overrides_external = !is.na(manual_symbol) & !is.na(external_gene_name) & manual_symbol != external_gene_name)
bulk_annotation <- tibble(gene_id = bulk_ids) %>% left_join(annotation, by = "gene_id") %>%
  mutate(preferred_symbol = coalesce(preferred_symbol, gene_id), preferred_symbol_source = coalesce(preferred_symbol_source, "unannotated_gene_id"))
symbol_to_ids <- split(bulk_annotation$gene_id, bulk_annotation$preferred_symbol)

ref <- readRDS(reference_file)
stopifnot(inherits(ref$counts, "sparseMatrix"), nrow(ref$counts) == 23049L, ncol(ref$counts) == 41953L,
          identical(colnames(ref$counts), ref$metadata$cell), !anyDuplicated(rownames(ref$counts)))
old_reference_features <- rownames(ref$counts)
fmap <- read_csv(feature_map_file, show_col_types = FALSE) %>% distinct(feature_name, original_feature_name)
stopifnot(!anyDuplicated(fmap$feature_name))
original_symbols <- fmap$original_feature_name[match(old_reference_features, fmap$feature_name)]
stopifnot(!anyNA(original_symbols), !anyDuplicated(original_symbols))
matched_ids <- lapply(original_symbols, function(s) symbol_to_ids[[s]])
n_matches <- lengths(matched_ids)
candidate_id <- vapply(matched_ids, function(x) if (length(x) == 1L) x else NA_character_, character(1))
duplicate_target <- !is.na(candidate_id) & (duplicated(candidate_id) | duplicated(candidate_id, fromLast = TRUE))
match_status <- ifelse(n_matches == 0L, "no_exact_symbol_match", ifelse(n_matches > 1L, "ambiguous_bulk_symbol", "exact_symbol_unique_bulk_id"))
match_status[duplicate_target] <- "multiple_reference_features_same_bulk_id"
accepted <- match_status == "exact_symbol_unique_bulk_id"
new_features <- ifelse(accepted, candidate_id, paste0("REF_ONLY::", original_symbols))
stopifnot(!anyDuplicated(new_features), sum(accepted) > 1000L)
crosswalk <- tibble(reference_feature = old_reference_features, original_symbol = original_symbols,
                    matrix_feature = new_features, bulk_gene_id = ifelse(accepted, candidate_id, NA_character_),
                    match_status = match_status, display_symbol = original_symbols,
                    candidate_bulk_gene_ids = vapply(matched_ids, paste, collapse = ";", character(1)),
                    symbol_source = bulk_annotation$preferred_symbol_source[match(candidate_id, bulk_annotation$gene_id)],
                    match_evidence = ifelse(accepted, "case-sensitive original symbol; unique bulk stable ID; original reference ID NOT independently verified", "retained in reference; excluded from cross-source matching"))
crosswalk$display_symbol[accepted] <- bulk_annotation$preferred_symbol[match(candidate_id[accepted], bulk_annotation$gene_id)]

# Row-name assignment does not alter sparse entries, dimensions or cell order.
before_counts <- sum(ref$counts)
rownames(ref$counts) <- new_features
ref$feature_crosswalk <- crosswalk
ref$gene_identity_note <- "All original features retained. Accepted IDs are exact-symbol-supported, not independently verified original reference gene IDs. No lowercase conversion, suffix removal, ambiguous-ID choice or row merging."
saveRDS(ref, file.path(output_dir, "reference_identity_preserved.rds"), compress = TRUE)
saveRDS(bulk_counts, file.path(output_dir, "bulk_counts_by_gene_id.rds"), compress = TRUE)
write_csv(manifest, file.path(output_dir, "bulk_sample_manifest.csv"))
write_csv(crosswalk, file.path(output_dir, "gene_crosswalk.csv"))
write_csv(bulk_annotation, file.path(output_dir, "bulk_gene_annotation_provenance.csv"))
write_csv(bulk_annotation %>% filter(preferred_symbol_source == "manual_symbol"), file.path(output_dir, "manual_symbol_provenance.csv"))
write_csv(bind_rows(bulk_file_qc), file.path(output_dir, "bulk_file_QA.csv"))

# ---- Audit quantities and round-trip integrity. ----
old_clean <- tolower(gsub("\\s+", "", sub(" \\(.*\\)$", "", old_reference_features)))
old_dropped <- duplicated(old_clean)
crosswalk$previously_dropped_by_clean <- old_dropped
write_csv(crosswalk[old_dropped, ], file.path(output_dir, "previously_dropped_feature_resolution.csv"))
verified <- readRDS(file.path(output_dir, "reference_identity_preserved.rds"))
stopifnot(identical(verified$counts@x, ref$counts@x), identical(verified$counts@i, ref$counts@i),
          identical(verified$counts@p, ref$counts@p), identical(verified$metadata, ref$metadata),
          identical(dimnames(verified$counts), dimnames(ref$counts)), sum(verified$counts) == before_counts,
          identical(tools::md5sum(input_files), input_md5))
qa <- tibble(metric = c("reference_features_preserved", "reference_cells_preserved", "reference_total_counts", "bulk_gene_ID_rows", "bulk_samples", "bulk_total_counts", "exact_symbol_unique_ID_matches", "unresolved_reference_features_preserved", "ambiguous_bulk_symbol_reference_rows", "multiple_reference_features_same_target", "reference_count_mass_on_matched_rows", "reference_matched_count_fraction", "previously_dropped_features_preserved", "previously_dropped_features_now_exact_matched", "manual_symbol_bulk_genes", "manual_override_external_bulk_genes", "accepted_reference_matches_using_manual_symbol", "accepted_reference_matches_manual_differs_external", "all_production_input_hashes_unchanged", "roundtrip_count_values_and_metadata_identical", "sample_parser_agrees_with_sample_manifest"),
              value = as.character(c(nrow(ref$counts), ncol(ref$counts), before_counts, nrow(bulk_counts), ncol(bulk_counts), sum(bulk_counts), sum(accepted), sum(!accepted), sum(match_status == "ambiguous_bulk_symbol"), sum(duplicate_target), sum(ref$counts[accepted, , drop = FALSE]), sum(ref$counts[accepted, , drop = FALSE]) / before_counts, sum(old_dropped), sum(old_dropped & accepted), sum(bulk_annotation$preferred_symbol_source == "manual_symbol"), sum(bulk_annotation$manual_overrides_external, na.rm = TRUE), sum(crosswalk$symbol_source[accepted] == "manual_symbol", na.rm = TRUE), sum(bulk_annotation$manual_overrides_external[match(candidate_id[accepted], bulk_annotation$gene_id)], na.rm = TRUE), TRUE, TRUE, TRUE)))
write_csv(qa, file.path(output_dir, "gene_identity_QA.csv"))
write_csv(tibble(path = names(input_md5), md5_before = unname(input_md5), md5_after = unname(tools::md5sum(input_files))), file.path(output_dir, "input_file_integrity.csv"))
print(qa, n = Inf)
message("Identity-preserving inputs written: ", output_dir, "\nNo cell filtering, count merging, normalization or model fitting was performed.")

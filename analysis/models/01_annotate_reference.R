root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
atlas_dir <- file.path(root_dir, "reference")
cluster_file <- file.path(atlas_dir, "GSE158142_Raj2020_author_cluster_annotation_table.csv")
cell_file <- file.path(atlas_dir, "GSE158142_Raj2020_author_annotated_cell_metadata.csv")
reference_file <- file.path(root_dir, "reference", "Raj2020_24hpf_2dpf_3dpf_music_reference.rds")
rules_file <- file.path(root_dir, "reference/annotation_target_review.csv")
broad_file <- file.path(root_dir, "reference", "B_program_to_broad_family_mapping.csv")
output_dir <- file.path(model_dir, "annotation_corrected")
output_rds <- file.path(output_dir, "Raj2020_24hpf_2dpf_3dpf_annotation_corrected_reference.rds")

suppressPackageStartupMessages({
  library(Matrix)
  library(readr)
  library(dplyr)
  library(digest)
})
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
input_files <- c(cluster_file, cell_file, reference_file, rules_file, broad_file)
stopifnot(all(file.exists(input_files)), !output_rds %in% input_files)
input_md5 <- tools::md5sum(input_files)

# ---- Explicit stage-cluster crosswalk, not substring-priority annotation. ----
clusters <- read_csv(cluster_file, show_col_types = FALSE)
cells <- read_csv(cell_file, show_col_types = FALSE)
rules <- read_csv(rules_file, show_col_types = FALSE)
matched_stages <- c("24hpf", "2dpf", "3dpf")
stopifnot(setequal(clusters$ref_stage, matched_stages), setequal(cells$ref_stage, matched_stages),
          setequal(rules$ref_stage, matched_stages), nrow(clusters) == 201L, nrow(cells) == 41953L,
          !anyDuplicated(clusters$raj2020_stage_cluster_id),
          !anyDuplicated(cells$cell), !anyDuplicated(rules$stage_cluster_id))
rule_index <- match(rules$stage_cluster_id, clusters$raj2020_stage_cluster_id)
stopifnot(!anyNA(rule_index),
          identical(rules$source_fine, clusters$raj2020_assigned_cell_type[rule_index]),
          identical(rules$old_anatomy, clusters$raj2020_anatomical_group[rule_index]),
          identical(rules$old_parent, clusters$raj2020_deconvolution_group[rule_index]),
          all(rules$n_cells == clusters$n_cells_in_merged_object[rule_index]))

crosswalk <- clusters %>%
  rename(original_anatomical_group = raj2020_anatomical_group,
         original_deconvolution_group = raj2020_deconvolution_group) %>%
  mutate(raj2020_anatomical_group = original_anatomical_group,
         raj2020_deconvolution_group = original_deconvolution_group,
         revision_reason = "Unchanged from previous local grouping; not a new biological validation",
         revision_evidence = NA_character_, revision_caveat = NA_character_)
crosswalk$raj2020_anatomical_group[rule_index] <- rules$recommended_anatomy
crosswalk$raj2020_deconvolution_group[rule_index] <- rules$recommended_parent
crosswalk$revision_reason[rule_index] <- rules$review_reason
crosswalk$revision_evidence[rule_index] <- rules$evidence
crosswalk$revision_caveat[rule_index] <- rules$remaining_ambiguity
crosswalk$annotation_changed <- with(crosswalk,
  original_anatomical_group != raj2020_anatomical_group |
    original_deconvolution_group != raj2020_deconvolution_group)
stopifnot(setequal(which(crosswalk$annotation_changed), rule_index))

broad_map <- read_csv(broad_file, show_col_types = FALSE) %>%
  bind_rows(tibble(cell_group = c("Pharyngeal arch/craniofacial", "Ambiguous/mixed"),
                   broad_family = c("Craniofacial/pharyngeal", "Other/non-neural")))
stopifnot(!anyDuplicated(broad_map$cell_group))
crosswalk$broad_family <- broad_map$broad_family[
  match(crosswalk$raj2020_deconvolution_group, broad_map$cell_group)]
stopifnot(!anyNA(crosswalk$broad_family))

# Preserve the exact author fine labels and cell IDs in the stage-matched atlas metadata.
cell_index <- match(cells$raj2020_stage_cluster_id, crosswalk$raj2020_stage_cluster_id)
stopifnot(!anyNA(cell_index),
          identical(cells$raj2020_assigned_cell_type, crosswalk$raj2020_assigned_cell_type[cell_index]),
          identical(cells$raj2020_deconvolution_group, crosswalk$original_deconvolution_group[cell_index]))
corrected_cells <- cells %>%
  rename(original_anatomical_group = raj2020_anatomical_group,
         original_deconvolution_group = raj2020_deconvolution_group)
for (field in c("raj2020_anatomical_group", "raj2020_deconvolution_group", "broad_family",
                "annotation_changed", "revision_reason")) {
  corrected_cells[[field]] <- crosswalk[[field]][cell_index]
}

# ---- Correct only metadata of the minimal reference. Keep every raw feature. ----
message("Reading the existing minimal reference; no QC or count transformation...")
ref <- readRDS(reference_file)
original_metadata <- ref$metadata
counts_hash <- digest(ref$counts, algo = "xxhash64")
ref_index <- match(original_metadata$cell, corrected_cells$cell)
stopifnot(!anyNA(ref_index), ncol(ref$counts) == 41953L, nrow(ref$counts) == 23049L,
          identical(colnames(ref$counts), original_metadata$cell),
          identical(original_metadata$ref_stage, corrected_cells$ref_stage[ref_index]),
          identical(original_metadata$raj2020_assigned_cell_type,
                    corrected_cells$raj2020_assigned_cell_type[ref_index]),
          identical(original_metadata$raj2020_deconvolution_group,
                    corrected_cells$original_deconvolution_group[ref_index]))
for (field in c("raj2020_stage_cluster_id", "original_anatomical_group", "original_deconvolution_group",
                "raj2020_anatomical_group", "raj2020_deconvolution_group", "broad_family",
                "annotation_changed", "revision_reason")) {
  ref$metadata[[field]] <- corrected_cells[[field]][ref_index]
}
ref$annotation_revision <- list(
  version = "20260929_annotation_only",
  status = "annotation_corrected_gene_identity_pending",
  original_reference = reference_file,
  crosswalk = file.path(output_dir, "cluster_crosswalk_stage_matched.csv"),
  qc_policy = "Author-published retained cells unchanged; no new QC filtering",
  gene_policy = "All 23049 original feature rows retained; no lowercase/dedup or aggregation",
  downstream_policy = "Not yet activated. Do not use old clean_gene/!duplicated preprocessing unchanged."
)
stopifnot(identical(ref$metadata$cell, original_metadata$cell),
          identical(ref$metadata$reference_donor, original_metadata$reference_donor),
          identical(ref$metadata$raj2020_assigned_cell_type, original_metadata$raj2020_assigned_cell_type),
          identical(digest(ref$counts, algo = "xxhash64"), counts_hash))

write_csv(crosswalk, file.path(output_dir, "cluster_crosswalk_stage_matched.csv"))
write_csv(filter(crosswalk, annotation_changed), file.path(output_dir, "changed_clusters.csv"))
write_csv(corrected_cells, file.path(output_dir, "atlas_cell_metadata_corrected.csv.gz"))
write_csv(ref$metadata, file.path(output_dir, "reference_cell_metadata_corrected.csv.gz"))
write_csv(broad_map, file.path(output_dir, "program_to_broad_family_corrected.csv"))
write_csv(count(ref$metadata, ref_stage, original_deconvolution_group, raj2020_deconvolution_group,
                revision_reason, annotation_changed, name = "n_reference_cells"),
          file.path(output_dir, "reference_group_changes.csv"))
write_csv(count(ref$metadata, ref_stage, raj2020_deconvolution_group, name = "n_reference_cells"),
          file.path(output_dir, "reference_stage_group_counts.csv"))
saveRDS(ref, output_rds, compress = TRUE)

# Read back the actual saved object, including all sparse counts, once.
rm(ref)
invisible(gc())
saved <- readRDS(output_rds)
qa <- tibble(
  check = c("All 201 stage-matched cluster keys covered", "All stage-matched atlas cells retained", "All prepared cells retained",
            "All raw feature rows retained", "Saved counts and names unchanged", "Author fine labels unchanged",
            "Donor labels unchanged", "Only reviewed cluster groups changed", "Original input files unchanged"),
  pass = c(nrow(crosswalk) == 201L, nrow(corrected_cells) == 41953L,
           identical(saved$metadata$cell, original_metadata$cell), nrow(saved$counts) == 23049L,
           identical(digest(saved$counts, algo = "xxhash64"), counts_hash),
           identical(saved$metadata$raj2020_assigned_cell_type, original_metadata$raj2020_assigned_cell_type),
           identical(saved$metadata$reference_donor, original_metadata$reference_donor),
           setequal(which(crosswalk$annotation_changed), rule_index),
           identical(unname(tools::md5sum(input_files)), unname(input_md5))))
write_csv(qa, file.path(output_dir, "revision_validation.csv"))
write_csv(tibble(file = input_files, md5 = unname(input_md5)), file.path(output_dir, "input_checksums.csv"))
stopifnot(all(qa$pass))
message("Annotation-only reference saved: ", output_rds)
message("Current reference cells with changed groups: ", sum(saved$metadata$annotation_changed))
message("No MuSiC, mapping, Monocle or figure recomputation has been performed.")
print(qa)

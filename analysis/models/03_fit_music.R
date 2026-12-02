suppressPackageStartupMessages({
  library(Matrix)
  library(Biobase)
  library(MuSiC)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
})

model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
input_dir <- file.path(model_dir, "inputs")
output_dirs <- c(
  full_reference = file.path(model_dir, "music"),
  marker_only_control = file.path(model_dir, "control_marker_only_music")
)
stage_reference_map <- c(`22` = "24hpf", `48` = "2dpf", `72` = "3dpf")
configuration <- list(
  algorithm_version = "revised-music-v1",
  annotation_column = "raj2020_deconvolution_group",
  max_cells_per_celltype = 450L,
  minimum_cells_per_celltype = 20L,
  markers_per_celltype = 70L,
  minimum_marker_specificity = 0.25,
  minimum_marker_log2_cpm = 1,
  seed = 20260719L,
  proportion_sum_tolerance = 1e-8
)

assert_that <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
}

validate_counts <- function(counts, label) {
  assert_that(length(dim(counts)) == 2L, paste(label, "must be a matrix."))
  assert_that(!is.null(rownames(counts)) && !is.null(colnames(counts)),
              paste(label, "requires named rows and columns."))
  assert_that(!anyNA(rownames(counts)) && !anyDuplicated(rownames(counts)) &&
                all(nzchar(rownames(counts))) &&
                !anyNA(colnames(counts)) && !anyDuplicated(colnames(counts)),
              paste(label, "has missing/duplicated identifiers."))
  values <- if (inherits(counts, "sparseMatrix")) counts@x else counts
  assert_that(all(is.finite(values)) && all(values >= 0),
              paste(label, "contains nonfinite or negative counts; not replaced."))
  assert_that(all(Matrix::colSums(counts) > 0),
              paste(label, "contains a zero-library column."))
  invisible(TRUE)
}

balance_reference_cells <- function(metadata, maximum_per_celltype,
                                    minimum_per_celltype, seed) {
  set.seed(seed)
  annotation_column <- configuration$annotation_column
  eligible_groups <- metadata %>%
    count(.data[[annotation_column]], name = "n_cells") %>%
    filter(n_cells >= minimum_per_celltype) %>% pull(all_of(annotation_column))
  eligible <- metadata %>% filter(.data[[annotation_column]] %in% eligible_groups)
  donor_target <- max(20L, ceiling(maximum_per_celltype /
                                  max(1L, n_distinct(eligible$reference_donor))))
  eligible %>%
    group_by(.data[[annotation_column]], reference_donor) %>%
    group_modify(~slice_sample(.x, n = min(nrow(.x), donor_target))) %>%
    ungroup() %>% group_by(.data[[annotation_column]]) %>%
    group_modify(~slice_sample(.x, n = min(nrow(.x), maximum_per_celltype))) %>%
    ungroup()
}

make_signature_log2_cpm <- function(counts, labels) {
  labels <- factor(labels)
  design <- sparse.model.matrix(~0 + labels)
  colnames(design) <- levels(labels)
  pseudobulk <- counts %*% design
  library_size <- Matrix::colSums(pseudobulk)
  assert_that(all(library_size > 0), "A reference group has a zero library.")
  log2(as.matrix(t(t(pseudobulk) / (library_size / 1e6))) + 1)
}

rank_reference_markers <- function(signature_log2_cpm, common_genes,
                                   top_n = 70L, minimum_specificity = 0.25,
                                   minimum_expression = 1) {
  signature <- signature_log2_cpm[
    intersect(rownames(signature_log2_cpm), common_genes), , drop = FALSE
  ]
  signature <- signature[rowSums(signature > 0) > 0, , drop = FALSE]
  bind_rows(lapply(seq_len(ncol(signature)), function(i) {
    maximum_other <- if (ncol(signature) == 1L) rep(0, nrow(signature)) else
      apply(signature[, -i, drop = FALSE], 1, max)
    tibble(cell_group = colnames(signature)[i], gene = rownames(signature),
           group_log2_cpm = signature[, i],
           max_other_group_log2_cpm = maximum_other,
           specificity_delta = signature[, i] - maximum_other) %>%
      filter(group_log2_cpm >= minimum_expression,
             specificity_delta >= minimum_specificity) %>%
      arrange(desc(specificity_delta), desc(group_log2_cpm)) %>%
      slice_head(n = top_n) %>% mutate(marker_rank = row_number())
  }))
}

make_eset <- function(counts, pheno) {
  pheno <- as.data.frame(pheno)[colnames(counts), , drop = FALSE]
  assert_that(identical(rownames(pheno), colnames(counts)),
              "ExpressionSet sample/cell metadata are not aligned.")
  ExpressionSet(assayData = as.matrix(counts),
                phenoData = AnnotatedDataFrame(pheno))
}

validate_proportions <- function(proportions, expected_samples, expected_groups) {
  assert_that(is.matrix(proportions) && is.numeric(proportions),
              "MuSiC weighted proportions are not a numeric matrix.")
  assert_that(identical(rownames(proportions), expected_samples),
              "MuSiC returned unexpected sample identities/order.")
  assert_that(!anyDuplicated(colnames(proportions)) &&
                setequal(colnames(proportions), expected_groups),
              "MuSiC excluded or changed a selected reference group; inspect raw fit.")
  assert_that(all(is.finite(proportions)) && all(proportions >= 0),
              "MuSiC returned nonfinite/negative proportions; raw fit retained, no zero replacement.")
  assert_that(all(abs(rowSums(proportions) - 1) <=
                    configuration$proportion_sum_tolerance),
              "MuSiC proportions do not sum to one; raw fit retained, no renormalization.")
  invisible(TRUE)
}

sample_diagnostics <- function(fit, samples, bulk_marker_counts, bulk_stage,
                               variant, elapsed_seconds) {
  proportions <- fit$Est.prop.weighted
  tibble(
    sample = samples, stage_hpf = bulk_stage, model_variant = variant,
    n_positive_fitting_markers = Matrix::colSums(bulk_marker_counts > 0),
    fraction_sum = rowSums(proportions),
    minimum_fraction = apply(proportions, 1, min),
    maximum_fraction = apply(proportions, 1, max),
    n_nonfinite_fractions = rowSums(!is.finite(proportions)),
    n_negative_fractions = rowSums(proportions < 0, na.rm = TRUE),
    r_squared = unname(fit$r.squared.full[samples]),
    n_nonfinite_variances = rowSums(!is.finite(fit$Var.prop)),
    n_negative_variances = rowSums(fit$Var.prop < 0, na.rm = TRUE),
    elapsed_stage_seconds = elapsed_seconds,
    convergence_status = "not returned by MuSiC::music_prop 0.2.0"
  )
}

prepare_stage <- function(bulk_stage, reference_counts, reference_meta,
                          bulk_counts, gene_crosswalk, stage_dir) {
  matched_stage <- unname(stage_reference_map[as.character(bulk_stage)])
  stage_seed <- configuration$seed + bulk_stage
  stage_meta <- reference_meta %>% filter(ref_stage == .env$matched_stage)
  selected <- balance_reference_cells(
    stage_meta, configuration$max_cells_per_celltype,
    configuration$minimum_cells_per_celltype, stage_seed
  ) %>% mutate(deconv_label = factor(.data[[configuration$annotation_column]]),
               music_reference_stage = matched_stage, bulk_stage_hpf = bulk_stage,
               selection_seed = stage_seed)
  assert_that(nrow(selected) > 0 && nlevels(selected$deconv_label) > 1L,
              paste("Insufficient reference groups for", bulk_stage, "hpf."))
  counts <- reference_counts[, selected$cell, drop = FALSE]
  common_genes <- intersect(rownames(counts), rownames(bulk_counts))
  signature <- make_signature_log2_cpm(counts, selected$deconv_label)
  markers <- rank_reference_markers(
    signature, common_genes, configuration$markers_per_celltype,
    configuration$minimum_marker_specificity, configuration$minimum_marker_log2_cpm
  )
  features <- intersect(unique(markers$gene), common_genes)
  assert_that(length(features) >= 100L, paste("Too few markers for", bulk_stage, "hpf."))
  markers <- markers %>% mutate(bulk_stage_hpf = bulk_stage,
                                reference_stage = matched_stage,
                                used_in_music = gene %in% features, .before = 1) %>%
    left_join(gene_crosswalk %>% select(matrix_feature, display_symbol),
              by = c("gene" = "matrix_feature"), relationship = "many-to-one")
  reference_cells <- selected %>%
    count(bulk_stage_hpf, music_reference_stage, deconv_label, name = "n_cells_used") %>%
    rename(cell_group = deconv_label)
  eligibility <- stage_meta %>%
    count(.data[[configuration$annotation_column]], name = "n_available") %>%
    rename(cell_group = all_of(configuration$annotation_column)) %>%
    left_join(reference_cells %>% select(cell_group, n_cells_used), by = "cell_group") %>%
    mutate(n_cells_used = coalesce(n_cells_used, 0L),
           eligible_minimum20 = n_available >= configuration$minimum_cells_per_celltype,
           bulk_stage_hpf = bulk_stage, reference_stage = matched_stage)
  write_csv(selected, file.path(stage_dir, paste0("reference_cells_selected_for_", bulk_stage, "hpf.csv.gz")))
  write_csv(markers, file.path(stage_dir, paste0("reference_markers_", bulk_stage, "hpf.csv")))
  write_csv(eligibility, file.path(stage_dir, paste0("reference_group_eligibility_", bulk_stage, "hpf.csv")))
  list(counts = counts, selected = selected, features = features, markers = markers,
       reference_cells = reference_cells, common_genes = common_genes,
       reference_stage = matched_stage)
}

fit_stage <- function(stage, bulk_stage, bulk_counts, bulk_meta, variant, output_dir) {
  stage_dir <- file.path(output_dir, "stage_results")
  prefix <- paste0(bulk_stage, "hpf")
  files <- c(
    raw_fit = file.path(stage_dir, paste0("music_fit_raw_", prefix, ".rds")),
    proportions = file.path(stage_dir, paste0("music_deconvolution_", prefix, "_long.csv")),
    diagnostics = file.path(stage_dir, paste0("music_sample_diagnostics_", prefix, ".csv")),
    qc = file.path(stage_dir, paste0("music_fit_QC_", prefix, ".csv"))
  )
  completed_path <- file.path(stage_dir, paste0("completed_", prefix, ".rds"))
  selection <- list(cells = stage$selected$cell, features = stage$features)
  if (file.exists(completed_path)) {
    completed <- readRDS(completed_path)
    assert_that(identical(completed$selection, selection) && all(file.exists(files)),
                paste("Completed stage has changed/missing inputs or outputs:", variant, prefix))
    assert_that(identical(unname(tools::md5sum(files)), completed$output_md5),
                paste("Completed output changed:", variant, prefix))
    message("Reuse completed ", variant, " ", prefix)
    return(invisible(NULL))
  }
  stage_samples <- bulk_meta$sample[bulk_meta$stage_hpf == bulk_stage]
  bulk_marker_counts <- bulk_counts[stage$features, stage_samples, drop = FALSE]
  assert_that(all(Matrix::colSums(bulk_marker_counts) > 0),
              "A bulk sample has no positive selected marker counts.")
  reference_pheno <- stage$selected %>%
    select(cell, deconv_label, reference_donor, music_reference_stage, bulk_stage_hpf) %>%
    column_to_rownames("cell")
  sc_counts <- if (variant == "full_reference") stage$counts else
    stage$counts[stage$features, , drop = FALSE]
  message("Fit ", variant, " ", prefix, ": ", nrow(sc_counts), " reference genes; ",
          ncol(sc_counts), " cells; ", length(stage$features), " fitting markers.")
  start_time <- proc.time()[["elapsed"]]
  fit <- MuSiC::music_prop(
    bulk.eset = make_eset(bulk_marker_counts,
                          data.frame(sample_id = stage_samples, row.names = stage_samples)),
    sc.eset = make_eset(sc_counts, reference_pheno),
    clusters = "deconv_label", samples = "reference_donor",
    markers = stage$features, verbose = TRUE, normalize = FALSE
  )
  elapsed <- proc.time()[["elapsed"]] - start_time
  # Save before validation: an invalid fit remains inspectable, never silently fixed.
  saveRDS(fit, files[["raw_fit"]], compress = TRUE)
  diagnostics <- sample_diagnostics(fit, stage_samples, bulk_marker_counts,
                                    bulk_stage, variant, elapsed)
  write_csv(diagnostics, files[["diagnostics"]])
  proportions <- fit$Est.prop.weighted
  validate_proportions(proportions, stage_samples, levels(stage$selected$deconv_label))
  result <- as_tibble(proportions, rownames = "sample") %>%
    pivot_longer(-sample, names_to = "cell_group", values_to = "estimated_fraction") %>%
    mutate(stage_hpf = bulk_stage, reference_stage = stage$reference_stage, .before = 2) %>%
    left_join(bulk_meta, by = c("sample", "stage_hpf"), relationship = "many-to-one")
  qc <- tibble(
    bulk_stage_hpf = bulk_stage, reference_stage = stage$reference_stage,
    model_variant = variant, n_bulk_samples = length(stage_samples),
    n_reference_cells = ncol(sc_counts), n_reference_input_genes = nrow(sc_counts),
    n_reference_celltypes = nlevels(stage$selected$deconv_label),
    n_common_genes = length(stage$common_genes), n_music_features = length(stage$features),
    n_fitting_genes_returned = nrow(fit$Weight.gene),
    minimum_row_sum = min(rowSums(proportions)), maximum_row_sum = max(rowSums(proportions)),
    minimum_fraction = min(proportions), maximum_fraction = max(proportions),
    elapsed_seconds = elapsed, all_fractions_valid = TRUE,
    n_nonfinite_r_squared = sum(!is.finite(fit$r.squared.full)),
    n_nonfinite_variances = sum(!is.finite(fit$Var.prop)),
    n_negative_variances = sum(fit$Var.prop < 0, na.rm = TRUE)
  )
  write_csv(result, files[["proportions"]])
  write_csv(qc, files[["qc"]])
  saveRDS(list(selection = selection, output_md5 = unname(tools::md5sum(files)),
               finished = as.character(Sys.time())), completed_path)
  rm(fit, sc_counts, proportions)
  gc(verbose = FALSE)
  invisible(NULL)
}

combine_results <- function(output_dir, variant, all_markers, all_features,
                            all_reference_cells, bulk_meta, run_contract) {
  stage_dir <- file.path(output_dir, "stage_results")
  read_stage <- function(prefix, suffix) bind_rows(lapply(names(stage_reference_map), function(s) {
    read_csv(file.path(stage_dir, paste0(prefix, s, "hpf", suffix)), show_col_types = FALSE)
  }))
  results <- read_stage("music_deconvolution_", "_long.csv")
  qc <- read_stage("music_fit_QC_", ".csv")
  diagnostics <- read_stage("music_sample_diagnostics_", ".csv")
  replicate_mean <- results %>%
    group_by(stage_hpf, reference_stage, section, region, side, medial_lateral,
             spatial_position, cell_group) %>%
    summarise(mean_fraction = mean(estimated_fraction), sd_fraction = sd(estimated_fraction),
              minimum_fraction = min(estimated_fraction), maximum_fraction = max(estimated_fraction),
              n_replicates = n_distinct(replicate_id), .groups = "drop")
  write_csv(results, file.path(output_dir, "music_deconvolution_all_samples_long.csv"))
  write_csv(replicate_mean, file.path(output_dir, "music_deconvolution_replicate_mean.csv"))
  write_csv(qc, file.path(output_dir, "music_fit_QC.csv"))
  write_csv(diagnostics, file.path(output_dir, "music_sample_diagnostics.csv"))
  saveRDS(list(stage_reference_map = stage_reference_map, configuration = configuration,
               model_variant = variant, run_contract = run_contract, bulk_metadata = bulk_meta,
               deconvolution_long = results, replicate_mean = replicate_mean,
               reference_markers = all_markers, music_features = all_features,
               reference_cells = all_reference_cells, fit_qc = qc),
          file.path(output_dir, "stage_matched_music_results.rds"), compress = TRUE)
}

main <- function() {
  run_fits <- !"--prepare-only" %in% commandArgs(trailingOnly = TRUE)
  inputs <- file.path(input_dir, c("reference_identity_preserved.rds",
                                   "bulk_counts_by_gene_id.rds", "bulk_sample_manifest.csv",
                                   "gene_crosswalk.csv"))
  assert_that(all(file.exists(inputs)), paste("Missing revised inputs:",
              paste(inputs[!file.exists(inputs)], collapse = ", ")))
  run_contract <- list(configuration = configuration, stage_reference_map = stage_reference_map,
                       input_md5 = tools::md5sum(inputs),
                       package_versions = vapply(c("MuSiC", "Matrix", "dplyr", "Biobase"),
                                                  function(x) as.character(packageVersion(x)), ""))
  for (output_dir in output_dirs) {
    dir.create(file.path(output_dir, "stage_results"), recursive = TRUE, showWarnings = FALSE)
    contract_path <- file.path(output_dir, "run_contract.rds")
    if (file.exists(contract_path)) {
      assert_that(identical(readRDS(contract_path), run_contract),
                  paste("Inputs/configuration changed; do not mix cached results in", output_dir))
    } else saveRDS(run_contract, contract_path)
  }
  message("Load identity-preserved reference and original gene-ID bulk counts.")
  reference <- readRDS(inputs[[1]])
  bulk_counts <- readRDS(inputs[[2]])
  bulk_meta <- read_csv(inputs[[3]], show_col_types = FALSE)
  gene_crosswalk <- read_csv(inputs[[4]], show_col_types = FALSE)
  reference_counts <- reference$counts
  reference_meta <- as_tibble(reference$metadata)
  rm(reference)
  validate_counts(reference_counts, "Reference counts")
  validate_counts(bulk_counts, "Bulk counts")
  assert_that(all(c("cell", "ref_stage", "reference_donor", configuration$annotation_column) %in%
                    names(reference_meta)), "Reference metadata contract is incomplete.")
  assert_that(identical(colnames(reference_counts), reference_meta$cell),
              "Reference columns and metadata cells differ or are reordered.")
  required_meta <- c("cell", "ref_stage", "reference_donor", configuration$annotation_column)
  assert_that(!anyNA(reference_meta[, required_meta]) &&
                all(vapply(reference_meta[, required_meta], function(x) all(nzchar(as.character(x))), TRUE)),
              "Missing stage, group, cell or reference donor.")
  assert_that(nrow(bulk_meta) == 192L && !anyDuplicated(bulk_meta$sample) &&
                identical(colnames(bulk_counts), bulk_meta$sample) &&
                setequal(bulk_meta$stage_hpf, c(22L, 48L, 72L)) &&
                all(table(bulk_meta$stage_hpf) == 64L) &&
                !anyNA(bulk_meta[, c("stage_hpf", "replicate_id", "section", "region")]),
              "Bulk manifest is not the expected aligned 192-sample set.")
  assert_that(identical(rownames(reference_counts), gene_crosswalk$matrix_feature),
              "Gene crosswalk order/identity differs from reference features.")
  for (output_dir in output_dirs) {
    write_csv(bulk_meta, file.path(output_dir, "bulk_sample_manifest.csv"))
  }
  all_markers <- all_features <- all_reference_cells <- list()
  for (bulk_stage in as.integer(names(stage_reference_map))) {
    message("Prepare bulk ", bulk_stage, " hpf -> reference ", stage_reference_map[as.character(bulk_stage)])
    stage <- prepare_stage(bulk_stage, reference_counts, reference_meta, bulk_counts,
                           gene_crosswalk, file.path(output_dirs[["full_reference"]], "stage_results"))
    key <- as.character(bulk_stage)
    all_markers[[key]] <- stage$markers
    all_features[[key]] <- tibble(bulk_stage_hpf = bulk_stage,
                                  reference_stage = stage$reference_stage, gene = stage$features)
    all_reference_cells[[key]] <- stage$reference_cells
    if (run_fits) {
      for (variant in names(output_dirs)) {
        fit_stage(stage, bulk_stage, bulk_counts, bulk_meta, variant, output_dirs[[variant]])
        gc(verbose = FALSE)
      }
    }
    rm(stage)
    gc(verbose = FALSE)
  }
  all_markers <- bind_rows(all_markers)
  all_features <- bind_rows(all_features)
  all_reference_cells <- bind_rows(all_reference_cells)
  for (variant in names(output_dirs)) {
    output_dir <- output_dirs[[variant]]
    write_csv(all_markers, file.path(output_dir, "reference_specific_markers_by_stage.csv"))
    write_csv(all_features, file.path(output_dir, "music_features_used_by_stage.csv"))
    write_csv(all_reference_cells, file.path(output_dir, "reference_cells_used_by_stage_celltype.csv"))
    if (run_fits) combine_results(output_dir, variant, all_markers, all_features,
                                  all_reference_cells, bulk_meta, run_contract)
    writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
  }
  message(if (run_fits) "Completed full-reference and matched marker-only fits." else
            "Prepared revised cells/markers only; no MuSiC model was fitted.")
}

if (!isTRUE(getOption("zf.music.functions_only"))) main()

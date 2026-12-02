root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
reference_file <- file.path(model_dir, "inputs/reference_identity_preserved.rds")
bulk_file <- file.path(model_dir, "inputs/bulk_counts_by_gene_id.rds")
manifest_file <- file.path(model_dir, "inputs/bulk_sample_manifest.csv")
music_file <- file.path(model_dir, "music/music_deconvolution_all_samples_long.csv")
marker_file <- file.path(model_dir, "music/reference_specific_markers_by_stage.csv")
qc_file <- file.path(root_dir, "reference/fig1_all_sample_qc_metrics.csv")
output_dir <- file.path(model_dir, "mapping")
control_dir <- file.path(output_dir, "normalization_control")

baseline_cell_equivalents <- 1000
minimum_capacity_factor <- 0.80
maximum_capacity_factor <- 1.20
capacity_shrinkage_power <- 0.50
markers_per_group <- 80L
maximum_mapping_genes <- 1200L
sinkhorn_temperature <- 0.12
sinkhorn_iterations <- 2000L
sinkhorn_tolerance <- 1e-10
set.seed(20260812)

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
})

# ---- Small numerical helpers; --self-test performs no data/model loading. ----
logcpm_with_totals <- function(x, library_totals) {
  stopifnot(length(library_totals) == ncol(x), all(is.finite(library_totals)),
            all(library_totals >= 0))
  library_totals[library_totals <= 0] <- 1
  # Scale the selected sparse matrix, not an all-genes dense matrix.
  scaled <- x %*% Matrix::Diagonal(x = 1e6 / library_totals)
  result <- log2(as.matrix(scaled) + 1)
  dimnames(result) <- dimnames(x)
  result
}
logcpm <- function(x) logcpm_with_totals(x, Matrix::colSums(x))
zrow <- function(x) {
  s <- apply(x, 1, sd)
  s[!is.finite(s) | s < 1e-8] <- 1
  sweep(sweep(x, 1, rowMeans(x), "-"), 1, s, "/")
}
cosine <- function(a, b) {
  an <- sqrt(colSums(a^2)); bn <- sqrt(colSums(b^2))
  an[an < 1e-8] <- 1; bn[bn < 1e-8] <- 1
  t(sweep(a, 2, an, "/")) %*% sweep(b, 2, bn, "/")
}
sinkhorn_quota <- function(sim, target_mass, temperature = sinkhorn_temperature,
                           max_iter = sinkhorn_iterations, tolerance = sinkhorn_tolerance) {
  group_total <- sum(target_mass)
  if (group_total <= 0) return(matrix(0, nrow(sim), ncol(sim)))
  target <- pmax(target_mass / group_total, 1e-14)
  target <- target / sum(target)
  source <- rep(1 / nrow(sim), nrow(sim))
  k <- exp((sim - max(sim)) / temperature)
  k[!is.finite(k) | k < 1e-300] <- 1e-300
  u <- rep(1, nrow(sim)); v <- rep(1, ncol(sim))
  for (iteration in seq_len(max_iter)) {
    old_v <- v
    u <- source / pmax(as.numeric(k %*% v), 1e-300)
    v <- target / pmax(as.numeric(crossprod(k, u)), 1e-300)
    if (max(abs(v - old_v)) < tolerance) break
  }
  sweep(k * u, 2, v, "*") * group_total
}

fit_pool <- function(sm, bz, meta, bm, quota_matrix) {
  transport <- matrix(0, nrow(meta), nrow(bm), dimnames = list(meta$cell, bm$sample))
  desired_sample_mass <- bm$target_cell_equivalents / sum(bm$target_cell_equivalents)
  for (grp in unique(meta$raj2020_deconvolution_group)) {
    idx <- which(meta$raj2020_deconvolution_group == grp)
    if (length(idx) < 2 || !grp %in% rownames(quota_matrix)) next
    target_mass <- quota_matrix[grp, bm$sample] * desired_sample_mass
    if (sum(target_mass) <= 1e-12) next
    transport[idx, ] <- sinkhorn_quota(cosine(sm[, idx, drop = FALSE], bz), target_mass)
  }
  stopifnot(all(colSums(transport) > 0), all(is.finite(transport)))
  transport <- sweep(transport, 2, pmax(colSums(transport), 1e-300), "/")
  sweep(transport, 2, desired_sample_mass, "*")
}

aggregate_fine <- function(transport, meta, bm) {
  # Exact row sums replace the large cell x sample x annotation intermediate.
  sums <- rowsum(transport * sum(bm$target_cell_equivalents),
                 meta$raj2020_stage_cluster_id, reorder = FALSE)
  labels <- meta %>% distinct(raj2020_stage_cluster_id, fine_label, ref_stage,
                              raj2020_assigned_cell_type, raj2020_anatomical_group,
                              raj2020_deconvolution_group)
  stopifnot(!anyDuplicated(labels$raj2020_stage_cluster_id))
  as_tibble(sums, rownames = "raj2020_stage_cluster_id") %>%
    pivot_longer(-raj2020_stage_cluster_id, names_to = "sample",
                 values_to = "weighted_cell_equivalents") %>%
    left_join(labels, by = "raj2020_stage_cluster_id") %>%
    left_join(bm %>% select(sample, stage_hpf, replicate_id, section, region,
                            target_cell_equivalents), by = "sample") %>%
    mutate(within_compartment_fraction = weighted_cell_equivalents / target_cell_equivalents) %>%
    select(sample, stage_hpf, replicate_id, section, region, fine_label,
           raj2020_anatomical_group, raj2020_deconvolution_group,
           weighted_cell_equivalents, everything())
}

quota_check <- function(fine, quota_matrix, variant) {
  actual <- fine %>% group_by(sample, stage_hpf, replicate_id, raj2020_deconvolution_group) %>%
    summarise(actual_fraction = sum(within_compartment_fraction), .groups = "drop")
  expected <- as_tibble(quota_matrix, rownames = "raj2020_deconvolution_group") %>%
    pivot_longer(-raj2020_deconvolution_group, names_to = "sample",
                 values_to = "expected_music_fraction")
  actual %>% full_join(expected, by = c("sample", "raj2020_deconvolution_group")) %>%
    mutate(variant = variant, actual_fraction = replace_na(actual_fraction, 0),
           expected_music_fraction = replace_na(expected_music_fraction, 0),
           fraction_error = actual_fraction - expected_music_fraction)
}

raw_fine_lr <- function(fine) {
  # Match the existing LR analysis: normalize within anatomical parent, not
  # the whole tissue and not the deconvolution-group naming hierarchy.
  fine %>% group_by(sample, stage_hpf, replicate_id, section, region,
                    raj2020_anatomical_group) %>%
    mutate(anatomical_parent_fraction = sum(within_compartment_fraction),
           within_parent_fraction = if_else(anatomical_parent_fraction > 0,
             within_compartment_fraction / anatomical_parent_fraction, NA_real_)) %>%
    ungroup() %>%
    select(stage_hpf, replicate_id, section, region, raj2020_stage_cluster_id,
           raj2020_assigned_cell_type, fine_label, raj2020_anatomical_group,
           raj2020_deconvolution_group, within_parent_fraction) %>%
    pivot_wider(names_from = region, values_from = within_parent_fraction) %>%
    mutate(Inner = R1 - L1, Outer = R2 - L2) %>%
    pivot_longer(c(Inner, Outer), names_to = "pair", values_to = "R_minus_L") %>%
    mutate(R_minus_L_pp = 100 * R_minus_L)
}

tiny_helper_tests <- function() {
  x <- Matrix(matrix(c(2, 1, 7, 4, 8, 8, 12, 2, 6, 1, 3, 36), nrow = 3), sparse = TRUE)
  dimnames(x) <- list(paste0("g", 1:3), paste0("c", 1:4))
  expected <- log2(sweep(as.matrix(x), 2, colSums(x), "/") * 1e6 + 1)
  stopifnot(isTRUE(all.equal(logcpm(x), expected, tolerance = 1e-12)))
  selected <- x[1:2, , drop = FALSE]
  new_norm <- logcpm_with_totals(selected, colSums(x))
  stopifnot(isTRUE(all.equal(new_norm, expected[1:2, ], tolerance = 1e-12)),
            max(abs(new_norm - logcpm(selected))) > 0.1,
            all(is.finite(zrow(new_norm))))
  sim <- matrix(c(0.1, 0.8, 0.7, 0.2, 0.6, 0.4), nrow = 3)
  transport <- sinkhorn_quota(sim, c(0.15, 0.25))
  stopifnot(max(abs(colSums(transport) - c(0.15, 0.25))) < 1e-9,
            max(abs(rowSums(transport) - 0.4 / 3)) < 1e-8)
  meta <- tibble(cell = paste0("c", 1:4), ref_stage = "24hpf",
                 raj2020_stage_cluster_id = c("24hpf_1", "24hpf_1", "24hpf_2", "24hpf_2"),
                 raj2020_assigned_cell_type = c("fine a", "fine a", "fine b", "fine b"),
                 raj2020_anatomical_group = "parent", raj2020_deconvolution_group = "parent") %>%
    mutate(fine_label = paste0(raj2020_assigned_cell_type, " [", raj2020_stage_cluster_id, "]"))
  bm <- tibble(sample = c("L2", "L1", "R1", "R2"), stage_hpf = 22L,
               replicate_id = 1L, section = 1L, region = c("L2", "L1", "R1", "R2"),
               target_cell_equivalents = c(800, 1000, 1100, 1200))
  q <- matrix(1, 1, 4, dimnames = list("parent", bm$sample))
  fitted <- fit_pool(zrow(new_norm), zrow(new_norm), meta, bm, q)
  fine <- aggregate_fine(fitted, meta, bm)
  manual <- rowsum(fitted * sum(bm$target_cell_equivalents), meta$raj2020_stage_cluster_id)
  stopifnot(max(abs(colSums(fitted) * sum(bm$target_cell_equivalents) - bm$target_cell_equivalents)) < 1e-8,
            max(abs(quota_check(fine, q, "test")$fraction_error)) < 1e-8,
            isTRUE(all.equal(sum(fine$weighted_cell_equivalents), sum(manual))))
  lr <- raw_fine_lr(fine)
  stopifnot(nrow(lr) == 4L, max(abs(lr$R_minus_L[lr$pair == "Inner"] -
                                     (lr$R1 - lr$L1)[lr$pair == "Inner"])) < 1e-12)
  # Test chunked compressed export without allocating the full cell-weight table.
  test_file <- tempfile(fileext = ".csv.gz")
  connection <- gzfile(test_file, open = "wb")
  write_csv(tibble(cell = c("a", "b"), mapping_weight = c(0.2, 0.8)), connection)
  write_csv(tibble(cell = c("c", "d"), mapping_weight = c(0.3, 0.7)), connection, col_names = FALSE)
  close(connection)
  exported <- read_csv(test_file, show_col_types = FALSE)
  stopifnot(identical(exported$cell, c("a", "b", "c", "d")),
            isTRUE(all.equal(exported$mapping_weight, c(0.2, 0.8, 0.3, 0.7))))
  unlink(test_file)
  message("Mapping helper tests passed: sparse normalization, preserved full-library denominator, ",
          "Sinkhorn margins, matrix aggregation, quota reconciliation, R-L sign and chunked gzip export.")
}

run_mapping <- function() {
  files <- c(reference_file, bulk_file, manifest_file, music_file, marker_file, qc_file)
  stopifnot(all(file.exists(files)))
  for (path in c(file.path(output_dir, c("objects", "tables", "reports")), control_dir,
                 file.path(output_dir, "tables/continuous_reference_cell_mapping"))) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  input_md5 <- tools::md5sum(files)
  ref <- readRDS(reference_file)
  bulk <- readRDS(bulk_file)
  manifest <- read_csv(manifest_file, show_col_types = FALSE)
  music_all <- read_csv(music_file, show_col_types = FALSE)
  markers_all <- read_csv(marker_file, show_col_types = FALSE)
  stopifnot(nrow(manifest) == 192L, !anyDuplicated(manifest$sample),
            !anyDuplicated(ref$metadata$cell), !anyDuplicated(rownames(ref$counts)),
            !anyDuplicated(rownames(bulk)), identical(colnames(ref$counts), ref$metadata$cell),
            setequal(colnames(bulk), manifest$sample),
            all(c("cell", "ref_stage", "raj2020_stage_cluster_id", "raj2020_assigned_cell_type",
                  "raj2020_anatomical_group", "raj2020_deconvolution_group") %in% names(ref$metadata)),
            !anyNA(ref$metadata$raj2020_deconvolution_group),
            all(nzchar(ref$metadata$raj2020_deconvolution_group)))
  # Counts carry explicit identity keys. There is deliberately no name cleanup,
  # symbol collapse, duplicate removal or join back to the old annotation table.
  common <- intersect(rownames(ref$counts), rownames(bulk))
  stopifnot(length(common) > 1200L, !any(grepl("^REF_ONLY", common)))
  write_csv(tibble(gene = common), file.path(output_dir, "tables/00_common_gene_identity_keys.csv"))
  write_csv(ref$metadata, file.path(output_dir, "tables/00_reference_cell_metadata.csv.gz"))
  write_csv(manifest, file.path(output_dir, "tables/00_bulk_sample_manifest.csv"))

  sample_qc <- read_csv(qc_file, show_col_types = FALSE) %>%
    select(sample, detected_genes_cpm_gt_0_25, effective_transcript_diversity) %>%
    inner_join(manifest %>% select(sample, stage_hpf, replicate_id), by = "sample") %>%
    group_by(stage_hpf, replicate_id) %>%
    mutate(detected_gene_ratio = detected_genes_cpm_gt_0_25 / median(detected_genes_cpm_gt_0_25),
           diversity_ratio = effective_transcript_diversity / median(effective_transcript_diversity),
           raw_rna_content_proxy = sqrt(detected_gene_ratio * diversity_ratio),
           shrunk_capacity_factor = raw_rna_content_proxy ^ capacity_shrinkage_power,
           capacity_factor = pmin(maximum_capacity_factor, pmax(minimum_capacity_factor, shrunk_capacity_factor)),
           target_cell_equivalents = baseline_cell_equivalents * capacity_factor,
           capacity_was_bounded = shrunk_capacity_factor < minimum_capacity_factor |
             shrunk_capacity_factor > maximum_capacity_factor) %>% ungroup()
  stopifnot(nrow(sample_qc) == 192L, !anyDuplicated(sample_qc$sample),
            all(is.finite(sample_qc$target_cell_equivalents)))
  write_csv(sample_qc, file.path(output_dir, "tables/00_sample_specific_soft_capacity.csv"))

  stage_map <- tibble(stage_hpf = c(22L, 48L, 72L), ref_stage = c("24hpf", "2dpf", "3dpf"))
  maps <- fine_main <- fine_control <- confidence_all <- quota_all <- feature_all <- denominator_all <- list()
  weight_path <- file.path(output_dir, "tables/continuous_reference_cell_mapping/03_region_reference_cell_mapping_weights.csv.gz")
  weight_connection <- gzfile(weight_path, open = "wb")
  on.exit(close(weight_connection), add = TRUE)
  first_weight_chunk <- TRUE

  for (ii in seq_len(nrow(stage_map))) {
    stage <- stage_map$stage_hpf[ii]; reference_stage <- stage_map$ref_stage[ii]
    meta <- ref$metadata %>% filter(.data$ref_stage == .env$reference_stage) %>%
      mutate(fine_label = paste0(raj2020_assigned_cell_type, " [", raj2020_stage_cluster_id, "]"))
    rc <- ref$counts[common, meta$cell, drop = FALSE]
    # Single stage-wide denominator over ALL common genes. It is reused for
    # both replicates and is independent of their selected 1200 features.
    reference_common_totals <- Matrix::colSums(rc)
    markers <- markers_all %>% filter(bulk_stage_hpf == .env$stage, used_in_music, gene %in% common) %>%
      group_by(cell_group) %>% slice_min(marker_rank, n = markers_per_group, with_ties = FALSE) %>%
      ungroup() %>% pull(gene) %>% unique()
    stopifnot(length(markers) >= 2L, nrow(meta) > 0L, all(reference_common_totals > 0))

    for (replicate_value in 1:2) {
      key <- paste(stage, replicate_value, sep = "_")
      message("Mapping ", key, ": full-common-gene denominator + matched old-denominator control")
      bm <- manifest %>% filter(stage_hpf == .env$stage, replicate_id == .env$replicate_value) %>%
        left_join(sample_qc %>% select(sample, capacity_factor, target_cell_equivalents,
                    raw_rna_content_proxy, shrunk_capacity_factor, capacity_was_bounded), by = "sample") %>%
        mutate(region = factor(region, levels = c("L2", "L1", "R1", "R2"))) %>% arrange(section, region)
      stopifnot(nrow(bm) == 32L, !anyDuplicated(paste(bm$section, bm$region)))
      bl <- logcpm(bulk[common, bm$sample, drop = FALSE])
      variance <- apply(bl[markers, , drop = FALSE], 1, var)
      genes <- head(names(sort(variance[variance > 0], decreasing = TRUE)), maximum_mapping_genes)
      stopifnot(length(genes) >= 2L, !anyDuplicated(genes))
      selected_reference <- rc[genes, , drop = FALSE]
      bz <- zrow(bl[genes, , drop = FALSE])
      music <- music_all %>% filter(sample %in% bm$sample) %>%
        mutate(estimated_fraction = pmax(estimated_fraction, 0)) %>% group_by(sample) %>%
        mutate(estimated_fraction = estimated_fraction / sum(estimated_fraction)) %>% ungroup()
      stopifnot(setequal(music$sample, bm$sample), all(is.finite(music$estimated_fraction)),
                !anyDuplicated(paste(music$sample, music$cell_group)))
      qwide <- music %>% select(cell_group, sample, estimated_fraction) %>%
        pivot_wider(names_from = sample, values_from = estimated_fraction, values_fill = 0)
      quota_matrix <- as.matrix(qwide[, bm$sample]); rownames(quota_matrix) <- qwide$cell_group
      stopifnot(all(rownames(quota_matrix) %in% meta$raj2020_deconvolution_group),
                max(abs(colSums(quota_matrix) - 1)) < 1e-10)

      sm <- zrow(logcpm_with_totals(selected_reference, reference_common_totals))
      transport <- fit_pool(sm, bz, meta, bm, quota_matrix)
      fine_main[[key]] <- aggregate_fine(transport, meta, bm)
      quota_all[[paste0(key, "_main")]] <- quota_check(fine_main[[key]], quota_matrix, "full_common_denominator")
      source_mass <- rowSums(transport)
      probability <- transport
      positive <- source_mass > 0
      probability[positive, ] <- sweep(transport[positive, , drop = FALSE], 1, source_mass[positive], "/")
      confidence_all[[key]] <- tibble(cell = meta$cell, source_mass = source_mass) %>%
        mutate(top1_probability = apply(probability, 1, max),
               top2_probability = apply(probability, 1, function(z) sort(z, decreasing = TRUE)[2]),
               enrichment_over_uniform = top1_probability * nrow(bm),
               top1_top2_ratio = top1_probability / pmax(top2_probability, 1e-12),
               confidence_tier = case_when(enrichment_over_uniform >= 2 & top1_top2_ratio >= 1.5 ~ "high",
                 enrichment_over_uniform >= 1 & top1_top2_ratio >= 1.1 ~ "moderate", TRUE ~ "low"),
               stage_hpf = stage, replicate_id = replicate_value) %>% left_join(meta, by = "cell")
      maps[[key]] <- list(stage_hpf = stage, replicate_id = replicate_value, samples = bm$sample,
                           transport = transport, conditional_probability = probability, mapping_genes = genes,
                           normalization = "Reference and bulk CPM totals use all matched common genes")
      weights <- sweep(transport, 2, colSums(transport), "/")
      long_weights <- as_tibble(weights, rownames = "cell") %>%
        pivot_longer(-cell, names_to = "sample", values_to = "mapping_weight") %>%
        left_join(bm %>% select(sample, section, region, side, medial_lateral), by = "sample") %>%
        mutate(stage_hpf = stage, stage_label = paste(stage, "hpf"), ref_stage = reference_stage,
               replicate_id = replicate_value)
      write_csv(long_weights, weight_connection, col_names = first_weight_chunk)
      first_weight_chunk <- FALSE
      rm(sm, long_weights, weights, probability, transport)

      # Normalization-only control: SAME cells, quotas, capacities and features.
      # Only the reference library denominator reverts to the selected gene set.
      control_transport <- fit_pool(zrow(logcpm(selected_reference)), bz, meta, bm, quota_matrix)
      fine_control[[key]] <- aggregate_fine(control_transport, meta, bm)
      quota_all[[paste0(key, "_control")]] <- quota_check(fine_control[[key]], quota_matrix, "selected_feature_denominator_control")
      feature_all[[key]] <- tibble(stage_hpf = stage, ref_stage = reference_stage,
                                    replicate_id = replicate_value, mapping_rank = seq_along(genes),
                                    gene = genes, bulk_logCPM_variance = unname(variance[genes]))
      selected_totals <- Matrix::colSums(selected_reference)
      denominator_all[[key]] <- tibble(cell = meta$cell, stage_hpf = stage, replicate_id = replicate_value,
                                        all_common_gene_counts = reference_common_totals,
                                        selected_feature_counts = selected_totals,
                                        selected_fraction = selected_totals / reference_common_totals)
      rm(control_transport, bl, bz, selected_reference)
      invisible(gc())
    }
    rm(rc)
    invisible(gc())
  }

  saveRDS(maps, file.path(output_dir, "objects/independent_replicate_capacity_constrained_mapping.rds"))
  write_csv(bind_rows(confidence_all), file.path(output_dir, "tables/03_reference_profile_confidence_by_independent_mapping.csv.gz"))
  write_csv(bind_rows(feature_all), file.path(output_dir, "tables/05_mapping_feature_identity_keys.csv"))
  write_csv(bind_rows(denominator_all), file.path(output_dir, "tables/06_reference_normalization_denominators.csv.gz"))
  quota_qc <- bind_rows(quota_all)
  write_csv(quota_qc, file.path(output_dir, "tables/07_parent_MuSiC_quota_reconciliation.csv"))
  for (variant in c("main", "control")) {
    dest <- if (variant == "main") file.path(output_dir, "tables") else control_dir
    fine <- bind_rows(if (variant == "main") fine_main else fine_control)
    broad <- fine %>% group_by(sample, stage_hpf, replicate_id, section, region,
                                raj2020_deconvolution_group) %>%
      summarise(weighted_cell_equivalents = sum(weighted_cell_equivalents), .groups = "drop")
    capacity_qc <- fine %>% group_by(sample, stage_hpf, replicate_id, section, region) %>%
      summarise(total_weighted_cell_equivalents = sum(weighted_cell_equivalents),
                fraction_sum = sum(within_compartment_fraction), .groups = "drop") %>%
      left_join(sample_qc %>% select(sample, target_cell_equivalents), by = "sample") %>%
      mutate(capacity_error = total_weighted_cell_equivalents - target_cell_equivalents)
    write_csv(fine, file.path(dest, "01_sample_fine_state_weighted_cell_equivalents.csv.gz"))
    write_csv(broad, file.path(dest, "02_sample_broad_type_weighted_cell_equivalents.csv"))
    write_csv(capacity_qc, file.path(dest, "04_equal_capacity_QC.csv"))
    write_csv(raw_fine_lr(fine), file.path(dest, "08_raw_anatomical_parent_fine_state_LR.csv.gz"))
    stopifnot(nrow(capacity_qc) == 192L, max(abs(capacity_qc$capacity_error)) < 1e-6,
              max(abs(capacity_qc$fraction_sum - 1)) < 1e-8)
  }
  write_csv(tibble(file = files, md5 = unname(input_md5)), file.path(output_dir, "reports/input_checksums.csv"))
  stopifnot(identical(unname(tools::md5sum(files)), unname(input_md5)))
  report <- c("Revised identity-preserved, annotation-corrected mapping",
    "Six independent stage x biological-replicate pools; 32 compartments in each.",
    "No cell QC or original count-row deduplication. Matching uses explicit one-to-one gene identity keys.",
    "Reference and bulk library denominators both span ALL common genes; only selected reference rows are densified.",
    "The control shares revised MuSiC quotas, marker selection, reference cells and capacities; only its reference denominator differs.",
    "Per-library soft capacities are derived from QC, followed by entropy-regularized transport using row-standardized expression.",
    "Fine LR: R-L within the same anatomical parent, stage, replicate, AP section and inner/outer pair.",
    "These are raw fine-state effects, not a rerun of the downstream marker-supported ranking.",
    "Weighted cell equivalents and confidence tiers remain analytical measures, not physical cell counts or calibrated probabilities.",
    paste("Maximum absolute parent MuSiC quota error:", format(max(abs(quota_qc$fraction_error)), digits = 8)),
    paste("Reference cells retained:", ncol(ref$counts)),
    paste("Reference count rows retained:", nrow(ref$counts)),
    paste("Explicit matched common genes:", length(common)))
  write_lines(report, file.path(output_dir, "reports/mapping_method_and_QA.txt"))
  if (max(abs(quota_qc$fraction_error)) > 1e-6) {
    warning("Parent quota residual exceeds 1e-6; inspect 07_parent_MuSiC_quota_reconciliation.csv before downstream interpretation.")
  }
  message(paste(report, collapse = "\n"))
}

if ("--self-test" %in% commandArgs(trailingOnly = TRUE)) {
  tiny_helper_tests()
} else {
  run_mapping()
}

root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
count_file <- file.path(model_dir, "inputs/bulk_counts_by_gene_id.rds")
manifest_file <- file.path(model_dir, "inputs/bulk_sample_manifest.csv")
annotation_file <- file.path(model_dir, "inputs/bulk_gene_annotation_provenance.csv")
output_dir <- file.path(model_dir, "bulk_evidence")
G_genes <- c("sox3", "sox2", "pcna", "mki67", "ascl1a", "tubb5", "gad1b", "gad2", "slc17a6a", "slc17a6b")

suppressPackageStartupMessages({library(edgeR); library(dplyr); library(tidyr); library(readr)})
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
inputs <- c(count_file, manifest_file, annotation_file)
stopifnot(all(file.exists(inputs)))
input_md5 <- tools::md5sum(inputs)
counts <- readRDS(count_file)
manifest <- read_csv(manifest_file, show_col_types = FALSE)
annotation <- read_csv(annotation_file, show_col_types = FALSE,
                       col_types = cols_only(gene_id = col_character(), preferred_symbol = col_character())) %>%
  select(gene_id, gene_symbol = preferred_symbol)
stopifnot(nrow(counts) == 32057L, ncol(counts) == 192L,
          identical(colnames(counts), manifest$sample), !anyDuplicated(rownames(counts)),
          all(is.finite(counts)), all(counts >= 0), !anyDuplicated(annotation$gene_id))
annotation <- annotation[match(rownames(counts), annotation$gene_id), ]
stopifnot(!anyNA(annotation$gene_id), identical(annotation$gene_id, rownames(counts)))

# Fig4 keeps the existing per-stage TMM definition. Samples remain individual
# biological replicate x compartment observations; counts are NEVER symbol-collapsed.
stage_cpm <- matrix(NA_real_, nrow(counts), ncol(counts), dimnames = dimnames(counts))
normalization <- list()
lr <- list()
for (stage in c(22L, 48L, 72L)) {
  bm <- filter(manifest, stage_hpf == stage) %>% arrange(replicate_id, section, region)
  y <- calcNormFactors(DGEList(counts[, bm$sample, drop = FALSE]), method = "TMM")
  mat <- cpm(y, log = FALSE)
  stage_cpm[, bm$sample] <- mat
  normalization[[as.character(stage)]] <- tibble(
    sample = bm$sample, stage_hpf = stage, library_size = y$samples$lib.size,
    tmm_factor = y$samples$norm.factors,
    effective_library_size = y$samples$lib.size * y$samples$norm.factors)
  for (section_value in 1:8) for (pair_value in c("Inner", "Outer")) {
    left <- if (pair_value == "Inner") "L1" else "L2"
    right <- if (pair_value == "Inner") "R1" else "R2"
    lm <- filter(bm, section == section_value, region == left) %>% arrange(replicate_id)
    rm <- filter(bm, section == section_value, region == right) %>% arrange(replicate_id)
    stopifnot(nrow(lm) == 2L, nrow(rm) == 2L, identical(lm$replicate_id, rm$replicate_id))
    l <- mat[, lm$sample, drop = FALSE]; r <- mat[, rm$sample, drop = FALSE]
    dl <- log2(r + 0.5) - log2(l + 0.5)
    ml <- rowMeans(l); mr <- rowMeans(r)
    lr[[paste(stage, section_value, pair_value, sep = "_")]] <- tibble(
      gene_id = rownames(mat), gene_symbol = annotation$gene_symbol,
      stage_hpf = stage, section = section_value, pair = pair_value,
      left_region = left, right_region = right, mean_left_cpm = ml,
      mean_right_cpm = mr, mean_cpm = (ml + mr) / 2,
      log2fc_R_minus_L = log2(mr + 0.5) - log2(ml + 0.5),
      replicate_1_log2fc_R_minus_L = dl[, 1], replicate_2_log2fc_R_minus_L = dl[, 2],
      replicate_direction_consistent = sign(dl[, 1]) == sign(dl[, 2]) & sign(dl[, 1]) != 0)
  }
}
lr <- bind_rows(lr)
normalization <- bind_rows(normalization)
stopifnot(nrow(lr) == 32057L * 48L, all(is.finite(stage_cpm)), all(stage_cpm >= 0),
          !anyDuplicated(lr[c("gene_id", "stage_hpf", "section", "pair")]),
          max(abs(lr$log2fc_R_minus_L - (log2(lr$mean_right_cpm + .5) - log2(lr$mean_left_cpm + .5)))) < 1e-12)
saveRDS(stage_cpm, file.path(output_dir, "01_TMM_CPM_by_gene_id.rds"))
write_csv(normalization, file.path(output_dir, "01_TMM_normalization_QC.csv"))
write_csv(lr, file.path(output_dir, "02_bulk_LR_effects_gene_id.csv.gz"))

# Fig3 G keeps its original temporal estimator: TMM across all 192 samples,
# edgeR logCPM(prior.count=1), then equal mean of the 32 compartments per replicate.
# This is NOT the same estimator as log2(mean CPM+1) in the spatial heatmaps.
selected <- annotation %>% filter(gene_symbol %in% G_genes)
stopifnot(nrow(selected) == length(G_genes), !anyDuplicated(selected$gene_symbol))
y_all <- calcNormFactors(DGEList(counts), method = "TMM")
global_logcpm <- cpm(y_all, log = TRUE, prior.count = 1)[selected$gene_id, , drop = FALSE]
g_expression <- as_tibble(global_logcpm, rownames = "gene_id") %>%
  pivot_longer(-gene_id, names_to = "sample", values_to = "logCPM") %>%
  left_join(selected, by = "gene_id") %>%
  left_join(manifest, by = "sample")
g_mean <- g_expression %>% group_by(gene_id, gene_symbol, stage_hpf, replicate_id) %>%
  summarise(n_compartments = n(), logCPM = mean(logCPM), .groups = "drop") %>%
  group_by(gene_id) %>% mutate(center = mean(logCPM), spread = sd(logCPM),
                              gene_z = (logCPM - center) / spread) %>% ungroup()
stopifnot(nrow(g_mean) == 60L, all(g_mean$n_compartments == 32L), all(is.finite(g_mean$gene_z)))
write_csv(g_expression, file.path(output_dir, "03_G_gene_expression_per_sample.csv"))
write_csv(g_mean, file.path(output_dir, "04_G_gene_stage_replicate_means.csv"))
write_csv(tibble(sample = colnames(counts), library_size = y_all$samples$lib.size,
                  tmm_factor = y_all$samples$norm.factors,
                  effective_library_size = y_all$samples$lib.size * y_all$samples$norm.factors),
          file.path(output_dir, "03_G_global_TMM_normalization_QC.csv"))
write_csv(tibble(file = names(input_md5), md5 = unname(input_md5)),
          file.path(output_dir, "bulk_input_checksums.csv"))
stopifnot(identical(tools::md5sum(inputs), input_md5))
writeLines(c(
  "Bulk evidence from 32,057 original gene-ID rows; no symbol aggregation or new count filtering.",
  "Fig4: TMM separately for each stage (64 samples), as in the established LR screen.",
  "LR effect = log2(mean right CPM +0.5) - log2(mean left CPM +0.5). Two biological replicates have equal weight.",
  "Replicate effects are paired separately; no p-values or differential-expression significance invented.",
  "Spatial gene heatmaps must use arithmetic mean of two replicate CPM values, then log2(CPM+1).",
  "The same per-side arithmetic mean is used for spatial heatmaps and for MA effects.",
  "Fig3 G retains global 192-sample TMM and mean edgeR logCPM(prior.count=1) across 32 compartments within each biological replicate.",
  "Fig3 G row z-scores use the six stage x replicate means. They are temporal patterns, not absolute effect sizes.",
  "The two normalization scopes/estimators serve different comparisons and are explicitly recorded, not interchanged.",
  capture.output(sessionInfo())), file.path(output_dir, "README_bulk_estimators.txt"))
message("Bulk evidence complete: ", nrow(lr), " gene x LR-location rows; 60 temporal gene means.")

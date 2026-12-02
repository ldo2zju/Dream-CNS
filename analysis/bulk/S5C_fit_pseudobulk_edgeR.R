# Biological-replicate pseudobulk contrasts for stage, AP and LR.


script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "common.R"))
table_dir <- source_table_dir("FigS5C")

suppressPackageStartupMessages({library(edgeR); library(limma); library(tidyverse)})

set.seed(20260903)

parse_sample <- function(sample) {
  tibble(sample = sample) %>%
    mutate(
      sample_std = str_replace(sample, "^S72h_", "S72_"),
      stage_hpf = as.integer(str_match(sample_std, "^S(\\d+)_")[, 2]),
      embryo_batch = as.integer(str_match(sample_std, "^S\\d+_(\\d+)_")[, 2]),
      section = as.integer(str_match(sample_std, "^S\\d+_\\d+_(\\d+)_")[, 2]),
      region = str_match(sample_std, "_([LR][12])$")[, 2],
      side = str_sub(region, 1, 1),
      medial_lateral = as.integer(str_sub(region, 2, 2))
    )
}

read_counts <- function(path) {
  read_csv(path, show_col_types = FALSE, name_repair = "unique_quiet") %>%
    rename(gene_id = 1)
}

read_dge_genes <- function(path) {
  object <- unclass(readRDS(path))
  genes <- as.data.frame(object$genes) %>%
    rownames_to_column("gene_id") %>%
    as_tibble()
  symbol_column <- intersect(
    c("external_gene_name", "gene_name", "gene_symbol"), names(genes)
  )
  if (length(symbol_column) == 0) {
    return(tibble(gene_id = genes$gene_id, gene_symbol = NA_character_))
  }
  tibble(
    gene_id = genes$gene_id,
    gene_symbol = as.character(genes[[symbol_column[[1]]]])
  )
}

counts_paths <- sort(list.files(
  file.path(input_root, "bulk"), pattern = "_counts\\.csv$", full.names = TRUE
))
dge_paths <- sort(list.files(
  file.path(input_root, "bulk"), pattern = "_dgeList\\.rds$", full.names = TRUE
))
if (length(counts_paths) != 6 || length(dge_paths) != 6) {
  stop("Expected six count tables and six DGEList objects under: ",
       file.path(input_root, "bulk"))
}

message("Reading the six count matrices...")
counts_table <- map(counts_paths, read_counts) %>%
  reduce(full_join, by = "gene_id") %>%
  mutate(across(-gene_id, ~replace_na(.x, 0)))
counts <- as.matrix(counts_table[, -1])
rownames(counts) <- counts_table$gene_id
storage.mode(counts) <- "numeric"

sample_meta <- parse_sample(colnames(counts)) %>%
  group_by(stage_hpf) %>%
  mutate(replicate = dense_rank(embryo_batch)) %>%
  ungroup()
if (anyNA(sample_meta$stage_hpf) || anyNA(sample_meta$section) ||
    anyNA(sample_meta$region)) {
  stop("At least one sample name could not be parsed.")
}
counts <- counts[, sample_meta$sample, drop = FALSE]

annotation <- map_dfr(dge_paths, read_dge_genes) %>%
  mutate(gene_symbol = na_if(gene_symbol, "")) %>%
  group_by(gene_id) %>%
  summarise(
    gene_symbol = first(na.omit(gene_symbol), default = NA_character_),
    .groups = "drop"
  )
manual_symbols <- tribble(
  ~gene_id, ~manual_symbol,
  "ENSDARG00000053569", "sox3",
  "ENSDARG00000036186", "mbpa",
  "ENSDARG00000054879", "six3b",
  "ENSDARG00000029263", "hoxb3a",
  "ENSDARG00000095675", "ccdc141",
  "ENSDARG00000021195", "st8sia6"
)
gene_lookup <- tibble(gene_id = rownames(counts)) %>%
  left_join(annotation, by = "gene_id") %>%
  left_join(manual_symbols, by = "gene_id") %>%
  transmute(
    gene_id,
    gene_symbol = coalesce(manual_symbol, gene_symbol, gene_id)
  )

aggregate_pseudobulk <- function(metadata, grouping_columns) {
  keys <- metadata %>%
    distinct(across(all_of(grouping_columns))) %>%
    arrange(across(all_of(grouping_columns)))

  pseudobulk_counts <- vapply(seq_len(nrow(keys)), function(i) {
    keep <- rep(TRUE, nrow(metadata))
    for (column in grouping_columns) {
      keep <- keep & as.character(metadata[[column]]) == as.character(keys[[column]][[i]])
    }
    rowSums(counts[, metadata$sample[keep], drop = FALSE])
  }, numeric(nrow(counts)))

  sample_names <- apply(keys, 1, paste, collapse = "__")
  colnames(pseudobulk_counts) <- sample_names
  keys$sample <- sample_names
  list(counts = pseudobulk_counts, metadata = keys)
}

fit_edger <- function(pseudobulk, design, contrast, group) {
  y <- DGEList(counts = pseudobulk$counts)
  keep <- filterByExpr(y, group = group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  test <- glmQLFTest(fit, contrast = contrast)

  result <- topTags(test, n = Inf, sort.by = "none")$table %>%
    rownames_to_column("gene_id") %>%
    as_tibble()

  normalized_log_cpm <- cpm(y, log = TRUE, prior.count = 0.5)
  list(result = result, log_cpm = normalized_log_cpm)
}

# -----------------------------------------------------------------------------
# Three biologically replicated pseudobulk comparisons.
# Stage: 72 - 22 hpf. AP: posterior S7/S8 - anterior S1/S2.
# LR: right - left. Positive logFC always points to the second state named above.
# -----------------------------------------------------------------------------
stage_meta <- sample_meta %>%
  mutate(
    condition = factor(
      case_when(
        stage_hpf == 22 ~ "Early",
        stage_hpf == 48 ~ "Middle",
        TRUE ~ "Late"
      ),
      levels = c("Early", "Middle", "Late")
    )
  )
stage_pb <- aggregate_pseudobulk(stage_meta, c("stage_hpf", "replicate", "condition"))
stage_design <- model.matrix(~0 + condition, data = stage_pb$metadata)
colnames(stage_design) <- levels(stage_pb$metadata$condition)
stage_contrast <- makeContrasts(Late - Early, levels = stage_design)
stage_fit <- fit_edger(stage_pb, stage_design, stage_contrast,
                       stage_pb$metadata$condition)

ap_meta <- sample_meta %>%
  filter(section %in% c(1, 2, 7, 8)) %>%
  mutate(
    condition = factor(
      if_else(section %in% c(1, 2), "Anterior", "Posterior"),
      levels = c("Anterior", "Posterior")
    ),
    block = factor(paste(stage_hpf, replicate, sep = "_"))
  )
ap_pb <- aggregate_pseudobulk(ap_meta, c("stage_hpf", "replicate", "block", "condition"))
ap_design <- model.matrix(~block + condition, data = ap_pb$metadata)
ap_contrast <- setNames(rep(0, ncol(ap_design)), colnames(ap_design))
ap_contrast["conditionPosterior"] <- 1
ap_fit <- fit_edger(ap_pb, ap_design, ap_contrast, ap_pb$metadata$condition)

lr_meta <- sample_meta %>%
  mutate(
    condition = factor(side, levels = c("L", "R")),
    block = factor(paste(stage_hpf, replicate, sep = "_"))
  )
lr_pb <- aggregate_pseudobulk(lr_meta, c("stage_hpf", "replicate", "block", "condition"))
lr_design <- model.matrix(~block + condition, data = lr_pb$metadata)
lr_contrast <- setNames(rep(0, ncol(lr_design)), colnames(lr_design))
lr_contrast["conditionR"] <- 1
lr_fit <- fit_edger(lr_pb, lr_design, lr_contrast, lr_pb$metadata$condition)

comparison_specs <- tribble(
  ~axis, ~title, ~negative_label, ~positive_label, ~x_label,
  "stage", "Developmental stage", "Early-high", "Late-high", "log2 FC (72/22 hpf)",
  "AP", "Anterior–posterior", "Anterior-high", "Posterior-high", "log2 FC (posterior/anterior)",
  "LR", "Left–right", "Left-high", "Right-high", "log2 FC (right/left)"
)

deg_results <- bind_rows(
  stage_fit$result %>% mutate(axis = "stage"),
  ap_fit$result %>% mutate(axis = "AP"),
  lr_fit$result %>% mutate(axis = "LR")
) %>%
  left_join(gene_lookup, by = "gene_id") %>%
  left_join(comparison_specs, by = "axis") %>%
  mutate(
    neg_log10_fdr = -log10(pmax(FDR, 1e-300)),
    significant = FDR < 0.05 & abs(logFC) >= 1,
    direction = case_when(
      significant & logFC < 0 ~ negative_label,
      significant & logFC > 0 ~ positive_label,
      TRUE ~ "Not significant"
    )
  )

write_csv(deg_results, file.path(table_dir, "01_three_axis_pseudobulk_DEG_results.csv.gz"))
write_csv(stage_pb$metadata, file.path(table_dir, "02_stage_pseudobulk_samples.csv"))
write_csv(ap_pb$metadata, file.path(table_dir, "03_AP_pseudobulk_samples.csv"))
write_csv(lr_pb$metadata, file.path(table_dir, "04_LR_pseudobulk_samples.csv"))

deg_counts <- deg_results %>%
  filter(significant) %>%
  count(axis, direction, name = "n_DEGs") %>%
  arrange(match(axis, c("stage", "AP", "LR")), direction)
write_csv(deg_counts, file.path(table_dir, "06_significant_DEG_counts.csv"))

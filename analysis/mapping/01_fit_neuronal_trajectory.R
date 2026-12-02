# Fit a neuronal developmental trajectory on the expression and labels of the reference atlas.
# The specified validation genes are excluded before learning the principal graph.
suppressPackageStartupMessages({
  library(monocle3)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
})
set.seed(20260825)
reference_file <- file.path(Sys.getenv("DREAM_DATA_ROOT"), "reference/Raj2020_24hpf_2dpf_3dpf_music_reference.rds")
out <- file.path(Sys.getenv("DREAM_PANEL_RESULTS"), "trajectory")
table_dir <- file.path(out, "tables")
object_dir <- file.path(out, "objects")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
reference_stage_levels <- c("24 hpf", "2 dpf", "3 dpf")
spec <- list(
    title = "Neuronal lineage",
    states = c(
      "progenitors", "committed progenitors", "cycling cells",
      "progenitors/neurons (differentiating)",
      "neurons", "neurons, gabaergic", "neurons (not gabaergic)",
      "neurons (gabaergic ++)",
      "neurons (glutamatergic +)", "neurons (glutamatergic ++)"
    ),
    programs = c(
      "Neural progenitor/proliferative", "Other neuron",
      "GABAergic neuron", "Glutamatergic neuron"
    ),
    state_map = c(
      "progenitors" = "Progenitor",
      "committed progenitors" = "Progenitor",
      "cycling cells" = "Progenitor",
      "progenitors/neurons (differentiating)" = "Transition",
      "neurons" = "Immature neuron",
      "neurons, gabaergic" = "Immature neuron",
      "neurons (not gabaergic)" = "Immature neuron",
      "neurons (gabaergic ++)" = "Mature neuron",
      "neurons (glutamatergic +)" = "Mature neuron",
      "neurons (glutamatergic ++)" = "Mature neuron"
    ),
    state_order = c("Progenitor", "Transition", "Immature neuron", "Mature neuron"),
    markers = c(
      "sox2", "sox3", "pcna", "mki67",
      "ascl1a", "neurod1", "elavl3", "tubb5",
      "gad1b", "gad2", "slc17a6a", "slc17a6b", "slc17a7a"
    )
  )
scale_01 <- function(x) {
  interval <- range(x[is.finite(x)])
  (x - interval[1]) / diff(interval)
}


reference <- readRDS(reference_file)

fit_lineage <- function(lineage_id, spec) {
  message("Fitting ", spec$title, "...")

  cells <- as_tibble(reference$metadata) %>%
    filter(
      raj2020_assigned_cell_type %in% spec$states,
      raj2020_deconvolution_group %in% spec$programs
    ) %>%
    transmute(
      cell,
      stage = recode(
        ref_stage, `24hpf` = "24 hpf", `2dpf` = "2 dpf", `3dpf` = "3 dpf"
      ),
      fine_state = raj2020_assigned_cell_type,
      program = raj2020_deconvolution_group,
      validation_state = unname(spec$state_map[fine_state])
    ) %>%
    distinct(cell, .keep_all = TRUE) %>%
    mutate(
      stage = factor(stage, levels = reference_stage_levels),
      validation_state = factor(validation_state, levels = spec$state_order),
      known_rank = as.numeric(validation_state) - 1
    )

  ordered_cells <- cells$cell
  counts <- reference$counts[, ordered_cells, drop = FALSE]
  heldout_markers <- intersect(spec$markers, rownames(counts))
  if (length(heldout_markers) < length(spec$markers)) {
    stop("A requested held-out marker is missing for ", lineage_id, ".")
  }

  library_size <- Matrix::colSums(counts)
  logcounts <- counts %*% Matrix::Diagonal(x = 1e4 / pmax(library_size, 1))
  logcounts@x <- log1p(logcounts@x)
  dimnames(logcounts) <- dimnames(counts)

  detected_cells <- Matrix::rowSums(counts > 0)
  eligible_genes <- which(detected_cells >= max(30, round(0.01 * ncol(counts))))
  eligible_logcounts <- logcounts[eligible_genes, , drop = FALSE]
  gene_mean <- Matrix::rowMeans(eligible_logcounts)
  gene_square <- eligible_logcounts
  gene_square@x <- gene_square@x^2
  gene_variance <- Matrix::rowMeans(gene_square) - gene_mean^2
  hvg_candidates <- eligible_genes[order(gene_variance, decreasing = TRUE)]
  hvg_candidates <- hvg_candidates[!rownames(counts)[hvg_candidates] %in% heldout_markers]
  hvg_names <- rownames(counts)[head(hvg_candidates, 1800)]

  cell_metadata <- as.data.frame(cells)
  rownames(cell_metadata) <- cell_metadata$cell
  gene_metadata <- data.frame(
    gene_short_name = rownames(counts),
    row.names = rownames(counts),
    stringsAsFactors = FALSE
  )

  cds <- new_cell_data_set(
    counts,
    cell_metadata = cell_metadata,
    gene_metadata = gene_metadata
  )
  cds <- preprocess_cds(
    cds, method = "PCA", num_dim = 30, norm_method = "log",
    use_genes = hvg_names, scaling = TRUE
  )
  cds <- reduce_dimension(
    cds, reduction_method = "UMAP", preprocess_method = "PCA",
    umap.n_neighbors = 30, umap.min_dist = 0.18,
    umap.fast_sgd = FALSE, cores = 1
  )
  cds <- cluster_cells(cds, reduction_method = "UMAP", resolution = 1e-3)
  cds <- learn_graph(cds, use_partition = FALSE, close_loop = FALSE)

  umap_coordinates <- reducedDims(cds)$UMAP
  root_pool <- cells %>%
    filter(stage == "24 hpf", fine_state == "progenitors") %>%
    pull(cell)
  root_centroid <- colMeans(umap_coordinates[root_pool, , drop = FALSE])
  root_distance <- rowSums(
    (umap_coordinates[root_pool, , drop = FALSE] -
       matrix(root_centroid, nrow = length(root_pool), ncol = 2, byrow = TRUE))^2
  )
  root_cells <- root_pool[order(root_distance)][seq_len(min(100, length(root_pool)))]
  cds <- order_cells(cds, root_cells = root_cells)

  cells <- cells %>%
    mutate(
      monocle_pseudotime = scale_01(monocle3::pseudotime(cds)[cell]),
      UMAP_1 = umap_coordinates[cell, 1],
      UMAP_2 = umap_coordinates[cell, 2]
    )
  finite_cells <- sum(is.finite(cells$monocle_pseudotime))
  if (finite_cells < 0.8 * nrow(cells)) {
    stop("Too few cells received finite pseudotime for ", lineage_id, ".")
  }

  known_order_metrics <- tibble(
    lineage = spec$title,
    n_cells = finite_cells,
    kendall_tau = cor(
      cells$known_rank, cells$monocle_pseudotime,
      method = "kendall", use = "complete.obs"
    ),
    spearman_rho = cor(
      cells$known_rank, cells$monocle_pseudotime,
      method = "spearman", use = "complete.obs"
    )
  )

  marker_expression <- as.matrix(logcounts[heldout_markers, , drop = FALSE])
  marker_long <- as_tibble(t(marker_expression), rownames = "cell") %>%
    left_join(cells %>% select(cell, monocle_pseudotime), by = "cell") %>%
    filter(is.finite(monocle_pseudotime)) %>%
    pivot_longer(
      cols = all_of(heldout_markers),
      names_to = "gene", values_to = "log_expression"
    ) %>%
    mutate(
      pseudotime_bin = pmin(floor(monocle_pseudotime * 30), 29),
      bin_center = (pseudotime_bin + 0.5) / 30
    ) %>%
    group_by(gene, pseudotime_bin, bin_center) %>%
    summarise(mean_expression = mean(log_expression), .groups = "drop") %>%
    group_by(gene) %>%
    mutate(
      scaled_expression =
        (mean_expression - mean(mean_expression)) / pmax(sd(mean_expression), 1e-8),
      pseudotime_rho = cor(bin_center, mean_expression, method = "spearman")
    ) %>%
    ungroup() %>%
    mutate(gene = factor(gene, levels = rev(heldout_markers)))

  write_csv(cells, file.path(table_dir, paste0(lineage_id, "_01_cells_with_pseudotime.csv.gz")))
  write_csv(known_order_metrics, file.path(table_dir, paste0(lineage_id, "_02_known_order_metrics.csv")))
  write_csv(marker_long, file.path(table_dir, paste0(lineage_id, "_03_heldout_marker_trends.csv")))
  saveRDS(cds, file.path(object_dir, paste0(lineage_id, "_monocle3_cds.rds")))

  graph_points <- t(principal_graph_aux(cds)[["UMAP"]]$dp_mst)
    graph_edges <- igraph::as_data_frame(
      principal_graph(cds)[["UMAP"]], what = "edges"
    ) %>%
      transmute(
        from, to,
        x = graph_points[from, 1], y = graph_points[from, 2],
        xend = graph_points[to, 1], yend = graph_points[to, 2]
      )
    write_csv(graph_edges, file.path(table_dir, "neuronal_07_principal_graph_edges.csv"))
}

fit_lineage("neuronal", spec)

# Stage-specific AP and LR expression of 12 markers on the gene-symbol scale.


script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "common.R"))
table_dir <- source_table_dir("FigS5E")

count_file <- file.path(input_root, "bulk/bulk_counts_gene_symbol_collapsed.rds")
manifest_file <- file.path(input_root, "bulk/bulk_sample_manifest.csv")
normalization_file <- file.path(input_root, "bulk/01_TMM_normalization_QC.csv")

genes <- c(
  "grin1b", "slc6a1b", "gfap", "lin28a", "phox2a", "pax2a", "foxg1b",
  "rx1", "elavl2", "slc7a3b", "slc8a1a", "rbfox1l"
)
regions <- c("L2", "L1", "R1", "R2")
heat_colours <- c("#2166AC", "#67A9CF", "#FFFFBF", "#EF8A62", "#B2182B")
width_mm <- 110
height_mm <- 78

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

counts <- readRDS(count_file)
count_keys <- tolower(gsub("\\s+", "", sub(" \\(.*\\)$", "", rownames(counts))))
gene_index <- match(genes, count_keys)

if (anyNA(gene_index)) {
  missing_genes <- genes[is.na(gene_index)]
  similar_names <- vapply(missing_genes, function(gene) {
    matches <- rownames(counts)[grepl(gene, count_keys, fixed = TRUE)]
    paste(matches, collapse = "; ")
  }, character(1))
  stop(
    "These requested genes were not found in the collapsed count matrix: ",
    paste(missing_genes, collapse = ", "), "\\nPossible matching names: ",
    paste(paste(names(similar_names), similar_names, sep = " = "), collapse = " | ")
  )
}

meta <- merge(
  fread(manifest_file), fread(normalization_file),
  by = c("sample", "stage_hpf")
)
stopifnot(
  nrow(meta) == 192,
  !anyDuplicated(meta$sample),
  all(meta$sample %in% colnames(counts)),
  all(is.finite(meta$effective_library_size)),
  all(meta$effective_library_size > 0)
)

expression_matrix <- as.matrix(counts[gene_index, meta$sample, drop = FALSE])
rownames(expression_matrix) <- genes
long <- as.data.table(as.table(expression_matrix))
setnames(long, c("gene", "sample", "raw_count"))
long <- merge(long, meta, by = "sample")
long[, cpm := raw_count / effective_library_size * 1e6]

# Two biological replicates are summarized at each stage x AP section x LR layer.
heatmap_data <- long[, .(
  n_replicates = uniqueN(replicate_id),
  mean_cpm = weighted.mean(cpm, effective_library_size),
  unweighted_mean_cpm = mean(cpm)
), by = .(gene, stage_hpf, section, region)]
stopifnot(
  nrow(heatmap_data) == length(genes) * 3 * 8 * 4,
  all(heatmap_data$n_replicates == 2),
  all(is.finite(heatmap_data$mean_cpm))
)

heatmap_data[, expression := log2(mean_cpm + 1)]
heatmap_data[, stage := factor(paste0(stage_hpf, "hpf"), levels = c("22hpf", "48hpf", "72hpf"))]
heatmap_data[, section_label := factor(paste0("S", section), levels = paste0("S", 8:1))]
heatmap_data[, region := factor(region, levels = regions)]

make_heatmap <- function(gene_name) {
  plot_data <- heatmap_data[gene == gene_name]
  colour_upper <- ceiling(max(plot_data$expression))
  header <- ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "white", colour = "#302C2A", linewidth = 0.4) +
    annotate("text", x = 0.5, y = 0.5, label = gene_name, fontface = "italic", family = "Arial", size = 4) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0))
  heatmap <- ggplot(plot_data, aes(region, section_label, fill = expression)) +
    geom_tile(width = 0.94, height = 0.94, colour = "white", linewidth = 0.25) +
    facet_grid(. ~ stage) +
    coord_fixed() +
    scale_fill_gradientn(
      colours = heat_colours,
      limits = c(0, colour_upper),
      breaks = scales::breaks_pretty(n = 4),
      name = "log2\\n(TMM-CPM + 1)"
    ) +
    scale_x_discrete(expand = expansion(add = 0.03)) +
    scale_y_discrete(expand = expansion(add = 0.03)) +
    labs(x = NULL, y = "AP section") +
    guides(fill = guide_colourbar(barheight = grid::unit(24, "mm"), barwidth = grid::unit(3, "mm"))) +
    theme_void(base_size = 8, base_family = "Arial") +
    theme(
      axis.text.x = element_text(size = 7, colour = "black", margin = margin(t = 3)),
      axis.text.y = element_text(size = 7, colour = "black", margin = margin(r = 3)),
      axis.title.y = element_text(size = 8, angle = 90, margin = margin(r = 4)),
      strip.text = element_text(size = 10, margin = margin(b = 4)),
      panel.spacing.x = grid::unit(3.5, "mm"),
      legend.position = "right",
      legend.title = element_text(size = 6),
      legend.text = element_text(size = 6),
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(3, 0, 0, 0)
    )
  header / heatmap + plot_layout(heights = c(0.12, 1))
}

for (gene in genes) {
  save_panel(make_heatmap(gene), file.path(figure_dir, paste0("FigS5E_", gene)), width_mm, height_mm)
}

fwrite(long, file.path(table_dir, "gene_expression_per_replicate.csv"))
fwrite(heatmap_data, file.path(table_dir, "gene_expression_heatmap_source.csv"))

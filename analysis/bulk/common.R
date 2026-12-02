# Shared command-line inputs and vector export for the whole-transcriptome analyses.
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2L) stop("Usage: Rscript PANEL.R DATA_DIRECTORY OUTPUT_DIRECTORY")
input_root <- normalizePath(arguments[[1]], mustWork = TRUE)
if (!dir.exists(arguments[[2]])) dir.create(arguments[[2]], recursive = TRUE)
root_dir <- normalizePath(arguments[[2]], mustWork = TRUE)
if (identical(input_root, root_dir)) stop("Choose a separate output directory.")
figure_dir <- file.path(root_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

source_table_dir <- function(panel) {
  result <- file.path(root_dir, "tables", panel)
  dir.create(result, recursive = TRUE, showWarnings = FALSE)
  result
}

save_panel <- function(plot, filename, width_mm, height_mm) {
  svglite::svglite(paste0(filename, ".svg"), width = width_mm / 25.4, height = height_mm / 25.4)
  on.exit(grDevices::dev.off())
  print(plot)
}

root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
output_dir <- file.path(
  Sys.getenv("DREAM_PANEL_RESULTS"),
  "FigS6"
)
figure_dir <- file.path(output_dir, "figures")
individual_dir <- file.path(figure_dir, "individual_panels")
source_dir <- file.path(output_dir, "source_data")

new_music_file <- file.path(
  model_dir, "music/music_deconvolution_all_samples_long.csv"
)
mapping_object_file <- file.path(
  model_dir,
  "mapping/objects/independent_replicate_capacity_constrained_mapping.rds"
)
confidence_file <- file.path(
  model_dir,
  "mapping/tables/03_reference_profile_confidence_by_independent_mapping.csv.gz"
)
capacity_file <- file.path(
  model_dir,
  "mapping/tables/00_sample_specific_soft_capacity.csv"
)
manifest_file <- file.path(
  model_dir,
  "mapping/tables/00_bulk_sample_manifest.csv"
)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(svglite)
  library(ragg)
})

required_files <- c(
  new_music_file, mapping_object_file, confidence_file,
  capacity_file, manifest_file
)
if (!all(file.exists(required_files))) {
  stop("Missing required input(s):\n", paste(required_files[!file.exists(required_files)], collapse = "\n"))
}

dir.create(individual_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

save_svg_png <- function(plot_object, stem, width_mm, height_mm, dpi = 350) {
  svglite::svglite(
    paste0(stem, ".svg"),
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    bg = "white",
    system_fonts = list(sans = "Arial")
  )
  print(plot_object)
  grDevices::dev.off()

  ragg::agg_png(
    paste0(stem, ".png"),
    width = width_mm,
    height = height_mm,
    units = "mm",
    res = dpi,
    background = "white"
  )
  print(plot_object)
  grDevices::dev.off()
}

theme_pub <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text = element_text(colour = "#252A2E"),
      plot.title = element_text(face = "bold", colour = "#20262B"),
      plot.subtitle = element_text(colour = "#66717A"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", colour = "#30383E"),
      panel.grid = element_blank(),
      plot.margin = margin(2, 3, 2, 2)
    )
}

# -----------------------------------------------------------------------------
# A. Revised full MuSiC deconvolution: no replicate averaging.
# -----------------------------------------------------------------------------

music <- read_csv(new_music_file, show_col_types = FALSE) %>%
  mutate(
    stage_hpf = as.integer(stage_hpf),
    replicate_id = as.integer(replicate_id),
    section = factor(as.integer(section), levels = 1:8, labels = paste0("S", 1:8)),
    region = factor(region, levels = c("L2", "L1", "R1", "R2")),
    percentage = 100 * estimated_fraction,
    percentage_label = if_else(
      round(percentage) >= 1,
      paste0(round(percentage), "%"),
      ""
    )
  )

# Preserve the original visualization logic: order rows within each stage by
# their peak spatial position, then by their weighted spatial centre.
stage_orders <- music %>%
  mutate(
    section_number = as.integer(section),
    position_number = 4 * (section_number - 1L) + as.integer(region)
  ) %>%
  group_by(stage_hpf, cell_group) %>%
  summarise(
    weighted_center = weighted.mean(position_number, estimated_fraction + 1e-8),
    peak_position = position_number[which.max(estimated_fraction)],
    .groups = "drop"
  ) %>%
  arrange(stage_hpf, peak_position, weighted_center, cell_group) %>%
  group_by(stage_hpf) %>%
  summarise(cell_type_order = list(cell_group), .groups = "drop")

purple_scale <- c(
  "#FFFFFF", "#F5F0F8", "#E5D8EC", "#CBB5D8",
  "#A984BC", "#7A4E9D", "#4A1F6F"
)

make_music_heatmap <- function(stage_value, replicate_value, compact = TRUE) {
  row_order <- stage_orders$cell_type_order[stage_orders$stage_hpf == stage_value][[1]]
  plot_data <- music %>%
    filter(stage_hpf == stage_value, replicate_id == replicate_value) %>%
    mutate(cell_group = factor(cell_group, levels = rev(row_order)))

  ggplot(plot_data, aes(region, cell_group, fill = percentage)) +
    geom_tile(colour = "#F0F0F0", linewidth = 0.12) +
    geom_text(
      aes(
        label = percentage_label,
        colour = percentage >= 45
      ),
      family = "Arial",
      size = if (compact) 1.15 else 1.8,
      show.legend = FALSE
    ) +
    facet_grid(. ~ section, scales = "free_x", space = "free_x") +
    scale_fill_gradientn(
      colours = purple_scale,
      limits = c(0, 100),
      breaks = c(0, 20, 40, 60, 80, 100),
      labels = label_percent(scale = 1),
      oob = squish,
      name = "Estimated cell-type\npercentage"
    ) +
    scale_colour_manual(values = c(`FALSE` = "#252525", `TRUE` = "white")) +
    scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
    scale_y_discrete(drop = FALSE, expand = c(0, 0)) +
    labs(
      title = paste0(stage_value, " hpf - Replicate ", replicate_value),
      x = NULL,
      y = NULL
    ) +
    theme_pub(if (compact) 5.4 else 7.5) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        size = if (compact) 7.7 else 10.5,
        margin = margin(b = 2)
      ),
      strip.text.x = element_text(size = if (compact) 4.7 else 6.5),
      axis.text.x = element_text(
        size = if (compact) 4.2 else 6,
        margin = margin(t = 1)
      ),
      axis.text.y = element_text(size = if (compact) 4.15 else 6.2),
      panel.spacing.x = grid::unit(0.35, "mm"),
      legend.title = element_text(size = if (compact) 5 else 7),
      legend.text = element_text(size = if (compact) 4.6 else 6.5),
      legend.key.height = grid::unit(if (compact) 12 else 18, "mm"),
      plot.margin = margin(3, 2, 2, 2)
    )
}

music_plots <- list()
for (stage_value in c(22L, 48L, 72L)) {
  for (replicate_value in c(1L, 2L)) {
    key <- paste0(stage_value, "_", replicate_value)
    music_plots[[key]] <- make_music_heatmap(stage_value, replicate_value, compact = TRUE)
    individual_plot <- make_music_heatmap(stage_value, replicate_value, compact = FALSE)
    save_svg_png(
      individual_plot,
      file.path(
        individual_dir,
        paste0(stage_value, "hpf_replicate", replicate_value, "_updated_MuSiC_percentage_heatmap")
      ),
      width_mm = 170,
      height_mm = 92,
      dpi = 300
    )
  }
}

music_composite <- (
  (music_plots[["22_1"]] | music_plots[["22_2"]]) /
    (music_plots[["48_1"]] | music_plots[["48_2"]]) /
    (music_plots[["72_1"]] | music_plots[["72_2"]])
) +
  plot_layout(guides = "collect", heights = c(1, 1.08, 1.08)) +
  plot_annotation(
    title = "A  Revised stage-matched MuSiC deconvolution",
    subtitle = "Absolute proportions for every independently deconvolved bulk compartment; no replicate averaging",
    theme = theme(
      text = element_text(family = "Arial"),
      plot.title = element_text(size = 9.2, face = "bold", colour = "#20262B"),
      plot.subtitle = element_text(size = 6.6, colour = "#66717A")
    )
  ) &
  theme(legend.position = "right")

# -----------------------------------------------------------------------------
# B. Revised confidence-weighted mapping masses from the revised mapping object.
# -----------------------------------------------------------------------------

mapping <- readRDS(mapping_object_file)
confidence <- read_csv(confidence_file, show_col_types = FALSE) %>%
  select(cell, stage_hpf, replicate_id, confidence_tier)
capacity <- read_csv(capacity_file, show_col_types = FALSE)
manifest <- read_csv(manifest_file, show_col_types = FALSE)

mapping_mass <- lapply(names(mapping), function(mapping_name) {
  item <- mapping[[mapping_name]]
  stage_value <- item$stage_hpf
  replicate_value <- item$replicate_id

  cell_equivalent_scale <- capacity %>%
    filter(
      stage_hpf == stage_value,
      replicate_id == replicate_value,
      sample %in% item$samples
    ) %>%
    summarise(total = sum(target_cell_equivalents), .groups = "drop") %>%
    pull(total)

  as.data.frame(item$transport * cell_equivalent_scale) %>%
    tibble::rownames_to_column("cell") %>%
    pivot_longer(-cell, names_to = "sample", values_to = "weighted_cell_equivalents") %>%
    left_join(
      confidence %>% filter(
        stage_hpf == stage_value,
        replicate_id == replicate_value
      ),
      by = "cell"
    ) %>%
    group_by(sample, confidence_tier) %>%
    summarise(
      weighted_cell_equivalents = sum(weighted_cell_equivalents),
      .groups = "drop"
    ) %>%
    mutate(stage_hpf = stage_value, replicate_id = replicate_value)
}) %>%
  bind_rows() %>%
  left_join(
    manifest %>% select(sample, stage_hpf, replicate_id, section, region),
    by = c("sample", "stage_hpf", "replicate_id")
  ) %>%
  mutate(
    stage = factor(paste0(stage_hpf, " hpf"), levels = c("22 hpf", "48 hpf", "72 hpf")),
    region = factor(region, levels = c("L2", "L1", "R1", "R2")),
    confidence_tier = factor(confidence_tier, levels = c("high", "moderate", "low")),
    sample_axis = factor(
      paste0("S", section, "-", region),
      levels = unlist(lapply(
        1:8,
        function(section_value) paste0("S", section_value, "-", c("L2", "L1", "R1", "R2"))
      ))
    )
  ) %>%
  group_by(stage, replicate_id, sample_axis) %>%
  mutate(total_weighted_cell_equivalents = sum(weighted_cell_equivalents)) %>%
  ungroup()

confidence_colours <- c(
  high = "#2D78B5",
  moderate = "#75C5B3",
  low = "#D8D8D8"
)

mapping_plot <- ggplot(
  mapping_mass,
  aes(sample_axis, weighted_cell_equivalents, fill = confidence_tier)
) +
  geom_col(width = 0.82, colour = "white", linewidth = 0.08) +
  geom_hline(yintercept = 1000, linetype = 2, linewidth = 0.28, colour = "#333333") +
  facet_grid(
    replicate_id ~ stage,
    labeller = labeller(replicate_id = function(x) paste0("Replicate ", x))
  ) +
  scale_fill_manual(
    values = confidence_colours,
    labels = c(high = "High", moderate = "Moderate", low = "Low"),
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = c(0, 250, 500, 750, 1000, 1200),
    expand = c(0, 0)
  ) +
  coord_cartesian(ylim = c(0, 1225)) +
  labs(
    title = "B  Revised absolute confidence-weighted mapping",
    subtitle = "Independent mapping; sample-specific soft capacities remain constrained to 800-1,200 weighted cell equivalents",
    x = "AP section and L/R compartment",
    y = "Weighted cell equivalents",
    fill = "Mapping confidence"
  ) +
  theme_classic(base_size = 6.4, base_family = "Arial") +
  theme(
    plot.title = element_text(size = 8.5, face = "bold", colour = "#20262B"),
    plot.subtitle = element_text(size = 6.1, colour = "#66717A"),
    axis.title = element_text(size = 6.2),
    axis.text.y = element_text(size = 5.4),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 3.7),
    strip.background = element_blank(),
    strip.text.x = element_text(size = 6.5, face = "bold"),
    strip.text.y = element_text(size = 5.7, face = "bold"),
    panel.spacing.x = grid::unit(2.5, "mm"),
    legend.position = "top",
    legend.title = element_text(size = 5.8),
    legend.text = element_text(size = 5.6),
    legend.key.height = grid::unit(2.4, "mm"),
    legend.key.width = grid::unit(3.5, "mm"),
    plot.margin = margin(2, 3, 2, 3)
  )

# -----------------------------------------------------------------------------
# Audit tables and hard checks.
# -----------------------------------------------------------------------------

sample_fraction_qc <- music %>%
  group_by(sample) %>%
  summarise(total_fraction = sum(estimated_fraction), .groups = "drop")
mapping_capacity_qc <- mapping_mass %>%
  distinct(sample, total_weighted_cell_equivalents) %>%
  left_join(capacity %>% select(sample, target_cell_equivalents), by = "sample") %>%
  mutate(error = total_weighted_cell_equivalents - target_cell_equivalents)

write_csv(music, file.path(source_dir, "A_revised_full_MuSiC_deconvolution.csv.gz"))
write_csv(mapping_mass, file.path(source_dir, "B_revised_confidence_weighted_mapping.csv"))
write_csv(sample_fraction_qc, file.path(source_dir, "QA_MuSiC_fraction_sums.csv"))
write_csv(mapping_capacity_qc, file.path(source_dir, "QA_mapping_capacity_reconciliation.csv"))

stopifnot(
  all(abs(sample_fraction_qc$total_fraction - 1) < 1e-8),
  all(abs(mapping_capacity_qc$error) < 1e-6),
  n_distinct(music$sample) == 192,
  n_distinct(mapping_mass$sample) == 192,
  !any(is.na(mapping_mass$confidence_tier))
)

# -----------------------------------------------------------------------------
# Export standalone panels and the portrait supplementary composite.
# -----------------------------------------------------------------------------

save_svg_png(
  music_composite,
  file.path(figure_dir, "A_updated_full_MuSiC_deconvolution"),
  width_mm = 183,
  height_mm = 178
)
save_svg_png(
  mapping_plot,
  file.path(figure_dir, "B_updated_absolute_confidence_mapping"),
  width_mm = 183,
  height_mm = 68
)

full_figure <- wrap_elements(full = music_composite) /
  wrap_elements(full = mapping_plot) +
  plot_layout(heights = c(178, 68))

save_svg_png(
  full_figure,
  file.path(figure_dir, "FigS6_full_deconvolution_and_mapping"),
  width_mm = 183,
  height_mm = 250,
  dpi = 350
)

export_files <- c(
  file.path(figure_dir, "A_updated_full_MuSiC_deconvolution.svg"),
  file.path(figure_dir, "A_updated_full_MuSiC_deconvolution.png"),
  file.path(figure_dir, "B_updated_absolute_confidence_mapping.svg"),
  file.path(figure_dir, "B_updated_absolute_confidence_mapping.png"),
  file.path(figure_dir, "FigS6_full_deconvolution_and_mapping.svg"),
  file.path(figure_dir, "FigS6_full_deconvolution_and_mapping.png")
)
export_qa <- tibble(
  file = export_files,
  exists = file.exists(export_files),
  size_bytes = file.info(export_files)$size,
  editable_text = vapply(
    export_files,
    function(path) {
      if (!grepl("\\.svg$", path)) return(NA)
      any(grepl("<text", readLines(path, warn = FALSE), fixed = TRUE))
    },
    logical(1)
  )
)
write_csv(export_qa, file.path(source_dir, "QA_figure_exports.csv"))
stopifnot(
  all(export_qa$exists),
  all(export_qa$size_bytes > 10000),
  all(export_qa$editable_text[grepl("\\.svg$", export_qa$file)])
)

message("Updated supplementary figure written to: ", figure_dir)

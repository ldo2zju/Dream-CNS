# MA plots for the three pseudobulk contrasts.


script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "common.R"))
table_dir <- source_table_dir("FigS5C")

input_file <- file.path(table_dir, "01_three_axis_pseudobulk_DEG_results.csv.gz")

fdr_cutoff <- 0.05
logfc_cutoff <- 1
labels_per_direction <- 2L
extra_labels <- list(stage = character(), AP = character(), LR = character())
panel_width_mm <- 61
panel_height_mm <- 48
# Match the blue/red endpoints of the adjacent pattern-ranking heatmaps.
# Neutral grey remains a threshold category, not a continuous expression value.
colours <- c(Negative = "#4F6F8F", Positive = "#A94F55", Other = "#BFC5C9")

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggrepel); library(patchwork)
})

# One point = one tested gene; model effect = edgeR logFC; abundance = edgeR logCPM.
# Stage: six pseudobulks (two biological replicates/stage), Late - Early contrast.
# AP/LR: six stage-by-replicate paired blocks, not 192 independent replicates.
# Common axes preserve effect-size comparison. No clipping or artificial labels.
specs <- tibble(
  axis = c("stage", "AP", "LR"),
  title = c("Developmental stage", "Anterior-posterior", "Left-right"),
  contrast = c("72 vs 22 hpf", "S7/S8 vs S1/S2", "Right vs left; all stages"),
  negative = c("Early-high", "Anterior-high", "Left-high"),
  positive = c("Late-high", "Posterior-high", "Right-high")
)
d <- read_csv(input_file, show_col_types = FALSE)
stopifnot(setequal(unique(d$axis), specs$axis), !anyDuplicated(d[c("axis", "gene_id")]),
          all(is.finite(d$logCPM)), all(is.finite(d$logFC)),
          all(is.finite(d$PValue)), all(is.finite(d$FDR)),
          all(d$FDR >= 0 & d$FDR <= 1))
bh_check <- d %>% group_by(axis) %>% summarise(
  max_BH_difference = max(abs(p.adjust(PValue, method = "BH") - FDR)), .groups = "drop")
stopifnot(all(bh_check$max_BH_difference < 1e-10))
d <- d %>% mutate(
  passes = FDR < fdr_cutoff & abs(logFC) >= logfc_cutoff,
  plot_class = case_when(passes & logFC < 0 ~ "Negative", passes & logFC > 0 ~ "Positive", TRUE ~ "Other")
)
stopifnot(identical(d$passes, d$significant))
label_tables <- lapply(specs$axis, function(ax) {
  dd <- filter(d, axis == ax)
  stopifnot(all(extra_labels[[ax]] %in% c(dd$gene_symbol, dd$gene_id)))
  automatic <- dd %>% filter(passes, !is.na(gene_symbol), gene_symbol != "", !grepl("^ENSDARG", gene_symbol)) %>%
    arrange(FDR, desc(abs(logFC)), gene_id) %>% distinct(gene_symbol, .keep_all = TRUE) %>%
    group_by(plot_class) %>% slice_head(n = labels_per_direction) %>% ungroup()
  bind_rows(automatic, filter(dd, gene_symbol %in% extra_labels[[ax]] | gene_id %in% extra_labels[[ax]])) %>%
    distinct(gene_id, .keep_all = TRUE)
})
labels <- bind_rows(label_tables)
d <- d %>% mutate(labelled = paste(axis, gene_id) %in% paste(labels$axis, labels$gene_id))
summary <- d %>% group_by(axis) %>% summarise(
  tested = n(), negative = sum(plot_class == "Negative"), positive = sum(plot_class == "Positive"),
  below_joint_cutoff = sum(plot_class == "Other"), labelled = sum(labelled), .groups = "drop")
xlim <- c(floor(min(d$logCPM)), ceiling(max(d$logCPM)))
ylim <- c(-1, 1) * (ceiling(max(abs(d$logFC)) / 2) * 2 + 1)

make_ma <- function(ax) {
  dd <- filter(d, axis == ax)
  ll <- filter(labels, axis == ax)
  ss <- filter(specs, axis == ax)
  nn <- filter(summary, axis == ax)
  ggplot(dd, aes(logCPM, logFC)) +
    geom_hline(yintercept = 0, linewidth = .25, colour = "#6C777E") +
    geom_hline(yintercept = c(-1, 1) * logfc_cutoff, linewidth = .18, colour = "#B8BEC3", linetype = "dashed") +
    geom_point(data = filter(dd, !passes), colour = colours[["Other"]], size = .25, alpha = .28, stroke = 0) +
    geom_point(data = filter(dd, passes), aes(colour = plot_class), size = .34, alpha = .72, stroke = 0) +
    geom_point(data = ll, aes(colour = plot_class), size = 1, stroke = 0) +
    geom_text_repel(data = ll, aes(label = gene_symbol), size = 1.75, fontface = "italic", family = "Arial",
      seed = 20261010, colour = "#30383E", box.padding = .28, point.padding = .16,
      min.segment.length = 0, segment.size = .18, segment.color = "#7F898E",
      max.overlaps = Inf, max.iter = 20000, max.time = Inf, force = 2,
      ylim = c(ylim[1] + 3, ylim[2] - 3)) +
    annotate("text", x = xlim[2], y = ylim[2] - .5,
      label = paste0(ss$positive, ": ", format(nn$positive, big.mark = ",", trim = TRUE)),
      hjust = 1, vjust = 1, size = 1.7, colour = colours[["Positive"]], family = "Arial") +
    annotate("text", x = xlim[2], y = ylim[1] + .5,
      label = paste0(ss$negative, ": ", format(nn$negative, big.mark = ",", trim = TRUE)),
      hjust = 1, vjust = 0, size = 1.7, colour = colours[["Negative"]], family = "Arial") +
    scale_colour_manual(values = colours, guide = "none") +
    scale_x_continuous(limits = xlim, breaks = c(-5, 0, 5, 10, 15), expand = expansion(mult = .025)) +
    scale_y_continuous(limits = ylim, breaks = c(-10, 0, 10), expand = expansion(mult = 0)) +
    labs(title = ss$title, subtitle = ss$contrast, x = "Mean expression (log2 CPM)", y = "log2 fold change") +
    theme_classic(base_size = 6, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = .25, colour = "#30383E"),
      axis.ticks = element_line(linewidth = .25, colour = "#30383E"),
      axis.text = element_text(size = 5.5, colour = "#30383E"),
      axis.title = element_text(size = 5.8),
      plot.title = element_text(size = 7, face = "bold"),
      plot.subtitle = element_text(size = 5.3, colour = "#65717A"),
      plot.margin = margin(3, 3, 3, 3))
}

for (axis in specs$axis) {
  svg_file <- file.path(figure_dir, paste0("FigS5C_", axis, ".svg"))
  svglite::svglite(svg_file, width = panel_width_mm/25.4, height = panel_height_mm/25.4,
                   bg = "white", system_fonts = list(sans = "Arial"))
  print(make_ma(axis))
  dev.off()
}

write_csv(d, file.path(table_dir, "MA_all_tested_genes.csv.gz"))
write_csv(labels, file.path(table_dir, "MA_labelled_genes.csv"))
write_csv(summary, file.path(table_dir, "MA_gene_counts.csv"))
write_csv(bh_check, file.path(table_dir, "BH_FDR_reconciliation.csv"))

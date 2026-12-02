root_dir <- normalizePath(Sys.getenv("DREAM_DATA_ROOT"), mustWork = TRUE)
model_dir <- normalizePath(Sys.getenv("DREAM_MODELS"), mustWork = TRUE)
output_dir <- file.path(Sys.getenv("DREAM_PANEL_RESULTS"), "FigS7-S8")
figure_dir <- file.path(output_dir, "figures")
source_dir <- file.path(output_dir, "source_data")
mapping_file <- file.path(model_dir, "mapping/objects/independent_replicate_capacity_constrained_mapping.rds")
fine_file <- file.path(model_dir, "mapping/tables/01_sample_fine_state_weighted_cell_equivalents.csv.gz")
manifest_file <- file.path(model_dir, "mapping/tables/00_bulk_sample_manifest.csv")
metadata_file <- file.path(model_dir, "annotation_corrected/atlas_cell_metadata_corrected.csv.gz")
atlas_file <- file.path(root_dir, "reference/00_stage_matched_reference_UMAP.csv.gz")
cell_file <- file.path(file.path(Sys.getenv("DREAM_PANEL_RESULTS"), "trajectory/tables"), "neuronal_01_cells_with_pseudotime.csv.gz")
stage_colours <- c(`22 hpf` = "#527F9C", `48 hpf` = "#C79A49", `72 hpf` = "#B96D78")
stage_levels <- names(stage_colours)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(patchwork); library(scales); library(svglite); library(ragg)
})
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
inputs <- c(mapping_file, fine_file, manifest_file, metadata_file, atlas_file, cell_file)
stopifnot(all(file.exists(inputs)))
theme_set(theme_classic(base_size = 7, base_family = "Arial") + theme(
  plot.title = element_text(size = 8, face = "bold"),
  plot.subtitle = element_text(size = 6, colour = "#66717A"),
  axis.text = element_text(size = 6, colour = "#30383E"),
  axis.title = element_text(size = 6.5),
  strip.background = element_blank(), strip.text = element_text(size = 6.5, face = "bold"),
  legend.title = element_text(size = 6), legend.text = element_text(size = 5.5),
  plot.margin = margin(5, 5, 5, 5)))
save_plot <- function(p, name, w = 183, h = 65) {
  stem <- file.path(figure_dir, name)
  svglite::svglite(paste0(stem, ".svg"), width = w/25.4, height = h/25.4,
                  bg = "white", system_fonts = list(sans = "Arial"))
  print(p); dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "mm", res = 300, background = "white")
  print(p); dev.off()
}

# Column normalization gives comparable within-compartment fractions.
# Neither the transport model nor its capacities are refitted in this script.
maps <- readRDS(mapping_file)
manifest <- read_csv(manifest_file, show_col_types = FALSE)
cells <- read_csv(cell_file, show_col_types = FALSE) %>% select(cell, UMAP_1, UMAP_2)
meta <- read_csv(metadata_file, show_col_types = FALSE)
atlas <- read_csv(atlas_file, show_col_types = FALSE) %>%
  select(cell, UMAP_1, UMAP_2) %>% distinct(cell, .keep_all = TRUE) %>%
  left_join(meta %>% select(cell, broad_family), by = "cell", relationship = "one-to-one")
stopifnot(nrow(atlas) == 41953, !anyNA(atlas$broad_family), nrow(cells) == 6989)
rep_effects <- bind_rows(lapply(maps, function(item) {
  w <- sweep(item$transport, 2, colSums(item$transport), "/")
  bm <- manifest[match(colnames(w), manifest$sample), ]
  stopifnot(!anyNA(bm$sample), max(abs(colSums(w)-1)) < 1e-10)
  total <- rowSums(w)
  center <- as.numeric(w %*% bm$section) / pmax(total, 1e-300)
  left <- rowSums(w[, bm$region %in% c("L1", "L2"), drop = FALSE])
  right <- rowSums(w[, bm$region %in% c("R1", "R2"), drop = FALSE])
  il <- rowSums(w[, bm$region == "L1", drop = FALSE])
  ir <- rowSums(w[, bm$region == "R1", drop = FALSE])
  tibble(cell = rownames(w), stage_hpf = item$stage_hpf, replicate_id = item$replicate_id,
    weight = rowMeans(w), ap = (center-4.5)/3.5,
    lr = (right-left)/pmax(right+left, 1e-300),
    inner_lr = (ir-il)/pmax(ir+il, 1e-300))
}))
wide <- rep_effects %>% pivot_wider(names_from = replicate_id,
  values_from = c(weight, ap, lr, inner_lr), names_sep = "_rep")
stopifnot(nrow(wide) == 41953, !anyNA(wide))
# Compute direction agreement BEFORE averaging. Do not overwrite replicate
# values inside summarise and then inadvertently compare the mean to itself.
effects <- wide %>% mutate(
  ap_agree = sign(ap_rep1) == sign(ap_rep2),
  lr_agree = sign(lr_rep1) == sign(lr_rep2),
  inner_lr_agree = sign(inner_lr_rep1) == sign(inner_lr_rep2),
  ap = (ap_rep1+ap_rep2)/2, lr = (lr_rep1+lr_rep2)/2,
  inner_lr = (inner_lr_rep1+inner_lr_rep2)/2,
  stage = factor(paste(stage_hpf, "hpf"), levels = stage_levels))
neural <- effects %>% inner_join(cells, by = "cell") %>%
  group_by(stage_hpf) %>% mutate(
    relative_weight = (weight_rep1/sum(weight_rep1)+weight_rep2/sum(weight_rep2))/2,
    support = percent_rank(relative_weight)) %>% ungroup() %>% arrange(support)
stopifnot(nrow(neural) == 6989, all(abs(effects$ap) <= 1), all(abs(effects$lr) <= 1))

qc <- bind_rows(lapply(c("Neuronal subset", "All mapped reference cells"), function(scope) {
  d <- if (scope == "Neuronal subset") semi_join(wide, cells, by = "cell") else wide
  bind_rows(lapply(c("ap", "lr", "inner_lr"), function(metric) {
    d %>% group_by(stage_hpf) %>% summarise(
      r = cor(.data[[paste0(metric, "_rep1")]], .data[[paste0(metric, "_rep2")]]),
      n_cells = n(),
      sign_agreement = mean(sign(.data[[paste0(metric, "_rep1")]]) == sign(.data[[paste0(metric, "_rep2")]])),
      .groups = "drop") %>% mutate(metric = metric, scope = scope)
  }))
})) %>% mutate(stage = factor(paste(stage_hpf, "hpf"), levels = stage_levels),
  metric = factor(metric, levels = c("inner_lr", "lr", "ap"),
                  labels = c("Inner LR", "All-layer LR", "AP")),
  scope = factor(scope, levels = c("Neuronal subset", "All mapped reference cells")))
counts <- atlas %>% count(broad_family)
lab <- setNames(paste0(counts$broad_family, " (", format(counts$n, big.mark = ",", trim = TRUE), ")"), counts$broad_family)
p_atlas <- ggplot(atlas, aes(UMAP_1, UMAP_2, colour = broad_family)) +
  geom_point(size = .10, alpha = .65, stroke = 0) + coord_equal() +
  scale_colour_discrete(labels = lab, name = NULL) +
  labs(title = "A  Corrected reference-atlas annotation", subtitle = "41,953 reference cells; three matched reference stages",
       x = "Atlas UMAP 1", y = "Atlas UMAP 2") +
  theme(legend.position = "bottom", legend.key.height = unit(2.4,"mm")) +
  guides(colour = guide_legend(ncol = 2, override.aes = list(size = 1.5, alpha = 1)))
background <- crossing(stage = factor(stage_levels, levels = stage_levels), cells)
map_base <- function(d) ggplot() +
  geom_point(data = background, aes(UMAP_1, UMAP_2), colour = "#DEE2E5", size = .17, alpha = .45, stroke = 0) +
  facet_grid(. ~ stage) + coord_equal() +
  labs(x = "Neuronal UMAP 1", y = "Neuronal UMAP 2") +
  theme(legend.position = "bottom", panel.spacing.x = unit(3, "mm"))
p_stage <- map_base(neural) +
  geom_point(data = neural, aes(UMAP_1, UMAP_2, colour = stage, alpha = support), size = .34, stroke = 0) +
  scale_colour_manual(values = stage_colours, guide = "none") +
  scale_alpha_continuous(range = c(.08, .95), breaks = c(0,.5,1), labels = c("Low","Median","High"), name = "Within-stage weight percentile") +
  labs(title = "Stage-matched neuronal mapping support", subtitle = "Fixed coordinates; each stage uses its matched reference; two-replicate mean")
effect_map <- function(metric, title, subtitle, labels) {
  d <- neural %>% mutate(value = .data[[metric]], agree = .data[[paste0(metric,"_agree")]])
  map_base(d) +
    geom_point(data = d, aes(UMAP_1, UMAP_2, colour = value), size = .34, stroke = 0) +
    scale_colour_gradient2(low = "#527F9C", mid = "#F2F1ED", high = "#B96D78",
      limits = c(-1,1), breaks = c(-1,0,1), labels = labels, name = "Normalized effect") +
    labs(title = title, subtitle = subtitle) +
    guides(colour = guide_colourbar(title.position = "top", barwidth = unit(35,"mm"), barheight = unit(2,"mm")))
}
p_ap <- effect_map("ap", "Anterior-posterior mapping structure",
  "Mean of both replicates; full normalized scale; no concordance filtering", c("Anterior (-1)","0","Posterior (+1)"))
p_lr <- effect_map("lr", "Left-right mapping structure",
  "(R - L) / (R + L); mean of both replicates; descriptive, not the within-parent Fig4 score",
  c("Left (-1)","0","Right (+1)"))
qc_all <- filter(qc, scope == "All mapped reference cells")
p_qc <- ggplot(qc_all, aes(stage, metric, fill = r)) +
  geom_tile(colour = "white", linewidth = .7) +
  geom_text(aes(label = sprintf("r = %.2f", r)), size = 1.9)  +
  scale_fill_gradient2(low = "#527F9C", mid = "#F2F1ED", high = "#B96D78", limits = c(-1,1), name = "Pearson r") +
  labs(title = "C  Replicate agreement", subtitle = "Pearson correlation across all stage-matched reference cells", x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom") +
  guides(fill = guide_colourbar(barwidth = unit(30,"mm"), barheight = unit(2,"mm")))
save_plot(p_atlas, "FigS8A_stage_matched_atlas", 105, 95)
p_b <- wrap_plots(p_stage, p_ap, p_lr, ncol = 1)
save_plot(p_b, "FigS8B_neuronal_stage_AP_LR", 183, 195)
save_plot(p_qc, "FigS8C_all_mapped_cell_replicate_agreement", 85, 65)
write_csv(qc_all, file.path(source_dir, "FigS8C_all_mapped_cell_correlations.csv"))

# Full inventory: aggregate author clusters within sample FIRST. Keep parent
# identities distinct. A stage without a label is NA, never a zero abundance.
fine <- read_csv(fine_file, show_col_types = FALSE) %>%
  transmute(sample, stage_hpf, replicate_id, section, region,
    parent = raj2020_deconvolution_group, state = raj2020_assigned_cell_type,
    fraction = within_compartment_fraction) %>%
  group_by(sample, stage_hpf, replicate_id, section, region, parent, state) %>%
  summarise(fraction = sum(fraction), .groups = "drop") %>%
  mutate(key = paste(parent, state, sep = " | "))
totals <- fine %>% group_by(sample) %>% summarise(total = sum(fraction), .groups = "drop")
stopifnot(nrow(totals) == 192, max(abs(totals$total-1)) < 1e-8)
keys <- fine %>% distinct(key, parent, state) %>% arrange(parent,state) %>%
  mutate(row_label = paste0(state, "  [", parent, "]"), page = ceiling(row_number()/56))
temporal <- fine %>% group_by(key, stage_hpf, replicate_id) %>%
  summarise(fraction = mean(fraction), .groups = "drop") %>%
  complete(key = keys$key, stage_hpf = c(22,48,72), replicate_id = 1:2) %>%
  left_join(keys, by = "key") %>% mutate(
    stage = factor(paste(stage_hpf,"hpf"), levels = stage_levels),
    replicate = paste("Replicate", replicate_id))
heat_scale <- function(limit) scale_fill_gradientn(colours = c("#FFFFFF","#E6DFF0","#B9A4CE","#7A5B93","#3F2C50"),
  limits = c(0,limit), labels = label_percent(accuracy = 1), na.value = "#D9DDE0", name = "Mean mapped\nfraction")
heat_theme <- theme(axis.line = element_blank(), axis.ticks = element_blank(),
  axis.text.y = element_text(size = 5.3), axis.text.x = element_text(size = 6), legend.position = "right")
for (page in unique(keys$page)) {
  k <- filter(keys, .data$page == .env$page)
  dat <- temporal %>% filter(key %in% k$key) %>% mutate(row_label = factor(row_label, levels = rev(k$row_label)))
  p <- ggplot(dat, aes(stage, row_label, fill = fraction)) + geom_tile(colour = "white", linewidth = .15) +
    facet_grid(. ~ replicate) + heat_scale(max(temporal$fraction,na.rm = TRUE)) +
    labs(title = paste0("Complete mapped-label inventory | ",page," / ",max(keys$page)),
      subtitle = "Grey = label absent from matched reference; shared names do not establish a lineage",
      x = NULL, y = NULL) + heat_theme
  save_plot(p, paste0("FigS7A_temporal_page",page), 183, 230)
}
ap_data <- fine %>% group_by(stage_hpf, replicate_id, section, key) %>%
  summarise(fraction = mean(fraction), .groups = "drop")
for (st in c(22,48,72)) {
  d <- filter(ap_data, stage_hpf == st)
  ord <- d %>% group_by(key) %>% summarise(center = weighted.mean(section,fraction+1e-12), .groups = "drop") %>% arrange(center)
  d <- d %>% left_join(keys, by = "key") %>%
    mutate(row_label = factor(row_label, levels = rev(keys$row_label[match(ord$key,keys$key)])),
           replicate = paste("Replicate",replicate_id))
  p <- ggplot(d, aes(section,row_label,fill = fraction)) + geom_tile(colour = "white", linewidth = .15) +
    facet_grid(. ~ replicate) + heat_scale(max(ap_data$fraction)) +
    scale_x_continuous(breaks = 1:8,labels = paste0("S",1:8),expand = c(0,0)) +
    labs(title = paste0(st," hpf | Complete AP mapping profiles"),
      subtitle = "L2, L1, R1 and R2 averaged within each replicate; rows ordered by mean AP position",
      x = "AP section", y = NULL) + heat_theme
  save_plot(p, paste0("FigS7B_AP_",st,"hpf"), 183, 240)
}
write_csv(neural, file.path(source_dir,"neuronal_effects_and_support.csv.gz"))
write_csv(rep_effects, file.path(source_dir,"all_cell_effects_by_replicate.csv.gz"))
write_csv(qc, file.path(source_dir,"replicate_agreement_by_scope.csv"))
write_csv(counts, file.path(source_dir,"corrected_atlas_broad_counts.csv"))
write_csv(temporal, file.path(source_dir,"temporal_inventory.csv.gz"))
write_csv(ap_data, file.path(source_dir,"AP_inventory.csv.gz"))
write_csv(keys, file.path(source_dir,"inventory_parent_state_keys.csv"))
write_csv(tibble(file = inputs, md5 = unname(tools::md5sum(inputs))), file.path(source_dir,"input_checksums.csv"))
write_csv(totals, file.path(source_dir,"QA_fine_fraction_sums.csv"))
print(qc, n = Inf)
message("Finished: ",output_dir)

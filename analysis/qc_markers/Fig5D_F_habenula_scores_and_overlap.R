args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript SCRIPT.R DATA_DIRECTORY OUTPUT_DIRECTORY MODEL_DIRECTORY")
root <- normalizePath(args[[1]], mustWork = TRUE)
out <- args[[2]]
model <- normalizePath(args[[3]], mustWork = TRUE)
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
})
for (d in c("figures", "source_data")) dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
files <- c(file.path(model, "inputs/bulk_counts_by_gene_id.rds"), file.path(model, "inputs/bulk_sample_manifest.csv"),
  file.path(model, "inputs/bulk_gene_annotation_provenance.csv"), file.path(root, "markers/marker_set_audit.csv"))
hash <- tools::md5sum(files)
counts <- readRDS(files[1])
meta <- fread(files[2])[stage_hpf == 72][order(replicate_id, section, region)]
ann <- fread(files[3])
stopifnot(ncol(counts) == 192, nrow(counts) == 32057, nrow(meta) == 64, !anyDuplicated(rownames(counts)))
y <- calcNormFactors(DGEList(counts[, meta$sample]), method = "TMM")
cp <- cpm(y)
norm <- data.table(sample = meta$sample, lib_size = y$samples$lib.size, TMM = y$samples$norm.factors)
fwrite(norm, file.path(out, "source_data/TMM_72hpf.csv"))
reference_cpm <- file.path(model, "bulk_evidence/01_TMM_CPM_by_gene_id.rds")
model_cpm <- readRDS(reference_cpm)
stopifnot(max(abs(cp - model_cpm[rownames(cp), colnames(cp)])) < 1e-08)
markers <- fread(files[4])[module == "C60_all_including_candidates", unique(gene)]
stopifnot(length(markers) == 70)
# Preserve the fixed marker list, record all current ID assignments explicitly.
cross <- rbindlist(lapply(markers, function(g) {
  a <- ann[tolower(preferred_symbol) == tolower(g)]
  stopifnot(nrow(a) > 0)
  data.table(marker = g, gene_id = a$gene_id, symbol = a$preferred_symbol, n_ids = nrow(a), rule = if (nrow(a) >
    1)
    "pooled marker unit for score; excluded from unambiguous gene candidates" else "unique current bulk symbol")
}))
fwrite(cross, file.path(out, "source_data/70_marker_gene_ID_crosswalk.csv"))
left <- meta[section == 2 & region == "L1"][order(replicate_id)]$sample
right <- meta[section == 2 & region == "R1"][order(replicate_id)]$sample
stopifnot(length(left) == 2, length(right) == 2)
l <- cp[, left]
r <- cp[, right]
x <- data.table(gene_id = rownames(cp), L = rowMeans(l), R = rowMeans(r), rep1 = log2((r[, 1] +
  0.5)/(l[, 1] + 0.5)), rep2 = log2((r[, 2] + 0.5)/(l[, 2] + 0.5)))
x[, symbol := ann$preferred_symbol[match(gene_id, ann$gene_id)]]
x[, `:=`(mean_cpm = (L + R)/2, M = log2((R + 0.5)/(L + 0.5)), reference_marker = gene_id %in% cross[n_ids ==
  1]$gene_id)]
x[, `:=`(expression_pass = mean_cpm >= 1, right_pass = mean_cpm >= 1 & M >= 1 & rep1 > 0 & rep2 >
  0, left_pass = mean_cpm >= 1 & M <= -1 & rep1 < 0 & rep2 < 0)]
x[, candidate := right_pass & reference_marker]
x[, category := fifelse(!expression_pass, "Below expression cutoff", fifelse(candidate, "Habenula candidate",
  fifelse(right_pass, "Right-associated", fifelse(left_pass, "Left-associated", "Other expressed"))))]
x[, A := log2(mean_cpm + 0.5)]
fwrite(x, file.path(out, "source_data/all_gene_screen.csv"))
fwrite(x[candidate == TRUE], file.path(out, "source_data/habenula_candidates.csv"))
# Score is a mean over 70 named marker units. Only the explicitly ambiguous unit pools two
# IDs.
mm <- t(vapply(markers, function(g) colSums(cp[cross[marker == g]$gene_id, , drop = FALSE]), numeric(ncol(cp))))
rownames(mm) <- markers
colnames(mm) <- colnames(cp)
z <- mm
for (rep in 1:2) {
  ii <- which(meta$replicate_id == rep)
  zz <- t(scale(t(log2(mm[, ii, drop = FALSE] + 1))))
  zz[!is.finite(zz)] <- 0
  z[, ii] <- zz
}
score <- copy(meta)
score[, score70 := colMeans(z)]
unique_markers <- cross[n_ids == 1, unique(marker)]
score[, score69 := colMeans(z[unique_markers, , drop = FALSE])]
bars <- score[region %in% c("L1", "R1"), .(score70 = mean(score70), score69 = mean(score69)), by = .(replicate_id,
  section)]
bars[, rank70 := frank(-score70, ties.method = "min"), by = replicate_id]
bars[, rank69 := frank(-score69, ties.method = "min"), by = replicate_id]
fwrite(score, file.path(out, "source_data/sample_marker_scores.csv"))
fwrite(bars, file.path(out, "source_data/inner_section_scores.csv"))
fwrite(data.table(file = basename(files), md5 = unname(hash)), file.path(out, "source_data/input_checksums.csv"))
theme_set(theme_classic(base_size = 8, base_family = "Arial") + theme(axis.text = element_text(colour = "#30383C"),
  axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.3), plot.title = element_text(size = 9,
    face = "bold"), plot.subtitle = element_text(size = 7, colour = "#64717A"), legend.title = element_blank(),
  legend.text = element_text(size = 6.5), plot.margin = margin(5, 6, 5, 5)))
bars[, replicate := factor(replicate_id, labels = c("Replicate 1", "Replicate 2"))]
bar <- ggplot(bars, aes(factor(section), score70, fill = replicate)) + annotate("rect", xmin = 1.5,
  xmax = 2.5, ymin = -Inf, ymax = Inf, fill = "#F4E8CE", alpha = 0.6) + geom_hline(yintercept = 0,
  colour = "#7B858A", linewidth = 0.3) + geom_col(position = position_dodge(0.76), width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", score70)), position = position_dodge(0.76), vjust = ifelse(bars$score70 >=
    0, -0.4, 1.25), size = 2.3) + scale_fill_manual(values = c("#4E8098", "#A7BDC7")) + scale_x_discrete(labels = paste0("S",
  1:8)) + scale_y_continuous(expand = expansion(mult = c(0.18, 0.22))) + labs(title = "Spatial support for a habenula-associated program",
  subtitle = "72 hpf | 70 fixed markers | inner compartments, mean of L1 and R1", x = "Anterior-posterior section",
  y = "Mean marker expression z-score", caption = "Gene-ID bulk input; marker-wise z-scores across 32 compartments per replicate.\nOne marker unit pools two IDs; S2 is highlighted as the assessed region, not as a uniquely proven peak.") +
  theme(legend.position = "top", legend.justification = "left", plot.caption = element_text(size = 6.5,
    hjust = 0))
save_plot <- function(p, name, w, h) {
  stem <- file.path(out, "figures", name)
  svglite::svglite(paste0(stem, ".svg"), width = w/25.4, height = h/25.4)
  print(p)
  dev.off()
  cairo_pdf(paste0(stem, ".pdf"), width = w/25.4, height = h/25.4, family = "Arial")
  print(p)
  dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "mm", res = 300, background = "white")
  print(p)
  dev.off()
}
save_plot(bar + labs(title = NULL, subtitle = NULL, caption = NULL), "Fig5D_region_scores", 125,
  65)
summary <- data.table(total_genes = nrow(x), expressed = sum(x$expression_pass), right_screen = sum(x$right_pass),
  left_screen = sum(x$left_pass), candidate_IDs = sum(x$candidate), fixed_markers = length(markers),
  unique_marker_units = length(unique_markers), rank_changes_excluding_ambiguous = sum(bars$rank70 !=
    bars$rank69))
fwrite(summary, file.path(out, "source_data/screen_summary.csv"))

shared_markers <- cross[n_ids == 1L & gene_id %in% x[candidate == TRUE, gene_id], unique(marker)]
stopifnot(length(shared_markers) == sum(x$candidate))
overlap <- data.table(right_only = sum(x$right_pass) - sum(x$candidate),
  overlap = length(shared_markers), marker_only = length(setdiff(markers, shared_markers)),
  eligible_marker_only = length(setdiff(unique_markers, shared_markers)),
  ambiguous_markers = length(setdiff(markers, unique_markers)), total_reference_markers = length(markers))
fwrite(overlap, file.path(out, "source_data", "Fig5F_intersection_counts.csv"))
# Equal-size circles identify sets; only the printed counts encode set sizes.
angle <- seq(0, 2*pi, length.out = 241)
circles <- rbindlist(lapply(c("Reference markers", "Right-associated bulk genes"), function(label) {
  centre <- if (label == "Reference markers") -0.58 else 0.58
  data.table(set = label, x = centre + cos(angle), y = sin(angle))
}))
counts_label <- data.table(x = c(-0.89, 0, 0.89), y = 0,
  count = c(overlap$marker_only, overlap$overlap, overlap$right_only))
venn <- ggplot(circles, aes(x, y, group = set, fill = set)) +
  geom_polygon(alpha = 0.55, colour = "#646B73", linewidth = 0.3) +
  geom_text(data = counts_label, aes(x, y, label = count), inherit.aes = FALSE, size = 3.6) +
  annotate("text", x = c(-0.9, 0.9), y = 1.24, size = 2.8,
           label = c("Dorsal habenula\nreference markers", "Right-associated\nbulk genes")) +
  scale_fill_manual(values = c("Reference markers" = "#B47BAD", "Right-associated bulk genes" = "#72B6D3")) +
  coord_equal() + theme_void() + theme(legend.position = "none")
save_plot(venn, "Fig5F_marker_bulk_overlap", 95, 65)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
stopifnot(identical(hash, tools::md5sum(files)))

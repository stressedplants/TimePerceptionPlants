# ==============================================================================
# 19_plot_from_source_data.R
# Redraws the figure panels using only the source-data workbook from
# 18_source_data_workbook.R, so the workbook can be checked against the figures
# by eye. No other data are read.
# Inputs:
#   outputs/source_data/Source_Data.xlsx
# Outputs:
#   plots/source_data_check/<panel>.pdf, one per sheet
# Stands alone: it does not need 0_load_packages_and_functions.R.
# ==============================================================================

library(openxlsx)
library(ggplot2)
library(pheatmap)
library(patchwork)
library(RColorBrewer)

# Settings ---------------------------------------------------------------------

source_data_file <- "outputs/source_data/Source_Data.xlsx"
check_dir <- "plots/source_data_check"
condition_colours <- c(dark = "black", light = "lightyellow", both = "grey")

dir.create(check_dir, recursive = TRUE, showWarnings = FALSE)

# Helpers ----------------------------------------------------------------------

# each sheet: title and notes, blank row, main table, then any extra tables, each
# after a blank row and a "Table: <name>" line. Returns the main table, or the named one.
read_panel <- function(sheet, table = NULL) {
  cells <- read.xlsx(source_data_file, sheet = sheet, colNames = FALSE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
  cells <- as.matrix(cells)
  blank <- rowSums(!is.na(cells)) == 0
  block <- cumsum(blank)[!blank] # blocks of non-blank rows
  blocks <- split(which(!blank), block)
  rows <- if (is.null(table)) {
    blocks[[2]]
  } else {
    found <- Filter(function(b) identical(unname(cells[b[1], 1]), paste("Table:", table)), blocks)
    if (!length(found)) stop("no table '", table, "' in sheet ", sheet)
    found[[1]][-1]
  }
  header <- cells[rows[1], ]
  used <- !is.na(header)
  out <- as.data.frame(cells[rows[-1], used, drop = FALSE], stringsAsFactors = FALSE)
  names(out) <- header[used]
  out[] <- lapply(out, type.convert, as.is = TRUE)
  out
}

# Figure 1c,d: predicted vs true flowering time --------------------------------

for (panel in c("Fig1c", "Fig1d")) {
  fig <- read_panel(panel)
  residuals <- fig$true_days_to_flower - fig$predicted_days_to_flower
  # R^2 as 1 - residual SS / total SS (this matches the published 0.76)
  r2 <- 1 - sum(residuals^2) / sum((fig$true_days_to_flower - mean(fig$true_days_to_flower))^2)
  label <- sprintf("R^2: %.2f\nRMSE: %.2f", r2, sqrt(mean(residuals^2)))
  
  p <- ggplot(fig, aes(x = true_days_to_flower, y = predicted_days_to_flower)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    geom_point(colour = "#1f77b4") +
    annotate("text", x = Inf, y = -Inf, label = label, hjust = 1.1, vjust = -0.5) +
    labs(x = "True Days to Flower", y = "Predicted Days to Flower", title = panel) +
    theme_bw()
  ggsave(file.path(check_dir, paste0(panel, ".pdf")), plot = p, width = 4, height = 3.5)
}

# Figure 1e: cross-correlation heatmap -----------------------------------------

fig <- read_panel("Fig1e")
cross_cor <- as.matrix(fig[, fig$gene])
rownames(cross_cor) <- fig$gene
gene_annotation <- data.frame(condition = fig$condition_primarily_expressed, row.names = fig$gene)

pheatmap(cross_cor,
         annotation_row = gene_annotation, annotation_col = gene_annotation,
         annotation_colors = list(condition = condition_colours),
         main = "Fig1e", filename = file.path(check_dir, "Fig1e.pdf"), width = 7, height = 6
)

# Figure 1f: correlation with flowering time -----------------------------------

fig <- read_panel("Fig1f")
correlation_columns <- c("FT_mean_control_dark", "FT_mean_treatment_light", "FT_st_error_control_dark", "FT_st_error_treatment_light")
ft_cor <- t(as.matrix(fig[, correlation_columns]))
colnames(ft_cor) <- fig$gene

row_annotation <- data.frame(
  condition = ifelse(grepl("dark", correlation_columns), "dark", "light"),
  variable = ifelse(grepl("mean", correlation_columns), "mean", "st err"),
  row.names = correlation_columns
)
gene_annotation <- data.frame(condition = fig$condition_primarily_expressed, row.names = fig$gene)

# columns stay in the sheet's order; rows are clustered as in the figure
pheatmap(ft_cor,
         cluster_cols = FALSE,
         annotation_row = row_annotation, annotation_col = gene_annotation,
         annotation_colors = list(condition = condition_colours),
         main = "Fig1f", filename = file.path(check_dir, "Fig1f.pdf"), width = 8, height = 3.5
)

# Figure 3a,b: LOD profiles ----------------------------------------------------

lod_colours <- list(
  Fig3a = c("grey44", "#74c476", "#238b45"),
  Fig3b = c("grey44", "#6baed6", "#2171b5")
)
qtl_gap_cM <- 25 # gap between chromosomes on the x-axis, as in qtl's plot.scanone

for (panel in c("Fig3a", "Fig3b")) {
  lod <- read_panel(panel)
  thresholds <- read_panel(panel, table = "thresholds")
  features <- read_panel(panel, table = "features")
  
  # chromosomes side by side: offset each by the length of those before it plus a gap
  chrs <- unique(lod$chr)
  chr_length <- tapply(lod$position_cM, factor(lod$chr, levels = chrs), max)
  chr_offset <- setNames(c(0, cumsum(chr_length + qtl_gap_cM))[seq_along(chrs)], chrs)
  lod$x <- lod$position_cM + chr_offset[as.character(lod$chr)]
  features$x_start <- features$start_cM + chr_offset[as.character(features$chr)]
  features$x_end <- features$end_cM + chr_offset[as.character(features$chr)]
  
  long <- do.call(rbind, lapply(seq_len(nrow(thresholds)), function(i) {
    data.frame(chr = lod$chr, x = lod$x, LOD = lod[[thresholds$trait[i]]], trait = thresholds$label[i])
  }))
  colours <- setNames(lod_colours[[panel]], thresholds$label)
  
  p <- ggplot(long, aes(x = x, y = LOD, colour = trait, group = interaction(trait, chr))) +
    geom_rect(data = features[features$start_cM != features$end_cM, ], aes(xmin = x_start, xmax = x_end, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey", alpha = 0.6) +
    geom_vline(data = features[features$start_cM == features$end_cM, ], aes(xintercept = x_start, linetype = feature)) +
    geom_hline(data = thresholds, aes(yintercept = lod_threshold_p05, colour = label), linewidth = 1) +
    geom_line() +
    scale_colour_manual(values = colours) +
    scale_linetype_manual(values = rep(c("dashed", "dotted"), length.out = sum(features$start_cM == features$end_cM))) +
    labs(x = if (length(chrs) > 1) paste("Chromosome", paste(chrs, collapse = " and ")) else paste("Chromosome", chrs, "position (cM)"), y = "LOD score", colour = NULL, linetype = NULL, title = panel) +
    theme_bw()
  ggsave(file.path(check_dir, paste0(panel, ".pdf")), plot = p, width = 7, height = 4.5)
}

# Figure 3c,d: warping offset by allele ----------------------------------------

allele_colours <- c("Ws-2" = "blue", "Tnz-1" = "red")
shift_h <- 104 # time of the missed light cue, marked on the plot

for (panel in c("Fig3c", "Fig3d")) {
  fig <- read_panel(panel)
  long <- do.call(rbind, lapply(names(allele_colours), function(g) {
    data.frame(time_h = fig$time_h, mean = fig[[paste(g, "mean")]], SD = fig[[paste(g, "SD")]], allele = g)
  }))
  
  # check: the group means are the means of the individual lines in the sheet
  lines <- read_panel(panel, table = "lines")
  for (g in names(allele_colours)) {
    recomputed <- rowMeans(lines[, grepl(paste0("(", g, ")"), names(lines), fixed = TRUE), drop = FALSE])
    message(panel, " ", g, ": largest difference from recomputed mean = ", signif(max(abs(recomputed - fig[[paste(g, "mean")]])), 2))
  }
  
  p <- ggplot(long, aes(x = time_h, y = mean, colour = allele, fill = allele)) +
    geom_ribbon(aes(ymin = mean - SD, ymax = mean + SD), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1.2) +
    geom_vline(xintercept = shift_h, linetype = "dashed") +
    scale_colour_manual(values = allele_colours) +
    scale_fill_manual(values = allele_colours) +
    labs(x = "Time (h)", y = "Warping offset (h)", colour = NULL, fill = NULL, title = panel) +
    theme_minimal()
  ggsave(file.path(check_dir, paste0(panel, ".pdf")), plot = p, width = 6, height = 4)
}

# Figure 3e,f: boxplots by allele ----------------------------------------------

for (panel in c("Fig3e", "Fig3f")) {
  fig <- read_panel(panel)
  trait <- names(fig)[4]
  fig$allele <- factor(fig$allele, levels = c("Ws-2", "Tnz-1"))
  plots <- lapply(unique(fig$marker), function(marker) {
    d <- fig[fig$marker == marker, ]
    p_value <- t.test(d[[trait]] ~ d$allele)$p.value
    ggplot(d, aes(x = allele, y = .data[[trait]])) +
      geom_boxplot(width = 0.6, fill = "grey", outlier.shape = NA) +
      labs(title = marker, subtitle = sprintf("T-test, p = %.2g", p_value), x = "Genotype", y = trait) +
      theme_classic()
  })
  ggsave(file.path(check_dir, paste0(panel, ".pdf")), plot = wrap_plots(plots), width = 6, height = 4)
}

# Figure 4a: splice-junction heatmap -------------------------------------------

fig <- read_panel("Fig4a")
samples <- read_panel("Fig4a", table = "samples")
proportions <- as.matrix(fig[, samples$sample])
rownames(proportions) <- fig$junction

kh_labels <- c("0" = "Ws-2/Ws-2", "1" = "Hetero/Ws-2", "2" = "Tnz-1/Ws-2", "3" = "Tnz-1/Hetero", "4" = "Tnz-1/Tnz-1")
sample_annotation <- data.frame(
  `KH genotype` = factor(kh_labels[as.character(samples$KH_Tnz1_copies)], levels = kh_labels),
  `Light treatment` = samples$light_treatment,
  row.names = samples$sample, check.names = FALSE
)
junction_annotation <- data.frame(gene = fig$gene, row.names = fig$junction)
gene_colours <- c("MAF1 (FLM)" = "yellow", "MAF2 (AGL31)" = "darkgreen", "MAF3 (AGL70)" = "lightgreen", "FLC" = "orange", "MAF4" = "cyan", "MAF5" = "purple", "rare junctions (pooled)" = "white")

pheatmap(proportions,
         scale = "row", cutree_cols = 2, show_colnames = FALSE,
         color = colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100),
         annotation_col = sample_annotation, annotation_row = junction_annotation,
         annotation_colors = list(
           `KH genotype` = setNames(c("white", "pink", "lightblue", "mediumblue", "black"), kh_labels),
           `Light treatment` = c(Dark = "black", Light = "lightyellow"),
           gene = gene_colours[unique(fig$gene)]
         ),
         main = "Fig4a", filename = file.path(check_dir, "Fig4a.pdf"), width = 10, height = 6
)

# Figure 4c: chimeric junction reads per RIL -----------------------------------

fig <- read_panel("Fig4c")
fig$line <- factor(fig$line, levels = fig$line) # keep the sheet's (plotted) order

p <- ggplot(fig, aes(x = line, y = reads_total, fill = KH29_allele)) +
  geom_col() +
  scale_fill_manual(values = c("Tnz-1" = "blue", "Hetero" = "violet", "Ws-2" = "grey")) +
  labs(x = "RILs", y = "# MAF2/3 chimeric SJs", fill = "KH29 genotype", title = "Fig4c") +
  theme_classic() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(file.path(check_dir, "Fig4c.pdf"), plot = p, width = 10, height = 3.5)

# Figure 5a: HIF bolting time ---------------------------------------------------

fig <- read_panel("Fig5a")
letters_table <- read_panel("Fig5a", table = "letters")
genotype_order <- letters_table$genotype # sheet order = plotted order
fig$genotype <- factor(fig$genotype, levels = genotype_order)
letters_table$genotype <- factor(letters_table$genotype, levels = genotype_order)
letters_table$y <- max(fig$days_to_bolting) + 0.08 * diff(range(fig$days_to_bolting))

p <- ggplot(fig, aes(x = genotype, y = days_to_bolting)) +
  geom_vline(xintercept = c(1.5, length(genotype_order) - 0.5), linetype = "dotted", colour = "grey70") +
  geom_boxplot(fill = "grey90", colour = "grey30", width = 0.6, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), colour = "grey20", alpha = 0.6, size = 1.5) +
  geom_text(data = letters_table, aes(x = genotype, y = y, label = significance_group), inherit.aes = FALSE) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  labs(x = "genotype", y = "Days until bolting under LD", title = "Fig5a") +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank())
ggsave(file.path(check_dir, "Fig5a.pdf"), plot = p, width = 6, height = 3.5)

# Figure 5b: model coefficients (printed, and drawn as a table) -----------------

fig <- read_panel("Fig5b")
coefficient_table <- data.frame(
  Term = fig$term_label,
  `Coefficient (95% CI)` = sprintf("%.2f (%.2f-%.2f)", fig$coefficient_exp, fig$ci95_low_exp, fig$ci95_high_exp),
  t = ifelse(fig$term == "(Intercept)", "", sprintf("%.2f", fig$t_value)),
  p = ifelse(fig$term == "(Intercept)", "", ifelse(fig$p_value < 0.001, formatC(fig$p_value, format = "e", digits = 1), sprintf("%.3f", fig$p_value))),
  check.names = FALSE
)
print(coefficient_table)
pdf(file.path(check_dir, "Fig5b.pdf"), width = 7, height = 2)
grid::grid.newpage()
gridExtra::grid.table(coefficient_table, rows = NULL)
dev.off()

# Figure 5c,d: mutational profiles ---------------------------------------------

for (panel in c("Fig5c", "Fig5d")) {
  fig <- read_panel(panel)
  domains <- read_panel(panel, table = "domains")
  moving_avg_offset <- 5 # domains are drawn at position + 5, as in 14_ecotypes.R
  p <- ggplot(fig, aes(x = alignment_position)) +
    geom_vline(xintercept = c(domains$start, domains$end) + moving_avg_offset, colour = "black") +
    geom_point(data = fig[fig$hotspot, ], aes(y = identity_called_bases), colour = "grey", size = 1) +
    geom_line(aes(y = rolling_average), na.rm = TRUE) +
    labs(x = "position (bp)", y = "identity", title = panel) +
    theme_bw()
  ggsave(file.path(check_dir, paste0(panel, ".pdf")), plot = p, width = 6, height = 3)
}

# Figure 5g,h: ecotype flowering time by KH17 group -----------------------------

for (panel in c("Fig5g", "Fig5h")) {
  fig <- read_panel(panel)
  value <- names(fig)[ncol(fig)]
  fig$accession <- factor(fig$accession, levels = fig$accession) # plotted order
  p <- ggplot(fig, aes(x = accession, y = .data[[value]], fill = kh17_group)) +
    geom_col(colour = "grey30") +
    scale_fill_manual(values = c("Tnz-1-like" = "red", "Ws-2-like" = "blue", neither = "grey")) +
    labs(x = "Ecotype", y = value, title = panel) +
    theme_classic()
  ggsave(file.path(check_dir, paste0(panel, ".pdf")), plot = p, width = 5, height = 3.5)
}

message("check plots written to ", check_dir)
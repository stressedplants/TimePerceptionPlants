# ==============================================================================
# 18_source_data_workbook.R
# Builds the source-data workbook required by Springer Nature: one sheet per
# figure panel, each holding the numbers plotted in that panel and nothing else.
# Each sheet starts with a title and short notes, then a blank row, then the
# table. Extra tables (e.g. thresholds, gene positions) follow after a blank row,
# each headed "Table: <name>".
# 19_plot_from_source_data.R redraws the panels from this workbook alone, as a check.
# Inputs (Figure 1):
#   outputs/tpm_tables/TPM_master_C.csv, TPM_master_T.csv       (expression, from 2)
#   outputs/traits/FT_exp_combined.csv                           (FT mean and SE, from 1)
#   outputs/elastic_net/commonENgenes.csv                        (from 3, used as a check)
#   data/handPickedElasticNetGenes.csv                           (genes in Fig. 1e,f)
#   python_results/DEG_Tnz_Ws_fixed/{Control,Treatment}/analysis/predictions/meanft_predictions.xlsx
# Inputs (Figure 3):
#   outputs/QTL/QTL_maping_lod_filtered_table.RData                 (QTL scan and thresholds, from 10)
#   outputs/QTL/QTL_plots_genotype_info.csv                      (from 10)
#   outputs/warping/reg_fulllength_to_means_ori{SDLD,LDLD}.RData (from 8)
# Inputs (Figure 4):
#   outputs/splicing/splice_heatmap_proportions.csv, splice_sample_annotation.csv, weirdSplices.csv (from 15)
# Inputs (Figure 5):
#   outputs/confirmation_floweringtime/bolting_days_long.csv, bolting_letters.csv,
#     bolting_lm_coefficients.csv, dunn_test_all_pairs_ft.csv (from 16)
#   outputs/ecotypes/mutational_profile_{kh17,kh29}.csv, domains_{kh17,kh29}.csv,
#     ecotype_flowering_kh17.csv (from 14)
# Outputs:
#   outputs/source_data/Source_Data.xlsx
# Run 0_load_packages_and_functions.R first (packages, genotype names, time settings).
# To add a figure: add a section below that builds each panel's table and calls add_panel().
# ==============================================================================

library(data.table)
library(readxl)
library(openxlsx)
library(pheatmap)
library(qtl)
library(fda)

# Settings ---------------------------------------------------------------------

source_data_file <- "outputs/source_data/Source_Data.xlsx"
expression_files <- c(control = "outputs/tpm_tables/TPM_master_C.csv", treatment = "outputs/tpm_tables/TPM_master_T.csv")
phenotype_file <- "outputs/traits/FT_exp_combined.csv"
handpicked_file <- "data/handPickedElasticNetGenes.csv"
common_genes_file <- "outputs/elastic_net/commonENgenes.csv"
prediction_file <- function(condition) {
  file.path("python_results/DEG_Tnz_Ws_fixed", condition, "analysis/predictions/meanft_predictions.xlsx")
}

# Fig. 1e: the gene clusters are cut from the row dendrogram of the correlation heatmap.
# cutree() numbers clusters in the order genes appear in handpicked_file, so with the
# current file cluster 1 (first gene BBX14) is "dark".
n_gene_clusters <- 3
cluster_labels <- c("1" = "dark", "2" = "light", "3" = "both")

# Helpers ----------------------------------------------------------------------

wb <- createWorkbook()
bold <- createStyle(textDecoration = "bold")

# one sheet per panel: title in row 1, notes below it, a blank row, then the table;
# any extra tables follow, each after a blank row and a "Table: <name>" line
add_panel <- function(sheet, title, notes, table, extra_tables = list()) {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, x = c(title, notes), startRow = 1)
  addStyle(wb, sheet, style = bold, rows = 1, cols = 1)
  row <- length(notes) + 3
  writeData(wb, sheet, x = table, startRow = row, headerStyle = bold)
  row <- row + nrow(table) + 2
  for (name in names(extra_tables)) {
    writeData(wb, sheet, x = paste("Table:", name), startRow = row)
    addStyle(wb, sheet, style = bold, rows = row, cols = 1)
    writeData(wb, sheet, x = extra_tables[[name]], startRow = row + 1, headerStyle = bold)
    row <- row + nrow(extra_tables[[name]]) + 3
  }
  setColWidths(wb, sheet, cols = seq_len(ncol(table)), widths = "auto")
}

# genotype names differ between tables (e.g. "WT_10_C", "WxT_10."); reduce them to one key
line_key <- function(x) {
  x <- toupper(x)
  ifelse(grepl("TNZ", x), "TNZ_1",
         ifelse(grepl("WS", x), "WS_2", paste0("WT_", sub("^\\D*(\\d+).*$", "\\1", x)))
  )
}

read_master <- function(file) {
  x <- fread(file, data.table = FALSE)
  x <- x[, names(x) != "V1", drop = FALSE] # row-number column added by write.csv()
  stopifnot(names(x)[1] == "gene_id")
  x
}

# Shared data ------------------------------------------------------------------

# control and treatment TPM side by side, genes in rows (the postdoc's "rnaseq" table)
rnaseq <- merge(read_master(expression_files["control"]), read_master(expression_files["treatment"]), by = "gene_id")
rownames(rnaseq) <- rnaseq$gene_id
rnaseq <- as.matrix(rnaseq[, -1])

handpicked <- read.csv(handpicked_file)
missing_genes <- setdiff(handpicked$id, rownames(rnaseq))
if (length(missing_genes)) stop("not in the TPM tables: ", paste(missing_genes, collapse = ", "))

common_genes <- read.csv(common_genes_file, header=TRUE)[,1]
not_common <- setdiff(handpicked$id, common_genes)
if (length(not_common)) warning("hand-picked genes not in commonENgenes.csv: ", paste(not_common, collapse = ", "))

# flowering-time mean and SE per line (the postdoc's "physiology" table)
phenotypes <- read.csv(phenotype_file, row.names = 1)
phenotypes$line <- line_key(rownames(phenotypes))
# keep lines with RNA-seq in both conditions
phenotypes <- phenotypes[paste0(phenotypes$line, "_C") %in% colnames(rnaseq) &
                           paste0(phenotypes$line, "_T") %in% colnames(rnaseq), ]
message(nrow(phenotypes), " lines have flowering time and RNA-seq in both conditions")

# Figure 1c,d: predicted vs true flowering time --------------------------------

prediction_panels <- c(Fig1c = "Control", Fig1d = "Treatment")

for (panel in names(prediction_panels)) {
  condition <- prediction_panels[[panel]]
  predictions <- read_excel(prediction_file(condition))
  # the first column holds the sample names if pandas wrote its index
  sample_names <- if (!names(predictions)[1] %in% c("true", "predicted")) predictions[[1]] else seq_len(nrow(predictions))
  panel_table <- data.frame(
    sample = sample_names,
    true_days_to_flower = predictions$true,
    predicted_days_to_flower = predictions$predicted
  )
  
  residuals <- panel_table$true_days_to_flower - panel_table$predicted_days_to_flower
  r2_pearson <- cor(panel_table$true_days_to_flower, panel_table$predicted_days_to_flower)^2
  r2_residual <- 1 - sum(residuals^2) / sum((panel_table$true_days_to_flower - mean(panel_table$true_days_to_flower))^2)
  rmse <- sqrt(mean(residuals^2))
  message(sprintf("%s: squared Pearson R = %.2f, 1 - SSres/SStot = %.2f, RMSE = %.2f", panel, r2_pearson, r2_residual, rmse))
  
  # check that "true" is the flowering-time mean used for Fig. 1f
  if (is.character(sample_names)) {
    ft_mean <- phenotypes$FT_mean[match(line_key(sample_names), phenotypes$line)]
    message(sprintf("  largest difference between 'true' and %s FT_mean: %.3g", phenotype_file, max(abs(ft_mean - panel_table$true_days_to_flower), na.rm = TRUE)))
  }
  
  add_panel(panel,
            title = sprintf("Fig. 1%s: elastic-net prediction of mean flowering time from %s gene expression", substr(panel, 5, 5), tolower(condition)),
            notes = c(
              "One row per line (leave-one-out cross-validation; each prediction is from the model that left that line out).",
              "Genes: those differentially expressed between Ws-2 and Tnz-1.",
              sprintf("R^2 (squared Pearson correlation) = %.2f; RMSE = %.2f days; n = %d lines.", r2_pearson, rmse, nrow(panel_table))
            ),
            table = panel_table
  )
}

# Figure 1e: cross-correlation of the hand-picked genes ------------------------

# Pearson correlation across all samples, control and treatment pooled
handpicked_expression <- rnaseq[handpicked$id, ]
cross_cor <- cor(t(handpicked_expression))
dimnames(cross_cor) <- list(handpicked$common, handpicked$common)

# pheatmap defaults (Euclidean distance, complete linkage), as in the figure
cross_cor_heatmap <- pheatmap(cross_cor, silent = TRUE)
gene_cluster <- cutree(cross_cor_heatmap$tree_row, k = n_gene_clusters)
gene_annotation <- data.frame(
  gene_id = handpicked$id,
  gene = handpicked$common,
  cluster = gene_cluster,
  condition_primarily_expressed = cluster_labels[as.character(gene_cluster)]
)
for (k in sort(unique(gene_cluster))) {
  message("cluster ", k, " (", cluster_labels[[as.character(k)]], "): ", paste(names(gene_cluster)[gene_cluster == k], collapse = ", "))
}

add_panel("Fig1e",
          title = "Fig. 1e: cross-correlation (Pearson's R) of the expression of the selected elastic-net genes",
          notes = c(
            sprintf("Correlations use all %d RNA-seq samples (control and treatment pooled), TPM.", ncol(handpicked_expression)),
            "Columns after condition_primarily_expressed: the correlation matrix (rows and columns in the same gene order).",
            "The figure clusters rows and columns by Euclidean distance with complete linkage (pheatmap defaults).",
            sprintf("cluster: the %d clusters cut from that dendrogram; condition_primarily_expressed is its label in the figure.", n_gene_clusters)
          ),
          table = data.frame(gene_annotation, cross_cor, check.names = FALSE)
)

# Figure 1f: correlation of expression with flowering time ---------------------

# Pearson correlation across lines, separately for each condition
ft_cor <- sapply(handpicked$id, function(gene) {
  expression_control <- rnaseq[gene, paste0(phenotypes$line, "_C")]
  expression_treatment <- rnaseq[gene, paste0(phenotypes$line, "_T")]
  c(
    FT_mean_control_dark = cor(expression_control, phenotypes$FT_mean),
    FT_mean_treatment_light = cor(expression_treatment, phenotypes$FT_mean),
    FT_st_error_control_dark = cor(expression_control, phenotypes$FT_se),
    FT_st_error_treatment_light = cor(expression_treatment, phenotypes$FT_se)
  )
})

# genes in plotted order: increasing sum of the four correlations
gene_order <- order(colSums(ft_cor))

add_panel("Fig1f",
          title = "Fig. 1f: correlation (Pearson's R) between gene expression and flowering time (FT) mean and standard error",
          notes = c(
            sprintf("Correlations across %d lines; control (dark) and treatment (light) expression are correlated separately.", nrow(phenotypes)),
            "Genes are listed in the plotted order (increasing sum of the four correlations).",
            "cluster and condition_primarily_expressed are the gene clusters from Fig. 1e."
          ),
          table = data.frame(gene_annotation[gene_order, ], t(ft_cor)[gene_order, ], row.names = NULL)
)

# Figure 3: QTL of flowering-time mean and standard error ----------------------

# Settings for Figure 3. Trait names are columns of the QTL cross; display names as in the figure.
qtl_file <- "outputs/QTL/QTL_maping_lod_filtered_table.RData"
qtl_pheno_cols <- 2:990 # phenotype columns scanned when threshold_5_HK was computed
genotype_info_file <- "outputs/QTL/QTL_plots_genotype_info.csv"
warp_files <- c(SDLD = "outputs/warping/reg_fulllength_to_means_oriSDLD.RData", LDLD = "outputs/warping/reg_fulllength_to_means_oriLDLD.RData")
allele_names <- c(W = "Ws-2", X = "Tnz-1")
lines_not_in_map <- "WxT_31." # left out of the chromosome 3 curves in 13_QTL_plots.R

lod_panels <- list(
  Fig3a = list(
    chr = c(1, 5),
    traits = c("FT mean" = "FT_mean", "Shift" = "ratio_SDLD_acc_centerdist", "Spread of Shift" = "sedist_warp_PC1_velLDLD"),
    features = data.frame(feature = c("MAF2", "KH29"), chr = 5, start_cM = c(129.7021294, 122.7670540134), end_cM = c(129.7021294, 122.7670540134))
  ),
  Fig3b = list(
    chr = 3,
    traits = c("FT se" = "FT_se", "Spread of Shift" = "sedist_warp_PC2_velSDLD", "Spread of Shape" = "varmx_se_total_euclid_SDLD_vel"),
    features = data.frame(feature = c("Centromere", "AtKH17"), chr = 3, start_cM = c(39.480, 34.15209502), end_cM = c(40.611, 34.15209502))
  )
)

# NOTE: 13_QTL_plots.R groups the chromosome 3 curves by SNP619, but the legend says SNP597.
curve_panels <- list(
  Fig3c = list(marker = "SNP1104", curves = "LDLD", drop_lines = character(0)),
  Fig3d = list(marker = "SNP619", curves = "SDLD", drop_lines = lines_not_in_map)
)

boxplot_panels <- list(
  Fig3e = list(trait = "FT_mean", label = "mean flowering time (days)", markers = c("SNP262", "SNP1104")),
  Fig3f = list(trait = "FT_se", label = "standard error of flowering time (days)", markers = c("SNP597", "SNP619"))
)

# Figure 3a,b: LOD profiles

qtl_data <- new.env()
load(qtl_file, envir = qtl_data)
set.seed(1234)
out_hk <- scanone(qtl_data$sug, pheno.col = qtl_pheno_cols, method = "hk")

for (panel in names(lod_panels)) {
  settings <- lod_panels[[panel]]
  on_chr <- out_hk$chr %in% settings$chr
  lod_table <- data.frame(marker = rownames(out_hk)[on_chr], chr = out_hk$chr[on_chr], position_cM = out_hk$pos[on_chr], out_hk[on_chr, settings$traits], check.names = FALSE)
  thresholds <- data.frame(
    trait = settings$traits,
    label = names(settings$traits),
    lod_threshold_p05 = sapply(settings$traits, function(trait) as.numeric(qtl_data$threshold_5_HK[which(colnames(out_hk) == trait) - 2]))
  )
  peaks <- sapply(settings$traits, function(trait) lod_table$marker[which.max(lod_table[[trait]])])
  message(panel, " peak markers: ", paste(names(settings$traits), peaks, sep = " = ", collapse = "; "))
  
  add_panel(panel,
            title = sprintf("Fig. 3%s: LOD profiles (Haley-Knott regression) on chromosome %s", substr(panel, 5, 5), paste(settings$chr, collapse = " and ")),
            notes = c(
              "Main table: LOD score of each trait at each marker or pseudomarker; one column per trait.",
              "Table thresholds: genome-wide significance threshold (p < 0.05, permutation test) for each trait.",
              "Table features: positions (cM) of the genes and features marked by vertical lines."
            ),
            table = lod_table,
            extra_tables = list(thresholds = thresholds, features = settings$features)
  )
}

# Figure 3c,d: mean warping offset of lines grouped by allele at a peak marker
# NOTE: these are time-warping functions minus clock time (hours), as in 13_QTL_plots.R,
#   not luminescence: the figure's y-axis label and the legend should be checked.

genotype_info <- read.csv(genotype_info_file)
new_time <- seq(from = time_start, to = time_end, length.out = n_time_points)

for (panel in names(curve_panels)) {
  settings <- curve_panels[[panel]]
  registration <- new.env()
  load(warp_files[[settings$curves]], envir = registration)
  reg <- get(ls(registration)[1], envir = registration)
  # mean warping function of each line, minus clock time
  offsets <- sapply(seq_len(n_geno), function(x) eval.fd(evalarg = new_time, mean.fd(reg[[x]]$warpfd), Lfdobj = 0)) - new_time
  colnames(offsets) <- sort(Genotype_names)
  
  allele <- setNames(genotype_info[[settings$marker]], genotype_info$Genotype)
  lines <- setdiff(names(allele)[allele %in% names(allele_names)], settings$drop_lines)
  group <- allele_names[allele[lines]]
  
  summary_table <- data.frame(time_h = new_time)
  for (g in allele_names) {
    summary_table[[paste(g, "mean")]] <- rowMeans(offsets[, lines[group == g], drop = FALSE])
    summary_table[[paste(g, "SD")]] <- apply(offsets[, lines[group == g], drop = FALSE], MARGIN = 1, sd)
  }
  line_table <- data.frame(time_h = new_time, offsets[, lines], check.names = FALSE)
  names(line_table)[-1] <- paste0(lines, " (", group, ")")
  
  add_panel(panel,
            title = sprintf("Fig. 3%s: mean time-warping offset of RILs with the Ws-2 or Tnz-1 allele at %s (%s curves)", substr(panel, 5, 5), settings$marker, settings$curves),
            notes = c(
              "Offset = mean warping function of the line's registered curves minus clock time (h). The shift is at 104 h.",
              sprintf("Main table: mean and SD across lines in each allele group (lines plotted: %d Ws-2, %d Tnz-1).", sum(group == "Ws-2"), sum(group == "Tnz-1")),
              "Table lines: each line's offset; the column name gives the line and its allele."
            ),
            table = summary_table,
            extra_tables = list(lines = line_table)
  )
}

# Figure 3e,f: trait by allele at the peak markers

for (panel in names(boxplot_panels)) {
  settings <- boxplot_panels[[panel]]
  box_table <- do.call(rbind, lapply(settings$markers, function(marker) {
    keep <- genotype_info[[marker]] %in% names(allele_names)
    data.frame(marker = marker, line = genotype_info$Genotype[keep], allele = allele_names[genotype_info[[marker]][keep]], value = genotype_info[[settings$trait]][keep], row.names = NULL)
  }))
  names(box_table)[names(box_table) == "value"] <- settings$trait
  p_values <- sapply(settings$markers, function(marker) {
    rows <- box_table$marker == marker
    t.test(box_table[[settings$trait]][rows] ~ box_table$allele[rows])$p.value
  })
  message(panel, " Welch t-test p: ", paste(settings$markers, signif(p_values, 2), sep = " = ", collapse = "; "))
  
  add_panel(panel,
            title = sprintf("Fig. 3%s: %s of RILs by allele at %s", substr(panel, 5, 5), settings$label, paste(settings$markers, collapse = " and ")),
            notes = c(
              "One row per line and marker; heterozygous and missing calls are excluded.",
              paste0("Welch two-sample t-test: ", paste(settings$markers, sprintf("p = %.2g", p_values), collapse = "; "), ".")
            ),
            table = box_table
  )
}

# Figure 4: KH alleles and splicing of MAF2 and MAF3 ---------------------------

# Settings for Figure 4
splice_heatmap_file <- "outputs/splicing/splice_heatmap_proportions.csv"
splice_annotation_file <- "outputs/splicing/splice_sample_annotation.csv"
chimera_file <- "outputs/splicing/weirdSplices.csv"
flc_family_names <- c(
  AT5G10140 = "FLC", AT1G77080 = "MAF1 (FLM)", AT5G65050 = "MAF2 (AGL31)", AT5G65060 = "MAF3 (AGL70)",
  AT5G65070 = "MAF4", AT5G65080 = "MAF5", sum = "rare junctions (pooled)"
)
treatment_names <- c(C = "Dark", T = "Light")
kh_allele_names <- c(T = "Tnz-1", H = "Hetero", W = "Ws-2")
tnz_copies <- c(T = 2, H = 1, W = 0) # copies of the Tnz-1 allele at one locus

# Figure 4a: splice-junction heatmap

splice_props <- read.csv(splice_heatmap_file, check.names = FALSE)
sample_annotation <- read.csv(splice_annotation_file)
stopifnot(identical(names(splice_props)[-(1:2)], sample_annotation$sample))

sample_table <- data.frame(
  sample = sample_annotation$sample,
  light_treatment = treatment_names[sample_annotation$tc],
  KH17_allele = kh_allele_names[sample_annotation$kh17],
  KH29_allele = kh_allele_names[sample_annotation$kh29],
  KH_Tnz1_copies = tnz_copies[sample_annotation$kh17] + tnz_copies[sample_annotation$kh29],
  row.names = NULL
)

add_panel("Fig4a",
          title = "Fig. 4a: splice junctions in FLC-family genes that differ between the two clusters of RNA-seq samples",
          notes = c(
            "Main table: one row per splice junction (chromosome, start, end); one column per RNA-seq sample.",
            "Values: the junction's share of all junction reads in its gene in that sample. The heatmap shows these as row z-scores.",
            "Junctions shown: shared above the abundance threshold and different between the two sample clusters (t-test, p < 0.05).",
            "Table samples: light treatment and KH17/KH29 alleles of each sample; KH_Tnz1_copies counts Tnz-1 copies over both loci (0-4)."
          ),
          table = data.frame(junction = splice_props$junction, gene_id = splice_props$gene_id, gene = flc_family_names[splice_props$gene_id], splice_props[, -(1:2)], check.names = FALSE),
          extra_tables = list(samples = sample_table)
)

# Figure 4c: MAF2/MAF3 chimeric junction reads per RIL

chimeras <- read.csv(chimera_file, row.names = 1, check.names = FALSE)
chimera_reads <- rowSums(chimeras)
line <- sub("_[CT]$", "", names(chimera_reads))
chimera_table <- data.frame(
  line = unique(line),
  reads_control_dark = chimera_reads[paste0(unique(line), "_C")],
  reads_treatment_light = chimera_reads[paste0(unique(line), "_T")],
  row.names = NULL
)
chimera_table$reads_total <- chimera_table$reads_control_dark + chimera_table$reads_treatment_light
kh29 <- setNames(sample_annotation$kh29, sample_annotation$sample)
chimera_table$KH29_allele <- kh_allele_names[kh29[paste0(chimera_table$line, "_C")]]
chimera_table <- chimera_table[order(chimera_table$reads_total), ] # plotted order

add_panel("Fig4c",
          title = "Fig. 4c: reads spanning MAF2-MAF3 chimeric splice junctions in each RIL",
          notes = c(
            sprintf("Reads summed over all %d chimeric junctions (donor in MAF2, acceptor in MAF3) and over the control and treatment samples of each line.", ncol(chimeras)),
            "Lines are listed in the plotted order (increasing total). KH29_allele colours the bars."
          ),
          table = chimera_table
)

# Figure 5: HIFs, KH mutational profiles and ecotype flowering time -----------

# Settings for Figure 5
hif_dir <- "outputs/confirmation_floweringtime"
ecotype_dir <- "outputs/ecotypes"
hif_genotypes <- c(
  "Ws-2" = "Ws-2", WW = "KH29-Ws MAF2-Ws", TW = "KH29-Tnz MAF2-Ws",
  WT = "KH29-Ws MAF2-Tnz", TT = "KH29-Tnz MAF2-Tnz", "Tnz-1" = "Tnz-1"
)
lm_terms <- c(
  "(Intercept)" = "Baseline (KH29-Ws MAF2-Ws, replicate 1)", rep2 = "Replicate 2 vs 1",
  KH29T = "KH29-Tnz vs KH29-Ws (with MAF2-Ws)", MAF2T = "MAF2-Tnz vs MAF2-Ws (with KH29-Ws)",
  "KH29T:MAF2T" = "KH29 x MAF2 interaction"
)
kh17_group_names <- c(red = "Tnz-1-like", pink = "Tnz-1-like", blue = "Ws-2-like", lightblue = "Ws-2-like", grey = "neither")

# Figure 5a: bolting time of the HIFs and parents

bolting <- read.csv(file.path(hif_dir, "bolting_days_long.csv"))
hif_alleles <- function(code, position) ifelse(nchar(code) == 2, c(W = "Ws-2", T = "Tnz-1")[substr(code, position, position)], NA)
bolting_table <- data.frame(
  replicate = bolting$rep,
  genotype = hif_genotypes[bolting$geno],
  KH29_allele = hif_alleles(bolting$geno, 1),
  MAF2_allele = hif_alleles(bolting$geno, 2),
  days_to_bolting = bolting$days,
  row.names = NULL
)
bolting_table <- bolting_table[order(match(bolting_table$genotype, hif_genotypes), bolting_table$replicate), ]
letters_table <- read.csv(file.path(hif_dir, "bolting_letters.csv"))
letters_table <- data.frame(genotype = hif_genotypes[letters_table$geno], significance_group = letters_table$letter)
dunn <- read.csv(file.path(hif_dir, "dunn_test_all_pairs_ft.csv"))
dunn_table <- data.frame(
  group1 = hif_genotypes[dunn$group1], group2 = hif_genotypes[dunn$group2],
  n1 = dunn$n1, n2 = dunn$n2, z = dunn$statistic, p = dunn$p, p_holm = dunn$p.adj
)

add_panel("Fig5a",
          title = "Fig. 5a: days to bolting under long days for the HIFs and the parental ecotypes",
          notes = c(
            "Main table: one row per plant; both replicates pooled, as in the box plots.",
            "Table letters: significance groups (Dunn's test with Holm adjustment, p < 0.05).",
            "Table dunn_tests: all pairwise Dunn's tests behind the letters."
          ),
          table = bolting_table,
          extra_tables = list(letters = letters_table, dunn_tests = dunn_table)
)

# Figure 5b: coefficients of the KH29 x MAF2 model

coefficients <- read.csv(file.path(hif_dir, "bolting_lm_coefficients.csv"))
stopifnot(all(coefficients$term %in% names(lm_terms)))

add_panel("Fig5b",
          title = "Fig. 5b: linear model log(days to bolting) ~ replicate + KH29 * MAF2 (HIFs only)",
          notes = c(
            "estimate_log_days and std_error are on the log scale; coefficient_exp and its 95% CI are exp() of them (fold change in days).",
            "The intercept's t-test (log(days) = 0) is not shown in the figure."
          ),
          table = data.frame(term_label = lm_terms[coefficients$term], coefficients, row.names = NULL)
)

# Figure 5c,d: mutational profiles of KH17 and KH29

profile_panels <- c(Fig5c = "kh17", Fig5d = "kh29")
for (sheet in names(profile_panels)) {
  gene <- toupper(profile_panels[[sheet]])
  profile <- read.csv(file.path(ecotype_dir, paste0("mutational_profile_", profile_panels[[sheet]], ".csv")))
  domains <- read.csv(file.path(ecotype_dir, paste0("domains_", profile_panels[[sheet]], ".csv")))
  add_panel(sheet,
            title = sprintf("Fig. 5%s: mutational profile of %s across 1001 Genomes ecotypes", substr(sheet, 5, 5), gene),
            notes = c(
              "Main table: one row per alignment column. identity_all: fraction of ecotypes matching the consensus, counting Ns and gaps as mismatches.",
              "identity_called_bases: the same ignoring Ns and gaps. rolling_average: mean of identity_all over this and the next 10 columns (black line).",
              "hotspot: identity_called_bases < 0.95 (grey points, plotted at identity_called_bases).",
              "Table domains: conserved domains from blastx of the ungapped consensus; the figure marks them at position + 5."
            ),
            table = profile,
            extra_tables = list(domains = domains)
  )
}

# Figure 5g,h: flowering time of ecotypes by KH17 group

ecotype_ft <- read.csv(file.path(ecotype_dir, "ecotype_flowering_kh17.csv"))
ecotype_ft$kh17_group <- kh17_group_names[ecotype_ft$kh17_group_colour]
ecotype_panels <- c(Fig5g = "mean_ft", Fig5h = "se_ft")
for (sheet in names(ecotype_panels)) {
  panel <- ecotype_panels[[sheet]]
  add_panel(sheet,
            title = sprintf("Fig. 5%s: %s of flowering time under short days for ecotypes with KH17 sequences", substr(sheet, 5, 5), ifelse(panel == "mean_ft", "mean", "standard error")),
            notes = c(
              "One row per ecotype, in plotted order (west to east by longitude).",
              "kh17_group: KH17 sequence cluster (Tnz-1-like red, Ws-2-like blue, neither grey)."
            ),
            table = ecotype_ft[, c("accession", "longitude", "latitude", "kh17_group", "kh17_group_colour", panel)]
  )
}

# Save -------------------------------------------------------------------------

dir.create(dirname(source_data_file), recursive = TRUE, showWarnings = FALSE)
saveWorkbook(wb, source_data_file, overwrite = TRUE)
message("written: ", source_data_file)
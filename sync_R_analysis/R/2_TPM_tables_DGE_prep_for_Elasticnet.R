# ==============================================================================
# 2_TPM_tables_DGE_prep_for_Elasticnet.R
# Filters the TPM tables, z-scores each gene, and keeps the top 20% of genes
# by Ws-2 / Tnz-1 control-vs-treatment fold change as elastic-net input.
# Inputs:
#   outputs/tpm_tables/TPM_master_C.csv, TPM_master_T.csv     (starting tables)
#   outputs/tpm_tables/TPM_filtered_C.csv, TPM_filtered_T.csv (check only)
# Outputs:
#   outputs/tpm_tables/Zscore_DEG_Ws_Tnz_control.csv
#   outputs/tpm_tables/Zscore_DEG_Ws_Tnz_treatment.csv
#   (commented out) outputs/tpm_tables/Zscore_*_TPM10.csv
# Run 0_load_packages_and_functions.R first (packages and helper functions).
# ==============================================================================

# Settings ---------------------------------------------------------------------

# lines that did not pass the QTL analysis, removed before filtering
excluded_lines <- c("WT_3", "WT_4", "WT_6", "WT_31", "WT_54")

# keep genes with TPM > TPMthreshold in at least `percentage` of lines (each condition)
TPMthreshold <- 10
percentage <- 0.5

# fold change: pseudocount added before log10; genes above this quantile of the
# fold-change distance are kept (0.8 = top 20%)
pseudocount <- 1
fc_quantile <- 0.8

# Load TPM tables --------------------------------------------------------------

# The filtering below gives the same result whether these tables are the full
# TPM tables or have already been filtered, so either can be used here.
drop_cols <- function(dt, cols) { # drop columns by reference, ignoring any that are absent
  cols <- intersect(cols, names(dt))
  if (length(cols)) dt[, (cols) := NULL]
  invisible(dt)
}

Control_data <- fread("outputs/tpm_tables/TPM_master_C.csv")
Treatment_data <- fread("outputs/tpm_tables/TPM_master_T.csv")

# drop the row-number column that write.csv() adds, if present: gene_id must be column 1
drop_cols(Control_data, "V1")
drop_cols(Treatment_data, "V1")
stopifnot(names(Control_data)[1] == "gene_id", names(Treatment_data)[1] == "gene_id")

# edit** remove genotypes that did not pass qtl analysis (skipped if already removed)
drop_cols(Control_data, paste0(excluded_lines, "_C"))
drop_cols(Treatment_data, paste0(excluded_lines, "_T"))

# Expression filter: TPM > 10 in at least 50% of genotypes ---------------------

# filter for genes where at least 50% of genotypes have a TPM value >10 in each condidtion separately

# Calculate the number of samples
num_samples <- ncol(Control_data[, -1])

# Create a logical vector indicating whether each gene meets the criteria
genes_to_keep_C <- apply(Control_data[, -1], MARGIN = 1, function(row) {
  sum(row <= TPMthreshold) <= (num_samples * percentage)
})

genes_to_keep_T <- apply(Treatment_data[, -1], MARGIN = 1, function(row) {
  sum(row <= TPMthreshold) <= (num_samples * percentage)
})

# Filter each data frame to keep only the genes that meet the criteria
filtered_df_C <- Control_data[genes_to_keep_C, ]
filtered_df_T <- Treatment_data[genes_to_keep_T, ]

# find the intersection of these genes so always using the same list of genes in future analysis

# NOTE: the comment above says intersection, but union() keeps genes passing the
#   filter in either condition. Check which was intended.
genes_to_keep <- union(filtered_df_C$gene_id, filtered_df_T$gene_id)

setkey(Control_data, gene_id)
setkey(Treatment_data, gene_id)

filtered_df_C <- Control_data[genes_to_keep]
filtered_df_T <- Treatment_data[genes_to_keep]

# Check against the saved filtered tables -------------------------------------

# Same genes and same columns as TPM_filtered_<C/T>.csv? Reports, does not stop.
check_filtered <- function(new, file) {
  old <- fread(file)
  drop_cols(old, "V1")
  message(basename(file), ": genes ", if (setequal(new$gene_id, old$gene_id)) "match" else
      sprintf("differ (%d here, %d in file, %d shared)", nrow(new), nrow(old),
        length(intersect(new$gene_id, old$gene_id))),
    "; columns ", if (setequal(names(new), names(old))) "match" else "differ")
}
check_filtered(filtered_df_C, "outputs/tpm_tables/TPM_filtered_C.csv")
check_filtered(filtered_df_T, "outputs/tpm_tables/TPM_filtered_T.csv")

# Z-score each gene ------------------------------------------------------------

# get zcores of each TPM table by normalising each gene

Control_TPM10 <- filtered_df_C
Treatment_TPM10 <- filtered_df_T

genenames <- Control_TPM10$gene_id
Zscore_Control_TPM10 <- get_z_score_matrix(Control_TPM10[, -1])
Zscore_Control_TPM10 <- data.frame(Zscore_Control_TPM10)
rownames(Zscore_Control_TPM10) <- genenames

genenames <- Treatment_TPM10$gene_id
Zscore_Treatment_TPM10 <- get_z_score_matrix(Treatment_TPM10[, -1])
Zscore_Treatment_TPM10 <- data.frame(Zscore_Treatment_TPM10)
rownames(Zscore_Treatment_TPM10) <- genenames

# save output
# write.csv(Zscore_Control_TPM10, file = "outputs/tpm_tables/Zscore_Control_TPM10.csv")
# write.csv(Zscore_Treatment_TPM10, file = "outputs/tpm_tables/Zscore_Treatment_TPM10.csv")

# Parental (Ws-2, Tnz-1) control-vs-treatment fold change ----------------------

# need to calculate the the logfold change between the control group and the treatment  for parents and use the common gene set

Control_TPM10_WS <- Control_TPM10$WS_2_C
Control_TPM10_TNZ <- Control_TPM10$TNZ_1_C

Treatment_TPM10_WS <- Treatment_TPM10$WS_2_T
Treatment_TPM10_TNZ <- Treatment_TPM10$TNZ_1_T

# Calculate log fold change

log10_fc_ws_ws_CT <- log10(Control_TPM10_WS + pseudocount) - log10(Treatment_TPM10_WS + pseudocount)
log10_fc_tnz_tnz_CT <- log10(Control_TPM10_TNZ + pseudocount) - log10(Treatment_TPM10_TNZ + pseudocount)

# combineinto matrix and convert to dataframe

logFC_Ws_Tnz <- cbind(Control_TPM10[, 1], log10_fc_ws_ws_CT, log10_fc_tnz_tnz_CT)
logFC_Ws_Tnz <- as.data.frame(logFC_Ws_Tnz)

# Ensure the X and Y columns are numeric
logFC_Ws_Tnz$log10_fc_ws_ws_CT <- as.numeric(logFC_Ws_Tnz$log10_fc_ws_ws_CT)
logFC_Ws_Tnz$log10_fc_tnz_tnz_CT <- as.numeric(logFC_Ws_Tnz$log10_fc_tnz_tnz_CT)

# calulate the eluclidean distance for distane (sqrt(x^2+y^2)>1)
euclid_dist_Ws_Tnz <- sqrt((log10_fc_ws_ws_CT)^2 + (log10_fc_tnz_tnz_CT)^2)

# Find the threshold for the top 20% distances
threshold_Ws_Tnz <- quantile(euclid_dist_Ws_Tnz, probs = fc_quantile)

# Keep only the points with the top 20% distances
Ws_Tnz_top_20 <- logFC_Ws_Tnz[euclid_dist_Ws_Tnz > threshold_Ws_Tnz, ]

Ws_Tnz_top_20 <- as.data.frame(Ws_Tnz_top_20)
Ws_Tnz_top_20$log10_fc_ws_ws_CT <- as.numeric(Ws_Tnz_top_20$log10_fc_ws_ws_CT)
Ws_Tnz_top_20$log10_fc_tnz_tnz_CT <- as.numeric(Ws_Tnz_top_20$log10_fc_tnz_tnz_CT)

# Plot fold changes; top 20% in blue -------------------------------------------

# plot of all points and the ones to include in alanysis in blue
ggplot(logFC_Ws_Tnz, aes(x = log10_fc_ws_ws_CT, y = log10_fc_tnz_tnz_CT)) +
  geom_point(size = 0.8) +
  theme_classic() +
  labs(
    x = expression(Log[10] ~ "Fold Change WS Control and Treatment"),
    y = expression(Log[10] ~ "Fold Change TNZ Control and Treatment"),
    title = ""
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0), size = 14),
    axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0), size = 14),
    axis.text.x = element_text(hjust = 1, size = 12, colour = "black"),
    axis.text.y = element_text(size = 14, color = "black")
  ) +
  geom_point(data = Ws_Tnz_top_20, aes(x = log10_fc_ws_ws_CT, y = log10_fc_tnz_tnz_CT),
    color = "blue", size = 0.8)

# Subset z-scores to the top 20% genes and save --------------------------------

# filter each origional dataset for the genes that pass the threshold.

Zscore_DEG_Ws_Tnz_control <- Zscore_Control_TPM10[euclid_dist_Ws_Tnz > threshold_Ws_Tnz, ]
Zscore_DEG_Ws_Tnz_treatment <- Zscore_Treatment_TPM10[euclid_dist_Ws_Tnz > threshold_Ws_Tnz, ]

# save files
write.csv(Zscore_DEG_Ws_Tnz_control, "outputs/tpm_tables/Zscore_DEG_Ws_Tnz_control.csv")
write.csv(Zscore_DEG_Ws_Tnz_treatment, "outputs/tpm_tables/Zscore_DEG_Ws_Tnz_treatment.csv")

# These files are used for the elastic net input.

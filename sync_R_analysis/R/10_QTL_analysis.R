# ==============================================================================
# 10_QTL_analysis.R
# Cleans the genetic map (missing data, duplicate and distorted markers),
# checks recombination fractions, re-estimates the map and scans all traits
# for QTL (Haley-Knott) with permutation thresholds.
# Inputs:
#   outputs/QTL/FULL_table_of_traits_map.csv
# Outputs:
#   outputs/QTL/QTL_maping_lod.RData (filtered map `mapthis`, read by 17_)
#   outputs/QTL/QTL_maping_lod_filtered_table.RData (sug, out_hk, thresh_HK,
#     threshold_5_HK; read by 13_ and 18_)
#   outputs/QTL/QTL_plots_genotype_info.csv (read by 13_)
# Run 0_load_packages_and_functions.R first (packages and helper functions).
# ==============================================================================

# Settings ---------------------------------------------------------------------

min_markers_per_line <- 600 # lines typed at fewer markers are removed
min_lines_per_marker <- 40 # markers typed in fewer lines are removed
distortion_p <- 1e-10 # markers with segregation-distortion p below this are removed
allele_check_lod <- 5 # LOD threshold for checkAlleles()

# QTL peak markers plotted in 13_QTL_plots.R (positions in the unfiltered marker list)
peak_snps <- c(597, 619, 262, 1104, 281, 42, 295, 1098)
# QTL scan (as in 17_RR_otherHeterogeneityMeasures.R)
genotyping_error <- 0.0001
n_permutations <- 1000
qtl_seed <- 1234

# Load map and traits ----------------------------------------------------------

trait_table <- read.cross("csv", "", "outputs/QTL/FULL_table_of_traits_map.csv", estimate.map = FALSE, crosstype = "riself", genotypes = c("W", "X", "H", "U"))

summary(trait_table)
plotMissing(trait_table)

# Remove individuals and markers with missing data -----------------------------

plot(ntyped(trait_table, "ind"), ylab = "No.markers", xlab = "No. individuals", main = "No. genotypes by individual")
plot(ntyped(trait_table, "mar"), ylab = "No. individuals", xlab = "No. markers", main = "No. genotypes by marker")

# In this case with such high numbers of markers its still not missing in more than 50% so will remove just one individual for this
mapthis <- subset(trait_table, ind = (ntyped(trait_table) > min_markers_per_line))
summary(mapthis)

# with the markers there are some markers that are missing in lots of individual and due to the amount of markers it is good to remove

# To omit the markers with lots of missing data, we first need to identify the names of the markers, then use drop.markers().
nt.bymar <- ntyped(mapthis, "mar")
todrop <- names(nt.bymar[nt.bymar < min_lines_per_marker])
mapthis <- drop.markers(mapthis, todrop)

summary(mapthis)

# Drop duplicate markers -------------------------------------------------------

dup <- findDupMarkers(mapthis, exact.only = TRUE, adjacent.only = TRUE)

mapthis <- drop.markers(mapthis, unlist(dup))
summary(mapthis)

# Drop markers with segregation distortion -------------------------------------

gt <- geno.table(mapthis)
summary(mapthis)

gt[gt$P.value < 0.05 / totmar(mapthis), ]
todrop <- rownames(gt[gt$P.value < distortion_p, ])

mapthis <- drop.markers(mapthis, todrop)
summary(mapthis)

# Genotype frequencies ---------------------------------------------------------

g <- pull.geno(mapthis)

gfreq <- apply(g, MARGIN = 1, function(a) table(factor(a, levels = 1:2)))
gfreq <- t(t(gfreq) / colSums(gfreq))

# filter duplicated records

plot(gfreq[1, ], ylab = "Genotype frequency", main = c("Ws", "Tnz")[1], ylim = c(0, 1))
plot(gfreq[2, ], ylab = "Genotype frequency", main = c("Ws", "Tnz")[2], ylim = c(0, 1))

# Recombination fractions ------------------------------------------------------

mapthis <- est.rf(mapthis)
checkAlleles(mapthis, threshold = allele_check_lod)
rf <- pull.rf(mapthis)
lod <- pull.rf(mapthis, what = "lod")
plotRF(mapthis, main = "")

# save
# jpeg("plots/marker_linkage.svg", width = 7.2, height = 6)

# Re-estimate the map, scan for QTL and get permutation thresholds -------------

# NOTE: this section was missing from the postdoc's script; it is rebuilt from
#   17_RR_otherHeterogeneityMeasures.R, which says it repeats the scan "as in
#   10_QTL_analysis.R". Check that the LOD profiles, peaks and thresholds match
#   Fig. 3 (e.g. chromosome 3 runs 0 to ~86 cM; FT mean threshold ~2.8).
map <- est.map(mapthis, error.prob = genotyping_error, map.function = "kosambi")
mapthis <- replace.map(mapthis, map)
sug <- calc.genoprob(mapthis, step = 0, map.function = "kosambi", error.prob = genotyping_error)

pheno_cols <- 2:ncol(sug$pheno) # every trait; 13_QTL_plots.R assumes this is 2:990
message("Scanning ", length(pheno_cols), " traits")
set.seed(qtl_seed)
out_hk <- scanone(sug, pheno.col = pheno_cols, method = "hk")

message("Running ", n_permutations, " permutations (slow)")
set.seed(qtl_seed)
thresh_HK <- scanone(sug, pheno.col = pheno_cols, n.perm = n_permutations, method = "hk", verbose = FALSE)
threshold_5_HK <- summary(thresh_HK, alpha = 0.05)

# Save the map and scan ---------------------------------------------------------

# filtered map, read by 17_RR_otherHeterogeneityMeasures.R
save(mapthis, file = "outputs/QTL/QTL_maping_lod.RData")
# scan and thresholds, read by 13_QTL_plots.R and 18_source_data_workbook.R
save(sug, out_hk, thresh_HK, threshold_5_HK, file = "outputs/QTL/QTL_maping_lod_filtered_table.RData")

# Rebuild QTL_plots_genotype_info.csv (read by 13_QTL_plots.R) -----------------

# Used by 13_QTL_plots.R for the boxplots at the QTL peak markers. One row per
# line: Genotype, the six developmental traits, then the call at each peak
# marker (W = Ws-2, X = Tnz-1, as coded in read.cross() above).
# The SNP numbers in 13_ do not match row numbers of the filtered out_hk (e.g.
# SNP262 sits at rows 209-211, SNP1104 at 776-778), so they are taken to be
# positions in the unfiltered marker list; calls come from the unfiltered cross.
dev_traits <- c("FT_mean", "FT_se", "leaves_mean", "leaves_se", "weights_mean", "weights_se")
geno_codes <- c("W", "X", "H", "U")

stopifnot(all(dev_traits %in% names(trait_table$pheno)))

all_markers <- markernames(trait_table)
snp_names <- paste0("SNP", peak_snps)
if (!all(snp_names %in% all_markers)) {
  snp_names <- all_markers[peak_snps] # markers not named SNP<n>: take the n-th marker
}
message("Peak markers used: ", paste(snp_names, collapse = ", "))

peak_geno <- pull.geno(trait_table)[, snp_names, drop = FALSE]
peak_geno <- matrix(geno_codes[peak_geno], nrow = nrow(peak_geno),
                    dimnames = list(NULL, paste0("SNP", peak_snps)))

genotype_info <- data.frame(
  Genotype = as.character(trait_table$pheno[[1]]),
  trait_table$pheno[, dev_traits],
  peak_geno
)
if (!all(grepl("^WxT_[0-9]+\\.$", genotype_info$Genotype))) {
  warning("Some IDs are not in the 'WxT_<n>.' form that 13_ uses to match curve columns")
}

# Check: rows of these markers in the filtered map. If 13_'s out_hk was scanned
# on this map with step = 0, expect SNP597/SNP619 within 390:414, SNP262 near
# 209:211 and SNP1104 near 776:778.
print(setNames(match(snp_names, markernames(mapthis)), paste0("SNP", peak_snps)))

write.csv(genotype_info, "outputs/QTL/QTL_plots_genotype_info.csv", row.names = FALSE)
# ==============================================================================
# 5_FPCA_fullcurves_functional_traits.R
# FPCA of the full-length curves (all conditions together and SD_LD alone),
# giving per-genotype centre, spread and outlier-count traits. Run twice:
# unrotated and with varimax rotation.
# Inputs:
#   outputs/topcount/Total_curves_{SDLD,SDSD,LDLD}.csv
# Outputs:
#   outputs/traits/table_of_phenotypes_fullcurves.csv
#   outputs/traits/table_of_phenotypes_fullcurves_varmx.csv
#   outputs/topcount/genotype_means_{SDLD,SDSD,LDLD}.csv
# Run 0_load_packages_and_functions.R first (packages and helper functions).
# ==============================================================================

# Settings ---------------------------------------------------------------------

n_basis <- 300
smoothing_lambda <- 1
mean_curve_nbasis <- 200 # basis for the genotype mean curves

# curves per genotype at the start of each experiment (before filtering)
n_start_SDLD <- 48
n_start_SDSD <- 12
n_start_LDLD <- 12

# rows of the genotype-level tables (centres, spreads): one block per condition
rows_SDLD <- genotype_block(1)
rows_SDSD <- genotype_block(2)
rows_LDLD <- genotype_block(3)

# Load curves ------------------------------------------------------------------

Total_curves_SD_LD <- read.csv(file = "outputs/topcount/Total_curves_SDLD.csv")
Total_curves_SD_SD <- read.csv(file = "outputs/topcount/Total_curves_SDSD.csv")
Total_curves_LD_LD <- read.csv(file = "outputs/topcount/Total_curves_LDLD.csv")

# all curves were evalutaed under the same time frame so xan just combine the dataframes togetther

new_ZT <- Total_curves_SD_LD[, 1]

Total_curves_SD_LD <- Total_curves_SD_LD[, -1]
Total_curves_SD_SD <- Total_curves_SD_SD[, -1]
Total_curves_LD_LD <- Total_curves_LD_LD[, -1]

Total_curves_ALL_rmout <- cbind(Total_curves_SD_LD, Total_curves_SD_SD, Total_curves_LD_LD)

# normalise before analysis
Total_curves_ALL_rmout <- apply(Total_curves_ALL_rmout, MARGIN = 2, function(X)(X - min(X, na.rm = TRUE)) / diff(range(X, na.rm = TRUE)))

Total_curves_ALL_rmout <- data.matrix(Total_curves_ALL_rmout)

BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_ZT), max(new_ZT)), norder = 4, nbasis = n_basis)

# using high smothing to get overall shape of curves
fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = smoothing_lambda)
sp_totalsmooth <- smooth.basis(argvals = new_ZT, y = Total_curves_ALL_rmout, fdParobj = fdobj)
# plot(sp_totalsmooth, lty = "solid")

ori_obj <- deriv.fd(sp_totalsmooth$fd, Lfdobj = 0)
vel_obj <- deriv.fd(sp_totalsmooth$fd, Lfdobj = 1)
acc_obj <- deriv.fd(sp_totalsmooth$fd, Lfdobj = 2)

# FPCA: all conditions ---------------------------------------------------------

fpca_ori <- pca.fd(ori_obj, nharm = 3, harmfdPar = fdPar(ori_obj), centerfns = FALSE)
# fpca_ori <- fda::varmx.pca.fd(fpca_ori)
scores <- fpca_ori$scores
rownames(scores) <- colnames(Total_curves_ALL_rmout)
# this plots each of the principle compments
plot(fpca_ori$harmonics, lty = "solid", lwd = 2, main = "SD_LD, SD_SD, LD_LD origional curves")
legend("bottomright", c("FPC1", "FPC2", "FPC3"), col = c("black", "red", "green"), lty = 1)
fpca_ori$varprop * 100
sum(fpca_ori$varprop * 100)

fpca_vel <- pca.fd(vel_obj, nharm = 3, harmfdPar = fdPar(vel_obj), centerfns = FALSE)
# fpca_vel <- fda::varmx.pca.fd(fpca_vel)

scores <- fpca_vel$scores

rownames(scores) <- colnames(Total_curves_ALL_rmout)

# this plots each of the principle compments
plot(fpca_vel$harmonics, lty = "solid", lwd = 2)
legend("bottomright", c("FPC1", "FPC2", "FPC3"), col = c("black", "red", "green"), lty = 1)
fpca_vel$varprop * 100
sum(fpca_vel$varprop * 100)

fpca_acc <- pca.fd(acc_obj, nharm = 3, harmfdPar = fdPar(acc_obj), centerfns = FALSE)
# fpca_acc <- fda::varmx.pca.fd(fpca_acc)
scores <- fpca_acc$scores

rownames(scores) <- colnames(Total_curves_ALL_rmout)

# this plots each of the principle compments
plot(fpca_acc$harmonics, lty = "solid", lwd = 2)
legend("bottomright", c("FPC1", "FPC2", "FPC3"), col = c("black", "red", "green"), lty = 1)
fpca_acc$varprop * 100
sum(fpca_acc$varprop * 100)

# Genotype centres in PC space -------------------------------------------------

# library(dplyr)
# Sum the x and y cooridants and average...

# make the my vetor twice as there is the SD and LD portion
my_vector_SDLD <- vector("numeric")
my_vector_SDSD <- vector("numeric")
my_vector_LDLD <- vector("numeric")

Total_curves_ALL_rmout <- data.frame(Total_curves_ALL_rmout)

Genotype_names_sorted <- sort(Genotype_names)
library(dplyr)
for (i in Genotype_names_sorted) {
  my_vector_SDLD[i] <- length(Total_curves_SD_LD %>%
    dplyr::select(dplyr::contains(i)))
  my_vector_SDSD[i] <- length(Total_curves_SD_SD %>%
    dplyr::select(dplyr::contains(i)))
  my_vector_LDLD[i] <- length(Total_curves_LD_LD %>%
    dplyr::select(dplyr::contains(i)))
}

my_vector_SDLD <- my_vector_SDLD[order(names(my_vector_SDLD))]
my_vector_SDSD <- my_vector_SDSD[order(names(my_vector_SDSD))]
my_vector_LDLD <- my_vector_LDLD[order(names(my_vector_LDLD))]

my_vector <- c(my_vector_SDLD, my_vector_SDSD, my_vector_LDLD)
cum <- cumsum(my_vector)
genotype_list <- list()

center_coords_ori <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_ori[i, ] <- c(mean(fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}
center_coords_vel <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_vel[i, ] <- c(mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

center_coords_acc <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_acc[i, ] <- c(mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

# Spread of replicates around the genotype centre ------------------------------

# SPREAD OF DATA workout the average euclinean distance to each center then divide by the number of reps in each genotype.

spread_coords_mean_ori <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_ori[i, ] <- c((sum(abs(center_coords_ori[i, 1] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_ori[i, 2] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_ori[i, 3] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

spread_coords_mean_vel <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_vel[i, ] <- c((sum(abs(center_coords_vel[i, 1] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_vel[i, 2] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_vel[i, 3] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

spread_coords_mean_acc <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_acc[i, ] <- c((sum(abs(center_coords_acc[i, 1] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_acc[i, 2] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_acc[i, 3] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

# do the total euclidean distance betwen all three of the pcs

spread_coords_mean_ori_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_ori_total[i, 1] <- sum(sqrt(((center_coords_ori[i, 1] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_ori[i, 2] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_ori[i, 3] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

spread_coords_mean_vel_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_vel_total[i, 1] <- sum(sqrt(((center_coords_vel[i, 1] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_vel[i, 2] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_vel[i, 3] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

spread_coords_mean_acc_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_acc_total[i, 1] <- sum(sqrt(((center_coords_acc[i, 1] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_acc[i, 2] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_acc[i, 3] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

# now the standard error of the spread

spread_coords_se_ori <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_ori[i, ] <- c((sd(abs(center_coords_ori[i, 1] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_ori[i, 2] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_ori[i, 3] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

spread_coords_se_vel <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_vel[i, ] <- c((sd(abs(center_coords_vel[i, 1] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_vel[i, 2] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_vel[i, 3] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

spread_coords_se_acc <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_acc[i, ] <- c((sd(abs(center_coords_acc[i, 1] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_acc[i, 2] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_acc[i, 3] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

# do the total euclidean distance betwen all three of the pcs

spread_coords_se_ori_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_ori_total[i, 1] <- sd(sqrt(((center_coords_ori[i, 1] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_ori[i, 2] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_ori[i, 3] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

spread_coords_se_vel_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_vel_total[i, 1] <- sd(sqrt(((center_coords_vel[i, 1] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_vel[i, 2] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_vel[i, 3] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

spread_coords_se_acc_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_acc_total[i, 1] <- sd(sqrt(((center_coords_acc[i, 1] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_acc[i, 2] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_acc[i, 3] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

# Spread ratio: controls vs SD_LD ----------------------------------------------

# look at the difference in the spread from the SD_LD and the SD_SD and LD_LD

# origional
# if above 1 then control is more variable if less than 1 then SD_LD is more variable

PC1_diff_SDLD_SDSD_ori_spread <- spread_coords_mean_ori[rows_SDSD, 1] / spread_coords_mean_ori[rows_SDLD, 1]
PC2_diff_SDLD_SDSD_ori_spread <- spread_coords_mean_ori[rows_SDSD, 2] / spread_coords_mean_ori[rows_SDLD, 2]
PC3_diff_SDLD_SDSD_ori_spread <- spread_coords_mean_ori[rows_SDSD, 3] / spread_coords_mean_ori[rows_SDLD, 3]

PC1_diff_SDLD_LDLD_ori_spread <- spread_coords_mean_ori[rows_LDLD, 1] / spread_coords_mean_ori[rows_SDLD, 1]
PC2_diff_SDLD_LDLD_ori_spread <- spread_coords_mean_ori[rows_LDLD, 2] / spread_coords_mean_ori[rows_SDLD, 2]
PC3_diff_SDLD_LDLD_ori_spread <- spread_coords_mean_ori[rows_LDLD, 3] / spread_coords_mean_ori[rows_SDLD, 3]

# veelocity

PC1_diff_SDLD_SDSD_vel_spread <- spread_coords_mean_vel[rows_SDSD, 1] / spread_coords_mean_vel[rows_SDLD, 1]
PC2_diff_SDLD_SDSD_vel_spread <- spread_coords_mean_vel[rows_SDSD, 2] / spread_coords_mean_vel[rows_SDLD, 2]
PC3_diff_SDLD_SDSD_vel_spread <- spread_coords_mean_vel[rows_SDSD, 3] / spread_coords_mean_vel[rows_SDLD, 3]

PC1_diff_SDLD_LDLD_vel_spread <- spread_coords_mean_vel[rows_LDLD, 1] / spread_coords_mean_vel[rows_SDLD, 1]
PC2_diff_SDLD_LDLD_vel_spread <- spread_coords_mean_vel[rows_LDLD, 2] / spread_coords_mean_vel[rows_SDLD, 2]
PC3_diff_SDLD_LDLD_vel_spread <- spread_coords_mean_vel[rows_LDLD, 3] / spread_coords_mean_vel[rows_SDLD, 3]

# acceleration

PC1_diff_SDLD_SDSD_acc_spread <- spread_coords_mean_acc[rows_SDSD, 1] / spread_coords_mean_acc[rows_SDLD, 1]
PC2_diff_SDLD_SDSD_acc_spread <- spread_coords_mean_acc[rows_SDSD, 2] / spread_coords_mean_acc[rows_SDLD, 2]
PC3_diff_SDLD_SDSD_acc_spread <- spread_coords_mean_acc[rows_SDSD, 3] / spread_coords_mean_acc[rows_SDLD, 3]

PC1_diff_SDLD_LDLD_acc_spread <- spread_coords_mean_acc[rows_LDLD, 1] / spread_coords_mean_acc[rows_SDLD, 1]
PC2_diff_SDLD_LDLD_acc_spread <- spread_coords_mean_acc[rows_LDLD, 2] / spread_coords_mean_acc[rows_SDLD, 2]
PC3_diff_SDLD_LDLD_acc_spread <- spread_coords_mean_acc[rows_LDLD, 3] / spread_coords_mean_acc[rows_SDLD, 3]

# make the my vetor twice as there is the SD and LD portion
pre_my_vector_SDLD <- vector("numeric")
pre_my_vector_SDSD <- vector("numeric")
pre_my_vector_LDLD <- vector("numeric")

Total_curves_ALL <- data.frame(Total_curves_ALL_rmout)

Genotype_names_sorted <- sort(Genotype_names)
library(dplyr)
for (i in Genotype_names_sorted) {
  pre_my_vector_SDLD[i] <- length(Total_curves_SD_LD %>%
    dplyr::select(dplyr::contains(i)))
  pre_my_vector_SDSD[i] <- length(Total_curves_SD_SD %>%
    dplyr::select(dplyr::contains(i)))
  pre_my_vector_LDLD[i] <- length(Total_curves_LD_LD %>%
    dplyr::select(dplyr::contains(i)))
}

pre_my_vector_SDLD <- pre_my_vector_SDLD[order(names(pre_my_vector_SDLD))]
pre_my_vector_SDSD <- pre_my_vector_SDSD[order(names(pre_my_vector_SDSD))]
pre_my_vector_LDLD <- pre_my_vector_LDLD[order(names(pre_my_vector_LDLD))]

# Number of curves removed by filtering ----------------------------------------

removed_outlier_only_SDLD <- pre_my_vector_SDLD - my_vector_SDLD
removed_outlier_only_SDSD <- pre_my_vector_SDSD - my_vector_SDSD
removed_outlier_only_LDLD <- pre_my_vector_LDLD - my_vector_LDLD

removed_fnt1_only_SDLD <- n_start_SDLD - pre_my_vector_SDLD
removed_fnt1_only_SDSD <- n_start_SDSD - pre_my_vector_SDSD
removed_fnt1_only_LDLD <- n_start_LDLD - pre_my_vector_LDLD

# divide by the number of samples to begin with as they will be different for the controls ?
removed_total_SDLD <- n_start_SDLD - my_vector_SDLD
removed_total_SDSD <- n_start_SDSD - my_vector_SDSD
removed_total_LDLD <- n_start_LDLD - my_vector_LDLD

# Trait table: all conditions --------------------------------------------------

# make a table with each of the results

table_of_phenotypes <- cbind(center_coords_ori[rows_SDLD, 1], center_coords_ori[rows_SDLD, 2], center_coords_ori[rows_SDLD, 3],

  center_coords_ori[rows_SDSD, 1], center_coords_ori[rows_SDSD, 2], center_coords_ori[rows_SDSD, 3],
  center_coords_ori[rows_LDLD, 1], center_coords_ori[rows_LDLD, 2], center_coords_ori[rows_LDLD, 3],
  center_coords_vel[rows_SDLD, 1], center_coords_vel[rows_SDLD, 2], center_coords_vel[rows_SDLD, 3],
  center_coords_vel[rows_SDSD, 1], center_coords_vel[rows_SDSD, 2], center_coords_vel[rows_SDSD, 3],
  center_coords_vel[rows_LDLD, 1], center_coords_vel[rows_LDLD, 2], center_coords_vel[rows_LDLD, 3],
  center_coords_acc[rows_SDLD, 1], center_coords_acc[rows_SDLD, 2], center_coords_acc[rows_SDLD, 3],
  center_coords_acc[rows_SDSD, 1], center_coords_acc[rows_SDSD, 2], center_coords_acc[rows_SDSD, 3],
  center_coords_acc[rows_LDLD, 1], center_coords_acc[rows_LDLD, 2], center_coords_acc[rows_LDLD, 3],
  spread_coords_mean_ori[rows_SDLD, 1], spread_coords_mean_ori[rows_SDLD, 2], spread_coords_mean_ori[rows_SDLD, 3],
  spread_coords_mean_ori[rows_SDSD, 1], spread_coords_mean_ori[rows_SDSD, 2], spread_coords_mean_ori[rows_SDSD, 3],
  spread_coords_mean_ori[rows_LDLD, 1], spread_coords_mean_ori[rows_LDLD, 2], spread_coords_mean_ori[rows_LDLD, 3],
  spread_coords_mean_vel[rows_SDLD, 1], spread_coords_mean_vel[rows_SDLD, 2], spread_coords_mean_vel[rows_SDLD, 3],
  spread_coords_mean_vel[rows_SDSD, 1], spread_coords_mean_vel[rows_SDSD, 2], spread_coords_mean_vel[rows_SDSD, 3],
  spread_coords_mean_vel[rows_LDLD, 1], spread_coords_mean_vel[rows_LDLD, 2], spread_coords_mean_vel[rows_LDLD, 3],
  spread_coords_mean_acc[rows_SDLD, 1], spread_coords_mean_acc[rows_SDLD, 2], spread_coords_mean_acc[rows_SDLD, 3],
  spread_coords_mean_acc[rows_SDSD, 1], spread_coords_mean_acc[rows_SDSD, 2], spread_coords_mean_acc[rows_SDSD, 3],
  spread_coords_mean_acc[rows_LDLD, 1], spread_coords_mean_acc[rows_LDLD, 2], spread_coords_mean_acc[rows_LDLD, 3],
  spread_coords_mean_ori_total[rows_SDLD, 1],
  spread_coords_mean_ori_total[rows_SDSD, 1],
  spread_coords_mean_ori_total[rows_LDLD, 1],
  spread_coords_mean_vel_total[rows_SDLD, 1],
  spread_coords_mean_vel_total[rows_SDSD, 1],
  spread_coords_mean_vel_total[rows_LDLD, 1],
  spread_coords_mean_acc_total[rows_SDLD, 1],
  spread_coords_mean_acc_total[rows_SDSD, 1],
  spread_coords_mean_acc_total[rows_LDLD, 1],
  spread_coords_se_ori[rows_SDLD, 1], spread_coords_se_ori[rows_SDLD, 2], spread_coords_se_ori[rows_SDLD, 3],
  spread_coords_se_ori[rows_SDSD, 1], spread_coords_se_ori[rows_SDSD, 2], spread_coords_se_ori[rows_SDSD, 3],
  spread_coords_se_ori[rows_LDLD, 1], spread_coords_se_ori[rows_LDLD, 2], spread_coords_se_ori[rows_LDLD, 3],
  spread_coords_se_vel[rows_SDLD, 1], spread_coords_se_vel[rows_SDLD, 2], spread_coords_se_vel[rows_SDLD, 3],
  spread_coords_se_vel[rows_SDSD, 1], spread_coords_se_vel[rows_SDSD, 2], spread_coords_se_vel[rows_SDSD, 3],
  spread_coords_se_vel[rows_LDLD, 1], spread_coords_se_vel[rows_LDLD, 2], spread_coords_se_vel[rows_LDLD, 3],
  spread_coords_se_acc[rows_SDLD, 1], spread_coords_se_acc[rows_SDLD, 2], spread_coords_se_acc[rows_SDLD, 3],
  spread_coords_se_acc[rows_SDSD, 1], spread_coords_se_acc[rows_SDSD, 2], spread_coords_se_acc[rows_SDSD, 3],
  spread_coords_se_acc[rows_LDLD, 1], spread_coords_se_acc[rows_LDLD, 2], spread_coords_se_acc[rows_LDLD, 3],
  spread_coords_se_ori_total[rows_SDLD, 1],
  spread_coords_se_ori_total[rows_SDSD, 1],
  spread_coords_se_ori_total[rows_LDLD, 1],
  spread_coords_se_vel_total[rows_SDLD, 1],
  spread_coords_se_vel_total[rows_SDSD, 1],
  spread_coords_se_vel_total[rows_LDLD, 1],
  spread_coords_se_acc_total[rows_SDLD, 1],
  spread_coords_se_acc_total[rows_SDSD, 1],
  spread_coords_se_acc_total[rows_LDLD, 1],

  PC1_diff_SDLD_SDSD_ori_spread, PC2_diff_SDLD_SDSD_ori_spread, PC3_diff_SDLD_SDSD_ori_spread,
  PC1_diff_SDLD_LDLD_ori_spread, PC2_diff_SDLD_LDLD_ori_spread, PC3_diff_SDLD_LDLD_ori_spread,
  PC1_diff_SDLD_SDSD_vel_spread, PC2_diff_SDLD_SDSD_vel_spread, PC3_diff_SDLD_SDSD_vel_spread,
  PC1_diff_SDLD_LDLD_vel_spread, PC2_diff_SDLD_LDLD_vel_spread, PC3_diff_SDLD_LDLD_vel_spread,
  PC1_diff_SDLD_SDSD_acc_spread, PC2_diff_SDLD_SDSD_acc_spread, PC3_diff_SDLD_SDSD_acc_spread,
  PC1_diff_SDLD_LDLD_acc_spread, PC2_diff_SDLD_LDLD_acc_spread, PC3_diff_SDLD_LDLD_acc_spread,

  removed_outlier_only_SDLD, removed_outlier_only_SDSD, removed_outlier_only_LDLD, removed_fnt1_only_SDLD, removed_fnt1_only_SDSD, removed_fnt1_only_LDLD, removed_total_SDLD, removed_total_SDSD, removed_total_LDLD)

row.names(table_of_phenotypes) <- Genotype_names_sorted

names1 <- c("PC1_gc_SDLD", "PC2_gc_SDLD", "PC3_gc_SDLD", "PC1_gc_SDSD", "PC2_gc_SDSD", "PC3_gc_SDSD", "PC1_gc_LDLD", "PC2_gc_LDLD", "PC3_gc_LDLD", "PC1_gc_SDLD_vel", "PC2_gc_SDLD_vel", "PC3_gc_SDLD_vel", "PC1_gc_SDSD_vel", "PC2_gc_SDSD_vel", "PC3_gc_SDSD_vel", "PC1_gc_LDLD_vel", "PC2_gc_LDLD_vel", "PC3_gc_LDLD_vel", "PC1_gc_SDLD_acc", "PC2_gc_SDLD_acc", "PC3_gc_SDLD_acc", "PC1_gc_SDSD_acc", "PC2_gc_SDSD_acc", "PC3_gc_SDSD_acc", "PC1_gc_LDLD_acc", "PC2_gc_LDLD_acc", "PC3_gc_LDLD_acc", "PC1_mean_dist_SDLD_ori", "PC2_mean_dist_SDLD_ori", "PC3_mean_dist_SDLD_ori", "PC1_mean_dist_SDSD_ori", "PC2_mean_dist_SDSD_ori", "PC3_mean_dist_SDSD_ori", "PC1_mean_dist_LDLD_ori", "PC2_mean_dist_LDLD_ori", "PC3_mean_dist_LDLD_ori", "PC1_mean_dist_SDLD_vel", "PC2_mean_dist_SDLD_vel", "PC3_mean_dist_SDLD_vel", "PC1_mean_dist_SDSD_vel", "PC2_mean_dist_SDSD_vel", "PC3_mean_dist_SDSD_vel", "PC1_mean_dist_LDLD_vel", "PC2_mean_dist_LDLD_vel", "PC3_mean_dist_LDLD_vel", "PC1_mean_dist_SDLD_acc", "PC2_mean_dist_SDLD_acc", "PC3_mean_dist_SDLD_acc", "PC1_mean_dist_SDSD_acc", "PC2_mean_dist_SDSD_acc", "PC3_mean_dist_SDSD_acc", "PC1_mean_dist_LDLD_acc", "PC2_mean_dist_LDLD_acc", "PC3_mean_dist_LDLD_acc", "mean_total_euclid_SDLD_ori", "mean_total_euclid_SDSD_ori", "mean_total_euclid_LDLD_ori", "mean_total_euclid_SDLD_vel", "mean_total_euclid_SDSD_vel", "mean_total_euclid_LDLD_vel", "mean_total_euclid_SDLD_acc", "mean_total_euclid_SDSD_acc", "mean_total_euclid_LDLD_acc", "PC1_se_dist_SDLD_ori", "PC2_se_dist_SDLD_ori", "PC3_se_dist_SDLD_ori", "PC1_se_dist_SDSD_ori", "PC2_se_dist_SDSD_ori", "PC3_se_dist_SDSD_ori", "PC1_se_dist_LDLD_ori", "PC2_se_dist_LDLD_ori", "PC3_se_dist_LDLD_ori", "PC1_se_dist_SDLD_vel", "PC2_se_dist_SDLD_vel", "PC3_se_dist_SDLD_vel", "PC1_se_dist_SDSD_vel", "PC2_se_dist_SDSD_vel", "PC3_se_dist_SDSD_vel", "PC1_se_dist_LDLD_vel", "PC2_se_dist_LDLD_vel", "PC3_se_dist_LDLD_vel", "PC1_se_dist_SDLD_acc", "PC2_se_dist_SDLD_acc", "PC3_se_dist_SDLD_acc", "PC1_se_dist_SDSD_acc", "PC2_se_dist_SDSD_acc", "PC3_se_dist_SDSD_acc", "PC1_se_dist_LDLD_acc", "PC2_se_dist_LDLD_acc", "PC3_se_dist_LDLD_acc", "se_total_euclid_SDLD_ori", "se_total_euclid_SDSD_ori", "se_total_euclid_LDLD_ori", "se_total_euclid_SDLD_vel", "se_total_euclid_SDSD_vel", "se_total_euclid_LDLD_vel", "se_total_euclid_SDLD_acc", "se_total_euclid_SDSD_acc", "se_total_euclid_LDLD_acc", "PC1_diff_SDLD_SDSD_ori_spread", "PC2_diff_SDLD_SDSD_ori_spread", "PC3_diff_SDLD_SDSD_ori_spread", "PC1_diff_SDLD_LDLD_ori_spread", "PC2_diff_SDLD_LDLD_ori_spread", "PC3_diff_SDLD_LDLD_ori_spread", "PC1_diff_SDLD_SDSD_vel_spread", "PC2_diff_SDLD_SDSD_vel_spread", "PC3_diff_SDLD_SDSD_vel_spread", "PC1_diff_SDLD_LDLD_vel_spread", "PC2_diff_SDLD_LDLD_vel_spread", "PC3_diff_SDLD_LDLD_vel_spread", "PC1_diff_SDLD_SDSD_acc_spread", "PC2_diff_SDLD_SDSD_acc_spread", "PC3_diff_SDLD_SDSD_acc_spread", "PC1_diff_SDLD_LDLD_acc_spread", "PC2_diff_SDLD_LDLD_acc_spread", "PC3_diff_SDLD_LDLD_acc_spread", "removed_outlier_only_SDLD", "removed_outlier_only_SDSD", "removed_outlier_only_LDLD", "removed_fnt1_only_SDLD", "removed_fnt1_only_SDSD", "removed_fnt1_only_LDLD", "removed_total_SDLD", "removed_total_SDSD", "removed_total_LDLD")
colnames(table_of_phenotypes) <- names1

# FPCA: SD_LD only -------------------------------------------------------------

# on SDLD only

Total_curves_SD_LD_rmout <- apply(Total_curves_SD_LD, MARGIN = 2, function(X)(X - min(X, na.rm = TRUE)) / diff(range(X, na.rm = TRUE)))
Total_curves_SD_LD_rmout <- data.matrix(Total_curves_SD_LD_rmout)
BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_ZT), max(new_ZT)), norder = 4, nbasis = n_basis)
# using high smothing to get overall shape of curves
fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = smoothing_lambda)
sp_totalsmooth_SDLD <- smooth.basis(argvals = new_ZT, y = Total_curves_SD_LD_rmout, fdParobj = fdobj)
# plot(sp_totalsmooth, lty = "solid")
ori_objSDLD <- deriv.fd(sp_totalsmooth_SDLD$fd, Lfdobj = 0)
vel_objSDLD <- deriv.fd(sp_totalsmooth_SDLD$fd, Lfdobj = 1)
acc_objSDLD <- deriv.fd(sp_totalsmooth_SDLD$fd, Lfdobj = 2)

# FPCA
fpca_oriSDLD <- pca.fd(ori_objSDLD, nharm = 3, harmfdPar = fdPar(ori_objSDLD), centerfns = FALSE)

scoresSDLD <- fpca_oriSDLD$scores
rownames(scoresSDLD) <- colnames(Total_curves_SD_LD_rmout)

fpca_velSDLD <- pca.fd(vel_objSDLD, nharm = 3, harmfdPar = fdPar(vel_objSDLD), centerfns = FALSE)

fpca_accSDLD <- pca.fd(acc_objSDLD, nharm = 3, harmfdPar = fdPar(acc_objSDLD), centerfns = FALSE)

# SCORES
# library(dplyr)
# Sum the x and y cooridants and average...

# make the my vetor twice as there is the SD and LD portion
my_vector_SDLD <- vector("numeric")

Total_curves_SD_LD_rmout <- data.frame(Total_curves_SD_LD_rmout)

Genotype_names_sorted <- sort(Genotype_names)
library(dplyr)
for (i in Genotype_names_sorted) {
  my_vector_SDLD[i] <- length(Total_curves_SD_LD_rmout %>%
    dplyr::select(dplyr::contains(i)))
}
my_vector_SDLD <- my_vector_SDLD[order(names(my_vector_SDLD))]

my_vector <- my_vector_SDLD
cum <- cumsum(my_vector)
genotype_list <- list()

center_coords_oriSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_oriSDLD[i, ] <- c(mean(fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}
center_coords_velSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_velSDLD[i, ] <- c(mean(fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

center_coords_accSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  # NOTE: PC2 and PC3 here use fpca_acc$scores (all conditions), not fpca_accSDLD.
  center_coords_accSDLD[i, ] <- c(mean(fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

# SPREAD OF DATA workout the average euclinean distance to each center then divide by the number of reps in each genotype.

spread_coords_mean_oriSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_oriSDLD[i, ] <- c((sum(abs(center_coords_oriSDLD[i, 1] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_oriSDLD[i, 2] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_oriSDLD[i, 3] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

spread_coords_mean_velSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_velSDLD[i, ] <- c((sum(abs(center_coords_velSDLD[i, 1] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_velSDLD[i, 2] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_velSDLD[i, 3] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

spread_coords_mean_accSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_accSDLD[i, ] <- c((sum(abs(center_coords_accSDLD[i, 1] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_accSDLD[i, 2] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_accSDLD[i, 3] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

# do the total euclidean distance betwen all three of the pcs

spread_coords_mean_oriSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_oriSDLD_total[i, 1] <- sum(sqrt(((center_coords_oriSDLD[i, 1] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_oriSDLD[i, 2] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_oriSDLD[i, 3] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

spread_coords_mean_velSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_velSDLD_total[i, 1] <- sum(sqrt(((center_coords_velSDLD[i, 1] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_velSDLD[i, 2] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_velSDLD[i, 3] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

spread_coords_mean_accSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_accSDLD_total[i, 1] <- sum(sqrt(((center_coords_accSDLD[i, 1] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_accSDLD[i, 2] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_accSDLD[i, 3] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

# now the standard error of the spread

spread_coords_se_oriSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_oriSDLD[i, ] <- c((sd(abs(center_coords_oriSDLD[i, 1] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_oriSDLD[i, 2] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_oriSDLD[i, 3] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

spread_coords_se_velSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_velSDLD[i, ] <- c((sd(abs(center_coords_velSDLD[i, 1] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_velSDLD[i, 2] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_velSDLD[i, 3] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

spread_coords_se_accSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_accSDLD[i, ] <- c((sd(abs(center_coords_accSDLD[i, 1] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_accSDLD[i, 2] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_accSDLD[i, 3] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

# do the total euclidean distance betwen all three of the pcs

spread_coords_se_oriSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_oriSDLD_total[i, 1] <- sd(sqrt(((center_coords_oriSDLD[i, 1] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_oriSDLD[i, 2] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_oriSDLD[i, 3] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

spread_coords_se_velSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_velSDLD_total[i, 1] <- sd(sqrt(((center_coords_velSDLD[i, 1] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_velSDLD[i, 2] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_velSDLD[i, 3] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

spread_coords_se_accSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_accSDLD_total[i, 1] <- sd(sqrt(((center_coords_accSDLD[i, 1] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_accSDLD[i, 2] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_accSDLD[i, 3] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

# Trait table: SD_LD only, then save -------------------------------------------

# make a table with each of the results

table_of_phenotypesSDLD <- cbind(center_coords_oriSDLD[rows_SDLD, 1], center_coords_oriSDLD[rows_SDLD, 2], center_coords_oriSDLD[rows_SDLD, 3],
  center_coords_velSDLD[rows_SDLD, 1], center_coords_velSDLD[rows_SDLD, 2], center_coords_velSDLD[rows_SDLD, 3],
  center_coords_accSDLD[rows_SDLD, 1], center_coords_accSDLD[rows_SDLD, 2], center_coords_accSDLD[rows_SDLD, 3],
  spread_coords_mean_oriSDLD[rows_SDLD, 1], spread_coords_mean_oriSDLD[rows_SDLD, 2], spread_coords_mean_oriSDLD[rows_SDLD, 3],
  spread_coords_mean_velSDLD[rows_SDLD, 1], spread_coords_mean_velSDLD[rows_SDLD, 2], spread_coords_mean_velSDLD[rows_SDLD, 3],
  spread_coords_mean_accSDLD[rows_SDLD, 1], spread_coords_mean_accSDLD[rows_SDLD, 2], spread_coords_mean_accSDLD[rows_SDLD, 3],
  spread_coords_mean_oriSDLD_total[rows_SDLD, 1], spread_coords_mean_velSDLD_total[rows_SDLD, 1], spread_coords_mean_accSDLD_total[rows_SDLD, 1], spread_coords_se_oriSDLD[rows_SDLD, 1], spread_coords_se_oriSDLD[rows_SDLD, 2], spread_coords_se_oriSDLD[rows_SDLD, 3],
  spread_coords_se_velSDLD[rows_SDLD, 1], spread_coords_se_velSDLD[rows_SDLD, 2], spread_coords_se_velSDLD[rows_SDLD, 3],
  spread_coords_se_accSDLD[rows_SDLD, 1], spread_coords_se_accSDLD[rows_SDLD, 2], spread_coords_se_accSDLD[rows_SDLD, 3],
  spread_coords_se_oriSDLD_total[rows_SDLD, 1], spread_coords_se_velSDLD_total[rows_SDLD, 1], spread_coords_se_accSDLD_total[rows_SDLD, 1])

row.names(table_of_phenotypesSDLD) <- Genotype_names_sorted

colnames(table_of_phenotypesSDLD) <- c("SDLD_PC1_center", "SDLD_PC2_center", "SDLD_PC3_center", "SDLD_PC1_center_vel", "SDLD_PC2_center_vel", "SDLD_PC3_center_vel", "SDLD_PC1_center_acc", "SDLD_PC2_center_acc", "SDLD_PC3_center_acc", "SDLD_PC1_mean_dsit", "SDLD_PC2_mean_dsit", "SDLD_PC3_mean_dsit", "SDLD_PC1_mean_dsit_vel", "SDLD_PC2_mean_dsit_vel", "SDLD_PC3_mean_dsit_vel", "SDLD_PC1_mean_dsit_acc", "SDLD_PC2_mean_dsit_acc", "SDLD_PC3_mean_dsit_acc", "SDLD_total_euclid_mean_dist_ori", "SDLD_total_euclid_mean_dist_vel", "SDLD_total_euclid_mean_dist_acc", "SDLD_PC1_sd_dsit", "SDLD_PC2_sd_dsit", "SDLD_PC3_sd_dsit", "SDLD_PC1_sd_dsit_vel", "SDLD_PC2_sd_dsit_vel", "SDLD_PC3_sd_dsit_vel", "SDLD_PC1_sd_dsit_acc", "SDLD_PC2_sd_dsit_acc", "SDLD_PC3_sd_dsit_acc", "SDLD_total_euclid_sd_dist_ori", "SDLD_total_euclid_sd_dist_vel", "SDLD_total_euclid_sd_dist_acc")

# combine the two

table_of_phenotypes_all <- cbind(table_of_phenotypes, table_of_phenotypesSDLD)

# save file
# NOTE: saves table_of_phenotypes, not table_of_phenotypes_all, so the SD_LD-only
#   traits are not written (the varimax version below saves the _all table).
write.csv(table_of_phenotypes, "outputs/traits/table_of_phenotypes_fullcurves.csv")

# Varimax rotation: FPCA, all conditions ---------------------------------------

# normalise before analysis
Total_curves_ALL_rmout <- apply(Total_curves_ALL_rmout, MARGIN = 2, function(X)(X - min(X, na.rm = TRUE)) / diff(range(X, na.rm = TRUE)))

Total_curves_ALL_rmout <- data.matrix(Total_curves_ALL_rmout)

BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_ZT), max(new_ZT)), norder = 4, nbasis = n_basis)

# using high smothing to get overall shape of curves
fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = smoothing_lambda)
sp_totalsmooth <- smooth.basis(argvals = new_ZT, y = Total_curves_ALL_rmout, fdParobj = fdobj)
# plot(sp_totalsmooth, lty = "solid")

ori_obj <- deriv.fd(sp_totalsmooth$fd, Lfdobj = 0)
vel_obj <- deriv.fd(sp_totalsmooth$fd, Lfdobj = 1)
acc_obj <- deriv.fd(sp_totalsmooth$fd, Lfdobj = 2)

# FPCA

fpca_ori <- pca.fd(ori_obj, nharm = 3, harmfdPar = fdPar(ori_obj), centerfns = FALSE)
fpca_ori <- fda::varmx.pca.fd(fpca_ori)
scores <- fpca_ori$scores
rownames(scores) <- colnames(Total_curves_ALL_rmout)

fpca_vel <- pca.fd(vel_obj, nharm = 3, harmfdPar = fdPar(vel_obj), centerfns = FALSE)
fpca_vel <- fda::varmx.pca.fd(fpca_vel)
scores <- fpca_vel$scores
rownames(scores) <- colnames(Total_curves_ALL_rmout)

fpca_acc <- pca.fd(acc_obj, nharm = 3, harmfdPar = fdPar(acc_obj), centerfns = FALSE)
fpca_acc <- fda::varmx.pca.fd(fpca_acc)
scores <- fpca_acc$scores
rownames(scores) <- colnames(Total_curves_ALL_rmout)

# Varimax: genotype centres in PC space ----------------------------------------

# library(dplyr)
# Sum the x and y cooridants and average...

# make the my vetor twice as there is the SD and LD portion
my_vector_SDLD <- vector("numeric")
my_vector_SDSD <- vector("numeric")
my_vector_LDLD <- vector("numeric")

Total_curves_ALL_rmout <- data.frame(Total_curves_ALL_rmout)

Genotype_names_sorted <- sort(Genotype_names)
library(dplyr)
for (i in Genotype_names_sorted) {
  my_vector_SDLD[i] <- length(Total_curves_SD_LD %>%
    dplyr::select(dplyr::contains(i)))
  my_vector_SDSD[i] <- length(Total_curves_SD_SD %>%
    dplyr::select(dplyr::contains(i)))
  my_vector_LDLD[i] <- length(Total_curves_LD_LD %>%
    dplyr::select(dplyr::contains(i)))
}

my_vector_SDLD <- my_vector_SDLD[order(names(my_vector_SDLD))]
my_vector_SDSD <- my_vector_SDSD[order(names(my_vector_SDSD))]
my_vector_LDLD <- my_vector_LDLD[order(names(my_vector_LDLD))]

my_vector <- c(my_vector_SDLD, my_vector_SDSD, my_vector_LDLD)
cum <- cumsum(my_vector)
genotype_list <- list()

center_coords_ori <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_ori[i, ] <- c(mean(fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}
center_coords_vel <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_vel[i, ] <- c(mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

center_coords_acc <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_acc[i, ] <- c(mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

# Varimax: spread of replicates ------------------------------------------------

# SPREAD OF DATA workout the average euclinean distance to each center then divide by the number of reps in each genotype.

spread_coords_mean_ori <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_ori[i, ] <- c((sum(abs(center_coords_ori[i, 1] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_ori[i, 2] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_ori[i, 3] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

spread_coords_mean_vel <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_vel[i, ] <- c((sum(abs(center_coords_vel[i, 1] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_vel[i, 2] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_vel[i, 3] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

spread_coords_mean_acc <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_acc[i, ] <- c((sum(abs(center_coords_acc[i, 1] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_acc[i, 2] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_acc[i, 3] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

# do the total euclidean distance betwen all three of the pcs

spread_coords_mean_ori_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_ori_total[i, 1] <- sum(sqrt(((center_coords_ori[i, 1] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_ori[i, 2] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_ori[i, 3] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

spread_coords_mean_vel_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_vel_total[i, 1] <- sum(sqrt(((center_coords_vel[i, 1] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_vel[i, 2] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_vel[i, 3] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

spread_coords_mean_acc_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_acc_total[i, 1] <- sum(sqrt(((center_coords_acc[i, 1] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_acc[i, 2] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_acc[i, 3] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

# now the standard error of the spread

spread_coords_se_ori <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_ori[i, ] <- c((sd(abs(center_coords_ori[i, 1] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_ori[i, 2] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_ori[i, 3] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

spread_coords_se_vel <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_vel[i, ] <- c((sd(abs(center_coords_vel[i, 1] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_vel[i, 2] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_vel[i, 3] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

spread_coords_se_acc <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_acc[i, ] <- c((sd(abs(center_coords_acc[i, 1] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_acc[i, 2] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_acc[i, 3] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

# do the total euclidean distance betwen all three of the pcs

spread_coords_se_ori_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_ori_total[i, 1] <- sd(sqrt(((center_coords_ori[i, 1] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_ori[i, 2] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_ori[i, 3] - fpca_ori$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

spread_coords_se_vel_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_vel_total[i, 1] <- sd(sqrt(((center_coords_vel[i, 1] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_vel[i, 2] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_vel[i, 3] - fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

spread_coords_se_acc_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_acc_total[i, 1] <- sd(sqrt(((center_coords_acc[i, 1] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_acc[i, 2] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_acc[i, 3] - fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

# Varimax: spread ratio, controls vs SD_LD -------------------------------------

# look at the difference in the spread from the SD_LD and the SD_SD and LD_LD

# origional
# if above 1 then control is more variable if less than 1 then SD_LD is more variable

PC1_diff_SDLD_SDSD_ori_spread <- spread_coords_mean_ori[rows_SDSD, 1] / spread_coords_mean_ori[rows_SDLD, 1]
PC2_diff_SDLD_SDSD_ori_spread <- spread_coords_mean_ori[rows_SDSD, 2] / spread_coords_mean_ori[rows_SDLD, 2]
PC3_diff_SDLD_SDSD_ori_spread <- spread_coords_mean_ori[rows_SDSD, 3] / spread_coords_mean_ori[rows_SDLD, 3]

PC1_diff_SDLD_LDLD_ori_spread <- spread_coords_mean_ori[rows_LDLD, 1] / spread_coords_mean_ori[rows_SDLD, 1]
PC2_diff_SDLD_LDLD_ori_spread <- spread_coords_mean_ori[rows_LDLD, 2] / spread_coords_mean_ori[rows_SDLD, 2]
PC3_diff_SDLD_LDLD_ori_spread <- spread_coords_mean_ori[rows_LDLD, 3] / spread_coords_mean_ori[rows_SDLD, 3]

# veelocity

PC1_diff_SDLD_SDSD_vel_spread <- spread_coords_mean_vel[rows_SDSD, 1] / spread_coords_mean_vel[rows_SDLD, 1]
PC2_diff_SDLD_SDSD_vel_spread <- spread_coords_mean_vel[rows_SDSD, 2] / spread_coords_mean_vel[rows_SDLD, 2]
PC3_diff_SDLD_SDSD_vel_spread <- spread_coords_mean_vel[rows_SDSD, 3] / spread_coords_mean_vel[rows_SDLD, 3]

PC1_diff_SDLD_LDLD_vel_spread <- spread_coords_mean_vel[rows_LDLD, 1] / spread_coords_mean_vel[rows_SDLD, 1]
PC2_diff_SDLD_LDLD_vel_spread <- spread_coords_mean_vel[rows_LDLD, 2] / spread_coords_mean_vel[rows_SDLD, 2]
PC3_diff_SDLD_LDLD_vel_spread <- spread_coords_mean_vel[rows_LDLD, 3] / spread_coords_mean_vel[rows_SDLD, 3]

# acceleration

PC1_diff_SDLD_SDSD_acc_spread <- spread_coords_mean_acc[rows_SDSD, 1] / spread_coords_mean_acc[rows_SDLD, 1]
PC2_diff_SDLD_SDSD_acc_spread <- spread_coords_mean_acc[rows_SDSD, 2] / spread_coords_mean_acc[rows_SDLD, 2]
PC3_diff_SDLD_SDSD_acc_spread <- spread_coords_mean_acc[rows_SDSD, 3] / spread_coords_mean_acc[rows_SDLD, 3]

PC1_diff_SDLD_LDLD_acc_spread <- spread_coords_mean_acc[rows_LDLD, 1] / spread_coords_mean_acc[rows_SDLD, 1]
PC2_diff_SDLD_LDLD_acc_spread <- spread_coords_mean_acc[rows_LDLD, 2] / spread_coords_mean_acc[rows_SDLD, 2]
PC3_diff_SDLD_LDLD_acc_spread <- spread_coords_mean_acc[rows_LDLD, 3] / spread_coords_mean_acc[rows_SDLD, 3]

# Varimax: trait table, all conditions -----------------------------------------

# make a table with each of the results

table_of_phenotypes_varmx <- cbind(center_coords_ori[rows_SDLD, 1], center_coords_ori[rows_SDLD, 2], center_coords_ori[rows_SDLD, 3],
  center_coords_ori[rows_SDSD, 1], center_coords_ori[rows_SDSD, 2], center_coords_ori[rows_SDSD, 3],
  center_coords_ori[rows_LDLD, 1], center_coords_ori[rows_LDLD, 2], center_coords_ori[rows_LDLD, 3],
  center_coords_vel[rows_SDLD, 1], center_coords_vel[rows_SDLD, 2], center_coords_vel[rows_SDLD, 3],
  center_coords_vel[rows_SDSD, 1], center_coords_vel[rows_SDSD, 2], center_coords_vel[rows_SDSD, 3],
  center_coords_vel[rows_LDLD, 1], center_coords_vel[rows_LDLD, 2], center_coords_vel[rows_LDLD, 3],
  center_coords_acc[rows_SDLD, 1], center_coords_acc[rows_SDLD, 2], center_coords_acc[rows_SDLD, 3],
  center_coords_acc[rows_SDSD, 1], center_coords_acc[rows_SDSD, 2], center_coords_acc[rows_SDSD, 3],
  center_coords_acc[rows_LDLD, 1], center_coords_acc[rows_LDLD, 2], center_coords_acc[rows_LDLD, 3],
  spread_coords_mean_ori[rows_SDLD, 1], spread_coords_mean_ori[rows_SDLD, 2], spread_coords_mean_ori[rows_SDLD, 3],
  spread_coords_mean_ori[rows_SDSD, 1], spread_coords_mean_ori[rows_SDSD, 2], spread_coords_mean_ori[rows_SDSD, 3],
  spread_coords_mean_ori[rows_LDLD, 1], spread_coords_mean_ori[rows_LDLD, 2], spread_coords_mean_ori[rows_LDLD, 3],
  spread_coords_mean_vel[rows_SDLD, 1], spread_coords_mean_vel[rows_SDLD, 2], spread_coords_mean_vel[rows_SDLD, 3],
  spread_coords_mean_vel[rows_SDSD, 1], spread_coords_mean_vel[rows_SDSD, 2], spread_coords_mean_vel[rows_SDSD, 3],
  spread_coords_mean_vel[rows_LDLD, 1], spread_coords_mean_vel[rows_LDLD, 2], spread_coords_mean_vel[rows_LDLD, 3],
  spread_coords_mean_acc[rows_SDLD, 1], spread_coords_mean_acc[rows_SDLD, 2], spread_coords_mean_acc[rows_SDLD, 3],
  spread_coords_mean_acc[rows_SDSD, 1], spread_coords_mean_acc[rows_SDSD, 2], spread_coords_mean_acc[rows_SDSD, 3],
  spread_coords_mean_acc[rows_LDLD, 1], spread_coords_mean_acc[rows_LDLD, 2], spread_coords_mean_acc[rows_LDLD, 3],
  spread_coords_mean_ori_total[rows_SDLD, 1],
  spread_coords_mean_ori_total[rows_SDSD, 1],
  spread_coords_mean_ori_total[rows_LDLD, 1],
  spread_coords_mean_vel_total[rows_SDLD, 1],
  spread_coords_mean_vel_total[rows_SDSD, 1],
  spread_coords_mean_vel_total[rows_LDLD, 1],
  spread_coords_mean_acc_total[rows_SDLD, 1],
  spread_coords_mean_acc_total[rows_SDSD, 1],
  spread_coords_mean_acc_total[rows_LDLD, 1],
  spread_coords_se_ori[rows_SDLD, 1], spread_coords_se_ori[rows_SDLD, 2], spread_coords_se_ori[rows_SDLD, 3],
  spread_coords_se_ori[rows_SDSD, 1], spread_coords_se_ori[rows_SDSD, 2], spread_coords_se_ori[rows_SDSD, 3],
  spread_coords_se_ori[rows_LDLD, 1], spread_coords_se_ori[rows_LDLD, 2], spread_coords_se_ori[rows_LDLD, 3],
  spread_coords_se_vel[rows_SDLD, 1], spread_coords_se_vel[rows_SDLD, 2], spread_coords_se_vel[rows_SDLD, 3],
  spread_coords_se_vel[rows_SDSD, 1], spread_coords_se_vel[rows_SDSD, 2], spread_coords_se_vel[rows_SDSD, 3],
  spread_coords_se_vel[rows_LDLD, 1], spread_coords_se_vel[rows_LDLD, 2], spread_coords_se_vel[rows_LDLD, 3],
  spread_coords_se_acc[rows_SDLD, 1], spread_coords_se_acc[rows_SDLD, 2], spread_coords_se_acc[rows_SDLD, 3],
  spread_coords_se_acc[rows_SDSD, 1], spread_coords_se_acc[rows_SDSD, 2], spread_coords_se_acc[rows_SDSD, 3],
  spread_coords_se_acc[rows_LDLD, 1], spread_coords_se_acc[rows_LDLD, 2], spread_coords_se_acc[rows_LDLD, 3],
  spread_coords_se_ori_total[rows_SDLD, 1],
  spread_coords_se_ori_total[rows_SDSD, 1],
  spread_coords_se_ori_total[rows_LDLD, 1],
  spread_coords_se_vel_total[rows_SDLD, 1],
  spread_coords_se_vel_total[rows_SDSD, 1],
  spread_coords_se_vel_total[rows_LDLD, 1],
  spread_coords_se_acc_total[rows_SDLD, 1],
  spread_coords_se_acc_total[rows_SDSD, 1],
  spread_coords_se_acc_total[rows_LDLD, 1],

  PC1_diff_SDLD_SDSD_ori_spread, PC2_diff_SDLD_SDSD_ori_spread, PC3_diff_SDLD_SDSD_ori_spread,
  PC1_diff_SDLD_LDLD_ori_spread, PC2_diff_SDLD_LDLD_ori_spread, PC3_diff_SDLD_LDLD_ori_spread,
  PC1_diff_SDLD_SDSD_vel_spread, PC2_diff_SDLD_SDSD_vel_spread, PC3_diff_SDLD_SDSD_vel_spread,
  PC1_diff_SDLD_LDLD_vel_spread, PC2_diff_SDLD_LDLD_vel_spread, PC3_diff_SDLD_LDLD_vel_spread,
  PC1_diff_SDLD_SDSD_acc_spread, PC2_diff_SDLD_SDSD_acc_spread, PC3_diff_SDLD_SDSD_acc_spread,
  PC1_diff_SDLD_LDLD_acc_spread, PC2_diff_SDLD_LDLD_acc_spread, PC3_diff_SDLD_LDLD_acc_spread
)

row.names(table_of_phenotypes_varmx) <- Genotype_names_sorted

names1_varmx <- c("varmx_PC1_gc_SDLD", "varmx_PC2_gc_SDLD", "varmx_PC3_gc_SDLD", "varmx_PC1_gc_SDSD", "varmx_PC2_gc_SDSD", "varmx_PC3_gc_SDSD", "varmx_PC1_gc_LDLD", "varmx_PC2_gc_LDLD", "varmx_PC3_gc_LDLD", "varmx_PC1_gc_SDLD_vel", "varmx_PC2_gc_SDLD_vel", "varmx_PC3_gc_SDLD_vel", "varmx_PC1_gc_SDSD_vel", "varmx_PC2_gc_SDSD_vel", "varmx_PC3_gc_SDSD_vel", "varmx_PC1_gc_LDLD_vel", "varmx_PC2_gc_LDLD_vel", "varmx_PC3_gc_LDLD_vel", "varmx_PC1_gc_SDLD_acc", "varmx_PC2_gc_SDLD_acc", "varmx_PC3_gc_SDLD_acc", "varmx_PC1_gc_SDSD_acc", "varmx_PC2_gc_SDSD_acc", "varmx_PC3_gc_SDSD_acc", "varmx_PC1_gc_LDLD_acc", "varmx_PC2_gc_LDLD_acc", "varmx_PC3_gc_LDLD_acc", "varmx_PC1_mean_dist_SDLD_ori", "varmx_PC2_mean_dist_SDLD_ori", "varmx_PC3_mean_dist_SDLD_ori", "varmx_PC1_mean_dist_SDSD_ori", "varmx_PC2_mean_dist_SDSD_ori", "varmx_PC3_mean_dist_SDSD_ori", "varmx_PC1_mean_dist_LDLD_ori", "varmx_PC2_mean_dist_LDLD_ori", "varmx_PC3_mean_dist_LDLD_ori", "varmx_PC1_mean_dist_SDLD_vel", "varmx_PC2_mean_dist_SDLD_vel", "varmx_PC3_mean_dist_SDLD_vel", "varmx_PC1_mean_dist_SDSD_vel", "varmx_PC2_mean_dist_SDSD_vel", "varmx_PC3_mean_dist_SDSD_vel", "varmx_PC1_mean_dist_LDLD_vel", "varmx_PC2_mean_dist_LDLD_vel", "varmx_PC3_mean_dist_LDLD_vel", "varmx_PC1_mean_dist_SDLD_acc", "varmx_PC2_mean_dist_SDLD_acc", "varmx_PC3_mean_dist_SDLD_acc", "varmx_PC1_mean_dist_SDSD_acc", "varmx_PC2_mean_dist_SDSD_acc", "varmx_PC3_mean_dist_SDSD_acc", "varmx_PC1_mean_dist_LDLD_acc", "varmx_PC2_mean_dist_LDLD_acc", "varmx_PC3_mean_dist_LDLD_acc", "varmx_mean_total_euclid_SDLD_ori", "varmx_mean_total_euclid_SDSD_ori", "varmx_mean_total_euclid_LDLD_ori", "varmx_mean_total_euclid_SDLD_vel", "varmx_mean_total_euclid_SDSD_vel", "varmx_mean_total_euclid_LDLD_vel", "varmx_mean_total_euclid_SDLD_acc", "varmx_mean_total_euclid_SDSD_acc", "varmx_mean_total_euclid_LDLD_acc", "varmx_PC1_se_dist_SDLD_ori", "varmx_PC2_se_dist_SDLD_ori", "varmx_PC3_se_dist_SDLD_ori", "varmx_PC1_se_dist_SDSD_ori", "varmx_PC2_se_dist_SDSD_ori", "varmx_PC3_se_dist_SDSD_ori", "varmx_PC1_se_dist_LDLD_ori", "varmx_PC2_se_dist_LDLD_ori", "varmx_PC3_se_dist_LDLD_ori", "varmx_PC1_se_dist_SDLD_vel", "varmx_PC2_se_dist_SDLD_vel", "varmx_PC3_se_dist_SDLD_vel", "varmx_PC1_se_dist_SDSD_vel", "varmx_PC2_se_dist_SDSD_vel", "varmx_PC3_se_dist_SDSD_vel", "varmx_PC1_se_dist_LDLD_vel", "varmx_PC2_se_dist_LDLD_vel", "varmx_PC3_se_dist_LDLD_vel", "varmx_PC1_se_dist_SDLD_acc", "varmx_PC2_se_dist_SDLD_acc", "varmx_PC3_se_dist_SDLD_acc", "varmx_PC1_se_dist_SDSD_acc", "varmx_PC2_se_dist_SDSD_acc", "varmx_PC3_se_dist_SDSD_acc", "varmx_PC1_se_dist_LDLD_acc", "varmx_PC2_se_dist_LDLD_acc", "varmx_PC3_se_dist_LDLD_acc", "varmx_se_total_euclid_SDLD_ori", "varmx_se_total_euclid_SDSD_ori", "varmx_se_total_euclid_LDLD_ori", "varmx_se_total_euclid_SDLD_vel", "varmx_se_total_euclid_SDSD_vel", "varmx_se_total_euclid_LDLD_vel", "varmx_se_total_euclid_SDLD_acc", "varmx_se_total_euclid_SDSD_acc", "varmx_se_total_euclid_LDLD_acc", "varmx_PC1_diff_SDLD_SDSD_ori_spread", "varmx_PC2_diff_SDLD_SDSD_ori_spread", "varmx_PC3_diff_SDLD_SDSD_ori_spread", "varmx_PC1_diff_SDLD_LDLD_ori_spread", "varmx_PC2_diff_SDLD_LDLD_ori_spread", "varmx_PC3_diff_SDLD_LDLD_ori_spread", "varmx_PC1_diff_SDLD_SDSD_vel_spread", "varmx_PC2_diff_SDLD_SDSD_vel_spread", "varmx_PC3_diff_SDLD_SDSD_vel_spread", "varmx_PC1_diff_SDLD_LDLD_vel_spread", "varmx_PC2_diff_SDLD_LDLD_vel_spread", "varmx_PC3_diff_SDLD_LDLD_vel_spread", "varmx_PC1_diff_SDLD_SDSD_acc_spread", "varmx_PC2_diff_SDLD_SDSD_acc_spread", "varmx_PC3_diff_SDLD_SDSD_acc_spread", "varmx_PC1_diff_SDLD_LDLD_acc_spread", "varmx_PC2_diff_SDLD_LDLD_acc_spread", "varmx_PC3_diff_SDLD_LDLD_acc_spread")
colnames(table_of_phenotypes_varmx) <- names1_varmx

# Varimax: FPCA, SD_LD only ----------------------------------------------------

# on SDLD only

Total_curves_SD_LD_rmout <- apply(Total_curves_SD_LD, MARGIN = 2, function(X)(X - min(X, na.rm = TRUE)) / diff(range(X, na.rm = TRUE)))
Total_curves_SD_LD_rmout <- data.matrix(Total_curves_SD_LD_rmout)
BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_ZT), max(new_ZT)), norder = 4, nbasis = n_basis)
# using high smothing to get overall shape of curves
fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = smoothing_lambda)
sp_totalsmooth_SDLD <- smooth.basis(argvals = new_ZT, y = Total_curves_SD_LD_rmout, fdParobj = fdobj)
# plot(sp_totalsmooth, lty = "solid")
ori_objSDLD <- deriv.fd(sp_totalsmooth_SDLD$fd, Lfdobj = 0)
vel_objSDLD <- deriv.fd(sp_totalsmooth_SDLD$fd, Lfdobj = 1)
acc_objSDLD <- deriv.fd(sp_totalsmooth_SDLD$fd, Lfdobj = 2)

# FPCA
fpca_oriSDLD <- pca.fd(ori_objSDLD, nharm = 3, harmfdPar = fdPar(ori_objSDLD), centerfns = FALSE)
fpca_oriSDLD <- varmx.pca.fd(fpca_oriSDLD)
scoresSDLD <- fpca_oriSDLD$scores
rownames(scoresSDLD) <- colnames(Total_curves_SD_LD_rmout)

fpca_velSDLD <- pca.fd(vel_objSDLD, nharm = 3, harmfdPar = fdPar(vel_objSDLD), centerfns = FALSE)
fpca_velSDLD <- varmx.pca.fd(fpca_velSDLD)
fpca_accSDLD <- pca.fd(acc_objSDLD, nharm = 3, harmfdPar = fdPar(acc_objSDLD), centerfns = FALSE)
fpca_accSDLD <- varmx.pca.fd(fpca_accSDLD)
# SCORES
# library(dplyr)
# Sum the x and y cooridants and average...

# make the my vetor twice as there is the SD and LD portion
my_vector_SDLD <- vector("numeric")

Total_curves_SD_LD_rmout <- data.frame(Total_curves_SD_LD_rmout)

Genotype_names_sorted <- sort(Genotype_names)
library(dplyr)
for (i in Genotype_names_sorted) {
  my_vector_SDLD[i] <- length(Total_curves_SD_LD_rmout %>%
    dplyr::select(dplyr::contains(i)))
}
my_vector_SDLD <- my_vector_SDLD[order(names(my_vector_SDLD))]

my_vector <- my_vector_SDLD
cum <- cumsum(my_vector)
genotype_list <- list()

center_coords_oriSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_oriSDLD[i, ] <- c(mean(fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}
center_coords_velSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_velSDLD[i, ] <- c(mean(fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

center_coords_accSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  # NOTE: PC2 and PC3 here use fpca_acc$scores (all conditions), not fpca_accSDLD.
  center_coords_accSDLD[i, ] <- c(mean(fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_acc$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

# SPREAD OF DATA workout the average euclinean distance to each center then divide by the number of reps in each genotype.

spread_coords_mean_oriSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_oriSDLD[i, ] <- c((sum(abs(center_coords_oriSDLD[i, 1] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_oriSDLD[i, 2] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_oriSDLD[i, 3] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

spread_coords_mean_velSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_velSDLD[i, ] <- c((sum(abs(center_coords_velSDLD[i, 1] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_velSDLD[i, 2] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_velSDLD[i, 3] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

spread_coords_mean_accSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_accSDLD[i, ] <- c((sum(abs(center_coords_accSDLD[i, 1] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / my_vector[i]), (sum(abs(center_coords_accSDLD[i, 2] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / my_vector[i]), (sum(abs(center_coords_accSDLD[i, 3] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / my_vector[i]))
}

# do the total euclidean distance betwen all three of the pcs

spread_coords_mean_oriSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_oriSDLD_total[i, 1] <- sum(sqrt(((center_coords_oriSDLD[i, 1] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_oriSDLD[i, 2] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_oriSDLD[i, 3] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

spread_coords_mean_velSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_velSDLD_total[i, 1] <- sum(sqrt(((center_coords_velSDLD[i, 1] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_velSDLD[i, 2] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_velSDLD[i, 3] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

spread_coords_mean_accSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_mean_accSDLD_total[i, 1] <- sum(sqrt(((center_coords_accSDLD[i, 1] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_accSDLD[i, 2] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_accSDLD[i, 3] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / my_vector[i]
}

# now the standard error of the spread

spread_coords_se_oriSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_oriSDLD[i, ] <- c((sd(abs(center_coords_oriSDLD[i, 1] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_oriSDLD[i, 2] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_oriSDLD[i, 3] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

spread_coords_se_velSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_velSDLD[i, ] <- c((sd(abs(center_coords_velSDLD[i, 1] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_velSDLD[i, 2] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_velSDLD[i, 3] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

spread_coords_se_accSDLD <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_accSDLD[i, ] <- c((sd(abs(center_coords_accSDLD[i, 1] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])) / sqrt(my_vector[i])), (sd(abs(center_coords_accSDLD[i, 2] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])) / sqrt(my_vector[i])), (sd(abs(center_coords_accSDLD[i, 3] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])) / sqrt(my_vector[i])))
}

# do the total euclidean distance betwen all three of the pcs

spread_coords_se_oriSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_oriSDLD_total[i, 1] <- sd(sqrt(((center_coords_oriSDLD[i, 1] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_oriSDLD[i, 2] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_oriSDLD[i, 3] - fpca_oriSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

spread_coords_se_velSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_velSDLD_total[i, 1] <- sd(sqrt(((center_coords_velSDLD[i, 1] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_velSDLD[i, 2] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_velSDLD[i, 3] - fpca_velSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

spread_coords_se_accSDLD_total <- matrix(ncol = 1, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  spread_coords_se_accSDLD_total[i, 1] <- sd(sqrt(((center_coords_accSDLD[i, 1] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1])^2) + ((center_coords_accSDLD[i, 2] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2])^2) + (center_coords_accSDLD[i, 3] - fpca_accSDLD$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3])^2)) / sqrt(my_vector[i])
}

# Varimax: trait table SD_LD only, then save -----------------------------------

# make a table with each of the results

table_of_phenotypesSDLD_varmx <- cbind(center_coords_oriSDLD[rows_SDLD, 1], center_coords_oriSDLD[rows_SDLD, 2], center_coords_oriSDLD[rows_SDLD, 3],
  center_coords_velSDLD[rows_SDLD, 1], center_coords_velSDLD[rows_SDLD, 2], center_coords_velSDLD[rows_SDLD, 3],
  center_coords_accSDLD[rows_SDLD, 1], center_coords_accSDLD[rows_SDLD, 2], center_coords_accSDLD[rows_SDLD, 3],
  spread_coords_mean_oriSDLD[rows_SDLD, 1], spread_coords_mean_oriSDLD[rows_SDLD, 2], spread_coords_mean_oriSDLD[rows_SDLD, 3],
  spread_coords_mean_velSDLD[rows_SDLD, 1], spread_coords_mean_velSDLD[rows_SDLD, 2], spread_coords_mean_velSDLD[rows_SDLD, 3],
  spread_coords_mean_accSDLD[rows_SDLD, 1], spread_coords_mean_accSDLD[rows_SDLD, 2], spread_coords_mean_accSDLD[rows_SDLD, 3],
  spread_coords_mean_oriSDLD_total[rows_SDLD, 1], spread_coords_mean_velSDLD_total[rows_SDLD, 1], spread_coords_mean_accSDLD_total[rows_SDLD, 1], spread_coords_se_oriSDLD[rows_SDLD, 1], spread_coords_se_oriSDLD[rows_SDLD, 2], spread_coords_se_oriSDLD[rows_SDLD, 3],
  spread_coords_se_velSDLD[rows_SDLD, 1], spread_coords_se_velSDLD[rows_SDLD, 2], spread_coords_se_velSDLD[rows_SDLD, 3],
  spread_coords_se_accSDLD[rows_SDLD, 1], spread_coords_se_accSDLD[rows_SDLD, 2], spread_coords_se_accSDLD[rows_SDLD, 3],
  spread_coords_se_oriSDLD_total[rows_SDLD, 1], spread_coords_se_velSDLD_total[rows_SDLD, 1], spread_coords_se_accSDLD_total[rows_SDLD, 1])

row.names(table_of_phenotypesSDLD_varmx) <- Genotype_names_sorted

colnames(table_of_phenotypesSDLD_varmx) <- c("varmx_SDLD_PC1_center", "varmx_SDLD_PC2_center", "varmx_SDLD_PC3_center", "varmx_SDLD_PC1_center_vel", "varmx_SDLD_PC2_center_vel", "varmx_SDLD_PC3_center_vel", "varmx_SDLD_PC1_center_acc", "varmx_SDLD_PC2_center_acc", "varmx_SDLD_PC3_center_acc", "varmx_SDLD_PC1_mean_dsit", "varmx_SDLD_PC2_mean_dsit", "varmx_SDLD_PC3_mean_dsit", "varmx_SDLD_PC1_mean_dsit_vel", "varmx_SDLD_PC2_mean_dsit_vel", "varmx_SDLD_PC3_mean_dsit_vel", "varmx_SDLD_PC1_mean_dsit_acc", "varmx_SDLD_PC2_mean_dsit_acc", "varmx_SDLD_PC3_mean_dsit_acc", "varmx_SDLD_total_euclid_mean_dist_ori", "varmx_SDLD_total_euclid_mean_dist_vel", "varmx_SDLD_total_euclid_mean_dist_acc", "varmx_SDLD_PC1_sd_dsit", "varmx_SDLD_PC2_sd_dsit", "varmx_SDLD_PC3_sd_dsit", "varmx_SDLD_PC1_sd_dsit_vel", "varmx_SDLD_PC2_sd_dsit_vel", "varmx_SDLD_PC3_sd_dsit_vel", "varmx_SDLD_PC1_sd_dsit_acc", "varmx_SDLD_PC2_sd_dsit_acc", "varmx_SDLD_PC3_sd_dsit_acc", "varmx_SDLD_total_euclid_sd_dist_ori", "varmx_SDLD_total_euclid_sd_dist_vel", "varmx_SDLD_total_euclid_sd_dist_acc")

# combine the two

table_of_phenotypes_all_varmx <- cbind(table_of_phenotypes_varmx, table_of_phenotypesSDLD_varmx)

# save file
write.csv(table_of_phenotypes_all_varmx, "outputs/traits/table_of_phenotypes_fullcurves_varmx.csv")

# Genotype mean curves ---------------------------------------------------------

# (moved here from 4_filtering_and_smoothing_topcount_data.R: it needs the
# Total_curves_* tables, new_ZT and Genotype_names defined above)
Total_curves_SD_LD_rmout <- data.frame(Total_curves_SD_LD)
Total_curves_SD_SD_rmout <- data.frame(Total_curves_SD_SD)
Total_curves_LD_LD_rmout <- data.frame(Total_curves_LD_LD)
Total_curves_controls <- cbind(Total_curves_SD_SD, Total_curves_LD_LD)

Genotype_names <- sort(Genotype_names)
genotype_listSDLD <- list()
genotype_listSDSD <- list()
genotype_listLDLD <- list()
genotype_listcontrols <- list()

for (i in Genotype_names) {

  genotype_listSDLD[[i]] <- Total_curves_SD_LD_rmout %>%
    dplyr::select(dplyr::contains(i))

  genotype_listSDSD[[i]] <- Total_curves_SD_SD_rmout %>%
    dplyr::select(dplyr::contains(i))

  genotype_listLDLD[[i]] <- Total_curves_LD_LD_rmout %>%
    dplyr::select(dplyr::contains(i))

  genotype_listcontrols[[i]] <- Total_curves_controls %>%
    dplyr::select(dplyr::contains(i))
}

# need each aspect of yhe list to be numeric so...

for (i in 1:length(genotype_listSDLD)) {
  genotype_listSDLD[[i]] <- data.matrix(genotype_listSDLD[[i]])
  genotype_listSDSD[[i]] <- data.matrix(genotype_listSDSD[[i]])
  genotype_listLDLD[[i]] <- data.matrix(genotype_listLDLD[[i]])
  genotype_listcontrols[[i]] <- data.matrix(genotype_listcontrols[[i]])
}

# Now have a list again where each component is a genotype, so now for each genotype in this list must creast a smooth basis and then a functional data object.

BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_ZT), max(new_ZT)), norder = 4, nbasis = mean_curve_nbasis)
fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = smoothing_lambda)

genotype_smoothSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { smooth.basis(argvals = new_ZT, y = genotype_listSDLD[[x]], fdParobj = fdobj) })

genotype_smoothSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { smooth.basis(argvals = new_ZT, y = genotype_listSDSD[[x]], fdParobj = fdobj) })

genotype_smoothLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { smooth.basis(argvals = new_ZT, y = genotype_listLDLD[[x]], fdParobj = fdobj) })

genotype_smoothcontrols <- lapply(X = seq(from = 1, to = length(genotype_listcontrols)), FUN = function(x) { smooth.basis(argvals = new_ZT, y = genotype_listcontrols[[x]], fdParobj = fdobj) })

# now for each one take the first derivative and find a standard deviation curve

# SDLD
mean_genotype_oriSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { mean.fd(genotype_smoothSDLD[[x]]$fd) })

# SDSD
mean_genotype_oriSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { mean.fd(genotype_smoothSDSD[[x]]$fd) })

# LDLD
mean_genotype_oriLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { mean.fd(genotype_smoothLDLD[[x]]$fd) })

# evalulate each of the mean functions under the same time frame
means_dfSDLD <- sapply(mean_genotype_oriSDLD, FUN = function(i) { fda::eval.fd(new_ZT, i) })
colnames(means_dfSDLD) <- Genotype_names

means_dfSDSD <- sapply(mean_genotype_oriSDSD, FUN = function(i) { fda::eval.fd(new_ZT, i) })
colnames(means_dfSDSD) <- Genotype_names

means_dfLDLD <- sapply(mean_genotype_oriLDLD, FUN = function(i) { fda::eval.fd(new_ZT, i) })
colnames(means_dfLDLD) <- Genotype_names

# save means as a csv file

write.csv(means_dfSDLD, "outputs/topcount/genotype_means_SDLD.csv")
write.csv(means_dfSDSD, "outputs/topcount/genotype_means_SDSD.csv")
write.csv(means_dfLDLD, "outputs/topcount/genotype_means_LDLD.csv")

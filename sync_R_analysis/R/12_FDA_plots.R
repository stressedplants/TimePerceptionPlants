# ==============================================================================
# 12_FDA_plots.R
# Figures for the functional data analysis: FPCA harmonics of the pre/post
# shift velocity curves, the genotype-centre plot and score plots per
# condition.
# Inputs:
#   outputs/topcount/curves_pre_post_{SDLD,SDSD,LDLD}.csv
# Outputs:
#   plots/FPCA_vel_harmonics.svg, gc_plot.svg, FPCA_{SDLD,SDSD,LDLD}.svg
# Run 0_load_packages_and_functions.R first (packages and helper functions).
# ==============================================================================

# Settings ---------------------------------------------------------------------

n_basis <- 100
smoothing_lambda <- 1

# Packages ---------------------------------------------------------------------

library(dplyr)
library(data.table)
library(fda)

# this file looks at the QTL traits for pre and post shift of the experiment for SD_LD, SD_SD and LD_LD

# Load pre/post curves ---------------------------------------------------------

curves_pre_post_SDLD <- read.csv(file = "outputs/topcount/curves_pre_post_SDLD.csv")
curves_pre_post_SDSD <- read.csv(file = "outputs/topcount/curves_pre_post_SDSD.csv")
curves_pre_post_LDLD <- read.csv(file = "outputs/topcount/curves_pre_post_LDLD.csv")

# all curves were evalutaed under the same time frame (48 hours) so xan just combine the dataframes togetther
new_ZT <- seq(from = 1, to = window_hours, length.out = n_window_points)

curves_pre_post_SDLD <- curves_pre_post_SDLD[, -1]
curves_pre_post_SDSD <- curves_pre_post_SDSD[, -1]
curves_pre_post_LDLD <- curves_pre_post_LDLD[, -1]

# Each file holds every curve twice: the pre-shift window, then the post-shift
# window (cbind(pre, post) in 4_), so the split is at half the column count.
n_SDLD <- ncol(curves_pre_post_SDLD) / 2
n_SDSD <- ncol(curves_pre_post_SDSD) / 2
n_LDLD <- ncol(curves_pre_post_LDLD) / 2
stopifnot(n_SDLD %% 1 == 0, n_SDSD %% 1 == 0, n_LDLD %% 1 == 0)

curves_SDLD_pre <- curves_pre_post_SDLD[, 1:n_SDLD]
curves_SDLD_post <- curves_pre_post_SDLD[, (n_SDLD + 1):(2 * n_SDLD)]

curves_SDSD_pre <- curves_pre_post_SDSD[, 1:n_SDSD]
curves_SDSD_post <- curves_pre_post_SDSD[, (n_SDSD + 1):(2 * n_SDSD)]

curves_LDLD_pre <- curves_pre_post_LDLD[, 1:n_LDLD]
curves_LDLD_post <- curves_pre_post_LDLD[, (n_LDLD + 1):(2 * n_LDLD)]

Total_curves_ALL_rmout <- cbind(curves_SDLD_pre, curves_SDSD_pre, curves_LDLD_pre, curves_SDLD_post, curves_SDSD_post, curves_LDLD_post)

Total_curves_ALL_rmout <- apply(Total_curves_ALL_rmout, MARGIN = 2, function(X)(X - min(X, na.rm = TRUE)) / diff(range(X, na.rm = TRUE)))

Total_curves_ALL_rmout <- data.matrix(Total_curves_ALL_rmout)

BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_ZT), max(new_ZT)), norder = 4, nbasis = n_basis)

fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = smoothing_lambda)
smooth_both <- smooth.basis(argvals = new_ZT, y = Total_curves_ALL_rmout, fdParobj = fdobj)

ori_obj <- deriv.fd(smooth_both$fd, Lfdobj = 0)
vel_obj <- deriv.fd(smooth_both$fd, Lfdobj = 1)
acc_obj <- deriv.fd(smooth_both$fd, Lfdobj = 2)

# FPCA of the velocity curves --------------------------------------------------

fpca_vel <- pca.fd(vel_obj, nharm = 3, harmfdPar = fdPar(vel_obj), centerfns = FALSE)
# fpca_vel <- fda::varmx.pca.fd(fpca_vel)

scores <- fpca_vel$scores

rownames(scores) <- colnames(Total_curves_ALL_rmout)

# this plots each of the principle compments
svg("plots/FPCA_vel_harmonics.svg", width = 7.2, height = 6)

plot(fpca_vel$harmonics, lty = "solid", lwd = 2, xlab = "time (h)")
legend("topright", c("FPC1", "FPC2", "FPC3"), col = c("black", "red", "green"), lty = 1, lwd = 2, bty = "n")

dev.off()

fpca_vel$varprop * 100
sum(fpca_vel$varprop * 100)

# SCORES
# library(dplyr)
# Sum the x and y cooridants and average...

# Genotype centres in PC space -------------------------------------------------

# make the my vetor twice as there is the SD and LD portion
my_vector_SDLD <- vector("numeric")
my_vector_SDSD <- vector("numeric")
my_vector_LDLD <- vector("numeric")

Total_curves_ALL_rmout <- data.frame(Total_curves_ALL_rmout)
Total_curves_SD_LD_rmout <- data.frame(curves_SDLD_pre)
Total_curves_SD_SD_rmout <- data.frame(curves_SDSD_pre)
Total_curves_LD_LD_rmout <- data.frame(curves_LDLD_pre)

Genotype_names <- sort(Genotype_names)
library(dplyr)
for (i in Genotype_names) {
  my_vector_SDLD[i] <- length(Total_curves_SD_LD_rmout %>%
    dplyr::select(dplyr::contains(i)))
  my_vector_SDSD[i] <- length(Total_curves_SD_SD_rmout %>%
    dplyr::select(dplyr::contains(i)))
  my_vector_LDLD[i] <- length(Total_curves_LD_LD_rmout %>%
    dplyr::select(dplyr::contains(i)))
}

# combine twice because its the pre section and then the post section

my_vector <- c(my_vector_SDLD, my_vector_SDSD, my_vector_LDLD, my_vector_SDLD, my_vector_SDSD, my_vector_LDLD)

cum <- cumsum(my_vector)
genotype_list <- list()

center_coords_vel <- matrix(ncol = 3, nrow = length(my_vector))
for (i in 1:length(my_vector)) {
  center_coords_vel[i, ] <- c(mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 1]), mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 2]), mean(fpca_vel$scores[(1 + (cum[i] - my_vector[i])):cum[i], 3]))
}

# Rows of center_coords_vel come in six blocks of one row per genotype, in the
# order the curves were combined above.
blocks <- split(seq_along(my_vector),
  rep(c("SDLD_pre", "SDSD_pre", "LDLD_pre", "SDLD_post", "SDSD_post", "LDLD_post"), each = n_geno))

# rows of fpca_vel$scores holding the curves behind centre k
curve_rows <- function(k)(cum[k] - my_vector[k] + 1):cum[k]

# plot for genotype centers: curves of one genotype (the first) in SD_LD, before
# and after the shift, joined to their genotype centre
k_pre <- blocks$SDLD_pre[1]
k_post <- blocks$SDLD_post[1]

svg("plots/gc_plot.svg", width = 7.2, height = 6)

plot(fpca_vel$scores, xlab = 'PC Score 1', ylab = 'PC Score 2', col = "white",
  cex.lab = 1.5, cex.axis = 1.5, cex = 1)
# plot all 1st genotype for
# NOTE: the original used rows 1:43 and 3492:3535 with centres 1 and 193. With
#   the published curve counts the first genotype's post-shift curves start at
#   row 3202, so rows 3492:3535 were another genotype's curves joined to this
#   genotype's centre. This version uses the genotype's own curves.
points(fpca_vel$scores[curve_rows(k_pre), 1], fpca_vel$scores[curve_rows(k_pre), 2], pch = 19, col = "grey44")
segments(fpca_vel$scores[curve_rows(k_pre), 1], fpca_vel$scores[curve_rows(k_pre), 2], center_coords_vel[k_pre, 1], center_coords_vel[k_pre, 2], col = "grey44")
points(center_coords_vel[k_pre, 1], center_coords_vel[k_pre, 2], pch = 19, col = "slateblue2", lwd = 4)

points(fpca_vel$scores[curve_rows(k_post), 1], fpca_vel$scores[curve_rows(k_post), 2], pch = 19, col = "grey44")
segments(fpca_vel$scores[curve_rows(k_post), 1], fpca_vel$scores[curve_rows(k_post), 2], center_coords_vel[k_post, 1], center_coords_vel[k_post, 2], col = "grey44")
points(center_coords_vel[k_post, 1], center_coords_vel[k_post, 2], pch = 19, col = "darkblue", lwd = 4)

dev.off()

# plot for each condidion together...

par(mar = c(5, 5, 4, 2))

# Score plots per condition ----------------------------------------------------

# FOR THE SD_LDPLANTS

svg("plots/FPCA_SDLD.svg", width = 7.2, height = 6)

plot(center_coords_vel[blocks$SDLD_pre, 1], center_coords_vel[blocks$SDLD_pre, 2], xlab = 'PC Score 1', ylab = 'PC Score 2',
  cex.lab = 1.5, cex.axis = 1.5, cex = 1, col = "slateblue2", pch = 19, xlim = c(0, 0.6), ylim = c(-0.4, 0.55), main = "SD --> LD")
points(center_coords_vel[blocks$SDLD_post, 1], center_coords_vel[blocks$SDLD_post, 2], xlab = 'PC Score 1', ylab = 'PC Score 2',
  cex.lab = 1.5, cex.axis = 1.5, cex = 1, col = "darkblue", pch = 19)
legend("bottomleft", c("SD_LD pre shift", "SD_LD post shift"), col = c("slateblue2", "darkblue"), pch = 19, bty = "n", cex = 1.5)
dev.off()

svg("plots/FPCA_SDSD.svg", width = 7.2, height = 6)
# FOR THE SD_SD PLANTS
plot(center_coords_vel[blocks$SDSD_pre, 1], center_coords_vel[blocks$SDSD_pre, 2], xlab = 'PC Score 1', ylab = 'PC Score 2',
  cex.lab = 1.5, cex.axis = 1.5, cex = 1, col = "red2", pch = 19, xlim = c(0, 0.6), ylim = c(-0.4, 0.55), main = "SD --> SD")
points(center_coords_vel[blocks$SDSD_post, 1], center_coords_vel[blocks$SDSD_post, 2], xlab = 'PC Score 1', ylab = 'PC Score 2',
  cex.lab = 1.5, cex.axis = 1.5, cex = 1, col = "darkred", pch = 19)
legend("bottomleft", c("SD_SD pre shift", "SD_SD post shift"), col = c("red2", "darkred"), pch = 19, bty = "n", cex = 1.5)
dev.off()

# FOR THE LD_LD PLANTS

svg("plots/FPCA_LDLD.svg", width = 7.2, height = 6)

plot(center_coords_vel[blocks$LDLD_pre, 1], center_coords_vel[blocks$LDLD_pre, 2], xlab = 'PC Score 1', ylab = 'PC Score 2',
  cex.lab = 1.5, cex.axis = 1.5, cex = 1, col = "green3", pch = 19, xlim = c(0, 0.6), ylim = c(-0.4, 0.55), main = "LD --> LD")
points(center_coords_vel[blocks$LDLD_post, 1], center_coords_vel[blocks$LDLD_post, 2], xlab = 'PC Score 1', ylab = 'PC Score 2',
  cex.lab = 1.5, cex.axis = 1.5, cex = 1, col = "darkgreen", pch = 19)
legend("bottomright", c("LD_LD pre shift", "LD_LD post shift"), col = c("green3", "darkgreen"), pch = 19, bty = "n", cex = 1.5)

dev.off()



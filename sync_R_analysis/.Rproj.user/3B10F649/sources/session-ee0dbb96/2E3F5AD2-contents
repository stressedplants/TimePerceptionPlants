# ==============================================================================
# 8_time_warping.R
# Registers (time-warps) every curve to its genotype mean, for the original,
# velocity and acceleration curves in each condition.
# Inputs:
#   outputs/topcount/Total_curves_{SDLD,SDSD,LDLD}.csv
#   outputs/topcount/genotype_means_{SDLD,SDSD,LDLD}.csv
# Outputs:
#   outputs/warping/reg_fulllength_to_means_{ori,vel,acc}{SDLD,SDSD,LDLD}.RData (9 files)
# Run 0_load_packages_and_functions.R first (packages and helper functions).
# ==============================================================================

# Settings ---------------------------------------------------------------------

genotype_nbasis <- 200 # smoothing each genotype's curves
smoothing_lambda <- 1

# registration (warping) of each curve to its genotype mean
warp_nbasis <- 20
warp_lambda <- 0.1 # light smoothing of the warping functions
register_conv <- 1e-04
register_iterlim <- 20
register_crit <- 2

# Load curves and genotype means -----------------------------------------------

Total_curves_SD_LD_rmout <- read.csv(file = "outputs/topcount/Total_curves_SDLD.csv")
Total_curves_SD_SD_rmout <- read.csv(file = "outputs/topcount/Total_curves_SDSD.csv")
Total_curves_LD_LD_rmout <- read.csv(file = "outputs/topcount/Total_curves_LDLD.csv")
# remove first index column
new_ZT <- Total_curves_SD_LD_rmout[, 1]
Total_curves_SD_LD_rmout <- Total_curves_SD_LD_rmout[, -1]
Total_curves_SD_SD_rmout <- Total_curves_SD_SD_rmout[, -1]
Total_curves_LD_LD_rmout <- Total_curves_LD_LD_rmout[, -1]

# load in mean curves
Genotype_meansSDLD <- read.csv("outputs/topcount/genotype_means_SDLD.csv")
Genotype_meansSDSD <- read.csv("outputs/topcount/genotype_means_SDSD.csv")
Genotype_meansLDLD <- read.csv("outputs/topcount/genotype_means_LDLD.csv")
# remove first index column
Genotype_meansSDLD <- Genotype_meansSDLD[, -1]
Genotype_meansSDSD <- Genotype_meansSDSD[, -1]
Genotype_meansLDLD <- Genotype_meansLDLD[, -1]

# Split curves by genotype and smooth ------------------------------------------

# make the my vetor twice as there is the SD and LD portion
my_vector_SDLD <- vector("numeric")
my_vector_SDSD <- vector("numeric")
my_vector_LDLD <- vector("numeric")

Total_curves_SD_LD_rmout <- data.frame(Total_curves_SD_LD_rmout)
Total_curves_SD_SD_rmout <- data.frame(Total_curves_SD_SD_rmout)
Total_curves_LD_LD_rmout <- data.frame(Total_curves_LD_LD_rmout)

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
# make into functional data objects

genotype_listSDLD <- list()
genotype_listSDSD <- list()
genotype_listLDLD <- list()
# genotype_listcontrols <- list()

for (i in Genotype_names) {

  genotype_listSDLD[[i]] <- Total_curves_SD_LD_rmout %>%
    dplyr::select(dplyr::contains(i))

  genotype_listSDSD[[i]] <- Total_curves_SD_SD_rmout %>%
    dplyr::select(dplyr::contains(i))

  genotype_listLDLD[[i]] <- Total_curves_LD_LD_rmout %>%
    dplyr::select(dplyr::contains(i))

}

# need each aspect of yhe list to be numeric so...

for (i in 1:length(genotype_listSDLD)) {
  genotype_listSDLD[[i]] <- data.matrix(genotype_listSDLD[[i]])
  genotype_listSDSD[[i]] <- data.matrix(genotype_listSDSD[[i]])
  genotype_listLDLD[[i]] <- data.matrix(genotype_listLDLD[[i]])
}

# Now have a list again where each component is a genotype, so now for each genotype in this list must creast a smooth basis and then a functional data object.

BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_ZT), max(new_ZT)), norder = 4, nbasis = genotype_nbasis)
fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = smoothing_lambda)

genotype_smoothSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { smooth.basis(argvals = new_ZT, y = genotype_listSDLD[[x]], fdParobj = fdobj) })

genotype_smoothSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { smooth.basis(argvals = new_ZT, y = genotype_listSDSD[[x]], fdParobj = fdobj) })

genotype_smoothLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { smooth.basis(argvals = new_ZT, y = genotype_listLDLD[[x]], fdParobj = fdobj) })

# Original curves: register to genotype means ----------------------------------

genotype_smooth_oriSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothSDLD[[x]]$fd, Lfdobj = 0) })
genotype_smooth_oriSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothSDSD[[x]]$fd, Lfdobj = 0) })
genotype_smooth_oriLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothLDLD[[x]]$fd, Lfdobj = 0) })

# for means
genotype_meansSDLD <- list()
genotype_meansSDSD <- list()
genotype_meansLDLD <- list()

for (i in (1:n_geno)) {

  genotype_meansSDLD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansSDLD[, i], fdParobj = fdobj)
  genotype_meansSDSD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansSDSD[, i], fdParobj = fdobj)
  genotype_meansLDLD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansLDLD[, i], fdParobj = fdobj)
}

# no derivative for gneotpye means

genotype_means_oriSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansSDLD[[x]]$fd, Lfdobj = 0) })
genotype_means_oriSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansSDSD[[x]]$fd, Lfdobj = 0) })
genotype_means_oriLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansLDLD[[x]]$fd, Lfdobj = 0) })

# For registering the curves in each gneotype to its mean need to define smoothing parameter for warping functions
Wbasis <- create.bspline.basis(rangeval = c(time_start, time_end), norder = 4, nbasis = warp_nbasis)
Wfd0 <- fd(matrix(0, nrow = warp_nbasis, ncol = 1), Wbasis)
# set up the functional parameter object using only
# a light amount smoothing
WfdParobj <- fdPar(Wfd0, Lfdobj = 2, lambda = warp_lambda)

# register the functions

regSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_oriSDLD[[x]], yfd = genotype_smooth_oriSDLD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

regSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_oriSDSD[[x]], yfd = genotype_smooth_oriSDSD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

regLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_oriLDLD[[x]], yfd = genotype_smooth_oriLDLD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

# save the output
save(regSDLD, file = "outputs/warping/reg_fulllength_to_means_oriSDLD.RData")
save(regSDSD, file = "outputs/warping/reg_fulllength_to_means_oriSDSD.RData")
save(regLDLD, file = "outputs/warping/reg_fulllength_to_means_oriLDLD.RData")

# Velocity curves: register to genotype means ----------------------------------

genotype_smooth_velSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothSDLD[[x]]$fd, Lfdobj = 1) })
genotype_smooth_velSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothSDSD[[x]]$fd, Lfdobj = 1) })
genotype_smooth_velLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothLDLD[[x]]$fd, Lfdobj = 1) })

# for means
genotype_meansSDLD <- list()
genotype_meansSDSD <- list()
genotype_meansLDLD <- list()

for (i in (1:n_geno)) {

  genotype_meansSDLD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansSDLD[, i], fdParobj = fdobj)
  genotype_meansSDSD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansSDSD[, i], fdParobj = fdobj)
  genotype_meansLDLD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansLDLD[, i], fdParobj = fdobj)
}

# no derivative for gneotpye means
genotype_means_velSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansSDLD[[x]]$fd, Lfdobj = 1) })
genotype_means_velSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansSDSD[[x]]$fd, Lfdobj = 1) })
genotype_means_velLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansLDLD[[x]]$fd, Lfdobj = 1) })

# For registering the curves in each gneotype to its mean need to define smoothing parameter for warping functions
Wbasis <- create.bspline.basis(rangeval = c(time_start, time_end), norder = 4, nbasis = warp_nbasis)
Wfd0 <- fd(matrix(0, nrow = warp_nbasis, ncol = 1), Wbasis)
# set up the functional parameter object using only
# a light amount smoothing
WfdParobj <- fdPar(Wfd0, Lfdobj = 2, lambda = warp_lambda)

# register the functions

regSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_velSDLD[[x]], yfd = genotype_smooth_velSDLD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

regSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_velSDSD[[x]], yfd = genotype_smooth_velSDSD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

regLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_velLDLD[[x]], yfd = genotype_smooth_velLDLD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

# save the output

save(regSDLD, file = "outputs/warping/reg_fulllength_to_means_velSDLD.RData")
save(regSDSD, file = "outputs/warping/reg_fulllength_to_means_velSDSD.RData")
save(regLDLD, file = "outputs/warping/reg_fulllength_to_means_velLDLD.RData")

# Acceleration curves: register to genotype means ------------------------------

genotype_smooth_accSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothSDLD[[x]]$fd, Lfdobj = 2) })
genotype_smooth_accSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothSDSD[[x]]$fd, Lfdobj = 2) })
genotype_smooth_accLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_smoothLDLD[[x]]$fd, Lfdobj = 2) })

# for means

genotype_meansSDLD <- list()
genotype_meansSDSD <- list()
genotype_meansLDLD <- list()

for (i in (1:n_geno)) {

  genotype_meansSDLD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansSDLD[, i], fdParobj = fdobj)
  genotype_meansSDSD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansSDSD[, i], fdParobj = fdobj)
  genotype_meansLDLD[[i]] <- fda::smooth.basis(argvals = new_ZT, y = Genotype_meansLDLD[, i], fdParobj = fdobj)
}

# no derivative for gneotpye means

genotype_means_accSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansSDLD[[x]]$fd, Lfdobj = 2) })
genotype_means_accSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansSDSD[[x]]$fd, Lfdobj = 2) })
genotype_means_accLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { deriv.fd(genotype_meansLDLD[[x]]$fd, Lfdobj = 2) })

# For registering the curves in each gneotype to its mean need to define smoothing parameter for warping functions
Wbasis <- create.bspline.basis(rangeval = c(time_start, time_end), norder = 4, nbasis = warp_nbasis)
Wfd0 <- fd(matrix(0, nrow = warp_nbasis, ncol = 1), Wbasis)
# set up the functional parameter object using only
# a light amount smoothing
WfdParobj <- fdPar(Wfd0, Lfdobj = 2, lambda = warp_lambda)

# register the functions

regSDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_accSDLD[[x]], yfd = genotype_smooth_accSDLD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

regSDSD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_accSDSD[[x]], yfd = genotype_smooth_accSDSD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

regLDLD <- lapply(X = seq(from = 1, to = n_geno), FUN = function(x) { register.fd(y0fd = genotype_means_accLDLD[[x]], yfd = genotype_smooth_accLDLD[[x]], WfdParobj = WfdParobj, conv = register_conv, iterlim = register_iterlim, dbglev = 1, periodic = FALSE, crit = register_crit) })

# save the output

save(regSDLD, file = "outputs/warping/reg_fulllength_to_means_accSDLD.RData")
save(regSDSD, file = "outputs/warping/reg_fulllength_to_means_accSDSD.RData")
save(regLDLD, file = "outputs/warping/reg_fulllength_to_means_accLDLD.RData")

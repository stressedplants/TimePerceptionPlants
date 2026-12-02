# ==============================================================================
# 4_filtering_and_smoothing_topcount_data.R
# Filters, detrends and smooths the TopCount luminescence curves for each
# photoperiod condition, removes shape outliers across all conditions, and
# saves the cleaned curves for the FPCA scripts.
# Inputs:
#   data/topcount/SD_LD/plate_*
#   data/topcount/SD_SD/plate_*
#   data/topcount/LD_LD/plate_*
# Outputs:
#   outputs/topcount/Total_curves_{SDLD,SDSD,LDLD}.csv
#   outputs/topcount/curves_pre_post_{SDLD,SDSD,LDLD}.csv
# Run 0_load_packages_and_functions.R first (packages and helper functions).
# ==============================================================================

# Settings ---------------------------------------------------------------------

# curve filtering (filter_curves)
fit_from <- 55 # hours: curves are trimmed to fit_from-fit_to
fit_to <- 153
min_luminescence <- 200 # curves dipping below this are dropped
periodogram_hours <- 48 # periodogram on the last 48 h

# smoothing and outlier removal
outlier_derivative <- 1 # derivative used for shape-outlier detection in smooth_fun (1 = velocity)
n_basis <- 300
outlier_lambda <- 20 # heavy smoothing for the combined outlier step
smoothing_lambda <- 1

# SD_LD: load, filter and smooth plates ----------------------------------------

temp <- list.files(path = "data/topcount/SD_LD", pattern = "plate_*", full.names = TRUE)
myfiles <- lapply(temp, read.csv)

# make list containing the times for each plate (will be 16) and list for the plates
timesZT <- lapply(X = seq(1:length(myfiles)), FUN = function(g) { data.matrix(myfiles[[g]][, 1]) })
plates <- lapply(X = seq(1:length(myfiles)), FUN = function(g) { myfiles[[g]][, -1] })

# Run filter curves function (use 55-153) with periodogram on the last 48 hours
num <- lapply(X = seq(1:length(plates)), FUN = function(i) { filter_curves(plates[[i]], time = timesZT[[i]], from = fit_from, to = fit_to, min_lum = min_luminescence, periodogram_length = periodogram_hours) })

# remove time as fist column
timesZT <- lapply(X = seq(1:length(num)), FUN = function(g) { data.matrix(num[[g]][, 1]) })
plates <- lapply(X = seq(1:length(num)), FUN = function(g) { data.matrix(num[[g]][, -1]) })

# Run filter curves function (use 55-153) with periodogram on the last 48 hours
smoothing <- lapply(X = seq(1:length(plates)), FUN = function(i) { smooth_fun(plates[[i]], time = timesZT[[i]], outlier = outlier_derivative, shape = TRUE) })

# then evaluate each one over a new time frame (56,152)

new_timezt <- seq(from = time_start, to = time_end, length.out = n_time_points)
eval_smooth <- lapply(X = seq(1:length(smoothing)), FUN = function(i) { eval.fd(new_timezt, smoothing[[i]]$fd, Lfdobj = 0) })

# combine all curves together and removelist
Total_curves <- data.frame(bind_cols(eval_smooth))

# sort based on column names
Total_curves_SDLD <- Total_curves[, sort(colnames(Total_curves))]

# SD_SD: load, filter and smooth plates ----------------------------------------

temp <- list.files(path = "data/topcount/SD_SD", pattern = "plate_*", full.names = TRUE)
myfiles <- lapply(temp, read.csv)

# make list containing the times for each plate (will be 16) and list for the plates
timesZT <- lapply(X = seq(1:length(myfiles)), FUN = function(g) { data.matrix(myfiles[[g]][, 1]) })
plates <- lapply(X = seq(1:length(myfiles)), FUN = function(g) { myfiles[[g]][, -1] })

# Run through my filter curves function (use 55-153)
num <- lapply(X = seq(1:length(plates)), FUN = function(i) { filter_curves(plates[[i]], time = timesZT[[i]], from = fit_from, to = fit_to, min_lum = min_luminescence, periodogram_length = periodogram_hours) })

# remove time as fist colum
timesZT <- lapply(X = seq(1:length(num)), FUN = function(g) { data.matrix(num[[g]][, 1]) })
plates <- lapply(X = seq(1:length(num)), FUN = function(g) { data.matrix(num[[g]][, -1]) })

# Run filter curves function (use 55-153) with periodogram on the last 48 hours
smoothing <- lapply(X = seq(1:length(plates)), FUN = function(i) { smooth_fun(plates[[i]], time = timesZT[[i]], outlier = outlier_derivative, shape = TRUE) })

# then evaluate each one over a new time frame (56,152)
new_timezt <- seq(from = time_start, to = time_end, length.out = n_time_points)
eval_smooth <- lapply(X = seq(1:length(smoothing)), FUN = function(i) { eval.fd(new_timezt, smoothing[[i]]$fd, Lfdobj = 0) })

# combine all curves together and removelist
Total_curves <- data.frame(bind_cols(eval_smooth))

# sort based on column names
Total_curves_SDSD <- Total_curves[, sort(colnames(Total_curves))]

# LD_LD: load, filter and smooth plates ----------------------------------------

temp <- list.files(path = "data/topcount/LD_LD", pattern = "plate_*", full.names = TRUE)
myfiles <- lapply(temp, read.csv)

# make list containing the times for each plate (will be 16) and list for the plates
timesZT <- lapply(X = seq(1:length(myfiles)), FUN = function(g) { data.matrix(myfiles[[g]][, 1]) })
plates <- lapply(X = seq(1:length(myfiles)), FUN = function(g) { myfiles[[g]][, -1] })

# Run through my filter curves function (use 55-153)
num <- lapply(X = seq(1:length(plates)), FUN = function(i) { filter_curves(plates[[i]], time = timesZT[[i]], from = fit_from, to = fit_to, min_lum = min_luminescence, periodogram_length = periodogram_hours) })

# remove time as fist colum
timesZT <- lapply(X = seq(1:length(num)), FUN = function(g) { data.matrix(num[[g]][, 1]) })
plates <- lapply(X = seq(1:length(num)), FUN = function(g) { data.matrix(num[[g]][, -1]) })

# Run filter curves function (use 55-153) with periodogram on the last 48 hours
smoothing <- lapply(X = seq(1:length(plates)), FUN = function(i) { smooth_fun(plates[[i]], time = timesZT[[i]], outlier = outlier_derivative, shape = TRUE) })

# then evaluate each one over a new time frame (56,152)
new_timezt <- seq(from = time_start, to = time_end, length.out = n_time_points)
eval_smooth <- lapply(X = seq(1:length(smoothing)), FUN = function(i) { eval.fd(new_timezt, smoothing[[i]]$fd, Lfdobj = 0) })

# combine all curves together and removelist
Total_curves_LDLD <- data.frame(bind_cols(eval_smooth))

# sort based on column names
Total_curves_LDLD <- Total_curves_LDLD[, sort(colnames(Total_curves_LDLD))]

# Remove shape outliers across all conditions ----------------------------------

# combine all the datasets to filter for outliers.
Total_curves_ALL <- cbind(Total_curves_SDLD, Total_curves_SDSD, Total_curves_LDLD)
Total_curves_ALL <- data.matrix(Total_curves_ALL)

# create basis function
BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_timezt), max(new_timezt)), norder = 4, nbasis = n_basis)

# using high smothing to get overall shape of curves (lambda = 20)
fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = outlier_lambda)
sp_totalsmooth <- smooth.basis(argvals = new_timezt, y = Total_curves_ALL, fdParobj = fdobj)

o_sp_totalsmooth <- eval.fd(new_timezt, sp_totalsmooth$fd, Lfdobj = 0)
v_sp_totalsmooth <- eval.fd(new_timezt, sp_totalsmooth$fd, Lfdobj = 1)
a_sp_totalsmooth <- eval.fd(new_timezt, sp_totalsmooth$fd, Lfdobj = 2)

# transpose and do tvs mss outlier detection using second derivative
sp_transposed_curves <- t(a_sp_totalsmooth)

sp_transposed_curves <- data.matrix(sp_transposed_curves)

tvoutlier <- tvdmss(dts = sp_transposed_curves)

tvoutlier$shape_outliers
tvoutlier$magnitude_outliers

# remove the correct curves and split back into the different groups
# SD_LD
# NOTE: the `<` / `>` bounds below skip an outlier whose index falls exactly on a
#   group boundary, and if a group has no outliers `x[, -integer(0)]` drops
#   every column. Worth checking.
SD_LD_remove <- tvoutlier$shape_outliers[tvoutlier$shape_outliers < length(Total_curves_SDLD)]

# SD_SD
SD_SD_remove <- tvoutlier$shape_outliers[tvoutlier$shape_outliers > length(Total_curves_SDLD) & tvoutlier$shape_outliers < (length(Total_curves_SDLD) + length(Total_curves_SDSD))] - length(Total_curves_SDLD)

# LD_LD
LD_LD_remove <- tvoutlier$shape_outliers[tvoutlier$shape_outliers > (length(Total_curves_SDLD) + length(Total_curves_SDSD))] - (length(Total_curves_SDLD) + length(Total_curves_SDSD))

# final set with the removal of the outliers from each section (rmout mean removal of outliers)
Total_curves_SD_LD_rmout <- Total_curves_SDLD[, -SD_LD_remove]
Total_curves_SD_SD_rmout <- Total_curves_SDSD[, -SD_SD_remove]
Total_curves_LD_LD_rmout <- Total_curves_LDLD[, -LD_LD_remove]

# save each dataframe combined with the new time
forsavingSDLD <- cbind(new_timezt, Total_curves_SD_LD_rmout)

forsavingSDSD <- cbind(new_timezt, Total_curves_SD_SD_rmout)

forsavingLDLD <- cbind(new_timezt, Total_curves_LD_LD_rmout)

# save
write.csv(forsavingSDLD, "outputs/topcount/Total_curves_SDLD.csv", row.names = F)

write.csv(forsavingSDSD, "outputs/topcount/Total_curves_SDSD.csv", row.names = F)

write.csv(forsavingLDLD, "outputs/topcount/Total_curves_LDLD.csv", row.names = F)

# Split curves into pre- and post-shift windows --------------------------------

BASIS_bspline <- create.bspline.basis(rangeval = c(min(new_timezt), max(new_timezt)), norder = 4, nbasis = n_basis)
fdobj <- fdPar(BASIS_bspline, Lfdobj = 2, lambda = smoothing_lambda)

# make datamaxtric
Total_curves_SD_LD_rmout <- data.matrix(Total_curves_SD_LD_rmout)
Total_curves_SD_SD_rmout <- data.matrix(Total_curves_SD_SD_rmout)
Total_curves_LD_LD_rmout <- data.matrix(Total_curves_LD_LD_rmout)

# smooth basis
sp_totalsmooth_SDLD <- smooth.basis(argvals = new_timezt, y = Total_curves_SD_LD_rmout, fdParobj = fdobj)
sp_totalsmooth_SDSD <- smooth.basis(argvals = new_timezt, y = Total_curves_SD_SD_rmout, fdParobj = fdobj)
sp_totalsmooth_LDLD <- smooth.basis(argvals = new_timezt, y = Total_curves_LD_LD_rmout, fdParobj = fdobj)

# evalulate curves for post and pre shift then combine into one dataframe.

# FIRST ------- evaluate the curves from 48 hours before the missed cue..
time_pre <- seq(from = time_start, to = shift_time, length.out = n_window_points)
SDLD_pre_ori <- eval.fd(time_pre, sp_totalsmooth_SDLD$fd)
SDSD_pre_ori <- eval.fd(time_pre, sp_totalsmooth_SDSD$fd)
LDLD_pre_ori <- eval.fd(time_pre, sp_totalsmooth_LDLD$fd)

# SECOND ------- evaluate the curves from 48 hours AFTER the missed cue..
time_post <- seq(from = shift_time, to = time_end, length.out = n_window_points)
SDLD_post_ori <- eval.fd(evalarg = time_post, sp_totalsmooth_SDLD$fd)
SDSD_post_ori <- eval.fd(evalarg = time_post, sp_totalsmooth_SDSD$fd)
LDLD_post_ori <- eval.fd(evalarg = time_post, sp_totalsmooth_LDLD$fd)

# combine all should be two per genotype....

curves_pre_post_SDLD <- cbind(SDLD_pre_ori, SDLD_post_ori)
curves_pre_post_SDSD <- cbind(SDSD_pre_ori, SDSD_post_ori)
curves_pre_post_LDLD <- cbind(LDLD_pre_ori, LDLD_post_ori)

write.csv(curves_pre_post_SDLD, file = "outputs/topcount/curves_pre_post_SDLD.csv")
write.csv(curves_pre_post_SDSD, file = "outputs/topcount/curves_pre_post_SDSD.csv")
write.csv(curves_pre_post_LDLD, file = "outputs/topcount/curves_pre_post_LDLD.csv")

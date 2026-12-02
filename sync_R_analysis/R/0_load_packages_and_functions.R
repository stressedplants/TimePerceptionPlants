# ==============================================================================
# 0_load_packages_and_functions.R
# Loads the packages used by the analysis scripts, creates the output
# folders and defines the shared helper functions.
# Inputs:
#   none
# Outputs:
#   empty outputs/ and plots/ folders (if they do not exist yet)
# Open the project through its .Rproj file so the working directory is the
# project root: every path in these scripts is relative to it.
# ==============================================================================

# Packages ---------------------------------------------------------------------

# library(tidyverse) is not needed: the tidyverse packages used (dplyr, tidyr,
# ggplot2, readxl) are loaded individually, and tidyverse pulls in knitr.
library(dplyr)
library(fda)
library(fdaoutlier)
library(dtw)
library(reshape2)
library(data.table)
library(matrixStats)
library(ggplot2)
library(readxl)
library(igraph)
library(biomaRt)
library(patchwork)
# library(lomb)
library(stats)
library(pracma)
library(qtl2ggplot)
library(tidyr)
library(qtl)

# Project folders --------------------------------------------------------------

output_dirs <- c(
  "outputs/topcount", "outputs/warping", "outputs/traits", "outputs/tpm_tables", "outputs/QTL",
  "outputs/elastic_net", "outputs/splicing", "outputs/confirmation_floweringtime", "plots"
)
for (dir in output_dirs) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
}

# Shared settings --------------------------------------------------------------

# The 64 RILs analysed; curve column names start with these
Genotype_names <- c("WxT_1.", "WxT_2.", "WxT_3.", "WxT_4.", "WxT_5.", "WxT_6.", "WxT_9.", "WxT_10.", "WxT_11.", "WxT_12.", "WxT_13.", "WxT_14.", "WxT_15.", "WxT_16.", "WxT_17.", "WxT_18.", "WxT_19.", "WxT_21.", "WxT_22.", "WxT_23.", "WxT_24.", "WxT_25.", "WxT_26.", "WxT_27.", "WxT_28.", "WxT_29.", "WxT_30.", "WxT_31.", "WxT_34.", "WxT_35.", "WxT_36.", "WxT_38.", "WxT_39.", "WxT_40.", "WxT_41.", "WxT_42.", "WxT_44.", "WxT_45.", "WxT_46.", "WxT_47.", "WxT_48.", "WxT_49.", "WxT_50.", "WxT_51.", "WxT_52.", "WxT_55.", "WxT_56.", "WxT_57.", "WxT_58.", "WxT_59.", "WxT_61.", "WxT_62.", "WxT_63.", "WxT_64.", "WxT_65.", "WxT_66.", "WxT_68.", "WxT_69.", "WxT_71.", "WxT_73.", "WxT_74.", "WxT_76.", "WxT_77.", "WxT_78.")
n_geno <- length(Genotype_names)

# Rows of block b when genotype-level results are stacked n_geno rows per condition
genotype_block <- function(b)(b - 1) * n_geno + seq_len(n_geno)

# Time grid of the luminescence curves (hours)
time_start <- 56 # start of the analysed window
time_end <- 152 # end of the analysed window
n_time_points <- 300 # points the smoothed curves are evaluated at
shift_time <- 104 # missed cue: pre-shift window time_start-shift_time, post-shift shift_time-time_end
window_hours <- 48 # length of the pre- and post-shift windows
n_window_points <- 100 # points per pre- or post-shift window

# standard_error(): standard error ignoring NAs --------------------------------

standard_error <- function(x) {
  n <- sum(!is.na(x)) # Number of non-NA values
  sd <- sd(x, na.rm = TRUE) # Standard deviation excluding NA values
  se <- sd / sqrt(n) # Standard error
  return(se)
}

# get_z_score_matrix(): row-wise z-scores --------------------------------------

get_z_score_matrix <- function(df_in, include_na = FALSE) {
  # Input should be a data frame containing only numeric variables
  # Use include_na = TRUE to include rows with 0 standard deviation

  # Calculate z scores - i.e. transform each row by subtracting mean
  # then dividing by the standard deviation
  df_z <- (df_in - rowMeans(df_in)) / (rowSds(as.matrix(df_in)))[row(df_in)]

  # remove values with Na - i.e. anything where the standard deviation was 0
  if (!include_na) {
    df_z <- df_z %>% drop_na()
  }

  return(df_z)
}

# filter_curves(): trim, detrend and periodogram-filter curves -----------------

# NOTE: filter_curves() calls lomb::lsp() but library(lomb) is commented out above;
#   lomb must be installed for the lomb:: call to work.
filter_curves <- function(x, time, from = min(time, na.rm = TRUE), to = max(time, na.rm = TRUE), min_lum = 0, periodogram_length = NULL, period_range = c(18, 30), ofac = 44) {

  if (!any(apply(x, MARGIN = 2, is.numeric)))
    stop("values are NOT numeric. This is not permitted")

  if (!is.matrix(time))
    stop("Time is NOT matrix array. This is not permitted")

  length_df <- length(x)
  rownumber <- function(time, from, to) {
    minrow <- which(abs(time - from) == min(abs(time - from)))
    maxrow <- which(abs(time - to) == min(abs(time - to)))
    return(c(minrow, maxrow))
  }

  # create data frame for curves and time vector with number of rows based of to and form
  Curves_Timecut <- data.frame(x[rownumber(time = time, from = from, to = to)[1]:rownumber(time = time, from = from, to = to)[2], 1:length_df])

  time_cut <- time[rownumber(time = time, from = from, to = to)[1]:rownumber(time = time, from = from, to = to)[2], ]

  # create df of curves that exceed the minimum luminescence threshold
  Curves_set_min <- Curves_Timecut[sapply(Curves_Timecut, function(x) min(x, na.rm = T) > min_lum)]

  # trend and then detrend the curves and keep column names the same
  tred <- apply(Curves_set_min, MARGIN = 2, FUN = function(X) stats::lm(X ~ time_cut, na.action = na.exclude))
  detrend <- as.data.frame(sapply(X = seq(1:length(Curves_set_min)), FUN = function(g) { residuals(tred[[g]]) }))
  colnames(detrend) <- colnames(Curves_set_min)

  # depending on length specified to perfom periodogram

  # Calculate length of the periodogram
  if (is.null(periodogram_length)) {
    periodogram_from <- from
    periodogram_to <- to
  } else {
    if (periodogram_length > to - from) {
      stop("Periodogram length exceeds the length between 'from' and 'to'.")
    }
    if (periodogram_length < period_range[1]) {
      stop("Periodogram length must be greater than ", period_range[1])
    }
    periodogram_from <- max(time, na.rm = TRUE) - periodogram_length
    periodogram_to <- max(time, na.rm = TRUE)
  }

  # create dataframe of time from the last number of hours specified by periodogram length
  time_periodogram <- time_cut[rownumber(time_cut, max(time_cut) - periodogram_length, max(time_cut))[1]:rownumber(time_cut, max(time_cut) - periodogram_length, max(time_cut))[2]]

  # create dataframe of the last hours of the curves for periodogram analysis specified by periodogram length
  detrend_periodogram_df <- data.frame(detrend[rownumber(time_cut, max(time_cut) - periodogram_length, max(time_cut))[1]:rownumber(time_cut, max(time_cut) - periodogram_length, max(time_cut))[2], ])

  # perform ls periodogram then find the peaks of these and remove any curves where this is below 0.001 threshold
  pero <- apply(detrend_periodogram_df, MARGIN = 2, FUN = function(x) lomb::lsp(x, times = time_periodogram, type = "period", from = period_range[1], to = period_range[2], ofac = ofac, plot = FALSE))

  peaks <- lapply(X = seq(1:length(Curves_set_min)), FUN = function(g) { pracma::findpeaks(pero[[g]]$power, nups = 1, ndowns = 1, zero = "0") })

  peaks <- lapply(X = seq(1:length(Curves_set_min)), FUN = function(g) { max(peaks[[g]][, 1]) })

  # this removes curves that do not meet the periodogram threshold
  Curves_filterd <- detrend[sapply(X = seq(1:length(detrend)), FUN = function(g) { peaks[[g]] > pero[[g]]$sig.level })]
  finaldf <- cbind(time_cut, Curves_filterd)
  return(finaldf)

}

# smooth_fun(): normalise, smooth and drop shape outliers ----------------------

smooth_fun <- function(x, time, outlier = TRUE, shape = TRUE, n_eval = 300, lambda = 1, outlier_lambda = 50) {

  if (!any(apply(x, MARGIN = 2, is.numeric)))
    stop("values are NOT numeric. This is not permitted")

  if (!is.matrix(time))
    stop("Time is NOT matrix array. This is not permitted")
  # NORMALISE each curve
  norm_all <- apply(x, MARGIN = 2, FUN = function(X)(X - min(X, na.rm = TRUE)) / diff(range(X, na.rm = TRUE)))
  # create list containing each column and the time column with NAs removed
  everycurve <- list()
  for (i in 1:ncol(norm_all)) {

    # combine time column with every every column individually
    combine <- cbind(time, norm_all[, i])
    # append list with each time and curve combo with NAs removed.
    everycurve[[i]] <- na.omit(combine)
  }
  # now make a basis functions and functional parameter for each one....
  sp_fdobj <- list()
  for (i in 1:ncol(norm_all)) {
    # range and number of basis for each bassis functtions
    range <- c(min(everycurve[[i]][, 1]), max(everycurve[[i]][, 1]))
    basis_num <- length(everycurve[[i]][, 1]) + 2
    # basis function
    sp_BASIS_bspline <- fda::create.bspline.basis(rangeval = range, norder = 4, nbasis = basis_num)
    # Define Functional Parameter with Roughness Penalty
    sp_fdobj[[i]] <- fda::fdPar(sp_BASIS_bspline, Lfdobj = 2, lambda = lambda)
  }
  # for each curve make the smoothbasis
  sp_smoothbasis <- list()
  for (i in 1:ncol(norm_all)) {
    sp_smoothbasis[[i]] <- fda::smooth.basis(argvals = everycurve[[i]][, 1], y = everycurve[[i]][, 2], fdParobj = sp_fdobj[[i]])
  }
  # make a new time vector that will cover all the different times
  # the max of the minamum ZT time and the minamum of the maximum time
  min_time <- max(sapply(everycurve, function(x) min(x[, 1])))
  max_time <- min(sapply(everycurve, function(x) max(x[, 1])))
  new_time <- seq(min_time, max_time, length.out = n_eval)

  # evaluate the curves all under this new time
  eval_curves <- sapply(sp_smoothbasis, function(x) fda::eval.fd(new_time, x$fd))
  colnames(eval_curves) <- colnames(norm_all)

  # now create smooth functions for all cuvres together!
  Total_curves <- data.matrix(eval_curves)
  BASIS_bspline <- fda::create.bspline.basis(rangeval = c(min(new_time), max(new_time)), norder = 4, nbasis = n_eval + 2)
  fdobj_outlier <- fda::fdPar(BASIS_bspline, Lfdobj = 2, lambda = outlier_lambda)
  sp_totalsmooth_outlier <- fda::smooth.basis(argvals = new_time, y = Total_curves, fdParobj = fdobj_outlier)

  v_sp_totalsmooth_outlier <- fda::eval.fd(new_time, sp_totalsmooth_outlier$fd, outlier)
  # transpose and do tvs mss outlier detection....

  if (shape) {
    sp_transposed_curves <- data.matrix(t(v_sp_totalsmooth_outlier))

    tvoutlier <- fdaoutlier::tvdmss(dts = sp_transposed_curves)

    # tvoutlier$shape_outliers
    # tvoutlier$magnitude_outliers
    if (!is.null(tvoutlier$shape_outliers)) {
      Total_curves <- data.matrix(Total_curves[, -tvoutlier$shape_outliers])

    }
  }
  fdobj <- fda::fdPar(BASIS_bspline, Lfdobj = 2, lambda = lambda)
  sp_totalsmooth <- fda::smooth.basis(argvals = new_time, y = Total_curves, fdParobj = fdobj)
  # list_both <- list(sp_totalsmooth,new_time,Total_curves)
  return(sp_totalsmooth)
}

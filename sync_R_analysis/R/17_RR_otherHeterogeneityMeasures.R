# =============================================================================
# QTL analysis of within-genotype dispersion of the developmental traits
# (flowering time, leaf number, dry biomass): standard error, variance and
# coefficient of variation (CV).
# Stand-alone: recomputes the per-genotype statistics from the raw phenotype
# files, re-uses the filtered genetic map from 10_QTL_analysis.R, and runs the
# same Haley-Knott scan + 1000-permutation thresholds as the original analysis.
# Inputs: data/pheno/alldata_ADJUSTED{1,2}.csv, outputs/QTL/QTL_maping_lod.RData
#   (or data/QTL/FULL_table_of_traits_map.csv if that RData is missing)
# Outputs (in OUT_DIR = outputs/QTL_dispersion):
#   dispersion_traits_per_genotype.csv         per-genotype n, mean, se, var, sd, cv
#   QTL_output_LODscores_dispersion.csv        same format as QTL_output_LODscores.csv
#   threshold_QTLs_dispersion.csv              same format as threshold_QTLs.csv (5%)
#   QTL_table_CV_variance_Thresh10.csv         same format as DEG_ws_tnz_with_pavlue_Thresh10.csv
#                                              (CV and variance traits only)
#   QTL_significant_peaks_dispersion.csv       one row per significant peak (5%), all traits
#   Manhattan_se_var_cv.svg / .pdf / .png      supplementary figure
# =============================================================================

suppressPackageStartupMessages({
  library(qtl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# Settings ---------------------------------------------------------------------

# Raw phenotype files (as in 1_flowering_time_experiment_data_processing.R)
PHENO_DIR <- "data/pheno"
PHENO_FILES <- c(exp1_July = "alldata_ADJUSTED1.csv",
  exp2_Nov = "alldata_ADJUSTED2.csv")

# Genetic map. If the RData saved by 10_QTL_analysis.R exists, the filtered map
# (`mapthis`) is taken from it, so markers and positions are identical to the
# published scan. Otherwise the map is rebuilt from MAP_CSV with the same filters.
QTL_RDATA <- "outputs/QTL/QTL_maping_lod.RData"
MAP_CSV <- "data/QTL/FULL_table_of_traits_map.csv"
GENOTYPE_CODES <- c("W", "X", "H", "U")

OUT_DIR <- "outputs/QTL_dispersion"
N_PERM <- 1000
SEED <- 1234
ALPHA_TABLE <- 0.10 # the old p-value table used the 10% genome-wide threshold
ALPHA_PLOT <- 0.05 # threshold line drawn on the Manhattan plots

# How variance/CV are pooled across the two experiments:
#   "pooled"            - all plants from both experiments pooled, as the original
#                         SE was computed (includes any genotype x experiment shift)
#   "within_experiment" - pooled within-experiment variance,
#                         s^2_p = sum_e (n_e - 1) s^2_e / sum_e (n_e - 1)
DISPERSION_MODE <- "pooled"

TRAITS <- c(FT = "Days.to.flower", leaves = "Leaf.no", weights = "weight")
TRAIT_LABELS <- c(FT = "Flowering time", leaves = "Leaf number", weights = "Dry biomass")
STAT_LABELS <- c(se = "Standard error", var = "Variance", cv = "Coefficient of variation")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 1. Per-genotype statistics from raw data -------------------------------------

raw <- dplyr::bind_rows(lapply(names(PHENO_FILES), function(e) {
  d <- read.csv(file.path(PHENO_DIR, PHENO_FILES[[e]]))
  missing_cols <- setdiff(c("Genotype", TRAITS), names(d))
  if (length(missing_cols)) stop("Missing columns in ", PHENO_FILES[[e]], ": ",
    paste(missing_cols, collapse = ", "))
  d <- d[, c("Genotype", TRAITS)]
  names(d) <- c("Genotype", names(TRAITS))
  d$experiment <- e
  d
}))

raw_long <- raw %>%
  tidyr::pivot_longer(all_of(names(TRAITS)), names_to = "trait", values_to = "value") %>%
  dplyr::filter(!is.na(value))

# Same definition as the original standard_error(): sd / sqrt(n), across both experiments
geno_stats <- raw_long %>%
  dplyr::group_by(Genotype, trait) %>%
  dplyr::summarise(n = n(),
    mean = mean(value),
    sd = sd(value),
    se = sd(value) / sqrt(n()),
    var = var(value),
    .groups = "drop")

if (DISPERSION_MODE == "within_experiment") {
  within <- raw_long %>%
    dplyr::group_by(Genotype, trait, experiment) %>%
    dplyr::summarise(n_e = n(), var_e = if (n() > 1) var(value) else NA_real_, .groups = "drop") %>%
    dplyr::filter(!is.na(var_e)) %>%
    dplyr::group_by(Genotype, trait) %>%
    dplyr::summarise(var_w = sum((n_e - 1) * var_e) / sum(n_e - 1), .groups = "drop")
  geno_stats <- geno_stats %>%
    dplyr::left_join(within, by = c("Genotype", "trait")) %>%
    dplyr::mutate(var = var_w, sd = sqrt(var_w)) %>%
    dplyr::select(-var_w)
} else if (DISPERSION_MODE != "pooled") {
  stop("DISPERSION_MODE must be 'pooled' or 'within_experiment'")
}

geno_stats <- geno_stats %>% dplyr::mutate(cv = sd / mean)

# Wide table: FT_mean, FT_se, FT_var, FT_cv, leaves_mean, ...
geno_wide <- geno_stats %>%
  dplyr::select(Genotype, trait, n, mean, se, var, cv) %>%
  tidyr::pivot_wider(names_from = trait, values_from = c(n, mean, se, var, cv),
    names_glue = "{trait}_{.value}")

write.csv(geno_wide, file.path(OUT_DIR, "dispersion_traits_per_genotype.csv"), row.names = FALSE)

# 2. Genetic map ---------------------------------------------------------------
old <- new.env()
if (file.exists(QTL_RDATA)) {
  message("Loading filtered map from ", QTL_RDATA)
  load(QTL_RDATA, envir = old)
  mapthis <- old$mapthis
} else {
  message(QTL_RDATA, " not found: rebuilding the filtered map from ", MAP_CSV)
  mapthis <- read.cross("csv", "", MAP_CSV, estimate.map = FALSE,
    crosstype = "riself", genotypes = GENOTYPE_CODES)
  mapthis <- subset(mapthis, ind = (ntyped(mapthis) > 600))
  nt.bymar <- ntyped(mapthis, "mar")
  mapthis <- drop.markers(mapthis, names(nt.bymar[nt.bymar < 40]))
  dup <- findDupMarkers(mapthis, exact.only = TRUE, adjacent.only = TRUE)
  mapthis <- drop.markers(mapthis, unlist(dup))
  gt <- geno.table(mapthis)
  mapthis <- drop.markers(mapthis, rownames(gt[gt$P.value < 1e-10, ]))
  map <- est.map(mapthis, error.prob = 0.0001, map.function = "kosambi")
  mapthis <- replace.map(mapthis, map)
}

# 3. Attach new phenotypes to the cross ----------------------------------------

# Line IDs differ between files: raw phenotype files use "WT11", the cross uses
# "WxT_11.". Both are reduced to the line number ("11"). Anything not of the form
# WT<number> / WxT_<number>. (parents, other codes) gets NA and is excluded.
line_key <- function(x) {
  x <- trimws(as.character(x))
  pat <- "^W(x)?T_?([0-9]+)\\.?$"
  ok <- grepl(pat, x, ignore.case = TRUE)
  out <- rep(x = NA_character_, length(x))
  out[ok] <- as.character(as.integer(sub(pat, "\\2", x[ok], ignore.case = TRUE)))
  out
}

id_col <- names(mapthis$pheno)[1]
cross_id <- mapthis$pheno[[id_col]]
cross_key <- line_key(cross_id)
geno_wide$key <- line_key(geno_wide$Genotype)

if (any(duplicated(na.omit(geno_wide$key)))) stop("Duplicate line IDs in the raw phenotype data")
idx <- match(cross_key, geno_wide$key)
message(sum(!is.na(idx)), " of ", length(idx), " mapped RILs matched to raw phenotype data")
if (any(is.na(idx))) message("  Unmatched cross IDs: ", paste(cross_id[is.na(idx)], collapse = ", "))
unused <- setdiff(geno_wide$Genotype[!is.na(geno_wide$key)], geno_wide$Genotype[idx])
if (length(unused)) message("  Lines with phenotypes but not in the map: ", paste(unused, collapse = ", "))
if (sum(!is.na(idx)) < 20) stop("Too few RILs matched - check the ID format in column '", id_col, "'")

# Sanity check: the recomputed mean/SE should equal the values already in the
# trait table (this also confirms the ID matching and the SE definition).
for (col in c("FT_mean", "FT_se", "leaves_mean", "leaves_se", "weights_mean", "weights_se")) {
  if (col %in% names(mapthis$pheno)) {
    a <- as.numeric(mapthis$pheno[[col]]) ; b <- geno_wide[[col]][idx]
    ok <- !is.na(a) & !is.na(b)
    message(sprintf("  check %-13s vs existing table: max |diff| = %.3g, r = %.4f",
      col, max(abs(a[ok] - b[ok])), cor(a[ok], b[ok])))
  }
}

stat_cols <- as.vector(outer(names(TRAITS), c("mean", "se", "var", "cv"), paste, sep = "_"))
stat_cols <- stat_cols[order(match(sub("_.*", "", stat_cols), names(TRAITS)))]

cross <- mapthis
new_pheno <- data.frame(cross_id, geno_wide[idx, stat_cols], check.names = FALSE)
names(new_pheno)[1] <- id_col
cross$pheno <- new_pheno

# 4. QTL scan + permutation thresholds (as in 10_QTL_analysis.R) ---------------

set.seed(SEED)
sug <- calc.genoprob(cross, step = 0, map.function = "kosambi", error.prob = 0.0001)
pheno_idx <- 2:ncol(cross$pheno)

out_hk <- scanone(sug, pheno.col = pheno_idx, method = "hk")

message("Running ", N_PERM, " permutations (slow)...")
set.seed(SEED)
thresh_HK <- scanone(sug, pheno.col = pheno_idx, n.perm = N_PERM, method = "hk", verbose = FALSE)
threshold_5_HK <- summary(thresh_HK, alpha = 0.05)
threshold_tab <- summary(thresh_HK, alpha = ALPHA_TABLE)
threshold_plot <- summary(thresh_HK, alpha = ALPHA_PLOT)

write.csv(out_hk, file.path(OUT_DIR, "QTL_output_LODscores_dispersion.csv"))
write.csv(threshold_5_HK, file.path(OUT_DIR, "threshold_QTLs_dispersion.csv"))
save(cross, sug, out_hk, thresh_HK, threshold_5_HK, geno_wide,
  file = file.path(OUT_DIR, "QTL_dispersion.RData"))

# Reproducibility check against the published scan (SE traits are in both)
if (exists("out_hk", envir = old)) {
  for (col in intersect(c("FT_se", "leaves_se", "weights_se", "FT_mean"), colnames(old$out_hk))) {
    same_mk <- intersect(rownames(old$out_hk), rownames(out_hk))
    message(sprintf("  LOD %-9s vs published scan: max |diff| = %.3g", col,
      max(abs(old$out_hk[same_mk, col] - out_hk[same_mk, col]), na.rm = TRUE)))
  }
}

# 5. P-value table in the format of DEG_ws_tnz_with_pavlue_Thresh10.csv --------
# Rows: per-chromosome peak markers (summary format = "allpheno");
# cells: genome-wide permutation p-value where LOD > threshold, otherwise NA.

summ <- summary(out_hk, perms = thresh_HK, format = "allpheno", pvalues = TRUE)
n_tr <- length(pheno_idx)
lod_cols <- seq(from = 3, by = 2, length.out = n_tr)
pval_cols <- lod_cols + 1
trait_names <- colnames(out_hk)[- (1:2)]

lod <- as.matrix(summ[, lod_cols]) ; colnames(lod) <- trait_names
pval <- as.matrix(summ[, pval_cols]) ; colnames(pval) <- trait_names
sig <- sweep(lod, MARGIN = 2, threshold_tab[1, trait_names], ">")
pval_tab <- as.data.frame(ifelse(sig, pval, NA))

# Keep the CV and variance traits only; drop traits/markers without a QTL.
# (Filtering on non-NA rather than on colSums != 0, so a QTL with permutation
# p = 0 is not dropped.)
keep_traits <- grep("_(cv|var)$", trait_names, value = TRUE)
qtl_table <- pval_tab[, keep_traits, drop = FALSE]
qtl_table <- qtl_table[, colSums(!is.na(qtl_table)) > 0, drop = FALSE]
qtl_table <- qtl_table[rowSums(!is.na(qtl_table)) > 0,, drop = FALSE]

out_name <- sprintf("QTL_table_CV_variance_Thresh%02d.csv", round(100 * ALPHA_TABLE))
if (ncol(qtl_table) == 0 || nrow(qtl_table) == 0) {
  message("No CV or variance QTL above the ", 100 * ALPHA_TABLE, "% threshold")
  write.csv(data.frame(note = sprintf("No CV or variance QTL above the %d%% genome-wide threshold",
    round(100 * ALPHA_TABLE))),
    file.path(OUT_DIR, out_name), row.names = FALSE)
} else {
  write.csv(qtl_table, file.path(OUT_DIR, out_name))
}

# Long-format peak list (5%), all traits, with 1.5-LOD support intervals
peaks <- dplyr::bind_rows(lapply(trait_names, function(tr) {
  j <- match(tr, trait_names)
  s <- summary(out_hk, perms = thresh_HK, lodcolumn = j, alpha = 0.05, pvalues = TRUE)
  if (nrow(s) == 0) return(NULL)
  dplyr::bind_rows(lapply(seq_len(nrow(s)), function(k) {
    ci <- lodint(out_hk, chr = s$chr[k], lodcolumn = j, drop = 1.5)
    data.frame(trait = tr, peak_marker = rownames(s)[k], chr = s$chr[k], pos_cM = s$pos[k],
      # summary() returns chr, pos, then a (LOD, pval) pair for every trait
      LOD = s[k, 1 + 2 * j], perm_p = s[k, 2 + 2 * j],
      threshold_5pc = unname(threshold_5_HK[1, tr]),
      CI_left_cM = min(ci$pos), CI_right_cM = max(ci$pos))
  }))
}))
write.csv(if (is.null(peaks)) data.frame(note = "No QTL above the 5% threshold") else peaks,
  file.path(OUT_DIR, "QTL_significant_peaks_dispersion.csv"), row.names = FALSE)
if (!is.null(peaks)) print(peaks)

# 6. Manhattan-style plots -----------------------------------------------------
# Rows = mean | SE | variance | CV, columns = trait.

STAT_LABELS <- c(STAT_LABELS, "mean" = "Mean")

gap <- 10 # cM between chromosomes
chr_len <- tapply(out_hk$pos, out_hk$chr, max)
chr_off <- c(0, cumsum(chr_len + gap))[seq_along(chr_len)]
names(chr_off) <- names(chr_len)
chr_mid <- chr_off + chr_len / 2

plot_df <- data.frame(marker = rownames(out_hk), chr = out_hk$chr, pos = out_hk$pos,
  out_hk[, - (1:2)], check.names = FALSE) %>%
    dplyr::mutate(x = pos + chr_off[as.character(chr)],
      chr_parity = factor(as.integer(chr) %% 2)) %>%
        tidyr::pivot_longer(matches("_(mean|se|var|cv)$"), names_to = "col", values_to = "LOD") %>%
        dplyr::mutate(trait = factor(TRAIT_LABELS[sub("_.*", "", col)], levels = TRAIT_LABELS),
          stat = factor(STAT_LABELS[sub(".*_", "", col)], levels = STAT_LABELS))

thr_df <- data.frame(col = names(threshold_plot[1, ]), thr = as.numeric(threshold_plot[1, ])) %>%
  dplyr::filter(grepl("_(mean|se|var|cv)$", col)) %>%
  dplyr::mutate(trait = factor(TRAIT_LABELS[sub("_.*", "", col)], levels = TRAIT_LABELS),
    stat = factor(STAT_LABELS[sub(".*_", "", col)], levels = STAT_LABELS))

plot_df <- plot_df %>%
  dplyr::left_join(thr_df %>% dplyr::select(col, thr), by = "col") %>%
  dplyr::mutate(above = LOD > thr)

p <- ggplot(plot_df, aes(x = x, y = LOD)) +
  geom_point(aes(colour = chr_parity), size = 0.7) +
  geom_point(data = subset(plot_df, above), colour = "#C0392B", size = 1.1) +
  geom_hline(data = thr_df, aes(yintercept = thr), linetype = "dashed",
    colour = "grey20", linewidth = 0.4) +
      # print each panel's own permutation threshold in its top-left corner
      geom_text(data = thr_df, aes(x = -Inf, y = Inf, label = sprintf("threshold %.2f", thr)),
        hjust = -0.08, vjust = 1.3, size = 2.6, colour = "grey20", inherit.aes = FALSE) +
          facet_grid(stat ~ trait, scales = "free_y") +
          scale_colour_manual(values = c("0" = "grey35", "1" = "#6baed6"), guide = "none") +
          scale_x_continuous(breaks = chr_mid, labels = names(chr_mid), expand = c(0.01, 0)) +
          scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
          labs(x = "Chromosome", y = "LOD score") +
          theme_classic(base_size = 11) +
          theme(strip.background = element_blank(),
            strip.text = element_text(face = "bold", size = 10),
            axis.text = element_text(colour = "black"),
            panel.spacing = unit(0.8, "lines"))

ggsave(file.path(OUT_DIR, "Manhattan_mean_se_var_cv.svg"), p, width = 7.2, height = 8)
ggsave(file.path(OUT_DIR, "Manhattan_mean_se_var_cv.pdf"), p, width = 7.2, height = 8)
ggsave(file.path(OUT_DIR, "Manhattan_mean_se_var_cv.png"), p, width = 7.2, height = 8, dpi = 300)

message("Done. Outputs in ", normalizePath(OUT_DIR))

# 7. Mean-SD scaling: is CV the right normalisation? ---------------------------
# Fit log(sd_g) = b0 + b1 * log(mean_g) across mapped RILs (one point per line).
#   b1 ~ 0   : SD independent of the mean -> use SD / variance
#   b1 ~ 0.5 : variance proportional to the mean (Poisson-like) -> Fano factor var/mean
#   b1 ~ 1   : SD proportional to the mean -> CV
# The 95% CI of b1 is reported, along with which of these values it contains.
# Also saved: residual log-SD per line ("dispersion beyond what the mean
# predicts"), which makes no assumption about b1.

ll_df <- dplyr::bind_rows(lapply(names(TRAITS), function(tr) {
  data.frame(Genotype = cross$pheno[[id_col]], trait = tr,
    mean = cross$pheno[[paste0(tr, "_mean")]],
    sd = sqrt(cross$pheno[[paste0(tr, "_var")]]))
})) %>%
  dplyr::filter(!is.na(mean), !is.na(sd), mean > 0, sd > 0) %>%
  dplyr::mutate(log_mean = log(mean), log_sd = log(sd),
    trait_label = factor(TRAIT_LABELS[trait], levels = TRAIT_LABELS))

ll_fits <- lapply(split(ll_df, ll_df$trait), function(d) lm(log_sd ~ log_mean, data = d))

ll_stats <- dplyr::bind_rows(lapply(names(TRAITS), function(tr) {
  fit <- ll_fits[[tr]] ; d <- ll_df[ll_df$trait == tr, ]
  ci <- unname(confint(fit)["log_mean", ])
  b1 <- unname(coef(fit)["log_mean"])
  in_ci <- function(v) ci[1] <= v && v <= ci[2]
  supported <- c("SD/variance (b1 = 0)", "Fano factor (b1 = 0.5)", "CV (b1 = 1)")[
    c(in_ci(0), in_ci(0.5), in_ci(1))]
  data.frame(trait = tr, n = nrow(d),
    mean_range = sprintf("%.3g-%.3g", min(d$mean), max(d$mean)),
    fold_range_of_mean = max(d$mean) / min(d$mean),
    intercept_b0 = unname(coef(fit)[1]),
    slope_b1 = b1, slope_CI95_low = ci[1], slope_CI95_high = ci[2],
    p_slope_vs_0 = summary(fit)$coefficients["log_mean", 4],
    p_slope_vs_1 = 2 * pt(-abs((b1 - 1) / summary(fit)$coefficients["log_mean", 2]),
      df = fit$df.residual),
    R2 = summary(fit)$r.squared,
    models_within_CI = if (length(supported)) paste(supported, collapse = "; ") else "none")
}))
write.csv(ll_stats, file.path(OUT_DIR, "mean_sd_scaling_stats.csv"), row.names = FALSE)
print(ll_stats)

# Residual log-SD per line, for mapping if no simple scaling model fits
ll_df$resid_log_sd <- NA_real_
for (tr in names(ll_fits)) ll_df$resid_log_sd[ll_df$trait == tr] <- residuals(ll_fits[[tr]])
write.csv(ll_df %>%
  dplyr::select(Genotype, trait, mean, sd, resid_log_sd) %>%
  tidyr::pivot_wider(names_from = trait, values_from = c(mean, sd, resid_log_sd),
    names_glue = "{trait}_{.value}"),
  file.path(OUT_DIR, "residual_log_sd_per_genotype.csv"), row.names = FALSE)

# Plot: log-log scatter, fitted line with 95% band, and a dashed slope-1 (CV)
# reference line through the centroid of each trait
ref_df <- ll_df %>%
  dplyr::group_by(trait, trait_label) %>%
  dplyr::summarise(x0 = mean(log_mean), y0 = mean(log_sd),
    xmin = min(log_mean), xmax = max(log_mean), .groups = "drop") %>%
      dplyr::mutate(y_start = y0 + (xmin - x0), y_end = y0 + (xmax - x0))

lab_df <- ll_stats %>%
  dplyr::mutate(trait_label = factor(TRAIT_LABELS[trait], levels = TRAIT_LABELS),
    label = sprintf("slope = %.2f [%.2f, %.2f]\nR\u00b2 = %.2f",
      slope_b1, slope_CI95_low, slope_CI95_high, R2)) %>%
        dplyr::left_join(ref_df %>% dplyr::select(trait, xmin), by = "trait")

p_ll <- ggplot(ll_df, aes(x = log_mean, y = log_sd)) +
  geom_point(size = 1.6, colour = "grey35") +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
    colour = "black", linewidth = 0.8, fill = "grey80") +
      geom_segment(data = ref_df, aes(x = xmin, xend = xmax, y = y_start, yend = y_end),
        linetype = "dashed", colour = "#C0392B", linewidth = 0.6, inherit.aes = FALSE) +
          geom_text(data = lab_df, aes(x = xmin, y = Inf, label = label),
            hjust = 0, vjust = 1.2, size = 3, lineheight = 0.95,
            colour = "grey20", inherit.aes = FALSE) +
              facet_wrap(~trait_label, scales = "free") +
              scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) + # room for the label
              labs(x = "log(genotype mean)", y = "log(genotype SD)",
                caption = "Solid: least-squares fit with 95% CI. Dashed red: slope 1 (constant CV) through the centroid.") +
                  theme_classic(base_size = 11) +
                  theme(strip.background = element_blank(),
                    strip.text = element_text(face = "bold", size = 10),
                    axis.text = element_text(colour = "black"),
                    plot.caption = element_text(size = 8, colour = "grey30", hjust = 0),
                    plot.margin = margin(t = 5, r = 12, b = 5, l = 5))

ggsave(file.path(OUT_DIR, "mean_sd_scaling.svg"), p_ll, width = 7.2, height = 3)
ggsave(file.path(OUT_DIR, "mean_sd_scaling.pdf"), p_ll, width = 7.2, height = 3)
ggsave(file.path(OUT_DIR, "mean_sd_scaling.png"), p_ll, width = 7.2, height = 3, dpi = 300)

message("Done. Outputs in ", normalizePath(OUT_DIR))

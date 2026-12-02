# ==============================================================================
# 16_confirmation_floweringtime.R
# Confirmation experiment: bolting time and leaf count of the parents and
# selected lines; Kruskal-Wallis / Dunn tests and a KH29 x MAF2 interaction model.
# Inputs:
#   data/pheno/confirmation_floweringtime/FloweringTimeRep_{1,2}.csv
#   data/pheno/confirmation_floweringtime/LeafCountRep{1,2}.csv
# Outputs:
#   outputs/confirmation_floweringtime/dunn_test_all_pairs_{ft,lc}.csv
#   outputs/confirmation_floweringtime/bolting_days_long.csv, bolting_letters.csv, bolting_lm_coefficients.csv
#   plots/confirmation_*.png
# ==============================================================================

# Settings ---------------------------------------------------------------------

alpha_letters <- 0.05 # significance level for the compact letter display

# Load data --------------------------------------------------------------------

ft_1 <- read.csv("data/pheno/confirmation_floweringtime/FloweringTimeRep_1.csv")
ft_2 <- read.csv("data/pheno/confirmation_floweringtime/FloweringTimeRep_2.csv")
lc_1 <- read.csv("data/pheno/confirmation_floweringtime/LeafCountRep1.csv")
lc_2 <- read.csv("data/pheno/confirmation_floweringtime/LeafCountRep2.csv")

# Bolting time: boxplot --------------------------------------------------------

boxplot(ft_1)
boxplot(ft_2)

# made pretty
library(ggplot2)
library(dplyr)
library(tidyr)

# Pool both replicates into one long table (NAs from unequal column lengths dropped)
ft_long <- bind_rows(as.data.frame(ft_1), as.data.frame(ft_2)) |>
  pivot_longer(everything(), names_to = "genotype", values_to = "days") |>
  filter(!is.na(days))

# Order: parents at the ends, the four lines from the shared background in the middle
geno_levels <- c("Ws.2",
                 "W.W..61.6.11...61.6.13.",
                 "T.W..42.2.7...42.2.8.",
                 "W.T..61.6.10...61.6.12.",
                 "T.T..61.6.",
                 "Tnz.1")

# KH29 allele on top, MAF2 allele below (same order as geno_levels)
geno_labels <- expression(
  "Ws-2",
  atop(italic(KH29)^Ws, italic(MAF2)^Ws),
  atop(italic(KH29)^Tnz, italic(MAF2)^Ws),
  atop(italic(KH29)^Ws, italic(MAF2)^Tnz),
  atop(italic(KH29)^Tnz, italic(MAF2)^Tnz),
  "Tnz-1"
)

ft_long$genotype <- factor(ft_long$genotype, levels = geno_levels)

ggplot(ft_long, aes(x = genotype, y = days)) +
  geom_vline(xintercept = c(1.5, 5.5), linetype = "dotted", colour = "grey70") +
  geom_boxplot(fill = "grey90", colour = "grey30", width = 0.6,
               outlier.shape = NA) + # points are shown by the jitter instead
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
             colour = "grey20", alpha = 0.6, size = 1.5) +
  scale_x_discrete(labels = geno_labels) +
  labs(x = "genotype", y = "Days until bolting under LD") +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank())

# Bolting time: Kruskal-Wallis and Dunn's tests --------------------------------

# statistical tests:  first KW-test and Dunns'

library(dplyr)
library(tidyr)

short_names <- c("Ws.2" = "Ws-2",
                 "W.W..61.6.11...61.6.13." = "WW",
                 "T.W..42.2.7...42.2.8." = "TW",
                 "W.T..61.6.10...61.6.12." = "WT",
                 "T.T..61.6." = "TT",
                 "Tnz.1" = "Tnz-1")

ft_long <- bind_rows(
  mutate(as.data.frame(ft_1), rep = "1"),
  mutate(as.data.frame(ft_2), rep = "2")
) |>
  pivot_longer(-rep, names_to = "genotype", values_to = "days") |>
  filter(!is.na(days)) |>
  mutate(geno = factor(short_names[genotype], levels = short_names),
         rep = factor(rep))

library(rstatix) # or FSA::dunnTest()

kruskal.test(days ~ geno, data = ft_long)

dunn_all <- dunn_test(ft_long, days ~ geno, p.adjust.method = "holm")
dunn_all

# save results

data_dir <- "outputs/confirmation_floweringtime"

write.csv(dunn_all, file.path(data_dir, "dunn_test_all_pairs_ft.csv"), row.names = FALSE)

# Bolting time: boxplot with significance letters ------------------------------

library(ggplot2)
library(multcompView)

safe <- function(x) gsub("-", "", x)

p_vec <- setNames(dunn_all$p.adj,
                  paste(safe(dunn_all$group1), safe(dunn_all$group2), sep = "-"))
cld <- multcompLetters(p_vec, threshold = alpha_letters)$Letters

geno_order <- levels(ft_long$geno)
y_top <- max(ft_long$days) + 0.08 * diff(range(ft_long$days))

letters_df <- data.frame(
  geno = factor(geno_order, levels = geno_order),
  letter = cld[safe(geno_order)],
  y = y_top
)

p_box <- ggplot(ft_long, aes(x = geno, y = days)) +
  geom_vline(xintercept = c(1.5, 5.5), linetype = "dotted", colour = "grey70") +
  geom_boxplot(fill = "grey90", colour = "grey30", width = 0.6, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
             colour = "grey20", alpha = 0.6, size = 1.5) +
  geom_text(data = letters_df, aes(x = geno, y = y, label = letter),
            inherit.aes = FALSE, size = 4, colour = "grey10") +
  scale_x_discrete(labels = geno_labels) +
  labs(x = "genotype", y = "Days until bolting under LD") +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank())

p_box

ggsave(file.path("plots/confirmation_bolting_boxplot.png"), plot = p_box,
       width = 5, height = 3, units = "in", dpi = 1000)

# save the plotted data and letters for the source-data workbook
write.csv(ft_long, file.path(data_dir, "bolting_days_long.csv"), row.names = FALSE)
write.csv(letters_df[, c("geno", "letter")], file.path(data_dir, "bolting_letters.csv"), row.names = FALSE)

# Bolting time: KH29 x MAF2 interaction model ----------------------------------

# test explicitly if there is an interaction between alleles

nil <- ft_long |>
  filter(geno %in% c("WW", "TW", "WT", "TT")) |>
  mutate(KH29 = factor(substr(geno, start = 1, stop = 1), levels = c("W", "T")), # first letter = KH29
         MAF2 = factor(substr(geno, start = 2, stop = 2), levels = c("W", "T")))

# Main test: linear model on log(days), with replicate as a block
fit <- lm(log(days) ~ rep + KH29 * MAF2, data = nil)
anova(fit) # read the KH29:MAF2 row (it's the last term, so the sequential test is fine)
summary(fit) # KH29T:MAF2T estimate; exp() of it = ratio of ratios
par(mfrow = c(2, 2)) ; plot(fit) # check residuals

library(gridExtra)
library(grid)
library(gtable)

fmt_p <- function(p) ifelse(is.na(p), "",
                            ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                                   formatC(p, format = "f", digits = 3)))
q <- function(x) paste0('"', x, '"') # wrap as a plotmath string so the cell parses

cs <- coef(summary(fit))
ci <- confint(fit)
stopifnot(identical(rownames(cs),
                    c("(Intercept)", "rep2", "KH29T", "MAF2T", "KH29T:MAF2T")))

# Row labels (plotmath: italic locus names, superscript alleles)
term_lab <- c(
  'Baseline~"("*italic(KH29)^Ws~italic(MAF2)^Ws*", replicate 1)"',
  '"Replicate 2 vs 1"',
  'italic(KH29)^Tnz~"vs"~italic(KH29)^Ws~"(with"~italic(MAF2)^Ws*")"',
  'italic(MAF2)^Tnz~"vs"~italic(MAF2)^Ws~"(with"~italic(KH29)^Ws*")"',
  'italic(KH29)%*%italic(MAF2)~"interaction"'
)

est <- cs[, "Estimate"]
fold <- sprintf("%.2f (%.2f\u2013%.2f)", exp(est), exp(ci[, 1]), exp(ci[, 2]))
t_col <- formatC(cs[, "t value"], format = "f", digits = 2)
p_col <- fmt_p(cs[, "Pr(>|t|)"])
t_col[1] <- "" ; p_col[1] <- "" # intercept test (log(days) = 0) is meaningless

summary_tab <- data.frame(
  Term = term_lab,
  # `Estimate (log scale)` = q(formatC(est, format = "f", digits = 3)),
  # SE = q(formatC(cs[, "Std. Error"], format = "f", digits = 3)),
  `Coefficient (95% CI)` = q(fold),
  t = q(t_col),
  p = q(p_col),
  check.names = FALSE
)

tab_theme <- ttheme_minimal(
  core = list(fg_params = list(parse = TRUE, hjust = 0, x = 0.04, fontsize = 9),
              bg_params = list(fill = c(rep(x = NA, times = 4), "grey92"))), # shade the interaction row
  colhead = list(fg_params = list(fontface = "bold", hjust = 0, x = 0.04, fontsize = 9))
)

tab_grob <- tableGrob(summary_tab, rows = NULL, theme = tab_theme)

# Rules: top, below header, bottom
tab_grob <- gtable_add_grob(
  tab_grob,
  grobs = list(segmentsGrob(y0 = unit(1, "npc"), y1 = unit(1, "npc"), gp = gpar(lwd = 1)),
               segmentsGrob(y0 = unit(0, "npc"), y1 = unit(0, "npc"), gp = gpar(lwd = 0.5)),
               segmentsGrob(y0 = unit(0, "npc"), y1 = unit(0, "npc"), gp = gpar(lwd = 1))),
  t = c(1, 1, nrow(tab_grob)), l = 1, r = ncol(tab_grob)
)

grid.newpage()
grid.draw(tab_grob)

ggplot2::ggsave(file.path("plots/confirmation_bolting_lm_summary_table.png"),
                plot = tab_grob, width = 5.5, height = 1.9, units = "in")

# save the model coefficients (numbers, not plotmath) for the source-data workbook
write.csv(data.frame(
  term = rownames(cs),
  estimate_log_days = est,
  std_error = cs[, "Std. Error"],
  coefficient_exp = exp(est),
  ci95_low_exp = exp(ci[, 1]),
  ci95_high_exp = exp(ci[, 2]),
  t_value = cs[, "t value"],
  p_value = cs[, "Pr(>|t|)"]
), file.path(data_dir, "bolting_lm_coefficients.csv"), row.names = FALSE)

# Leaf count: boxplot ----------------------------------------------------------

# plot boxplot
boxplot(lc_1)
boxplot(lc_2)

# made pretty
library(ggplot2)
library(dplyr)
library(tidyr)

# Pool both replicates into one long table (NAs from unequal column lengths dropped)
lc_long <- bind_rows(as.data.frame(lc_1), as.data.frame(lc_2)) |>
  pivot_longer(everything(), names_to = "genotype", values_to = "days") |>
  filter(!is.na(days))

# Order: parents at the ends, the four lines from the shared background in the middle
geno_levels <- c("Ws.2",
                 "W.W..61.6.11...61.6.13.",
                 "T.W..42.2.7...42.2.8.",
                 "W.T..61.6.10...61.6.12.",
                 "T.T..61.6.",
                 "Tnz.1")

# KH29 allele on top, MAF2 allele below (same order as geno_levels)
geno_labels <- expression(
  "Ws-2",
  atop(italic(KH29)^Ws, italic(MAF2)^Ws),
  atop(italic(KH29)^Tnz, italic(MAF2)^Ws),
  atop(italic(KH29)^Ws, italic(MAF2)^Tnz),
  atop(italic(KH29)^Tnz, italic(MAF2)^Tnz),
  "Tnz-1"
)

lc_long$genotype <- factor(lc_long$genotype, levels = geno_levels)

ggplot(lc_long, aes(x = genotype, y = days)) +
  geom_vline(xintercept = c(1.5, 5.5), linetype = "dotted", colour = "grey70") +
  geom_boxplot(fill = "grey90", colour = "grey30", width = 0.6,
               outlier.shape = NA) + # points are shown by the jitter instead
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
             colour = "grey20", alpha = 0.6, size = 1.5) +
  scale_x_discrete(labels = geno_labels) +
  labs(x = "genotype", y = "Leaf count at bolting under LD") +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank())

# Leaf count: Kruskal-Wallis and Dunn's tests ----------------------------------

# statistical tests:  first KW-test and Dunns'

library(dplyr)
library(tidyr)

short_names <- c("Ws.2" = "Ws-2",
                 "W.W..61.6.11...61.6.13." = "WW",
                 "T.W..42.2.7...42.2.8." = "TW",
                 "W.T..61.6.10...61.6.12." = "WT",
                 "T.T..61.6." = "TT",
                 "Tnz.1" = "Tnz-1")

lc_long <- bind_rows(
  mutate(as.data.frame(lc_1), rep = "1"),
  mutate(as.data.frame(lc_2), rep = "2")
) |>
  pivot_longer(-rep, names_to = "genotype", values_to = "days") |>
  filter(!is.na(days)) |>
  mutate(geno = factor(short_names[genotype], levels = short_names),
         rep = factor(rep))

library(rstatix) # or FSA::dunnTest()

kruskal.test(days ~ geno, data = lc_long)

dunn_all <- dunn_test(lc_long, days ~ geno, p.adjust.method = "holm")
dunn_all

# save results

data_dir <- "outputs/confirmation_floweringtime"

write.csv(dunn_all, file.path(data_dir, "dunn_test_all_pairs_lc.csv"), row.names = FALSE)

# Leaf count: boxplot with significance letters --------------------------------

library(ggplot2)
library(multcompView)

safe <- function(x) gsub("-", "", x)

p_vec <- setNames(dunn_all$p.adj,
                  paste(safe(dunn_all$group1), safe(dunn_all$group2), sep = "-"))
cld <- multcompLetters(p_vec, threshold = alpha_letters)$Letters

geno_order <- levels(lc_long$geno)
y_top <- max(lc_long$days) + 0.08 * diff(range(lc_long$days))

letters_df <- data.frame(
  geno = factor(geno_order, levels = geno_order),
  letter = cld[safe(geno_order)],
  y = y_top
)

p_box <- ggplot(lc_long, aes(x = geno, y = days)) +
  geom_vline(xintercept = c(1.5, 5.5), linetype = "dotted", colour = "grey70") +
  geom_boxplot(fill = "grey90", colour = "grey30", width = 0.6, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
             colour = "grey20", alpha = 0.6, size = 1.5) +
  geom_text(data = letters_df, aes(x = geno, y = y, label = letter),
            inherit.aes = FALSE, size = 4, colour = "grey10") +
  scale_x_discrete(labels = geno_labels) +
  labs(x = "genotype", y = "Leaf count at bolting under LD") +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank())

p_box

ggsave(file.path("plots/confirmation_leafcount_boxplot.png"), plot = p_box,
       width = 5, height = 3, units = "in", dpi = 1000)

# Leaf count: KH29 x MAF2 interaction model ------------------------------------

# test explicitly if there is an interaction between alleles

nil <- lc_long |>
  filter(geno %in% c("WW", "TW", "WT", "TT")) |>
  mutate(KH29 = factor(substr(geno, start = 1, stop = 1), levels = c("W", "T")), # first letter = KH29
         MAF2 = factor(substr(geno, start = 2, stop = 2), levels = c("W", "T")))

# Main test: linear model on log(days), with replicate as a block
fit <- lm(log(days) ~ rep + KH29 * MAF2, data = nil)
anova(fit) # read the KH29:MAF2 row (it's the last term, so the sequential test is fine)
summary(fit) # KH29T:MAF2T estimate; exp() of it = ratio of ratios
par(mfrow = c(2, 2)) ; plot(fit) # check residuals
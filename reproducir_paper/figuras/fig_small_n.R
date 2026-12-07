## =============================================================================
## fig_small_n.R -- Supporting Information Figure S10: the three examples with
## n = 20, 50 and 100 graphs per group. (A) probability of declaring that the
## populations differ at one alternative per example (Example 1: K = 8, p1 = 0.45;
## Example 2: intra-frontal probability 0.62; Example 3: lambda_F = 1.35, 64
## electrodes); (B, C) identification at the effect of each example (Example 1:
## K = 8, p1 = 0.7; Example 2: 0.40; Example 3: 0.75), mean and 95% interval over
## 30 simulations. Data: ../figura_n_chico/{power_summary,ident_summary}.csv
## Usage: Rscript fig_small_n.R -> fig_small_n.pdf/.png
## =============================================================================
source("helpers.R")
EXL <- c(iso = "Example 1: isolated edges", block = "Example 2: block", dist = "Example 3: distance, 64 electrodes")
ps <- read.csv("../figura_n_chico/power_summary.csv"); ps <- ps[!ps$null & ps$test %in% PW_LEV, ]
ps$Test <- factor(ps$test, levels = PW_LEV, labels = PW_LAB); ps$Ex <- factor(EXL[ps$ex], levels = EXL)
pd <- position_dodge(width = 6)
gA <- ggplot(ps, aes(n, rate, colour = Test, linetype = Test, group = Test)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.3, position = pd, linetype = 1) +
  geom_line(linewidth = 0.45, position = pd) + geom_point(size = 0.9, position = pd) + facet_wrap(~ Ex, nrow = 1) +
  scale_colour_manual(values = setNames(PW_PAL, PW_LAB), name = NULL) + scale_linetype_manual(values = setNames(PW_LTY, PW_LAB), name = NULL) +
  scale_x_continuous(breaks = c(20, 50, 100)) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Graphs per group (n)", y = "Probability of declaring\nthat the populations differ") + base_theme +
  theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 3, byrow = TRUE), linetype = guide_legend(ncol = 3, byrow = TRUE))
is <- read.csv("../figura_n_chico/ident_summary.csv"); is <- is[is$method %in% ID_LEV & paste(is$ex, is$level) %in% c("iso 0.7", "block 0.4", "dist 0.75"), ]
is$Method <- factor(is$method, levels = ID_LEV, labels = ID_LAB); is$Ex <- factor(EXL[is$ex], levels = EXL)
pdi <- position_dodge(width = 8)
idp <- function(v, se, ylab) ggplot(is, aes(n, .data[[v]], colour = Method, group = Method)) +
  geom_errorbar(aes(ymin = pmax(.data[[v]] - 1.96 * .data[[se]], 0), ymax = pmin(.data[[v]] + 1.96 * .data[[se]], 1)), width = 0, linewidth = 0.3, position = pdi) +
  geom_line(linewidth = 0.45, position = pdi) + geom_point(size = 1, position = pdi) + facet_wrap(~ Ex, nrow = 1) +
  scale_colour_manual(values = setNames(ID_PAL, ID_LAB), name = NULL) + scale_x_continuous(breaks = c(20, 50, 100)) +
  labs(x = "Graphs per group (n)", y = ylab) + base_theme
gB <- idp("tpr", "tpr_se", "Proportion of altered\nedges detected (TPR)") + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) + theme(legend.position = "none")
gC <- idp("fdr", "fdr_se", "Proportion of declared\nedges that are false (FDR)") + theme(legend.position = "bottom")
g <- gA / gB / gC + plot_layout(heights = c(1, 1, 1)) + plot_annotation(tag_levels = list(c("(A)", "(B)", "(C)")))
save_fig(g, "fig_small_n", 174, 205)

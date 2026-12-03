## =============================================================================
## fig_isolated.R -- Figure for Example 1 (isolated altered connections):
## (A) power of the global tests as the probability p1 of the K altered edges of
##     group 2 grows from 0.20 (null) , 64 nodes, K = 2 and K = 8;
## (B, C) edge identification (TPR, FDR) for 32, 64 and 128 nodes, K = 1 ... p/2,
##     p1 = 0.5 and 0.7 (the earlier Figure 1, with Fisher + BH).
## Data: ../figura_potencia_global (A), ../figura_aisladas/figure_isolated_bh_n100_data.csv (B, C).
## Usage: Rscript fig_isolated.R -> fig_isolated.pdf/.png
## =============================================================================
source("helpers.R")
gA <- power_panel(c("isolated64_K2", "isolated64_K8"),
                  c(isolated64_K2 = "64 nodes, K = 2 altered edges", isolated64_K8 = "64 nodes, K = 8 altered edges"),
                  function(m, l) l, expression("Probability "*italic(p)[1]*" of the altered edges in group 2 (0.20 = null hypothesis)"))
s <- read.csv("../figura_aisladas/figure_isolated_bh_n100_data.csv")
lev <- c("BrainNetTest original", "BrainNetTest combined", "Fisher + BH (q = 0.05)", "NBS p<0.01")
s$Method <- factor(s$method, levels = lev, labels = ID_LAB)
s$Kf <- factor(s$K, levels = sort(unique(s$K)))
s$Net <- factor(sprintf("%d nodes", s$nodes), levels = sprintf("%d nodes", sort(unique(s$nodes))))
s$Prob <- factor(sprintf("italic(p)[1] == %.1f", s$P1))
dodge <- position_dodge(width = 0.82)
facets <- facet_grid(Prob ~ Net, scales = "free_x", space = "free_x", labeller = labeller(Prob = label_parsed, Net = label_value))
ci <- function(m, se) geom_errorbar(aes(ymin = ifelse({{se}} > 0, pmax({{m}} - 1.96 * {{se}}, 0), NA),
                                        ymax = ifelse({{se}} > 0, pmin({{m}} + 1.96 * {{se}}, 1), NA)),
                                    position = dodge, width = 0.25, linewidth = 0.2, na.rm = TRUE)
fill <- scale_fill_manual(values = setNames(ID_PAL, ID_LAB), name = NULL)
yax <- scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(mult = c(0, 0.03)))
gB <- ggplot(s, aes(Kf, tpr, fill = Method)) + geom_col(position = dodge, width = 0.8) + ci(tpr, tpr_se) +
  facets + fill + yax + labs(x = NULL, y = "Proportion of altered edges\ndetected (TPR)") + base_theme +
  theme(legend.position = "top", panel.spacing.x = unit(3, "mm"))
gC <- ggplot(s, aes(Kf, fdr, fill = Method)) + geom_col(position = dodge, width = 0.8) + ci(fdr, fdr_se) +
  facets + fill + yax + labs(x = expression("Number of altered edges ("*italic(K)*")"),
  y = "Proportion of declared edges\nthat are false (FDR)") + base_theme +
  theme(legend.position = "none", strip.text.x = element_blank(), panel.spacing.x = unit(3, "mm"))
g <- gA / gB / gC + plot_layout(heights = c(1.1, 1, 1)) + plot_annotation(tag_levels = list(c("(A)", "(B)", "(C)")))
save_fig(g, "fig_isolated", 174, 215)

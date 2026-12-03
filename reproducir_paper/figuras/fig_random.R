## =============================================================================
## fig_random.R -- Supporting Information figure: altered edges chosen at random
## (64 nodes, background probability 0.20, K altered edges with probability p1 in
## group 2, chosen uniformly among all 2016 edges, so that they may share nodes).
## (A) power of the global tests for K = 8 and 32, from the null (p1 = 0.20) to weak
##     effects; (B, C) identification (TPR, FDR) with p1 = 0.5 for K = 8, 32 and 128,
##     with the isolated design of Example 1 (same K, no shared nodes) as open symbols;
## (D) connected components formed by the altered edges: share of altered edges by
##     size (in edges) of their component.
## Data: ../figura_aristas_azar/{power_summary,summary,components}.csv,
##       ../figura_aisladas/figure_isolated_bh_n100_data.csv (Example 1, K = 32) and
##       ../figura_n_chico/ident_summary.csv (isolated design, K = 8, 100 simulations).
## Usage: Rscript fig_random.R -> fig_random.pdf/.png
## =============================================================================
source("helpers.R")
ps <- read.csv("../figura_aristas_azar/power_summary.csv")
gA <- power_panel(c("random64_K8", "random64_K32"),
                  c(random64_K8 = "64 nodes, K = 8 random altered edges", random64_K32 = "64 nodes, K = 32 random altered edges"),
                  function(m, l) l, expression("Probability "*italic(p)[1]*" of the altered edges in group 2 (0.20 = null hypothesis)"), ps = ps)
s <- read.csv("../figura_aristas_azar/summary.csv")
map <- c("BrainNetTest original" = ID_LAB[1], "BrainNetTest combined" = ID_LAB[2], "FDR" = ID_LAB[3], "NBS p<0.01" = ID_LAB[4])
s <- s[s$method %in% names(map), ]; s$Method <- factor(map[s$method], levels = ID_LAB); s$Kf <- factor(s$K)
iso <- read.csv("../figura_aisladas/figure_isolated_bh_n100_data.csv")
iso <- iso[iso$nodes == 64 & iso$P1 == 0.5 & iso$K %in% unique(s$K), ]
imap <- c("BrainNetTest original" = ID_LAB[1], "BrainNetTest combined" = ID_LAB[2], "Fisher + BH (q = 0.05)" = ID_LAB[3], "NBS p<0.01" = ID_LAB[4])
## version 8: for K = 8 the isolated design was rerun with 100 simulations, as the random one
## (../figura_n_chico, iso n = 100, p1 = 0.5); K = 32 keeps the 30 simulations of Example 1
i8 <- read.csv("../figura_n_chico/ident_summary.csv"); i8 <- i8[i8$ex == "iso" & i8$n == 100 & i8$level == 0.5, ]
i8 <- data.frame(nodes = 64, K = 8, P1 = 0.5, method = c("BrainNetTest original" = "BrainNetTest original", "BrainNetTest combined" = "BrainNetTest combined",
  FDR = "Fisher + BH (q = 0.05)", "NBS p<0.01" = "NBS p<0.01")[i8$method], n_sims = i8$n_sims, tpr = i8$tpr, tpr_se = i8$tpr_se, fdr = i8$fdr, fdr_se = i8$fdr_se)
i8 <- i8[!is.na(i8$method), ]; iso <- rbind(iso[iso$K != 8, ], i8[, names(iso)])
iso$Method <- factor(imap[iso$method], levels = ID_LAB); iso$Kf <- factor(iso$K, levels = levels(s$Kf))
dodge <- position_dodge(width = 0.82)
fill <- scale_fill_manual(values = setNames(ID_PAL, ID_LAB), name = NULL)
yax <- scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.03)))
bars <- function(v, se, ylab) ggplot(s, aes(Kf, .data[[v]], fill = Method)) + geom_col(position = dodge, width = 0.8) +
  geom_errorbar(aes(ymin = ifelse(.data[[se]] > 0, pmax(.data[[v]] - 1.96 * .data[[se]], 0), NA),
                    ymax = ifelse(.data[[se]] > 0, pmin(.data[[v]] + 1.96 * .data[[se]], 1), NA)),
                position = dodge, width = 0.25, linewidth = 0.2, na.rm = TRUE) +
  geom_point(data = iso, aes(Kf, .data[[v]], group = Method, shape = "Isolated edges (Example 1)"), position = dodge,
             size = 1.3, stroke = 0.45, colour = "black", fill = "white") +
  scale_shape_manual(values = c("Isolated edges (Example 1)" = 23), name = NULL) + fill + yax +
  labs(x = expression("Number of altered edges ("*italic(K)*")"), y = ylab) + base_theme
gB <- bars("tpr", "tpr_se", "Proportion of altered edges\ndetected (TPR)")
gC <- bars("fdr", "fdr_se", "Proportion of declared edges\nthat are false (FDR)")
cp <- read.csv("../figura_aristas_azar/components.csv")
cl <- c(share_1 = "1", share_2_3 = "2-3", share_4_10 = "4-10", share_gt10 = ">10")
cd <- do.call(rbind, lapply(names(cl), function(k) data.frame(K = factor(cp$K), cls = cl[[k]], share = cp[[k]])))
cd$cls <- factor(cd$cls, levels = rev(unname(cl)))
gD <- ggplot(cd, aes(K, share, fill = cls)) + geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = setNames(c("#d9d9d9", "#a6a6a6", "#6e6e6e", "#303030"), unname(cl)), name = "Component size\n(edges)",
                    breaks = unname(cl)) +
  scale_y_continuous(limits = c(0, 1.0001), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.03))) +
  labs(x = expression("Number of altered edges ("*italic(K)*")"), y = "Share of altered edges by size\nof their connected component") +
  base_theme + theme(legend.title = element_text(size = 6))
low <- (gB | gC | gD) + plot_layout(widths = c(1, 1, 0.7), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.key.size = unit(2.4, "mm"))
low <- low & guides(fill = guide_legend(ncol = 2, order = 1), shape = guide_legend(order = 2))
g <- gA / low + plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = list(c("(A)", "(B)", "(C)", "(D)")))
save_fig(g, "fig_random", 174, 165)

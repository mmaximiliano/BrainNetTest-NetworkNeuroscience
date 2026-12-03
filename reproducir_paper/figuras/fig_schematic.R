## =============================================================================
## fig_schematic.R -- Figure 1 of version 5: the BrainNetTest procedure illustrated
## on one simulated data set of Example 2 (block model, 64 nodes, intra-frontal
## probability 0.70 vs 0.40, 100 graphs per group, B = 1000; data of simulation 1
## of ../figura_bloques_v6/results_ident/blocks_0.40, master seed 123; no per-graph
## variation of the probabilities). Combined stopping criterion, alpha = 0.05.
## (A) central graphs of the two populations; (B) step 1, ranking of the edges by
## marginal (Fisher) p value; (C) steps 2-4, p value of the test after removing the
## first s ranked edges, and the stopping point; (D) the critical set.
## Output: fig_schematic.pdf/.png and fig_schematic_summary.txt
## =============================================================================
source("../figura_distancia_anat/methods.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
CS <- c(15, 10, 12, 12, 15); REG <- c("F", "C", "LT", "RT", "O"); P <- 64; N <- 100; B <- 1000
gen <- function(intra) generate_category_graphs(n_graphs = N, n_nodes = P, n_communities = 5,
  community_sizes = CS, base_intra_prob = intra, base_inter_prob = 0.05,
  intra_prob_variation = 0, inter_prob_variation = 0)
set.seed(123)                                   # simulation 1 of figura_bloques_v6
pops <- list(Control = gen(rep(0.70, 5)), Patient = gen(c(0.40, rep(0.70, 4))))
path <- run_bnt_both(pops, 0.05, B, seed = 124, variants = c("original", "combined"), path_alpha = 0.6)
reg <- rep(REG, CS); ut <- edge_index(P); truth <- reg[ut[, 1]] == "F" & reg[ut[, 2]] == "F"
pc <- path$combined; k <- k_from_path(pc, 0.05); idx <- path$idx
pv <- fisher_pvalues(pops)                      # in edge_index order
ord_p <- pv[idx]
## ---- data for the panels
M1 <- Reduce(`+`, pops$Control) / N; M2 <- Reduce(`+`, pops$Patient) / N
mat_df <- function(M, lab) { d <- expand.grid(i = 1:P, j = 1:P); d$v <- as.vector(M); d$pop <- lab; d }
dA <- rbind(mat_df(M1, "Population 1"), mat_df(M2, "Population 2"))
brk <- cumsum(CS)[-5] + 0.5; mid <- cumsum(CS) - CS / 2 + 0.5
th <- theme_void(base_size = 7, base_family = "Helvetica") +
  theme(plot.title = element_text(size = 7, face = "bold", hjust = 0, margin = margin(b = 3)),
        plot.tag = element_text(face = "bold", size = 8), strip.text = element_text(size = 6.5, margin = margin(b = 2)))
thc <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        axis.text = element_text(colour = "black", size = 6), plot.title = element_text(size = 7, face = "bold", margin = margin(b = 3)),
        plot.tag = element_text(face = "bold", size = 8), legend.text = element_text(size = 6),
        legend.key.size = unit(2.5, "mm"), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
matplot <- function(d, fill_lab, pal_hi) ggplot(d, aes(j, i, fill = v)) + geom_raster() +
  geom_vline(xintercept = brk, linewidth = 0.15, colour = "grey55") + geom_hline(yintercept = brk, linewidth = 0.15, colour = "grey55") +
  scale_y_reverse(expand = c(0, 0), breaks = mid, labels = REG) + scale_x_continuous(expand = c(0, 0), breaks = mid, labels = REG) +
  coord_fixed() + th + theme(axis.text = element_text(size = 5.5, colour = "black"), axis.text.y = element_text(hjust = 1, margin = margin(r = 1)))
gA <- matplot(dA, "", "") + facet_wrap(~ pop, ncol = 1) +
  scale_fill_gradient(low = "white", high = "black", limits = c(0, 1), name = "Edge\nfrequency", breaks = c(0, 0.5, 1)) +
  theme(legend.position = "right", legend.key.width = unit(1.6, "mm"), legend.key.height = unit(5, "mm"),
        legend.title = element_text(size = 6), legend.text = element_text(size = 5.5)) +
  labs(title = "Two populations of networks\n(central graphs)")
S <- 200
dB <- data.frame(r = 1:S, lp = -log10(ord_p[1:S]), Edge = ifelse(truth[idx[1:S]], "altered", "unaltered"))
gB <- ggplot(dB, aes(r, lp, colour = Edge)) + geom_point(size = 0.45) +
  scale_colour_manual(values = c(altered = "#7a1f6e", unaltered = "#9a9a9a"), name = NULL,
                      labels = c(altered = "altered (simulation truth)", unaltered = "unaltered")) +
  labs(title = "1. Rank the edges by\nmarginal p-value", x = "Rank", y = expression(-log[10]~"marginal p-value")) + thc +
  guides(colour = guide_legend(override.aes = list(size = 1.4), nrow = 2))
sv <- seq_along(pc) - 1
dC <- data.frame(s = sv, p = pmax(pc, 1 / (B + 1)), Edge = c(ifelse(truth[idx[sv[-1]]], "altered", "unaltered"), NA)[seq_along(sv)])
gC <- ggplot(dC, aes(s, p)) + annotate("rect", xmin = -Inf, xmax = k, ymin = 0, ymax = Inf, fill = "#7a1f6e", alpha = 0.07) +
  geom_hline(yintercept = 0.05, linetype = 2, linewidth = 0.3, colour = "grey40") +
  geom_step(linewidth = 0.4, colour = "#1f5fae") + geom_vline(xintercept = k, linewidth = 0.3, colour = "#7a1f6e") +
  annotate("text", x = k, y = 0.25, label = sprintf("stop: s* = %d", k), hjust = 1.05, size = 2.1, colour = "#7a1f6e") +
  annotate("text", x = 2, y = 0.065, label = "alpha == 0.05", parse = TRUE, hjust = 0, vjust = 0, size = 2.1, colour = "grey30") +
  scale_y_log10(breaks = c(0.001, 0.01, 0.05, 0.5), labels = c("0.001", "0.01", "0.05", "0.5")) +
  labs(title = "2-4. Remove the top s edges and\nre-test; stop once p > 0.05", x = "Edges removed (s)", y = "p-value of the combined test") + thc
D <- matrix(NA_real_, P, P); crit <- idx[1:k]
cs <- ifelse(truth[crit], 1, 0.45)
D[cbind(ut[crit, 1], ut[crit, 2])] <- cs; D[cbind(ut[crit, 2], ut[crit, 1])] <- cs
dD <- data.frame(expand.grid(i = 1:P, j = 1:P), v = as.vector(D))
fp <- rbind(data.frame(i = ut[crit[!truth[crit]], 1], j = ut[crit[!truth[crit]], 2]), data.frame(i = ut[crit[!truth[crit]], 2], j = ut[crit[!truth[crit]], 1]))
gD <- matplot(dD) + scale_fill_gradient(low = "#e9a03b", high = "#7a1f6e", limits = c(0.45, 1), na.value = "white", guide = "none") +
  geom_point(data = fp, aes(j, i), inherit.aes = FALSE, shape = 21, size = 2.2, stroke = 0.35, colour = "#e9a03b") +
  labs(title = if (all(truth[crit])) sprintf("Critical set: %d edges\n(all of them altered)", k) else sprintf("Critical set: %d edges\n(%d altered, %d unaltered)", k, sum(truth[crit]), sum(!truth[crit])))
arrow_p <- ggplot() + annotate("segment", x = 0, xend = 1, y = 0.5, yend = 0.5, linewidth = 0.4,
  arrow = arrow(length = unit(1.4, "mm"), type = "closed")) + xlim(0, 1) + ylim(0, 1) + theme_void()
g <- (gA + arrow_p + gB + arrow_p + gC + arrow_p + gD) +
  plot_layout(widths = c(1.05, 0.07, 1, 0.07, 1.05, 0.07, 1)) &
  theme(plot.margin = margin(2, 2, 2, 2))
g <- g + plot_annotation(tag_levels = list(c("(A)", "", "(B)", "", "(C)", "", "(D)")))
W <- 186 / 25.4; H <- 68 / 25.4
cairo_pdf("fig_schematic.pdf", width = W, height = H, family = "Helvetica"); print(g); invisible(dev.off())
ggsave("fig_schematic.png", g, width = W, height = H, dpi = 300, bg = "white")
sink("fig_schematic_summary.txt")
cat(sprintf("k = %d; altered in critical set = %d of %d; unaltered = %d; global p (s = 0) = %.4f; original k = %d\n",
  k, sum(truth[crit]), sum(truth), sum(!truth[crit]), pc[1], k_from_path(path$original, 0.05)))
sink(); cat(readLines("fig_schematic_summary.txt"), sep = "\n")

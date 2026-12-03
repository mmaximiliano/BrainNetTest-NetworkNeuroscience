## =============================================================================
## figure_isolated_bh.R -- isolated altered connections (Example 1 of the NETN version):
## altered edges with no node in common whose end nodes keep their background
## connections, 100 graphs per group, all methods on the same data (results/,
## run_isolated.R). Same figure as supp_mat_figure_isolated.R with one more method:
## edge-wise Fisher exact tests with Benjamini-Hochberg correction (q = 0.05).
##   (A) true positive rate, (B) false discovery rate (mean over simulations of the
##   false discovery proportion V/R, with V/R = 0 when no edge is declared).
## Methods: BrainNetTest original and combined criterion, Fisher + BH, NBS (p < 0.01).
## Usage: Rscript figure_isolated_bh.R  ->  figure_isolated_bh_n100.pdf/.png and _data.csv
## =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
N <- 100; NBS_LEVEL <- 0.01
rd <- function(dir) { fs <- list.files(dir, sprintf("^n%d_p[0-9]+_K[0-9]+_P[0-9.]+\\.csv$", N), full.names = TRUE)
  do.call(rbind, lapply(fs, read.csv)) }
d <- rbind(subset(rd("results"), method %in% c("BrainNetTest original", "BrainNetTest combined", "FDR")),
           subset(rd("results"), method == "NBS" & level == NBS_LEVEL))
## all K (here the end nodes keep their background connections)

## false discovery proportion of each simulation (0 when nothing is declared)
d$fdp <- with(d, ifelse(true_pos + false_pos > 0, false_pos / (true_pos + false_pos), 0))
summ <- function(x) { n <- nrow(x)
  data.frame(nodes = x$nodes[1], K = x$K[1], P1 = x$P1[1], method = x$method[1], n_sims = n,
             tpr = mean(x$tpr), tpr_se = sd(x$tpr) / sqrt(n),
             fdr = mean(x$fdp), fdr_se = sd(x$fdp) / sqrt(n)) }
s <- do.call(rbind, lapply(split(d, list(d$nodes, d$K, d$P1, d$method), drop = TRUE), summ))

lev <- c("BrainNetTest original", "BrainNetTest combined", "FDR", "NBS")
lab <- c("BrainNetTest, original", "BrainNetTest, combined", "Fisher + BH (q = 0.05)", "NBS (p < 0.01)")
pal <- c("#9ec5ee", "#1f5fae", "#3f9b5a", "#e0712c")
s$Method <- factor(s$method, levels = lev)
s$method[s$method == "FDR"] <- "Fisher + BH (q = 0.05)"; s$method[s$method == "NBS"] <- "NBS p<0.01"
s$Kf  <- factor(s$K, levels = sort(unique(s$K)))
s$Net <- factor(sprintf("%d nodes", s$nodes), levels = sprintf("%d nodes", sort(unique(s$nodes))))
s$Prob <- factor(sprintf("italic(p)[1] == %.1f", s$P1))
write.csv(s[order(s$nodes, s$P1, s$K, s$Method), c("nodes", "K", "P1", "method", "n_sims", "tpr", "tpr_se", "fdr", "fdr_se")],
          "figure_isolated_bh_n100_data.csv", row.names = FALSE)

dodge <- position_dodge(width = 0.82)
base <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        axis.text = element_text(colour = "black", size = 6), axis.title = element_text(size = 7),
        strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 8),
        legend.text = element_text(size = 6.5), legend.key.size = unit(2.5, "mm"),
        panel.spacing.x = unit(3, "mm"), panel.spacing.y = unit(2.5, "mm"))
fill <- scale_fill_manual(values = pal, labels = lab, name = NULL)
yax  <- scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(mult = c(0, 0.03)))
facets <- facet_grid(Prob ~ Net, scales = "free_x", space = "free_x",
                     labeller = labeller(Prob = label_parsed, Net = label_value))

## bars with 95% confidence intervals (omitted when there is no variation)
ci <- function(m, se) geom_errorbar(aes(ymin = ifelse({{se}} > 0, pmax({{m}} - 1.96 * {{se}}, 0), NA),
                                        ymax = ifelse({{se}} > 0, pmin({{m}} + 1.96 * {{se}}, 1), NA)),
                                    position = dodge, width = 0.25, linewidth = 0.2, na.rm = TRUE)
gA <- ggplot(s, aes(Kf, tpr, fill = Method)) +
  geom_col(position = dodge, width = 0.8) + ci(tpr, tpr_se) +
  facets + fill + yax + labs(x = NULL, y = "Proportion of altered edges\ndetected (TPR)") + base
gB <- ggplot(s, aes(Kf, fdr, fill = Method)) +
  geom_col(position = dodge, width = 0.8) + ci(fdr, fdr_se) +
  facets + fill +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(mult = c(0, 0.03))) +
  labs(x = expression("Number of altered edges ("*italic(K)*")"), y = "Proportion of declared edges\nthat are false (FDR)") + base +
  theme(strip.text.x = element_blank())

g <- (gA / gB) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = list(c("(A)", "(B)"))) &
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0)) & guides(fill = guide_legend(nrow = 1))

W <- 174 / 25.4; H <- 125 / 25.4; out <- "figure_isolated_bh_n100"
pdf(paste0(out, ".pdf"), width = W, height = H, family = "Helvetica", useDingbats = FALSE); print(g); invisible(dev.off())
ggsave(paste0(out, ".png"), g, width = W, height = H, dpi = 300, bg = "white")
cat("written", out, "\n")

## =============================================================================
## helpers.R -- common style and the power panel of the figures of version 3.
## Power data: ../figura_potencia_global/power_summary.csv (isolated) and, for the
## block model without per-graph variation, ../figura_bloques_v6/power_summary.csv.
## =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
base_theme <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        axis.text = element_text(colour = "black", size = 6), axis.title = element_text(size = 7),
        strip.background = element_blank(), strip.text = element_text(size = 6.5, face = "bold"),
        plot.tag = element_text(face = "bold", size = 8), legend.text = element_text(size = 6.5),
        legend.key.size = unit(2.5, "mm"), legend.key.width = unit(5, "mm"))
## identification methods (same colours as the earlier figures)
ID_LEV <- c("BrainNetTest original", "BrainNetTest combined", "FDR", "NBS p<0.01")
ID_LAB <- c("BrainNetTest, original", "BrainNetTest, combined", "Fisher + BH (q = 0.05)", "NBS (p < 0.01)")
ID_PAL <- c("#9ec5ee", "#1f5fae", "#3f9b5a", "#e0712c")
## global tests
PW_LEV <- c("BrainNetTest, T (original)", "BrainNetTest, combined", "minP (U alone)",
            "Fisher + BH, calibrated q", "Fisher + BH, q = 0.05", "NBS p<0.01", "NBS p<0.05")
PW_LAB <- c("BrainNetTest, original (T)", "BrainNetTest, combined", "minP (most significant edge)",
            "Fisher + BH, q calibrated to at most 5% under H0", "Fisher + BH, q = 0.05",
            "NBS (p < 0.01)", "NBS (p < 0.05)")
PW_PAL <- c("#9ec5ee", "#1f5fae", "#8c6bb1", "#3f9b5a", "#3f9b5a", "#e0712c", "#e0712c")
PW_LTY <- c("solid", "solid", "solid", "solid", "dotted", "solid", "dashed")
read_power <- function() { a <- read.csv("../figura_potencia_global/power_summary.csv"); b <- read.csv("../figura_bloques_v6/power_summary.csv")
  rbind(a[a$model != "blocks", ], b[, names(a)]) }
power_panel <- function(models, facet_labels, xfun, xlab, ps = read_power()) {
  d <- subset(ps, model %in% models & test %in% PW_LEV)
  d$Test <- factor(d$test, levels = PW_LEV, labels = PW_LAB)
  d$Facet <- factor(facet_labels[d$model], levels = unname(facet_labels))
  d$x <- mapply(xfun, d$model, d$level)
  pd <- position_dodge(width = 0.006 * diff(range(d$x)) / 0.08)
  ggplot(d, aes(x, rate, colour = Test, linetype = Test, group = Test)) +
    geom_hline(yintercept = 0.05, colour = "grey60", linetype = 2, linewidth = 0.3) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.3, position = pd, linetype = 1) +
    geom_line(linewidth = 0.45, position = pd) + geom_point(size = 0.9, position = pd) +
    facet_wrap(~ Facet, scales = "free_x", nrow = 1) +
    scale_colour_manual(values = setNames(PW_PAL, PW_LAB), name = NULL) +
    scale_linetype_manual(values = setNames(PW_LTY, PW_LAB), name = NULL) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    labs(x = xlab, y = "Probability of declaring\nthat the populations differ") + base_theme +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0)) +
    guides(colour = guide_legend(ncol = 3, byrow = TRUE), linetype = guide_legend(ncol = 3, byrow = TRUE))
}
## per-simulation strips (TPR or FDR) for the block and distance examples
strip_panel <- function(metrics_file, var, ylab, lim, brk) {
  m <- read.csv(metrics_file); d <- subset(m, method %in% ID_LEV)
  d$Method <- factor(d$method, levels = ID_LEV,
                     labels = c("BrainNetTest\noriginal", "BrainNetTest\ncombined", "Fisher\n+ BH", "NBS\np < 0.01"))
  means <- aggregate(d[[var]], list(Method = d$Method), mean); names(means)[2] <- "v"
  ggplot(d, aes(Method, .data[[var]], colour = Method)) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.8, alpha = 0.85) +
    geom_errorbar(data = means, aes(Method, ymin = v, ymax = v), width = 0.45, linewidth = 0.5,
                  colour = "black", inherit.aes = FALSE) +
    scale_colour_manual(values = setNames(ID_PAL, levels(d$Method)), guide = "none") +
    scale_y_continuous(limits = lim, breaks = brk, expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = ylab) + base_theme
}
save_fig <- function(g, out, W, H) {
  pdf(paste0(out, ".pdf"), width = W / 25.4, height = H / 25.4, family = "Helvetica", useDingbats = FALSE); print(g); invisible(dev.off())
  ggsave(paste0(out, ".png"), g, width = W / 25.4, height = H / 25.4, dpi = 300, bg = "white"); cat("written", out, "\n") }

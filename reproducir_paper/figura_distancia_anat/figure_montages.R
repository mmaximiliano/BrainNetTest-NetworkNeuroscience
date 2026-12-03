## =============================================================================
## figure_montages.R -- the three montages of the distance model in the anatomical
## frame, seen from above (nose up): 128-electrode cap, and the BioSemi 64 and 32
## electrodes chosen from it, coloured by region.  -> figure_montages.pdf/.png
## =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) }); source("common.R")
fill <- c(Frontal = "#F3E3A1", Central = "#DCDCDC", `Left Temporal` = "#BFE0C2", `Right Temporal` = "#A9D9D2", Occipital = "#E6CFAE")
proj <- function(X) { r <- acos(pmax(pmin(X[, 3], 1), -1)) / (pi / 2); th <- atan2(X[, 2], X[, 1]); cbind(r * cos(th), r * sin(th)) }
circ <- data.frame(t = seq(0, 2 * pi, length.out = 200)); circ$x <- cos(circ$t); circ$y <- sin(circ$t)
nose <- data.frame(x = c(-0.12, 0, 0.12), y = c(0.99, 1.13, 0.99))
all <- load_montage(128); pa <- proj(all$coords)
panel <- function(n) { M <- load_montage(n); pp <- proj(M$coords)
  d <- data.frame(x = pp[, 1], y = pp[, 2], Region = factor(M$regions, levels = names(fill)))
  ggplot() + geom_path(data = circ, aes(x, y), linewidth = 0.3) + geom_path(data = nose, aes(x, y), linewidth = 0.3) +
    { if (n < 128) geom_point(data = data.frame(x = pa[, 1], y = pa[, 2]), aes(x, y), size = 0.4, colour = "grey70") } +
    geom_point(data = d, aes(x, y, fill = Region), shape = 21, size = if (n == 128) 1.3 else 2.2, stroke = 0.25) +
    scale_fill_manual(values = fill, name = NULL, drop = FALSE) + guides(fill = guide_legend(override.aes = list(size = 2.2))) + coord_equal(xlim = c(-1.35, 1.35), ylim = c(-1.35, 1.2)) +
    ggtitle(sprintf("%d electrodes", n)) + theme_void(base_size = 7, base_family = "Helvetica") +
    theme(plot.title = element_text(hjust = 0.5, size = 7, face = "bold")) }
g <- (panel(128) | panel(64) | panel(32)) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave("figure_montages.png", g, width = 174 / 25.4, height = 75 / 25.4, dpi = 300, bg = "white")
pdf("figure_montages.pdf", width = 174 / 25.4, height = 75 / 25.4, family = "Helvetica", useDingbats = FALSE); print(g); invisible(dev.off()); cat("written figure_montages\n")

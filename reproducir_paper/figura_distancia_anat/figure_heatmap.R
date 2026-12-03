## =============================================================================
## figure_heatmap.R -- detection frequency of every edge over the 30 simulations of
## the distance model (anatomical frame) at lambda_F = 0.75, BrainNetTest with the
## combined criterion (alpha = 0.05); electrodes ordered by region.
## Usage: Rscript figure_heatmap.R 64 -> figure_heatmap_m64.pdf/.png
## =============================================================================
suppressPackageStartupMessages(library(ggplot2))
n <- as.integer(commandArgs(TRUE)[1]); dir <- sprintf("results_ident/m%d_0.75", n)
meta <- readRDS(file.path(dir, "meta.rds")); det <- readRDS(file.path(dir, "detections.rds"))
METHOD <- Sys.getenv("METHOD", "BrainNetTest combined"); freq <- rowMeans(det[[METHOD]])
REGION_ORDER <- c("Frontal", "Central", "Left Temporal", "Right Temporal", "Occipital"); REGION_SHORT <- c("F", "C", "LT", "RT", "O")
HEAT_COLS <- c("#FFFFFF", "#FDE0DD", "#FA9FB5", "#F768A1", "#AE017E", "#49006A")
p <- length(meta$regions); ord <- order(factor(meta$regions, levels = REGION_ORDER)); rank <- integer(p); rank[ord] <- seq_len(p)
M <- matrix(NA_real_, p, p); M[meta$ut] <- freq; M[meta$ut[, 2:1]] <- freq
hd <- data.frame(x = rep(rank, times = p), y = rep(rank, each = p), freq = as.vector(M))
size <- as.vector(table(factor(meta$regions, levels = REGION_ORDER))); end <- cumsum(size); mid <- end - size / 2 + 0.5
g <- ggplot(hd, aes(x, y, fill = freq)) + geom_raster() +
  geom_vline(xintercept = end[-5] + 0.5, linewidth = 0.2, colour = "grey35", linetype = "22") +
  geom_hline(yintercept = end[-5] + 0.5, linewidth = 0.2, colour = "grey35", linetype = "22") +
  annotate("rect", xmin = 0.5, xmax = p + 0.5, ymin = 0.5, ymax = p + 0.5, fill = NA, colour = "black", linewidth = 0.3) +
  scale_x_continuous(breaks = mid, labels = REGION_SHORT, expand = c(0, 0)) +
  scale_y_reverse(breaks = mid, labels = REGION_SHORT, expand = c(0, 0)) +
  scale_fill_gradientn(colours = HEAT_COLS, limits = c(0, 1), breaks = c(0, 0.5, 1), na.value = "white", name = "Detection\nproportion") +
  coord_fixed() + labs(x = NULL, y = NULL) + theme_minimal(base_size = 7, base_family = "Helvetica") +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = "black", size = 7), axis.ticks = element_blank(),
        legend.key.width = unit(2.5, "mm"), legend.key.height = unit(8, "mm"))
## summary for the text: frontal edges by distance, non-frontal edges
tr <- meta$truth; dist <- meta$distance
cat(sprintf("frontal edges: mean detection %.3f; nearby (d < 0.3, n = %d) %.3f; far (d > 1, n = %d) %.3f; min %.3f\n",
    mean(freq[tr]), sum(tr & dist < 0.3), mean(freq[tr & dist < 0.3]), sum(tr & dist > 1), mean(freq[tr & dist > 1]), min(freq[tr])))
cat(sprintf("non-frontal edges: mean %.4f, max %.3f\n", mean(freq[!tr]), max(freq[!tr])))
W <- 100 / 25.4; H <- 84 / 25.4; out <- sprintf("figure_heatmap_m%d", n)
pdf(paste0(out, ".pdf"), width = W, height = H, family = "Helvetica", useDingbats = FALSE); print(g); invisible(dev.off())
ggsave(paste0(out, ".png"), g, width = W, height = H, dpi = 300, bg = "white"); cat("written", out, "\n")

## =============================================================================
## figure3_blocks_heatmap.R -- analogue of the block-model heatmap of the paper
## (figures/example1_panel_a_cabeza.png) with a new colour scale, for BrainNetTest
## with the combined test: detection frequency of every edge over the 30 simulations.
## The schematic head (legend for the region labels, one dot per node, no data) is
## the one of replication/example1_detection_heatmap.R, with one pastel colour per region.
## Version 6: block model without per-graph variation (../figura_bloques_v6).
## Usage: Rscript figure3_blocks_heatmap.R  ->  figure3_blocks_heatmap.pdf/.png
## =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
RES_DIR <- Sys.getenv("RES_DIR", "../figura_bloques_v6/results_ident/blocks_0.40")
METHOD  <- Sys.getenv("METHOD", "BrainNetTest combined")
meta <- readRDS(file.path(RES_DIR, "meta.rds"))
det  <- readRDS(file.path(RES_DIR, "detections.rds"))

SIZES <- meta$community_sizes; LABELS <- c("F", "C", "LT", "RT", "O")
P <- sum(SIZES); ends <- cumsum(SIZES); mids <- ends - SIZES / 2 + 0.5
## sequential palette shared with figura_distancia (white = never, dark purple = always),
## chosen to differ from the method colours (blue: BrainNetTest, orange: NBS)
HEAT_COLS <- c("#FFFFFF", "#FDE0DD", "#FA9FB5", "#F768A1", "#AE017E", "#49006A")

## ---- heatmap ------------------------------------------------------------------
freq <- rowMeans(det[[METHOD]])
M <- matrix(NA_real_, P, P); M[meta$ut] <- freq; M[meta$ut[, 2:1]] <- freq
hd <- data.frame(x = rep(seq_len(P), times = P), y = rep(seq_len(P), each = P), freq = as.vector(M))
heat <- ggplot(hd, aes(x, y, fill = freq)) + geom_raster() +
  geom_vline(xintercept = ends[-5] + 0.5, linewidth = 0.2, colour = "grey35", linetype = "22") +
  geom_hline(yintercept = ends[-5] + 0.5, linewidth = 0.2, colour = "grey35", linetype = "22") +
  annotate("rect", xmin = 0.5, xmax = P + 0.5, ymin = 0.5, ymax = P + 0.5, fill = NA,
           colour = "black", linewidth = 0.3) +
  scale_x_continuous(breaks = mids, labels = LABELS, expand = c(0, 0)) +
  scale_y_reverse(breaks = mids, labels = LABELS, expand = c(0, 0)) +
  scale_fill_gradientn(colours = HEAT_COLS, limits = c(0, 1), breaks = c(0, 0.5, 1),
                       na.value = "white", name = "Detection\nproportion") +
  coord_fixed() + labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = "Helvetica") +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = "black", size = 8),
        axis.ticks = element_blank(), legend.title = element_text(size = 7.5),
        legend.text = element_text(size = 7), legend.key.width = unit(2.5, "mm"),
        legend.key.height = unit(7, "mm"), plot.margin = margin(4, 4, 6, 4))

## ---- head legend (geometry of replication/example1_detection_heatmap.R) ----------
HEAD_A <- 1.00; HEAD_B <- 1.25; Y_FRONTAL <- 0.40; Y_OCCIP <- -0.45; X_CENTRAL <- 0.42
LAYOUT_SEED <- 20260908
ellipse_x <- function(y) HEAD_A * sqrt(pmax(0, 1 - (y / HEAD_B)^2))
band_polygon <- function(ylo, yhi, xmin = -Inf, xmax = Inf, n = 100) {
  ys <- seq(ylo, yhi, length.out = n)
  xr <- pmin(pmax(ellipse_x(ys), xmin), xmax); xl <- pmax(pmin(-ellipse_x(ys), xmax), xmin)
  data.frame(x = c(xr, rev(xl)), y = c(ys, rev(ys)))
}
region_dots <- function(n, ylo, yhi, xmin = -Inf, xmax = Inf) {
  out_x <- numeric(0); out_y <- numeric(0)
  repeat {
    xs <- runif(400, max(-HEAD_A, xmin), min(HEAD_A, xmax)); ys <- runif(400, ylo, yhi)
    ok <- (xs / HEAD_A)^2 + (ys / HEAD_B)^2 < 0.86
    out_x <- c(out_x, xs[ok]); out_y <- c(out_y, ys[ok]); if (length(out_x) >= n) break
  }
  data.frame(x = out_x[seq_len(n)], y = out_y[seq_len(n)])
}
bands <- rbind(
  cbind(band_polygon(Y_FRONTAL, HEAD_B), r = "F"),
  cbind(band_polygon(-HEAD_B, Y_OCCIP), r = "O"),
  cbind(band_polygon(Y_OCCIP, Y_FRONTAL, xmax = -X_CENTRAL), r = "LT"),
  cbind(band_polygon(Y_OCCIP, Y_FRONTAL, xmin = X_CENTRAL), r = "RT"),
  data.frame(x = c(-X_CENTRAL, X_CENTRAL, X_CENTRAL, -X_CENTRAL),
             y = c(Y_OCCIP, Y_OCCIP, Y_FRONTAL, Y_FRONTAL), r = "C"))
## one pastel colour per region, avoiding blue (BrainNetTest), orange (NBS) and the purple heatmap scale
FILL <- c(F = "#F3E3A1", C = "#DCDCDC", LT = "#BFE0C2", RT = "#A9D9D2", O = "#E6CFAE")
set.seed(LAYOUT_SEED)
dots <- rbind(
  region_dots(SIZES[1], Y_FRONTAL + 0.04, HEAD_B - 0.06),
  region_dots(SIZES[2], Y_OCCIP + 0.06, Y_FRONTAL - 0.06, -X_CENTRAL + 0.05, X_CENTRAL - 0.05),
  region_dots(SIZES[3], Y_OCCIP + 0.06, Y_FRONTAL - 0.06, -HEAD_A, -X_CENTRAL - 0.04),
  region_dots(SIZES[4], Y_OCCIP + 0.06, Y_FRONTAL - 0.06, X_CENTRAL + 0.04, HEAD_A),
  region_dots(SIZES[5], -HEAD_B + 0.08, Y_OCCIP - 0.04))
ear <- seq(-pi / 2, pi / 2, length.out = 60); ang <- seq(0, 2 * pi, length.out = 400)
extras <- rbind(
  data.frame(x = HEAD_A + 0.10 * cos(ear), y = 0.10 + 0.30 * sin(ear), g = "re"),
  data.frame(x = -HEAD_A - 0.10 * cos(ear), y = 0.10 + 0.30 * sin(ear), g = "le"),
  data.frame(x = c(-0.17, 0, 0.17), y = c(HEAD_B - 0.06, HEAD_B + 0.20, HEAD_B - 0.06), g = "no"))
labs_df <- data.frame(x = c(0, 0, -0.72, 0.72, 0), y = c(0.82, 0, 0, 0, -0.85), l = c("F", "C", "LT", "RT", "O"))
head <- ggplot() +
  geom_polygon(data = extras, aes(x, y, group = g), fill = "#EFE8D8", colour = "grey45", linewidth = 0.25) +
  geom_polygon(data = bands, aes(x, y, group = r, fill = r), colour = "grey60", linewidth = 0.25) +
  geom_path(data = data.frame(x = HEAD_A * cos(ang), y = HEAD_B * sin(ang)), aes(x, y),
            colour = "grey30", linewidth = 0.5) +
  geom_point(data = dots, aes(x, y), colour = "grey30", size = 0.35) +
  geom_text(data = labs_df, aes(x, y, label = l), size = 2.4, fontface = "bold", family = "Helvetica") +
  scale_fill_manual(values = FILL, guide = "none") +
  coord_fixed(xlim = c(-1.3, 1.3), ylim = c(-1.35, 1.5)) + theme_void()

## heatmap on the left; head legend top right; colour bar below it (as in the paper)
g <- heat + head + guide_area() +
  plot_layout(design = "AB\nAC", widths = c(4, 1.25), heights = c(1, 1.1), guides = "collect")
W <- 120 / 25.4; H <- 90 / 25.4; out <- "figure3_blocks_heatmap"
pdf(paste0(out, ".pdf"), width = W, height = H, family = "Helvetica", useDingbats = FALSE); print(g); invisible(dev.off())
ggsave(paste0(out, ".png"), g, width = W, height = H, dpi = 300, bg = "white")
cat("written", out, "\n")

# Rebuild Figure 7 and Table 2 from the archived group-level fits.
# Run from analisis_ABIDE: Rscript render_cached.R
suppressPackageStartupMessages(library(igraph))
networks <- c(pos = "Largest", neg = "Smallest")
fits <- lapply(names(networks), function(n) readRDS(sprintf("results/abide_%s.rds", n)))
names(fits) <- names(networks)
regions <- fits$pos$regions
stopifnot(length(regions) == 116L, identical(regions, fits$neg$regions))
source("aal_layout.R")
upper <- which(upper.tri(matrix(FALSE, length(regions), length(regions))), arr.ind = TRUE)
dir.create("figures", showWarnings = FALSE)
pdf("figures/real_data.pdf", width = 12, height = 6)
par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
top <- list()
for (network in names(networks)) {
  fit <- fits[[network]]
  selected <- fit$bnt$combined$critical
  connections <- data.frame(from = regions[upper[selected, 1]], to = regions[upper[selected, 2]])
  graph <- graph_from_data_frame(connections, directed = FALSE, vertices = regions)
  plot_head_degree(graph, coords2d, fit$fisher_p[selected])
  panel <- if (network == "pos") "A" else "B"
  title(sprintf("(%s) %s correlations: %d critical edges", panel, networks[[network]], ecount(graph)))

  counts <- sort(table(factor(c(connections$from, connections$to), levels = regions)), decreasing = TRUE)
  counts <- counts[counts >= 8L]
  top[[network]] <- data.frame(region = names(counts), critical_edges = as.integer(counts))
}
invisible(dev.off())
stopifnot(nrow(top$pos) == nrow(top$neg))
table2 <- data.frame(largest_region = top$pos$region, largest_critical_edges = top$pos$critical_edges,
                     smallest_region = top$neg$region, smallest_critical_edges = top$neg$critical_edges)
write.csv(table2, "results/table_2.csv", row.names = FALSE)
print(table2, row.names = FALSE)

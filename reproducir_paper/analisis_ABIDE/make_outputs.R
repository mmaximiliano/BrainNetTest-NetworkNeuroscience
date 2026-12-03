## make_outputs.R -- tables, figure and numbers of the ABIDE application
##   results/abide_summary.csv, results/critical_edges_<net>.csv,
##   results/top_regions.csv, results/numbers.json, figures/real_data.pdf
suppressPackageStartupMessages({ library(igraph); library(jsonlite) })
source("common.R")
d <- load_abide(); regions <- d$regions; source("aal_layout.R")
ut <- edge_index(116)
nets <- c(pos = "largest correlations", neg = "smallest correlations")
R <- lapply(names(nets), function(n) readRDS(sprintf("results/abide_%s.rds", n))); names(R) <- names(nets)
NC <- lapply(names(nets), function(n) { f <- sprintf("results/negcontrol_%s.csv", n); if (file.exists(f)) read.csv(f) }); names(NC) <- names(nets)
rows <- list(); num <- list(); top <- list(); dir.create("figures", showWarnings = FALSE)
for (n in names(nets)) {
  r <- R[[n]]; b <- r$bnt; crit <- b$combined$critical
  ce <- data.frame(rank = seq_along(crit), region1 = regions[ut[crit, 1]], region2 = regions[ut[crit, 2]],
                   p_fisher = r$fisher_p[crit], in_BH = crit %in% r$bh, in_NBS_p0.01 = crit %in% r$nbs$NBS_p0.01$edges)
  write.csv(ce, sprintf("results/critical_edges_%s.csv", n), row.names = FALSE)
  deg <- sort(table(factor(c(ce$region1, ce$region2), levels = regions)), decreasing = TRUE)
  top[[n]] <- data.frame(network = n, region = names(deg), critical_edges = as.integer(deg))
  nb <- r$nbs; nc <- NC[[n]]
  rows[[n]] <- data.frame(network = nets[[n]], n_ASD = r$n[1], n_TD = r$n[2], B = r$B,
    p_combined = b$combined$p_global, s_star_combined = b$combined$s_star,
    p_original = b$original$p_global, s_star_original = b$original$s_star, p_minP = b$minP$p_global,
    BH_edges = length(r$bh), BH_in_critical = sum(r$bh %in% crit),
    NBS05_edges = nb$NBS_p0.05$n_edges, NBS05_comp = nb$NBS_p0.05$n_comp,
    NBS01_edges = nb$NBS_p0.01$n_edges, NBS01_comp = nb$NBS_p0.01$n_comp,
    NBS001_edges = nb$NBS_p0.001$n_edges, NBS001_comp = nb$NBS_p0.001$n_comp,
    NBS01_in_critical = sum(nb$NBS_p0.01$edges %in% crit),
    negctrl_R = if (is.null(nc)) NA else nrow(nc),
    negctrl_sig_combined = if (is.null(nc)) NA else sum(nc$p_combined <= 0.05),
    negctrl_sig_original = if (is.null(nc)) NA else sum(nc$p_original <= 0.05),
    negctrl_BH_any = if (is.null(nc)) NA else sum(nc$bh_any))
}
S <- do.call(rbind, rows); write.csv(S, "results/abide_summary.csv", row.names = FALSE); print(t(S))
TOP <- do.call(rbind, top); write.csv(TOP, "results/top_regions.csv", row.names = FALSE)
for (n in names(nets)) { cat("\n", n, "\n"); print(head(top[[n]], 12), row.names = FALSE) }
## share of participants whose 10% smallest correlations are not all negative
q10 <- sapply(d$ts, function(z) quantile(cor(z)[upper.tri(diag(116))], 0.1))
write_json(list(summary = S, top = lapply(top, head, 12), q10_nonneg = sum(q10 >= 0), n = length(q10)),
           "results/numbers.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
## Figure: critical edges (combined criterion) on a schematic head; node size = degree
crit_graph <- function(n) { ce <- read.csv(sprintf("results/critical_edges_%s.csv", n))
  list(g = graph_from_data_frame(ce[, c("region1", "region2")], directed = FALSE, vertices = regions), p = ce$p_fisher) }
pdf("figures/real_data.pdf", width = 12, height = 6)
par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
for (n in names(nets)) { cg <- crit_graph(n)
  plot_head_degree(cg$g, coords2d, cg$p)
  title(sprintf("(%s) %s correlations: %d critical edges", if (n == "pos") "A" else "B",
                if (n == "pos") "Largest" else "Smallest", ecount(cg$g))) }
invisible(dev.off())

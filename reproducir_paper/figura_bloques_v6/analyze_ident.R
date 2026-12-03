## =============================================================================
## analyze_ident.R -- block model without per-graph variation; from results_ident/blocks_<INTRA>/curves_raw.rds:
##   metrics.csv     per simulation, default settings: BrainNetTest original and
##                   combined (alpha = 0.05), Fisher + BH (q = 0.05, method "FDR"),
##                   NBS p < 0.05 / 0.01 / 0.001 (same format as figura_distancia)
##   detections.rds  edges x simulations, same methods (for the heatmaps)
## and, over all directories, curves_summary.csv (every method over its tuning
## range) and matched_fdr.csv (TPR of Fisher + BH and NBS at the FDR of
## BrainNetTest combined, alpha = 0.05).  Usage: Rscript analyze_ident.R
## =============================================================================
source("methods.R")
QS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80)
dirs <- list.dirs("results_ident", recursive = FALSE); dirs <- dirs[file.exists(file.path(dirs, "curves_raw.rds"))]
allc <- list()
for (d in dirs) {
  r <- readRDS(file.path(d, "curves_raw.rds")); meta <- readRDS(file.path(d, "meta.rds")); truth <- meta$truth
  S <- length(r$paths); E <- length(truth); b <- basename(d)
  ev <- function(det) { tp <- sum(det & truth); fp <- sum(det & !truth)
    c(n_detected = tp + fp, true_pos = tp, false_pos = fp, tpr = tp / sum(truth), fpr = fp / sum(!truth),
      fdp = if (tp + fp > 0) fp / (tp + fp) else 0) }
  bnt_det <- function(P, v, a) { det <- logical(E); k <- k_from_path(P[[v]], a); if (k > 0) det[P$idx[seq_len(k)]] <- TRUE; det }
  defaults <- c("BrainNetTest original", "BrainNetTest combined", "FDR", "NBS p<0.05", "NBS p<0.01", "NBS p<0.001")
  det <- setNames(lapply(defaults, function(m) matrix(FALSE, E, S)), defaults); rows <- list(); cur <- list()
  for (s in seq_len(S)) {
    P <- r$paths[[s]]; adj <- p.adjust(r$pvals[, s], "BH")
    det[["BrainNetTest original"]][, s] <- bnt_det(P, "original", 0.05)
    det[["BrainNetTest combined"]][, s] <- bnt_det(P, "combined", 0.05)
    det[["FDR"]][, s] <- adj < 0.05
    for (t in c(0.05, 0.01, 0.001)) det[[sprintf("NBS p<%g", t)]][, s] <- r$nbs[[sprintf("NBS p<%g", t)]][, s]
    for (m in defaults) rows[[length(rows) + 1]] <- data.frame(sim = s, method = m, t(ev(det[[m]][, s])))
    for (a in r$alphas) cur[[length(cur) + 1]] <- data.frame(method = "BrainNetTest combined", param = a, sim = s, t(ev(bnt_det(P, "combined", a))))
    for (q in QS) cur[[length(cur) + 1]] <- data.frame(method = "Fisher + BH", param = q, sim = s, t(ev(adj < q)))
    for (k in seq_along(r$nbs_thr)) cur[[length(cur) + 1]] <- data.frame(method = "NBS", param = r$nbs_thr[k], sim = s, t(ev(r$nbs[[k]][, s])))
  }
  write.csv(do.call(rbind, rows), file.path(d, "metrics.csv"), row.names = FALSE); saveRDS(det, file.path(d, "detections.rds"))
  x <- do.call(rbind, cur)
  ag <- do.call(rbind, lapply(split(x, list(x$method, x$param), drop = TRUE), function(z) data.frame(
    model = sub("_.*", "", b), effect = as.numeric(sub(".*_", "", b)), method = z$method[1], param = z$param[1],
    tpr = mean(z$tpr), fdr = mean(z$fdp))))
  allc[[d]] <- ag
}
cs <- do.call(rbind, allc); rownames(cs) <- NULL; cs <- cs[order(cs$model, cs$effect, cs$method, cs$param), ]
write.csv(cs, "curves_summary.csv", row.names = FALSE)
interp <- function(z, f) { z <- z[order(z$fdr, z$tpr), ]; if (f > max(z$fdr)) return(c(NA, max(z$tpr))); if (f < min(z$fdr)) return(c(min(z$tpr), NA)); c(approx(z$fdr, z$tpr, xout = f, ties = max)$y, NA) }
mt <- do.call(rbind, lapply(split(cs, list(cs$model, cs$effect), drop = TRUE), function(z) {
  bnt <- z[z$method == "BrainNetTest combined" & z$param == 0.05, ]
  bh <- interp(z[z$method == "Fisher + BH", ], bnt$fdr); nb <- interp(z[z$method == "NBS", ], bnt$fdr)
  data.frame(model = z$model[1], effect = z$effect[1], fdr_bnt = bnt$fdr, tpr_bnt = bnt$tpr,
             tpr_bh_matched = bh[1], tpr_bh_max = bh[2], tpr_nbs_matched = nb[1], tpr_nbs_max = nb[2]) }))
write.csv(mt[order(mt$model, mt$effect), ], "matched_fdr.csv", row.names = FALSE)
print(mt[order(mt$model, mt$effect), ], digits = 3, row.names = FALSE)
for (d in dirs) { m <- read.csv(file.path(d, "metrics.csv")); cat(basename(d), "\n")
  print(aggregate(cbind(tpr, fdp) ~ method, m, mean), digits = 3) }

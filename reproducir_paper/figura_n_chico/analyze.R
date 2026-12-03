## =============================================================================
## analyze.R -- smaller samples (n graphs per group).
##  ident_summary.csv  mean TPR and FDR (FDP = 0 when nothing is declared) with
##                     standard errors, default settings, per example and n
##  power_summary.csv  rejection rate (exact 95% CI) under the null and at the
##                     alternative of each example; n = 100 taken from the runs
##                     of the article (figura_potencia_global, figura_bloques_v6,
##                     figura_distancia_anat). Fisher + BH calibrated: largest
##                     null value of p_simes with rejection rate <= 5%, per example and n.
## =============================================================================
source("methods.R")
## ---- identification
rows <- list()
for (d in list.dirs("results_ident", recursive = FALSE)) {
  f <- file.path(d, "curves_raw.rds"); if (!file.exists(f)) next
  r <- readRDS(f)
  for (s in seq_along(r$paths)) { truth <- r$truth[, s]; P <- r$paths[[s]]
    det <- list()
    for (v in c("original", "combined")) { x <- logical(length(truth)); k <- k_from_path(P[[v]], 0.05)
      if (k > 0) x[P$idx[seq_len(k)]] <- TRUE; det[[paste("BrainNetTest", v)]] <- x }
    det[["FDR"]] <- p.adjust(r$pvals[, s], "BH") < 0.05
    for (t in c(0.05, 0.01, 0.001)) det[[sprintf("NBS p<%g", t)]] <- r$nbs[[sprintf("NBS p<%g", t)]][, s]
    for (m in names(det)) { x <- det[[m]]; tp <- sum(x & truth); fp <- sum(x & !truth)
      rows[[length(rows) + 1]] <- data.frame(ex = r$ex, n = r$n, level = r$level, sim = s, method = m,
        tpr = tp / sum(truth), fdp = if (tp + fp) fp / (tp + fp) else 0, any = tp + fp > 0) } }
}
m <- do.call(rbind, rows); write.csv(m, "ident_metrics.csv", row.names = FALSE)
se <- function(x) sd(x) / sqrt(length(x))
is <- do.call(rbind, lapply(split(m, list(m$ex, m$n, m$level, m$method), drop = TRUE), function(z) data.frame(ex = z$ex[1], n = z$n[1],
  level = z$level[1], method = z$method[1], n_sims = nrow(z), tpr = mean(z$tpr), tpr_se = se(z$tpr), fdr = mean(z$fdp), fdr_se = se(z$fdp), n_any = sum(z$any))))
is <- is[order(is$ex, is$level, is$method, is$n), ]; write.csv(is, "ident_summary.csv", row.names = FALSE)
## ---- detection
q_star_fun <- function(s) { sv <- sort(unique(s)); max(sv[vapply(sv, function(q) mean(s <= q) <= 0.05, logical(1))]) }
cols <- c("p_T", "p_comb", "p_U", "p_simes", "nbs_005", "nbs_001", "nbs_0001")
d <- do.call(rbind, lapply(list.files("results_power", "\\.csv$", full.names = TRUE), function(f) read.csv(f)[, c(cols, "ex", "n", "level")]))
old <- function(f, ex, level) { x <- read.csv(f)[, cols]; x$ex <- ex; x$n <- 100; x$level <- level; x }
d <- rbind(d, old("../figura_potencia_global/results/isolated64_K2_0.20.csv", "iso", 0.20), old("../figura_potencia_global/results/isolated64_K8_0.45.csv", "iso", 0.45),
  old("../figura_bloques_v6/results_power/blocks_0.70.csv", "block", 0.70), old("../figura_bloques_v6/results_power/blocks_0.62.csv", "block", 0.62),
  old("../figura_distancia_anat/results_power/m64_1.50.csv", "dist", 1.50), old("../figura_distancia_anat/results_power/m64_1.35.csv", "dist", 1.35))
NULLS <- c(iso = 0.20, block = 0.70, dist = 1.50)
rate <- function(x) { b <- binom.test(sum(x), length(x)); c(rate = mean(x), lo = b$conf.int[1], hi = b$conf.int[2]) }
out <- list()
for (ex in names(NULLS)) for (n in sort(unique(d$n[d$ex == ex]))) {
  z0 <- d[d$ex == ex & d$n == n & d$level == NULLS[[ex]], ]; if (!nrow(z0)) next; qs <- q_star_fun(z0$p_simes)
  for (l in sort(unique(d$level[d$ex == ex & d$n == n]))) { z <- d[d$ex == ex & d$n == n & d$level == l, ]
    tests <- list(`BrainNetTest, T (original)` = z$p_T <= 0.05, `BrainNetTest, combined` = z$p_comb <= 0.05, `minP (U alone)` = z$p_U <= 0.05,
      `Fisher + BH, q = 0.05` = z$p_simes < 0.05, `Fisher + BH, calibrated q` = z$p_simes <= qs,
      `NBS p<0.05` = as.logical(z$nbs_005), `NBS p<0.01` = as.logical(z$nbs_001), `NBS p<0.001` = as.logical(z$nbs_0001))
    for (nm in names(tests)) { r <- rate(tests[[nm]])
      out[[length(out) + 1]] <- data.frame(ex = ex, n = n, level = l, null = l == NULLS[[ex]], n_sims = nrow(z), q_star = qs, test = nm,
        rate = r[["rate"]], lo = r[["lo"]], hi = r[["hi"]]) } } }
ps <- do.call(rbind, out); write.csv(ps, "power_summary.csv", row.names = FALSE)
w <- reshape(ps[, c("ex", "n", "level", "test", "rate")], idvar = c("ex", "n", "level"), timevar = "test", direction = "wide")
names(w) <- sub("^rate\\.", "", names(w)); print(w[order(w$ex, w$level, w$n), ], digits = 2, row.names = FALSE)
print(reshape(is[is$method %in% c("BrainNetTest original", "BrainNetTest combined", "FDR", "NBS p<0.01"), c("ex", "n", "method", "tpr", "fdr")],
  idvar = c("ex", "method"), timevar = "n", direction = "wide"), digits = 3, row.names = FALSE)

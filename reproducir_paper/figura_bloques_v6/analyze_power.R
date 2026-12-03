## =============================================================================
## analyze_power.R -- probability of declaring that the populations differ (level
## 0.05), block model without per-graph variation, from results_power/*.csv.
## Same tests and calibration of Fisher + BH as figura_potencia_global/analyze_power.R
## (q* = 5% quantile of p_simes under the null, INTRA = 0.70).
## Writes power_summary.csv (same format as figura_potencia_global) and q_calibrated.csv.
## =============================================================================
d <- do.call(rbind, lapply(list.files("results_power", pattern = "\\.csv$", full.names = TRUE), read.csv))
z0 <- d[d$level == 0.70, ]
## q* = largest null value of p_simes whose rejection rate under the null is at most 5%. Without
## ties this is the 5% quantile (type 1) used in figura_potencia_global; here the Simes p values
## of the null runs have ties (9 of 300 equal to 0.3246 at the 5% quantile), and the quantile
## would give a rate of 7.3% under the null.
sv <- sort(unique(z0$p_simes)); ok <- vapply(sv, function(q) mean(z0$p_simes <= q) <= 0.05, logical(1))
qcal <- data.frame(model = "blocks", n_null = nrow(z0), q_star = max(sv[ok]))
write.csv(qcal, "q_calibrated.csv", row.names = FALSE)
rate <- function(x) { b <- binom.test(sum(x), length(x)); c(rate = mean(x), lo = b$conf.int[1], hi = b$conf.int[2]) }
out <- list()
for (l in sort(unique(d$level))) {
  z <- d[d$level == l, ]; qs <- qcal$q_star
  tests <- list(`BrainNetTest, T (original)` = z$p_T <= 0.05, `BrainNetTest, combined` = z$p_comb <= 0.05,
    `minP (U alone)` = z$p_U <= 0.05, `Fisher + BH, q = 0.05` = z$p_simes < 0.05,
    `Fisher + BH, calibrated q` = z$p_simes <= qs,
    `NBS p<0.05` = z$nbs_005, `NBS p<0.01` = z$nbs_001, `NBS p<0.001` = z$nbs_0001)
  for (nm in names(tests)) { r <- rate(tests[[nm]])
    out[[length(out) + 1]] <- data.frame(model = "blocks", level = l, null = l == 0.70, n_sims = nrow(z), test = nm,
                                         rate = r[["rate"]], lo = r[["lo"]], hi = r[["hi"]]) } }
ps <- do.call(rbind, out); write.csv(ps, "power_summary.csv", row.names = FALSE); print(qcal)
w <- reshape(ps[, c("level", "n_sims", "test", "rate")], idvar = c("level", "n_sims"), timevar = "test", direction = "wide")
names(w) <- sub("^rate\\.", "", names(w)); print(w, digits = 2, row.names = FALSE)

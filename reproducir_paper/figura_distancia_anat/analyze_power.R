## =============================================================================
## analyze_power.R -- probability of declaring that the populations differ (level
## 0.05), distance model in the anatomical frame, from results_power/*.csv
## (files *_b.csv add simulations to the same level). Same tests and calibration
## of Fisher + BH as figura_potencia_global/analyze_power.R. Models are called
## distance128, distance64 and distance32. Writes power_summary.csv, q_calibrated.csv.
## =============================================================================
## version 8: calibrated q = largest null value of p_simes with rejection rate <= 5%
q_star_fun <- function(s) { sv <- sort(unique(s)); max(sv[vapply(sv, function(q) mean(s <= q) <= 0.05, logical(1))]) }  # version 8: largest null value with rejection rate <= 5%
fs <- list.files("results_power", pattern = "\\.csv$", full.names = TRUE)
d <- do.call(rbind, lapply(fs, read.csv)); d$model <- paste0("distance", d$n_elec)
qcal <- do.call(rbind, lapply(unique(d$model), function(m) { z <- d[d$model == m & d$level == 1.5, ]
  if (!nrow(z)) return(NULL); data.frame(model = m, n_null = nrow(z), q_star = q_star_fun(z$p_simes)) }))
write.csv(qcal, "q_calibrated.csv", row.names = FALSE)
rate <- function(x) { b <- binom.test(sum(x), length(x)); c(rate = mean(x), lo = b$conf.int[1], hi = b$conf.int[2]) }
out <- list()
for (m in unique(d$model)) for (l in sort(unique(d$level[d$model == m]))) {
  z <- d[d$model == m & d$level == l, ]; qs <- qcal$q_star[qcal$model == m]
  tests <- list(`BrainNetTest, T (original)` = z$p_T <= 0.05, `BrainNetTest, combined` = z$p_comb <= 0.05,
    `minP (U alone)` = z$p_U <= 0.05, `Fisher + BH, q = 0.05` = z$p_simes < 0.05,
    `Fisher + BH, calibrated q` = if (length(qs)) z$p_simes <= qs else rep(NA, nrow(z)),
    `NBS p<0.05` = z$nbs_005, `NBS p<0.01` = z$nbs_001, `NBS p<0.001` = z$nbs_0001)
  for (nm in names(tests)) { x <- tests[[nm]]; if (anyNA(x)) next; r <- rate(x)
    out[[length(out) + 1]] <- data.frame(model = m, level = l, null = l == 1.5, n_sims = nrow(z), test = nm,
                                         rate = r[["rate"]], lo = r[["lo"]], hi = r[["hi"]]) } }
ps <- do.call(rbind, out); write.csv(ps, "power_summary.csv", row.names = FALSE); print(qcal)
w <- reshape(ps[, c("model", "level", "n_sims", "test", "rate")], idvar = c("model", "level", "n_sims"), timevar = "test", direction = "wide")
names(w) <- sub("^rate\\.", "", names(w)); print(w, digits = 2, row.names = FALSE)

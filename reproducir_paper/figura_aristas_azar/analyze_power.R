## =============================================================================
## analyze_power.R -- probability of declaring that the populations differ (level
## 0.05), random altered edges, from results_power/*.csv. The null hypothesis is
## the model of every edge with probability 0.20 in both groups, the same as for
## the isolated edges of Example 1: its 300 simulations are taken from
## ../figura_potencia_global/results/isolated64_K2_0.20.csv and shared by K = 8 and 32.
## Fisher + BH with calibrated q: the same q* as for the isolated edges of Example 1
## (largest null value of p_simes with rejection rate <= 5%, over the same null
## simulations; figura_potencia_global/q_calibrated.csv).
## Writes power_summary.csv (same format as figura_potencia_global) and q_calibrated.csv.
## =============================================================================
d <- do.call(rbind, lapply(list.files("results_power", pattern = "\\.csv$", full.names = TRUE), read.csv))
z0 <- read.csv("../figura_potencia_global/results/isolated64_K2_0.20.csv"); z0$level <- 0.20
q_star_fun <- function(s) { sv <- sort(unique(s)); max(sv[vapply(sv, function(q) mean(s <= q) <= 0.05, logical(1))]) }  # version 8: largest null value with rejection rate <= 5%
qs <- q_star_fun(z0$p_simes)
qc <- read.csv("../figura_potencia_global/q_calibrated.csv"); stopifnot(abs(qs - qc$q_star[qc$model == "isolated64_K2"]) < 1e-12)
write.csv(data.frame(model = c("random64_K8", "random64_K32"), n_null = nrow(z0), q_star = qs), "q_calibrated.csv", row.names = FALSE)
rate <- function(x) { b <- binom.test(sum(x), length(x)); c(rate = mean(x), lo = b$conf.int[1], hi = b$conf.int[2]) }
out <- list()
for (m in c("random64_K8", "random64_K32")) {
  dm <- rbind(cbind(z0[, c("p_T", "p_comb", "p_U", "p_simes", "nbs_005", "nbs_001", "nbs_0001")], level = 0.20),
              d[d$model == m, c("p_T", "p_comb", "p_U", "p_simes", "nbs_005", "nbs_001", "nbs_0001", "level")])
  for (l in sort(unique(dm$level))) { z <- dm[dm$level == l, ]
    tests <- list(`BrainNetTest, T (original)` = z$p_T <= 0.05, `BrainNetTest, combined` = z$p_comb <= 0.05,
      `minP (U alone)` = z$p_U <= 0.05, `Fisher + BH, q = 0.05` = z$p_simes < 0.05, `Fisher + BH, calibrated q` = z$p_simes <= qs,
      `NBS p<0.05` = as.logical(z$nbs_005), `NBS p<0.01` = as.logical(z$nbs_001), `NBS p<0.001` = as.logical(z$nbs_0001))
    for (nm in names(tests)) { r <- rate(tests[[nm]])
      out[[length(out) + 1]] <- data.frame(model = m, level = l, null = l == 0.20, n_sims = nrow(z), test = nm,
                                           rate = r[["rate"]], lo = r[["lo"]], hi = r[["hi"]]) } } }
ps <- do.call(rbind, out); write.csv(ps, "power_summary.csv", row.names = FALSE); cat("q* =", qs, "\n")
w <- reshape(ps[, c("model", "level", "n_sims", "test", "rate")], idvar = c("model", "level", "n_sims"), timevar = "test", direction = "wide")
names(w) <- sub("^rate\\.", "", names(w)); print(w, digits = 2, row.names = FALSE)

## =============================================================================
## analyze_power.R -- probability of declaring that the populations differ, from
## results/*.csv (run_power.R), at nominal level 0.05.
##   BrainNetTest T (original), BrainNetTest combined, minP (U alone): p <= 0.05
##   Fisher + BH, nominal: at least one edge with BH q = 0.05  (p_simes < 0.05)
##   Fisher + BH, calibrated: q* = largest null value of p_simes whose rejection
##       rate under H0 is at most 5% (version 8; the 5% quantile when there are no
##       ties at it; with ties the quantile could exceed 5%, e.g. 5.3% for isolated)
##   NBS: any component declared, primary thresholds p < 0.05, 0.01, 0.001
## Writes power_summary.csv (rate and exact 95% CI) and q_calibrated.csv.
## Usage: Rscript analyze_power.R
## =============================================================================
q_star_fun <- function(s) { sv <- sort(unique(s)); max(sv[vapply(sv, function(q) mean(s <= q) <= 0.05, logical(1))]) }  # version 8: largest null value with rejection rate <= 5%
fs <- list.files("results", pattern = "\\.csv$", full.names = TRUE)
d <- do.call(rbind, lapply(fs, function(f) { x <- read.csv(f); x$tag <- sub("_b$", "", sub("\\.csv$", "", basename(f))); x }))
## files *_b.csv add simulations (independent seeds) to the same level
d$model <- sub("_[0-9.]+$", "", d$tag)
## the null of the isolated-edge model does not depend on K: reuse it for every K
for (m in setdiff(unique(d$model[grepl("^isolated", d$model)]), "isolated64_K2")) {
  z <- d[d$tag == "isolated64_K2_0.20", ]
  if (nrow(z)) { z$tag <- paste0(m, "_0.20"); z$model <- m; d <- rbind(d, z) } }
null_level <- c(blocks = 0.70, distance = 1.50, distance32 = 1.50,
                setNames(rep(0.20, sum(grepl("^isolated", unique(d$model)))), unique(d$model)[grepl("^isolated", unique(d$model))]))
qcal <- do.call(rbind, lapply(names(null_level), function(m) {
  z <- d[d$model == m & d$level == null_level[[m]], ]
  if (!nrow(z)) return(NULL)
  data.frame(model = m, n_null = nrow(z), q_star = q_star_fun(z$p_simes)) }))
write.csv(qcal, "q_calibrated.csv", row.names = FALSE)
rate <- function(x) { b <- binom.test(sum(x), length(x)); c(rate = mean(x), lo = b$conf.int[1], hi = b$conf.int[2]) }
out <- list()
for (tg in unique(d$tag)) {
  z <- d[d$tag == tg, ]; m <- z$model[1]; qs <- qcal$q_star[qcal$model == m]
  tests <- list(`BrainNetTest, T (original)` = z$p_T <= 0.05,
                `BrainNetTest, combined` = z$p_comb <= 0.05,
                `minP (U alone)` = z$p_U <= 0.05,
                `Fisher + BH, q = 0.05` = z$p_simes < 0.05,
                `Fisher + BH, calibrated q` = if (length(qs)) z$p_simes <= qs else rep(NA, nrow(z)),
                `NBS p<0.05` = z$nbs_005, `NBS p<0.01` = z$nbs_001, `NBS p<0.001` = z$nbs_0001)
  for (nm in names(tests)) { x <- tests[[nm]]; if (anyNA(x)) next
    r <- rate(x); out[[length(out) + 1]] <- data.frame(model = m, level = z$level[1], null = z$level[1] == null_level[[m]],
      n_sims = nrow(z), test = nm, rate = r[["rate"]], lo = r[["lo"]], hi = r[["hi"]]) }
}
ps <- do.call(rbind, out); ps <- ps[order(ps$model, -ps$null, ps$level, ps$test), ]
write.csv(ps, "power_summary.csv", row.names = FALSE)
print(qcal)
w <- reshape(ps[, c("model", "level", "n_sims", "test", "rate")], idvar = c("model", "level", "n_sims"), timevar = "test", direction = "wide")
names(w) <- sub("^rate\\.", "", names(w)); print(w, digits = 2, row.names = FALSE)

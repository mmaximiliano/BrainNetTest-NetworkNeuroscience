## sens_unrestricted.R -- sensitivity check: the main analysis with permutations of the
## labels across all participants (not restricted within sites), B = 5000.
source("common.R"); source("bnt_strata.R")
d <- load_abide(); H <- readRDS("results/fisher_table_374_442.rds"); out <- list()
for (net in c("pos", "neg")) {
  pp <- build_populations(d, net)
  set.seed(if (net == "pos") 2026201 else 2026202)
  perms <- lapply(1:5000, function(b) sample.int(length(pp$site)))
  b <- bnt_strata(pp$populations, perms = perms, H = H)
  main <- readRDS(sprintf("results/abide_%s.rds", net))$bnt
  out[[net]] <- data.frame(network = net, p_combined = b$combined$p_global, s_star_combined = b$combined$s_star,
    p_original = b$original$p_global, s_star_original = b$original$s_star,
    shared_with_within_site = sum(b$combined$critical %in% main$combined$critical))
}
x <- do.call(rbind, out); print(x); write.csv(x, "results/sensitivity_unrestricted.csv", row.names = FALSE)

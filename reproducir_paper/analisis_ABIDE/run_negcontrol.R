## run_negcontrol.R <pos|neg> <R> <B> -- negative control: the diagnostic labels are
## permuted within sites R times, and the global test of BrainNetTest (combined and
## original criterion; also minP) is repeated with B permutations within sites.
## Output: results/negcontrol_<net>.csv (one row per relabelling)
args <- commandArgs(TRUE); net <- args[1]; R <- as.integer(args[2]); B <- as.integer(args[3])
source("common.R"); source("bnt_strata.R")
d <- load_abide(); A <- make_networks(d, net)
H <- readRDS("results/fisher_table_374_442.rds")
out <- sprintf("results/negcontrol_%s.csv", net)
done <- if (file.exists(out)) nrow(read.csv(out)) else 0
for (r in setdiff(seq_len(R), seq_len(done))) {
  set.seed(3000000 + 1000 * (net == "neg") + r)
  lab <- labels_within(d$ph$DX, d$ph$site)
  pp <- pops_from(A, lab, d$ph$site)
  perms <- perms_within(pp$site, B, seed = 4000000 + 1000 * (net == "neg") + r)
  g <- bnt_strata(pp$populations, perms = perms, H = H, global_only = TRUE)
  bh_any <- as.logical(g[["bh_any"]])
  write.table(data.frame(r = r, p_combined = g[["combined"]], p_original = g[["original"]],
                         p_minP = g[["minP"]], bh_any = bh_any),
              out, sep = ",", row.names = FALSE, col.names = !file.exists(out), append = TRUE)
  if (r %% 10 == 0) message(net, " ", r, " ", format(Sys.time()))
}

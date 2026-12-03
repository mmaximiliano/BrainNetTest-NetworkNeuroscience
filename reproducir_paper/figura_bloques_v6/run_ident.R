## =============================================================================
## run_ident.R -- identification of the altered edges in the block model without
## per-graph variation (common.R), for any alpha / q / NBS threshold afterwards.
## Usage: N_SIMS=30 Rscript run_ident.R <INTRA>
##   INTRA = 0.40 is the example of the paper; 0.50, 0.55, 0.60 weaker effects;
##   INTRA = 0.70 is the null hypothesis (use OUT_ROOT=results_null, N_SIMS=500).
## Output: <OUT_ROOT>/blocks_<INTRA>/curves_raw.rds and meta.rds
##   curves_raw.rds: BrainNetTest p-value paths (any alpha <= 0.10, original and
##   combined), Fisher p values (BH at any q), NBS at six primary thresholds.
## 100 graphs per group, B = 1000, master seed 123 (simulation b: BrainNetTest
## permutations with seed 123 + b, NBS with seed 10^6 + 123 + b).
## =============================================================================
source("methods.R"); source("common.R")
INTRA <- as.numeric(commandArgs(TRUE)[1]); stopifnot(!is.na(INTRA))
N_SIMS <- as.integer(Sys.getenv("N_SIMS", "30")); B <- 1000; SEED0 <- 123
OUT <- file.path(Sys.getenv("OUT_ROOT", "results_ident"), sprintf("blocks_%.2f", INTRA)); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
ut <- edge_index(P_NODES)
truth <- if (INTRA == 0.70) rep(FALSE, nrow(ut)) else regions[ut[, 1]] == "Frontal" & regions[ut[, 2]] == "Frontal"
saveRDS(list(regions = regions, community_sizes = COMMUNITY_SIZES, ut = ut, truth = truth), file.path(OUT, "meta.rds"))
ALPHAS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10); NBS_THR <- c(0.05, 0.02, 0.01, 0.005, 0.002, 0.001)
pv <- matrix(NA_real_, nrow(ut), N_SIMS); paths <- vector("list", N_SIMS)
nbs <- setNames(lapply(NBS_THR, function(t) matrix(FALSE, nrow(ut), N_SIMS)), sprintf("NBS p<%g", NBS_THR))
set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  pops <- make_pops(INTRA)
  paths[[b]] <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, path_alpha = max(ALPHAS))
  rng <- .Random.seed                                   # NBS must not alter the data stream
  nb <- run_nbs(pops, thr_p = NBS_THR, alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  for (k in seq_along(NBS_THR)) nbs[[k]][, b] <- nb[[k]]
  pv[, b] <- fisher_pvalues(pops)
  if (b %% 5 == 0) cat(format(Sys.time(), "%H:%M:%S"), "sim", b, "\n")
}
saveRDS(list(alphas = ALPHAS, nbs_thr = NBS_THR, paths = paths, pvals = pv, nbs = nbs), file.path(OUT, "curves_raw.rds"))
cat("done\n")

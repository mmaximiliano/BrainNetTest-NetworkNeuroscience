## =============================================================================
## run_power.R -- power to detect THAT two populations differ (global question),
## under the null and under weak, diffuse differences.
##   blocks <p>      : block model of Example 2 (64 nodes); intra-frontal probability
##                     of group 2 = p (0.70 = null; group 1 always 0.70)
##   isolated <p1> <nodes> <K>: K altered edges with no node in common, probability
##                     0.20 in group 1 and p1 in group 2, background 0.20 (p1 = 0.20 = null)
##   distance <l> [32]: distance model of Example 3 on 128 (or 32) electrodes; decay
##                     rate of the frontal edges of group 2 = l (1.5 = null)
## For every simulated data set it records the p value of each global test:
##   p_T     BrainNetTest, global L1 statistic T (sum-type), permutation, B + 1
##   p_comb  BrainNetTest, combined criterion (T and U), same permutations
##   p_U     minP test: U = min Fisher p, calibrated by the same permutations
##   p_simes Simes p value of the Fisher p values = smallest BH-adjusted p value
##           (Fisher + BH declares at least one edge iff p_simes < q)
##   nbs_*   whether NBS (exact components, extent, FWER 0.05) declares any
##           component, for primary thresholds p < 0.05, 0.01, 0.001
## Settings: 100 graphs per group, B = 1000, N_SIMS from the environment (default 200).
## Usage: N_SIMS=200 Rscript run_power.R blocks 0.64
##        N_SIMS=200 Rscript run_power.R distance 1.35 32
##        N_SIMS=200 Rscript run_power.R isolated 0.40 64 2   (p1 = 0.40, 64 nodes, K = 2)
## SEED_OFFSET (environment) gives an independent stream to add simulations to a level.
## Output: results/<model>_<level>.csv  (one row per simulation)
## =============================================================================
source("methods.R")
args <- commandArgs(TRUE); MODEL <- args[1]; LEVEL <- as.numeric(args[2])
N_ELEC <- if (MODEL == "distance" && length(args) >= 3) as.integer(args[3]) else 128L
if (MODEL == "isolated") { P_NODES <- as.integer(args[3]); K_ALT <- as.integer(args[4]) }
N_SIMS <- as.integer(Sys.getenv("N_SIMS", "200")); N_GROUP <- 100; B <- 1000
NBS_THR <- c(0.05, 0.01, 0.001)
tag <- if (MODEL == "blocks") sprintf("blocks_%.2f", LEVEL) else if (MODEL == "isolated") sprintf("isolated%d_K%d_%.2f", P_NODES, K_ALT, LEVEL) else if (N_ELEC == 128L) sprintf("distance_%.2f", LEVEL) else sprintf("distance32_%.2f", LEVEL)
## seed: different stream for every model and level (and a new one for extra runs: SEED_OFFSET)
SEED0 <- 1000 * (match(MODEL, c("blocks", "distance", "isolated")) + (N_ELEC == 32L) * 2) + round(LEVEL * 100) +
  (if (MODEL == "isolated") 100000 * P_NODES + 10000 * K_ALT else 0) + as.integer(Sys.getenv("SEED_OFFSET", "0"))

if (MODEL == "blocks") {
  COMMUNITY_SIZES <- c(15, 10, 12, 12, 15)
  gen <- function(intra) generate_category_graphs(
    n_graphs = N_GROUP, n_nodes = 64, n_communities = 5, community_sizes = COMMUNITY_SIZES,
    base_intra_prob = intra, base_inter_prob = 0.05, intra_prob_variation = 0.02,
    inter_prob_variation = 0.01)
  make <- function() list(Control = gen(rep(0.70, 5)), Patient = gen(c(LEVEL, 0.70, 0.70, 0.70, 0.70)))
} else if (MODEL == "isolated") {
  ## background probability 0.20 in both groups; K altered edges with no node in common
  ## (redrawn in every simulation) with probability LEVEL in group 2 (0.20 = null)
  genI <- function(P) lapply(seq_len(N_GROUP), function(i) {
    A <- matrix(0L, P_NODES, P_NODES); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) })
  make <- function() {
    pr <- matrix(sample(P_NODES)[1:(2 * K_ALT)], ncol = 2, byrow = TRUE)
    Pc <- matrix(0.20, P_NODES, P_NODES); Pp <- Pc; Pp[pr] <- LEVEL; Pp[pr[, 2:1, drop = FALSE]] <- LEVEL
    list(Group1 = genI(Pc), Group2 = genI(Pp)) }
} else {
  electrodes <- read.csv(if (N_ELEC == 128L) "data/maxi_128_3D_electrodos.csv" else "data/electrodes_32.csv")
  coords <- as.matrix(electrodes[, c("x", "y", "z")]); D <- as.matrix(dist(coords))
  assign_regions <- function(coords) { region <- character(nrow(coords))
    for (i in seq_len(nrow(coords))) { x <- coords[i, 1]; y <- coords[i, 2]; z <- coords[i, 3]
      if (y > 0.3) region[i] <- "Frontal" else if (y < -0.5) region[i] <- "Occipital"
      else if (z > 0.7) region[i] <- "Central"
      else if (x < -0.5 && abs(y) < 0.5) region[i] <- "Left Temporal"
      else if (x > 0.5 && abs(y) < 0.5) region[i] <- "Right Temporal"
      else if (y > 0) region[i] <- "Frontal"
      else if (abs(x) > abs(y)) region[i] <- if (x < 0) "Left Temporal" else "Right Temporal"
      else region[i] <- "Occipital" }
    region }
  frontal_idx <- which(assign_regions(coords) == "Frontal")
  graph <- function(lf) { n <- nrow(D); P <- exp(-1.5 * D)
    for (i in frontal_idx) { P[i, ] <- exp(-lf * D[i, ]); P[, i] <- P[i, ] }
    diag(P) <- 0; adj <- matrix(0L, n, n); ut <- which(upper.tri(adj), arr.ind = TRUE)
    adj[ut] <- rbinom(nrow(ut), 1, P[ut]); adj + t(adj) }
  make <- function() list(Control = lapply(seq_len(N_GROUP), function(i) graph(1.5)),
                          Patient = lapply(seq_len(N_GROUP), function(i) graph(LEVEL)))
}

rows <- vector("list", N_SIMS)
set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  pops <- make()
  g <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, variants = c("original", "combined", "local"), path_alpha = 0)
  rng <- .Random.seed
  nb <- run_nbs(pops, thr_p = NBS_THR, alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  pv <- fisher_pvalues(pops); m <- length(pv)
  rows[[b]] <- data.frame(sim = b, p_T = g$original[1], p_comb = g$combined[1], p_U = g$local[1],
                          p_simes = min(1, min(m * sort(pv) / seq_len(m))),
                          nbs_005 = any(nb[[1]]), nbs_001 = any(nb[[2]]), nbs_0001 = any(nb[[3]]))
  if (b %% 10 == 0) cat(sprintf("sim %d\n", b))
}
out <- do.call(rbind, rows); out$model <- sub("_.*", "", tag); out$level <- LEVEL
suffix <- Sys.getenv("OUT_SUFFIX", "")
write.csv(out, file.path("results", paste0(tag, suffix, ".csv")), row.names = FALSE)
cat("done\n")

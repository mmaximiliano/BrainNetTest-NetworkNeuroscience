## =============================================================================
## run_isolated.R -- one condition of the isolated-edges study.
##
## Two populations of N graphs each. Every connection has probability 0.20 in
## both groups, except K isolated edges (no node in common, redrawn at random in
## every simulation) whose probability in the second group is P1.
## Methods (methods_isolated.R): BrainNetTest original and combined test
## (alpha = 0.05, B = 1000 permutations), FDR (Fisher + Benjamini-Hochberg,
## q = 0.05) and NBS (exact components, B = 1000, component FWER 0.05) at
## primary thresholds p < 0.05, 0.01 and 0.001.
##
## Usage: Rscript run_isolated.R <N> <nodes> <K> <P1> [n_sims]
##   e.g. Rscript run_isolated.R 100 64 8 0.5
## Output: results/n<N>_p<nodes>_K<K>_P<P1>.csv, one row per simulation and
## method; saved after every simulation; an interrupted run resumes from the
## last saved simulation.
## =============================================================================
args <- commandArgs(trailingOnly = TRUE)
N_GROUP <- as.integer(args[1]); p <- as.integer(args[2]); K <- as.integer(args[3])
P1 <- as.numeric(args[4]); N_SIMS <- if (length(args) >= 5) as.integer(args[5]) else 30
RES_DIR <- Sys.getenv("RES_DIR", "results")
P0 <- 0.20; B <- 1000; ALPHA <- 0.05; NBS_THR <- c(0.05, 0.01, 0.001)
stopifnot(2 * K <= p)                       # K edges with no node in common
source("methods_isolated.R")
dir.create(RES_DIR, showWarnings = FALSE)
out_file <- file.path(RES_DIR, sprintf("n%d_p%d_K%d_P%.1f.csv", N_GROUP, p, K, P1))

## distinct seed for every condition and simulation
seed_of <- function(b) 100 * (50000 * (N_GROUP / 50) + 1000 * match(p, c(32, 64, 128)) +
                              100 * match(K, c(1, 2, 8, 16, 32, 64)) + 10 * (P1 == 0.7)) + b

gen <- function(P) lapply(seq_len(N_GROUP), function(i) {
  A <- matrix(0L, p, p); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) })

rows <- list(); done <- integer(0)
if (file.exists(out_file)) { old <- read.csv(out_file); done <- unique(old$sim); rows[[1]] <- old }
for (b in setdiff(seq_len(N_SIMS), done)) {
  seed <- seed_of(b); set.seed(seed)
  pr <- matrix(sample(p)[1:(2 * K)], ncol = 2, byrow = TRUE)     # K disjoint pairs of nodes
  alt <- matrix(FALSE, p, p); alt[pr] <- TRUE; alt <- alt | t(alt)
  Pc <- matrix(P0, p, p); Pp <- Pc; Pp[alt] <- P1
  pops <- list(Group1 = gen(Pc), Group2 = gen(Pp))
  truth <- alt[upper.tri(alt)]

  bnt <- run_bnt_both(pops, ALPHA, B, seed = seed)
  fdr <- run_fdr(fisher_pvalues(pops), q = 0.05)
  set.seed(seed + 7); perms <- replicate(B, sample(2 * N_GROUP), simplify = FALSE)
  nbs <- run_nbs(pops, thr_p = NBS_THR, alpha = 0.05, perms = perms)

  dets <- c(list("BrainNetTest original|0.05" = bnt$original, "BrainNetTest combined|0.05" = bnt$combined,
                 "FDR|0.05" = fdr), setNames(nbs, sub("^NBS_p", "NBS|", names(nbs))))
  for (k in names(dets)) { d <- dets[[k]]; kk <- strsplit(k, "|", fixed = TRUE)[[1]]
    rows[[length(rows) + 1]] <- data.frame(n_group = N_GROUP, nodes = p, K = K, P1 = P1, sim = b,
      method = kk[1], level = as.numeric(kk[2]), true_pos = sum(d & truth), false_pos = sum(d & !truth),
      tpr = mean(d[truth]), any_false = as.numeric(any(d & !truth))) }
  write.csv(do.call(rbind, rows), out_file, row.names = FALSE)
  cat(sprintf("n=%d p=%d K=%d P1=%.1f sim %d: %s\n", N_GROUP, p, K, P1, b,
      paste(sprintf("%s %d/%d", names(dets), sapply(dets, function(d) sum(d & truth)),
                    sapply(dets, function(d) sum(d & !truth))), collapse = " | ")))
}
cat("done\n")

## =============================================================================
## run_nbs_aislados.R -- "NBS aislados": NBS only, with the altered edges
## effectively isolated in every network.
##
## Same design as run_isolated.R (N graphs per group, background probability
## 0.20, K altered edges with no node in common, probability P1 in the second
## group; the SAME altered edges, drawn with the same seeds), except that the two
## end nodes of every altered edge have no other connection: every other edge
## touching them has probability 0 in both groups. Each altered edge is then an
## isolated edge in every graph, so NBS can never merge it with background
## edges. When K = nodes / 2 every node is an end node and the networks contain
## only the K altered edges.
## Method: NBS with exact components (methods_isolated.R), B = 1000, component
## FWER 0.05, primary thresholds p < 0.05, 0.01, 0.001.
##
## Usage: Rscript run_nbs_aislados.R <N> <nodes> <K> <P1> [n_sims]
## Output: results_nbs_aislados/n<N>_p<nodes>_K<K>_P<P1>.csv (resumes if interrupted)
## =============================================================================
args <- commandArgs(trailingOnly = TRUE)
N_GROUP <- as.integer(args[1]); p <- as.integer(args[2]); K <- as.integer(args[3])
P1 <- as.numeric(args[4]); N_SIMS <- if (length(args) >= 5) as.integer(args[5]) else 30
RES_DIR <- Sys.getenv("RES_DIR_NBS", "results_nbs_aislados")
P0 <- 0.20; B <- 1000; NBS_THR <- c(0.05, 0.01, 0.001)
stopifnot(2 * K <= p)
source("methods_isolated.R")
dir.create(RES_DIR, showWarnings = FALSE)
out_file <- file.path(RES_DIR, sprintf("n%d_p%d_K%d_P%.1f.csv", N_GROUP, p, K, P1))

## same seeds as run_isolated.R, so the altered edges are the same ones
seed_of <- function(b) 100 * (50000 * (N_GROUP / 50) + 1000 * match(p, c(32, 64, 128)) +
                              100 * match(K, c(1, 2, 8, 16, 32, 64)) + 10 * (P1 == 0.7)) + b
gen <- function(P) lapply(seq_len(N_GROUP), function(i) {
  A <- matrix(0L, p, p); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) })

rows <- list(); done <- integer(0)
if (file.exists(out_file)) { old <- read.csv(out_file); done <- unique(old$sim); rows[[1]] <- old }
for (b in setdiff(seq_len(N_SIMS), done)) {
  seed <- seed_of(b); set.seed(seed)
  pr <- matrix(sample(p)[1:(2 * K)], ncol = 2, byrow = TRUE)     # same K disjoint pairs as run_isolated.R
  alt <- matrix(FALSE, p, p); alt[pr] <- TRUE; alt <- alt | t(alt)
  ends <- as.vector(pr)                                         # end nodes of the altered edges
  Pc <- matrix(P0, p, p); Pc[ends, ] <- 0; Pc[, ends] <- 0      # no other edge touches an end node
  Pp <- Pc; Pc[alt] <- P0; Pp[alt] <- P1
  set.seed(seed + 1)
  pops <- list(Group1 = gen(Pc), Group2 = gen(Pp))
  ## every end node has at most one edge (its altered edge) in every graph
  stopifnot(all(vapply(c(pops[[1]], pops[[2]]), function(A) max(rowSums(A[ends, , drop = FALSE])) <= 1, logical(1))))
  truth <- alt[upper.tri(alt)]
  set.seed(seed + 7); perms <- replicate(B, sample(2 * N_GROUP), simplify = FALSE)
  nbs <- run_nbs(pops, thr_p = NBS_THR, alpha = 0.05, perms = perms)
  for (k in names(nbs)) { d <- nbs[[k]]
    rows[[length(rows) + 1]] <- data.frame(n_group = N_GROUP, nodes = p, K = K, P1 = P1, sim = b,
      method = "NBS aislados", level = as.numeric(sub("NBS_p", "", k)), true_pos = sum(d & truth),
      false_pos = sum(d & !truth), tpr = mean(d[truth]), any_false = as.numeric(any(d & !truth))) }
  write.csv(do.call(rbind, rows), out_file, row.names = FALSE)
  cat(sprintf("n=%d p=%d K=%d P1=%.1f sim %d: %s\n", N_GROUP, p, K, P1, b,
      paste(sprintf("%s %d/%d", names(nbs), sapply(nbs, function(d) sum(d & truth)),
                    sapply(nbs, function(d) sum(d & !truth))), collapse = " | ")))
}
cat("done\n")

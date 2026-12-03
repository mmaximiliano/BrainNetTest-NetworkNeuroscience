## =============================================================================
## bench_lowmem.R -- accuracy (TPR, FPR) of identify_critical_links() from
## BrainNetTest 0.2.2 (original criterion, p value #{T_b < T_obs} / B, batch size 1)
## with bounded memory, for configurations whose permutation matrices exceed the
## memory of the machine (N = 256, n = 200 needs more than 4 GB with the package).
## It reproduces the package exactly: same seed, same permutation draws
## (replicate(B, sample.int(n)) right after set.seed(seed)), same edge-wise
## contributions (.observed_edge_deltas, .permuted_edge_deltas) and the same
## stopping rule, but the permuted contributions are computed in blocks of edges,
## only the first KMAX ranked edges are kept, and T_perm0 is accumulated by blocks.
## Validated against the package with N = 256 and n = 100 (results_b).
## Usage: Rscript bench_lowmem.R <N> <n> -> results_lowmem/benchmark_N<N>_n<n>.csv
## =============================================================================
suppressPackageStartupMessages(library(BrainNetTest)); ns <- asNamespace("BrainNetTest")
args <- commandArgs(TRUE); P <- as.integer(args[1]); NG <- as.integer(args[2])
N_SIMS <- 10; B <- 1000; ALPHA <- 0.05; MASTER_SEED <- 20260908; KMAX <- as.integer(Sys.getenv("KMAX", "6000")); CHUNK <- 2000
BASE_SIZES <- c(15, 10, 12, 12, 15)
scale_community_sizes <- function(p, base = BASE_SIZES) { raw <- p * base / sum(base); sizes <- floor(raw); short <- p - sum(sizes)
  if (short > 0) { take <- order(raw - sizes, decreasing = TRUE)[seq_len(short)]; sizes[take] <- sizes[take] + 1 }; sizes }
make_populations <- function(p, n, seed) { sizes <- scale_community_sizes(p)
  control <- generate_category_graphs(n_graphs = n, n_nodes = p, n_communities = length(sizes), community_sizes = sizes,
    base_intra_prob = rep(0.70, length(sizes)), base_inter_prob = 0.05, intra_prob_variation = 0, inter_prob_variation = 0, seed = seed)
  patient <- generate_category_graphs(n_graphs = n, n_nodes = p, n_communities = length(sizes), community_sizes = sizes,
    base_intra_prob = c(0.40, rep(0.70, length(sizes) - 1)), base_inter_prob = 0.05, intra_prob_variation = 0, inter_prob_variation = 0, seed = seed + 500000L)
  list(Control = control, Patient = patient) }
sizes <- scale_community_sizes(P); ut <- which(upper.tri(matrix(0, P, P)), arr.ind = TRUE); comm <- rep(seq_along(sizes), times = sizes)
truth <- comm[ut[, 1]] == 1 & comm[ut[, 2]] == 1
rows <- list()
for (s in seq_len(N_SIMS)) {
  seed <- MASTER_SEED + 1000L * s + P + NG; pops <- make_populations(P, NG, seed)
  set.seed(seed)                                         # as identify_critical_links(seed = seed)
  Npop <- lengths(pops); n <- sum(Npop)
  freq <- compute_edge_frequencies(pops)
  edge_df <- rank_edges(compute_edge_pvalues(freq$edge_counts, Npop, method = "fisher", adjust_method = "none"))
  obs <- ns$.observed_edge_deltas(freq$edge_counts, Npop, 1)
  key <- function(i, j) paste(i, j, sep = "-")
  map_idx <- match(key(edge_df$node1, edge_df$node2), key(obs$indices[, 1], obs$indices[, 2]))
  E <- length(map_idx); K <- min(KMAX, E)
  prefix_obs <- cumsum(obs$deltas[map_idx])[seq_len(K)]; T0 <- sum(obs$deltas)
  X <- ns$.graph_edge_matrix(pops, obs$indices)
  ## permutation draws exactly as .permuted_edge_counts()
  perm_mat <- replicate(B, sample.int(n)); cum <- c(0L, cumsum(Npop))
  W_list <- lapply(seq_along(Npop), function(k) { rows <- (cum[k] + 1L):cum[k + 1L]
    lin <- (rep(seq_len(B), each = Npop[k]) - 1L) * n + as.vector(perm_mat[rows, , drop = FALSE])
    W <- matrix(tabulate(lin, nbins = n * B), n, B); storage.mode(W) <- "double"; W })
  rank_of <- integer(E); rank_of[map_idx] <- seq_len(E)       # rank of each edge (package order)
  T_perm0 <- numeric(B); top <- matrix(0, K, B)
  for (st in seq(1, E, by = CHUNK)) { ix <- st:min(E, st + CHUNK - 1)
    Cc <- lapply(W_list, function(W) crossprod(X[, ix, drop = FALSE], W))
    dc <- ns$.permuted_edge_deltas(Cc, Npop, 1)
    T_perm0 <- T_perm0 + colSums(dc)
    r <- rank_of[ix]; keep <- r <= K; if (any(keep)) top[r[keep], ] <- dc[keep, , drop = FALSE] }
  prefix_perm <- apply(top, 2, cumsum)                        # K x B
  initial_p <- mean(T_perm0 < T0)
  if (initial_p > ALPHA) k <- 0L else {
    p_at <- rowMeans(sweep(prefix_perm, 1, prefix_obs) > matrix(T_perm0 - T0, K, B, byrow = TRUE))
    w <- which(p_at > ALPHA); if (!length(w)) stop("KMAX too small"); k <- w[1] }
  det <- logical(nrow(ut))
  if (k > 0) { i <- pmin(edge_df$node1[1:k], edge_df$node2[1:k]); j <- pmax(edge_df$node1[1:k], edge_df$node2[1:k])
    det <- paste(ut[, 1], ut[, 2]) %in% paste(i, j) }
  rows[[s]] <- data.frame(n_nodes = P, n_per_group = NG, replicate = s, k_removed = k,
    tpr = sum(det & truth) / sum(truth), fpr = sum(det & !truth) / sum(!truth))
  cat(sprintf("rep %d k %d TPR %.3f FPR %.5f\n", s, k, rows[[s]]$tpr, rows[[s]]$fpr))
}
dir.create("results_lowmem", showWarnings = FALSE)
write.csv(do.call(rbind, rows), sprintf("results_lowmem/benchmark_N%d_n%d.csv", P, NG), row.names = FALSE)

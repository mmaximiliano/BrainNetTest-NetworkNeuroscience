## =============================================================================
## common.R -- the three examples of the article with n graphs per group
## (smaller samples). Same models as the article:
##   iso    Example 1: 64 nodes, background probability 0.20, K = 8 altered edges
##          with no node in common (redrawn in every simulation), probability
##          `level` in group 2 (0.20 = null)
##   block  Example 2: block model without per-graph variation, intra-frontal
##          probability `level` in group 2 (0.70 = null) [../figura_bloques_v6]
##   dist   Example 3: distance model, 64 electrodes (BioSemi), frontal decay
##          rate `level` in group 2 (1.5 = null) [../figura_distancia_anat]
## make_data(ex, n, level) returns list(pops, truth); truth is a logical vector
## over the 2016 edges in the order of edge_index(64).
## =============================================================================
NULL_LEVEL <- c(iso = 0.20, block = 0.70, dist = 1.5)
ut64 <- edge_index(64)
## ---- Example 1
make_iso <- function(n, level, K = 8) {
  pr <- matrix(sample(64)[1:(2 * K)], ncol = 2, byrow = TRUE)
  Pc <- matrix(0.20, 64, 64); Pp <- Pc; Pp[pr] <- level; Pp[pr[, 2:1, drop = FALSE]] <- level
  gen <- function(P) lapply(seq_len(n), function(i) {
    A <- matrix(0L, 64, 64); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) })
  truth <- if (level == 0.20) rep(FALSE, nrow(ut64)) else {
    a <- cbind(pmin(pr[, 1], pr[, 2]), pmax(pr[, 1], pr[, 2])); paste(ut64[, 1], ut64[, 2]) %in% paste(a[, 1], a[, 2]) }
  list(pops = list(Group1 = gen(Pc), Group2 = gen(Pp)), truth = truth)
}
## ---- Example 2
CS <- c(15, 10, 12, 12, 15); REG <- rep(c("Frontal", "Central", "Left Temporal", "Right Temporal", "Occipital"), CS)
make_block <- function(n, level) {
  gen <- function(intra) generate_category_graphs(n_graphs = n, n_nodes = 64, n_communities = 5, community_sizes = CS,
    base_intra_prob = intra, base_inter_prob = 0.05, intra_prob_variation = 0, inter_prob_variation = 0)
  truth <- if (level == 0.70) rep(FALSE, nrow(ut64)) else REG[ut64[, 1]] == "Frontal" & REG[ut64[, 2]] == "Frontal"
  list(pops = list(Control = gen(rep(0.70, 5)), Patient = gen(c(level, rep(0.70, 4)))), truth = truth)
}
## ---- Example 3 (same code as ../figura_distancia_anat/common.R)
load_montage <- function(n_elec) {
  e <- read.csv(sprintf("data/electrodes_%d.csv", n_elec))
  coords <- as.matrix(e[, c("x", "y", "z")]); D <- as.matrix(dist(coords))
  region <- character(nrow(coords))
  for (i in seq_len(nrow(coords))) { x <- coords[i, 1]; y <- coords[i, 2]; z <- coords[i, 3]
    region[i] <- if (y > 0.3) "Frontal" else if (y < -0.5) "Occipital" else if (z > 0.7) "Central"
      else if (x < -0.5 && abs(y) < 0.5) "Left Temporal" else if (x > 0.5 && abs(y) < 0.5) "Right Temporal"
      else if (y > 0) "Frontal" else if (abs(x) > abs(y)) (if (x < 0) "Left Temporal" else "Right Temporal") else "Occipital" }
  list(D = D, regions = region, frontal_idx = which(region == "Frontal"))
}
M64 <- load_montage(64)
make_dist <- function(n, level) {
  M <- M64
  graph <- function(lf) { P <- exp(-1.5 * M$D)
    for (i in M$frontal_idx) { P[i, ] <- exp(-lf * M$D[i, ]); P[, i] <- P[i, ] }
    diag(P) <- 0; adj <- matrix(0L, 64, 64); adj[ut64] <- rbinom(nrow(ut64), 1, P[ut64]); adj + t(adj) }
  truth <- if (level == 1.5) rep(FALSE, nrow(ut64)) else (ut64[, 1] %in% M$frontal_idx) | (ut64[, 2] %in% M$frontal_idx)
  list(pops = list(Control = lapply(seq_len(n), function(i) graph(1.5)), Patient = lapply(seq_len(n), function(i) graph(level))), truth = truth)
}
make_data <- function(ex, n, level) switch(ex, iso = make_iso(n, level), block = make_block(n, level), dist = make_dist(n, level))

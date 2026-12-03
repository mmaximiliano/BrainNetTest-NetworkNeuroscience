## =============================================================================
## common.R -- random altered edges. Networks of N = 64 nodes; every edge is an
## independent Bernoulli variable with probability 0.20 in both groups, except
## K altered edges, chosen uniformly at random among the 2016 possible edges in
## every simulation (so they may share nodes and form connected components of
## any size), whose probability is P1 in the second group. Same background,
## group sizes and methods as Example 1 (isolated altered edges), where the K
## altered edges share no node.
## =============================================================================
N_NODES <- 64; N_GROUP <- 100; P0 <- 0.20
gen_graphs <- function(P) lapply(seq_len(N_GROUP), function(i) {
  A <- matrix(0L, N_NODES, N_NODES); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) })
## returns the populations and the indices (edge_index order) of the altered edges
make_random <- function(K, P1) {
  ut <- edge_index(N_NODES); alt <- sort(sample.int(nrow(ut), K))
  Pc <- matrix(P0, N_NODES, N_NODES); Pp <- Pc
  Pp[ut[alt, , drop = FALSE]] <- P1; Pp[ut[alt, 2:1, drop = FALSE]] <- P1
  list(pops = list(Group1 = gen_graphs(Pc), Group2 = gen_graphs(Pp)), alt = alt)
}
## connected components formed by the altered edges alone: size (in edges) of the
## component that contains each altered edge
altered_component_sizes <- function(alt) {
  ut <- edge_index(N_NODES); ce <- component_extents(alt, ut, N_NODES)
  ce$sizes[ce$memb_edge]
}

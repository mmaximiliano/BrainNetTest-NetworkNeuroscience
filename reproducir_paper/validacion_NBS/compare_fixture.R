# Run from validacion_NBS after generating the reference fixture with Python.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript compare_fixture.R reference.json")
source("../figura_bloques_v6/methods.R")
cases <- jsonlite::fromJSON(args[1], simplifyDataFrame = FALSE)

for (fixture in cases) {
  n <- fixture$n_nodes
  n1 <- fixture$n_per_group
  graphs <- lapply(seq_len(nrow(fixture$edges)), function(i) {
    graph <- matrix(0L, n, n)
    graph[upper.tri(graph)] <- fixture$edges[i, ]
    graph + t(graph)
  })
  groups <- list(graphs[seq_len(n1)], graphs[n1 + seq_len(n1)])
  # bctpy reorders subjects; run_nbs() reassigns labels to their original rows.
  # order() supplies the inverse permutation with R's one-based indexing.
  permutations <- lapply(seq_len(nrow(fixture$subject_orders)), function(i) {
    order(fixture$subject_orders[i, ])
  })
  detected <- run_nbs(groups, thr_p = fixture$primary_p, perms = permutations, details = TRUE)[[1]]
  details <- attr(detected, "details")
  membership <- integer(length(detected))
  for (members in split(details$sup, details$memb_edge)) {
    membership[members] <- min(members)
  }
  edge_p <- rep(1, length(detected))
  edge_p[details$sup] <- details$comp_p[details$memb_edge]
  stopifnot(identical(membership, as.integer(fixture$membership)),
            identical(edge_p, as.numeric(fixture$edge_p)),
            identical(as.logical(detected), fixture$edge_p < 0.05),
            identical(as.numeric(details$max_null), as.numeric(fixture$max_null)))
  cat(sprintf("%s: components = %d, declared edges = %d, matching permutation maxima = %d\n",
              fixture$case, length(unique(details$memb_edge)), sum(detected), length(permutations)))
}

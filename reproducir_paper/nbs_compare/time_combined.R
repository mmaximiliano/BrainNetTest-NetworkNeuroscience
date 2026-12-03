## time_combined.R -- running time of identify_critical_links() (original test)
## and of the combined-test prototype on the same data, B = 1000.
## Cases: first data set of the distance-based example (Example 2, 128 nodes,
## about 4500 edges removed: the most demanding case) and one altered edge in
## networks with 128 and 64 nodes. Usage: Rscript time_combined.R
suppressPackageStartupMessages(library(BrainNetTest)); source("bnt_extreme.R")
src <- readLines("eval_extreme.R")
eval(parse(text = src[grep("^  electrodes <- read.csv", src):grep("^  frontal_idx <- which", src)]))
eval(parse(text = src[grep("^  generate_distance_graph <- function", src) + 0:6]))
gen <- function(P) lapply(1:100, function(i) { p <- nrow(P); A <- matrix(0L, p, p); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) })
tm <- function(pops, label) {
  t0 <- Sys.time(); a <- suppressWarnings(identify_critical_links(pops, alpha = 0.05, n_permutations = 1000, seed = 1)); t1 <- Sys.time()
  b <- bnt_extreme(pops, 0.05, 1000, seed = 1, variants = "Comb"); t2 <- Sys.time()
  cat(sprintf("%-26s original %5.1f s (%4d edges) | combined %5.1f s (%4d edges)\n", label,
    as.numeric(t1 - t0, units = "secs"), NROW(a$critical_edges), as.numeric(t2 - t1, units = "secs"), nrow(b$Comb$critical))) }
set.seed(456); tm(list(lapply(1:100, function(i) generate_distance_graph(D_ex2, 1.5)),
                       lapply(1:100, function(i) generate_distance_graph(D_ex2, 1.5, frontal_idx, 0.75))), "Example 2 (128 nodes)")
set.seed(9);  P0 <- matrix(0.2, 128, 128); P1 <- P0; P1[5, 77] <- P1[77, 5] <- 0.7; tm(list(gen(P0), gen(P1)), "single edge (128 nodes)")
set.seed(10); P0 <- matrix(0.2, 64, 64);   P1 <- P0; P1[5, 33] <- P1[33, 5] <- 0.7; tm(list(gen(P0), gen(P1)), "single edge (64 nodes)")

## =============================================================================
## eval_extreme.R -- BrainNetTest (package statistic) vs the two prototypes that
## also use extreme edges (BNT+max, aSPU), plus Fisher+BH (FDR) as reference,
## on the SAME data sets as the earlier studies:
##   single   <nodes> <P1>   one altered edge (single_edge.R seeds)
##   isolated <nodes> <K>    K isolated edges (64: showcase_nbs.R; 128: isolated_p128.R seeds)
##   ex1 <effect> | ex2 <effect>   paper examples (nbs_effect_sweep.R data streams)
##   null <nodes>            no difference, Erdos-Renyi 0.20 (showcase_nbs.R seeds), 100 sims
## Usage: Rscript eval_extreme.R <mode> <a> [<b>] [n_sims]
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); MODE <- args[1]
source("methods.R"); source("bnt_extreme.R")
RES_DIR <- Sys.getenv("RES_DIR", "results_extreme")
VARIANTS <- strsplit(Sys.getenv("VARIANTS", "BNT,BNT+max,aSPU"), ",")[[1]]
dir.create(RES_DIR, showWarnings = FALSE)
N_GROUP <- 100; B <- 1000
genP <- function(P) { p <- nrow(P); lapply(seq_len(N_GROUP), function(i) {
  A <- matrix(0L, p, p); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) }) }
pos <- function(ce) { i <- pmin(ce$node1, ce$node2); j <- pmax(ce$node1, ce$node2); (j - 1) * (j - 2) / 2 + i }
rows <- list()
OUT_FILE <- file.path(RES_DIR, paste0(switch(MODE,
  single = sprintf("single_p%d_P%.2f", as.integer(args[2]), as.numeric(args[3])),
  isolated = sprintf("isolated_p%d_K%d", as.integer(args[2]), as.integer(args[3])),
  null = sprintf("null_p%d", as.integer(args[2])),
  ex1 = sprintf("ex1_%.2f", as.numeric(args[2])), ex2 = sprintf("ex2_%.2f", as.numeric(args[2]))), ".csv"))
## resume: keep simulations already saved in OUT_FILE and skip them; in the
## paper examples (ex1, ex2) the skipped permutation draws are replayed so that
## the data stream of the following simulations is unchanged
DONE <- integer(0)
if (file.exists(OUT_FILE)) { old <- read.csv(OUT_FILE, check.names = FALSE)
  DONE <- unique(old$sim); rows[[1]] <- old
  cat("resuming:", length(DONE), "simulations already in", OUT_FILE, "\n") }
record <- function(tag, b, pops, truth, seed) {
  if (b %in% DONE) { if (MODE %in% c("ex1", "ex2")) { set.seed(seed); invisible(replicate(B, sample.int(sum(lengths(pops))))) }
    return(invisible(NULL)) }
  res <- bnt_extreme(pops, 0.05, B, seed = seed, variants = VARIANTS)
  E <- length(truth); dets <- list()
  for (v in names(res)) { d <- logical(E); if (nrow(res[[v]]$critical)) d[pos(res[[v]]$critical)] <- TRUE; dets[[v]] <- d }
  rng <- .Random.seed
  dets[["FDR"]] <- run_fdr(fisher_pvalues(pops))
  assign(".Random.seed", rng, envir = .GlobalEnv)
  for (v in names(dets)) { d <- dets[[v]]
    rows[[length(rows) + 1]] <<- data.frame(tag, sim = b, method = v,
      global_p = if (v %in% names(res)) res[[v]]$global_p else NA, true_pos = sum(d & truth),
      false_pos = sum(d & !truth), tpr = if (any(truth)) mean(d[truth]) else NA,
      any_detected = as.numeric(any(d))) }
  if (exists("OUT_FILE")) write.csv(do.call(rbind, rows), OUT_FILE, row.names = FALSE)   # save after every sim
  cat(sprintf("%s sim %d: %s\n", paste(unlist(tag), collapse = " "), b, paste(sprintf("%s %d/%d", names(dets),
    sapply(dets, function(d) sum(d & truth)), sapply(dets, function(d) sum(d & !truth))), collapse = " | ")))
}

if (MODE == "single") {
  p <- as.integer(args[2]); P1 <- as.numeric(args[3]); NS <- if (length(args) >= 4) as.integer(args[4]) else 30
  ut <- edge_index(p)
  for (b in seq_len(NS)) {
    seed <- 30000 + 1000 * p + b; set.seed(seed)                       # as single_edge.R
    e <- sample(nrow(ut), 1); Pc <- matrix(0.20, p, p); Pp <- Pc
    Pp[ut[e, 1], ut[e, 2]] <- Pp[ut[e, 2], ut[e, 1]] <- P1
    set.seed(seed + round(1000 * P1)); pops <- list(genP(Pc), genP(Pp))
    record(list(mode = MODE, nodes = p, param = P1), b, pops, seq_len(nrow(ut)) == e, seed)
  }
  out <- sprintf("single_p%d_P%.2f", p, P1)
} else if (MODE == "isolated") {
  p <- as.integer(args[2]); K <- as.integer(args[3]); NS <- if (length(args) >= 4) as.integer(args[4]) else 30
  for (b in seq_len(NS)) {
    seed <- if (p == 64) 100 * K + b else 20000 + 100 * K + b; set.seed(seed)
    nodes <- sample(p); alt <- matrix(FALSE, p, p)
    pr <- matrix(nodes[1:(2 * K)], ncol = 2, byrow = TRUE); alt[pr] <- TRUE; alt <- alt | t(alt)
    Pc <- matrix(0.20, p, p); Pp <- Pc; Pp[alt] <- 0.55
    pops <- list(genP(Pc), genP(Pp))
    record(list(mode = MODE, nodes = p, param = K), b, pops, alt[upper.tri(alt)], seed)
  }
  out <- sprintf("isolated_p%d_K%d", p, K)
} else if (MODE == "null") {
  p <- as.integer(args[2]); NS <- if (length(args) >= 3) as.integer(args[3]) else 100
  for (b in seq_len(NS)) {
    seed <- 1e4 + 100 * p + b; set.seed(seed); Pc <- matrix(0.20, p, p)
    pops <- list(genP(Pc), genP(Pc))
    record(list(mode = MODE, nodes = p, param = 0), b, pops, rep(FALSE, p * (p - 1) / 2), seed)
  }
  out <- sprintf("null_p%d", p)
} else if (MODE == "ex1") {
  EFFECT <- as.numeric(args[2]); cs <- c(15, 10, 12, 12, 15); nc <- rep(1:5, cs); ut <- edge_index(64)
  truth <- nc[ut[, 1]] == 1 & nc[ut[, 2]] == 1
  seed0 <- 123; set.seed(seed0)
  for (b in seq_len(if (length(args) >= 3) as.integer(args[3]) else 30)) {
    ctrl <- generate_category_graphs(n_graphs = 100, n_nodes = 64, n_communities = 5,
      community_sizes = cs, base_intra_prob = rep(0.70, 5), base_inter_prob = 0.05,
      intra_prob_variation = 0.02, inter_prob_variation = 0.01)
    dis <- generate_category_graphs(n_graphs = 100, n_nodes = 64, n_communities = 5,
      community_sizes = cs, base_intra_prob = c(EFFECT, 0.70, 0.70, 0.70, 0.70), base_inter_prob = 0.05,
      intra_prob_variation = 0.02, inter_prob_variation = 0.01)
    record(list(mode = MODE, nodes = 64, param = EFFECT), b, list(ctrl, dis), truth, seed0 + b)
  }
  out <- sprintf("ex1_%.2f", EFFECT)
} else if (MODE == "ex2") {
  EFFECT <- as.numeric(args[2])
  electrodes <- read.csv("data/maxi_128_3D_electrodos.csv")
  coords <- as.matrix(electrodes[, c("x", "y", "z")]); D_ex2 <- as.matrix(dist(coords))
  region <- apply(coords, 1, function(v) { x <- v[1]; y <- v[2]; z <- v[3]
    if (y > 0.3) "Frontal" else if (y < -0.5) "Occipital" else if (z > 0.7) "Central"
    else if (x < -0.5 && abs(y) < 0.5) "Left Temporal" else if (x > 0.5 && abs(y) < 0.5) "Right Temporal"
    else if (y > 0) "Frontal" else if (abs(x) > abs(y)) { if (x < 0) "Left Temporal" else "Right Temporal" }
    else "Occipital" })
  frontal_idx <- which(region == "Frontal")
  generate_distance_graph <- function(D, lambda, frontal_idx = NULL, lambda_frontal = NULL) {
    n <- nrow(D); P <- exp(-lambda * D); diag(P) <- 0
    if (!is.null(frontal_idx) && !is.null(lambda_frontal)) for (i in frontal_idx) {
      P[i, ] <- exp(-lambda_frontal * D[i, ]); P[, i] <- P[i, ]; P[i, i] <- 0 }
    adj <- matrix(0L, n, n); ut <- which(upper.tri(adj), arr.ind = TRUE)
    adj[ut] <- rbinom(nrow(ut), 1, P[ut]); adj + t(adj)
  }
  ut <- edge_index(128); truth <- (ut[, 1] %in% frontal_idx) | (ut[, 2] %in% frontal_idx)
  seed0 <- 456; set.seed(seed0)
  for (b in seq_len(if (length(args) >= 3) as.integer(args[3]) else 30)) {
    ctrl <- lapply(1:100, function(i) generate_distance_graph(D_ex2, 1.5))
    dis  <- lapply(1:100, function(i) generate_distance_graph(D_ex2, 1.5, frontal_idx, EFFECT))
    record(list(mode = MODE, nodes = 128, param = EFFECT), b, list(ctrl, dis), truth, seed0 + b)
  }
  out <- sprintf("ex2_%.2f", EFFECT)
}
write.csv(do.call(rbind, rows), file.path(RES_DIR, paste0(out, ".csv")), row.names = FALSE)
cat("done\n")

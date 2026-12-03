## summarize_accuracy.R -- Table S4 (version 8): TPR / FPR of the scaled block model
## without per-graph variation, from results_a (N = 32, 64, 128), results_b (N = 256,
## n = 50, 100; package) and results_lowmem (N = 256, n = 200; bounded-memory replica,
## identical to the package on N = 256, n = 100). Writes accuracy_v8.csv.
a <- read.csv("results_a/benchmark_sbm_results.csv"); b <- read.csv("results_b/benchmark_sbm_results.csv")
l <- read.csv("results_lowmem/benchmark_N256_n200.csv")
x <- rbind(a[, c("n_nodes", "n_per_group", "replicate", "k_removed", "tpr", "fpr")], b[, c("n_nodes", "n_per_group", "replicate", "k_removed", "tpr", "fpr")], l[, c("n_nodes", "n_per_group", "replicate", "k_removed", "tpr", "fpr")])
s <- do.call(rbind, lapply(split(x, list(x$n_nodes, x$n_per_group), drop = TRUE), function(z) data.frame(N = z$n_nodes[1], n = z$n_per_group[1],
  n_rep = nrow(z), tpr = mean(z$tpr), fpr = mean(z$fpr), max_fpr = max(z$fpr), any_fp = sum(z$fpr > 0), k = mean(z$k_removed))))
s <- s[order(s$N, s$n), ]; write.csv(s, "accuracy_v8.csv", row.names = FALSE); print(s, digits = 3, row.names = FALSE)

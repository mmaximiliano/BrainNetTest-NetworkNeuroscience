# Isolated-edge localization results for Figures 2B–C and S4 (100 networks per group).
files <- list.files("results", pattern = "^n100_p[0-9]+_K[0-9]+_P[0-9.]+\\.csv$",
                    full.names = TRUE)
stopifnot(length(files) > 0L)
replicates <- do.call(rbind, lapply(files, read.csv))
methods <- c("BrainNetTest original", "BrainNetTest combined", "FDR", "NBS")
replicates <- subset(replicates, method %in% methods & (method != "NBS" | level == 0.01))
# A replicate with no discoveries contributes zero to the mean false discovery proportion.
discoveries <- replicates$true_pos + replicates$false_pos
replicates$fdp <- ifelse(discoveries > 0, replicates$false_pos / discoveries, 0)

summarize_condition <- function(x) {
  n <- nrow(x)
  data.frame(nodes = x$nodes[1], K = x$K[1], P1 = x$P1[1], method = x$method[1],
             n_sims = n, tpr = mean(x$tpr), tpr_se = sd(x$tpr) / sqrt(n),
             fdr = mean(x$fdp), fdr_se = sd(x$fdp) / sqrt(n))
}
groups <- split(replicates, replicates[c("nodes", "K", "P1", "method")], drop = TRUE)
results <- do.call(rbind, lapply(groups, summarize_condition))
results <- results[order(results$nodes, results$P1, results$K, match(results$method, methods)), ]
results$method[results$method == "FDR"] <- "Fisher + BH (q = 0.05)"
results$method[results$method == "NBS"] <- "NBS p<0.01"
write.csv(results, "figure_isolated_bh_n100_data.csv", row.names = FALSE)

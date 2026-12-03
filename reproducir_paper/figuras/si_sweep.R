## =============================================================================
## si_sweep.R -- identification as the effect weakens (bars, mean and 95% CI over
## 30 simulations): block model without per-graph variation (../figura_bloques_v6/results_ident/blocks_*) and
## distance model with 64 electrodes (anatomical frame, ../figura_distancia_anat/
## results_ident/m64_*). -> si_sweep.pdf/.png, si_sweep_data.csv
## =============================================================================
source("helpers.R")
rd <- function(dir, model, effect) { x <- read.csv(file.path(dir, "metrics.csv")); x$model <- model; x$effect <- effect; x }
b <- do.call(rbind, lapply(c(0.40, 0.50, 0.55, 0.60), function(e) rd(sprintf("../figura_bloques_v6/results_ident/blocks_%.2f", e), "blocks", e)))
d <- do.call(rbind, lapply(c(0.75, 1.00, 1.15, 1.25), function(e) rd(sprintf("../figura_distancia_anat/results_ident/m64_%.2f", e), "distance64", e)))
x <- rbind(b[, c("model", "effect", "sim", "method", "tpr", "fdp")], d[, c("model", "effect", "sim", "method", "tpr", "fdp")])
x <- subset(x, method %in% ID_LEV)
s <- do.call(rbind, lapply(split(x, list(x$model, x$effect, x$method), drop = TRUE), function(z) data.frame(model = z$model[1], effect = z$effect[1],
  method = z$method[1], tpr = mean(z$tpr), tpr_se = sd(z$tpr) / sqrt(nrow(z)), fdr = mean(z$fdp), fdr_se = sd(z$fdp) / sqrt(nrow(z)))))
write.csv(s, "si_sweep_data.csv", row.names = FALSE)
s$Method <- factor(s$method, levels = ID_LEV, labels = ID_LAB); s$Level <- factor(sprintf("%.2f", s$effect))
dodge <- position_dodge(width = 0.85)
panel <- function(m, var, se, ylab, xlab, lim) { z <- s[s$model == m, ]
  ggplot(z, aes(Level, .data[[var]], fill = Method)) + geom_col(position = dodge, width = 0.82) +
    geom_errorbar(aes(ymin = ifelse(.data[[se]] > 0, pmax(.data[[var]] - 1.96 * .data[[se]], 0), NA), ymax = ifelse(.data[[se]] > 0, pmin(.data[[var]] + 1.96 * .data[[se]], 1), NA)),
                  position = dodge, width = 0.3, linewidth = 0.25, na.rm = TRUE) +
    scale_fill_manual(values = setNames(ID_PAL, ID_LAB), name = NULL) + scale_y_continuous(limits = lim, expand = expansion(mult = c(0, 0.02))) +
    labs(x = xlab, y = ylab) + base_theme }
xb <- "Intra-frontal edge probability in group 2 (0.70 in group 1)"; xd <- expression("Frontal decay rate "*lambda[F]*" in group 2 (1.5 in group 1)")
tA <- "Proportion of altered edges\ndetected (TPR)"; tB <- "Proportion of declared edges\nthat are false (FDR)"
g <- (panel("blocks", "tpr", "tpr_se", tA, xb, c(0, 1)) | panel("blocks", "fdr", "fdr_se", tB, xb, c(0, 0.6))) /
     (panel("distance64", "tpr", "tpr_se", tA, xd, c(0, 1)) | panel("distance64", "fdr", "fdr_se", tB, xd, c(0, 0.6))) +
     plot_layout(guides = "collect") + plot_annotation(tag_levels = list(c("(A)", "(B)", "(C)", "(D)"))) & theme(legend.position = "top")
save_fig(g, "si_sweep", 174, 120)
print(s[order(s$model, s$effect, s$method), c("model", "effect", "method", "tpr", "fdr")], digits = 3, row.names = FALSE)

## =============================================================================
## si_null.R -- behaviour under the null hypothesis, block model (64 nodes, 500
## simulations, no per-graph variation; ../figura_bloques_v6/results_null) and distance model with 64
## electrodes (anatomical frame, 300 simulations; ../figura_distancia_anat/results_null).
## (A) family-wise error rate against the nominal level; (B) edges declared when an
## error occurs. Writes si_null_summary.csv and si_null.pdf/.png.
## =============================================================================
source("helpers.R"); source("../figura_distancia_anat/methods.R")
QS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10)
src <- c(blocks = "../figura_bloques_v6/results_null/blocks_0.70", distance64 = "../figura_distancia_anat/results_null/m64_1.50")
rows <- list()
for (m in names(src)) { r <- readRDS(file.path(src[[m]], "curves_raw.rds")); S <- length(r$paths)
  add <- function(method, param, counts) { a <- counts > 0; ci <- binom.test(sum(a), S)$conf.int
    rows[[length(rows) + 1]] <<- data.frame(model = m, n_sims = S, method = method, param = param, fwer = mean(a),
      fwer_lo = ci[1], fwer_hi = ci[2], edges_if_error = if (any(a)) mean(counts[a]) else NA, max_edges = max(counts)) }
  for (v in c("original", "combined")) for (a in r$alphas) add(paste("BrainNetTest", v), a, vapply(r$paths, function(P) k_from_path(P[[v]], a), integer(1)))
  for (q in QS) add("Fisher + BH", q, colSums(apply(r$pvals, 2, p.adjust, method = "BH") < q))
  for (k in seq_along(r$nbs_thr)) add(sprintf("NBS p<%g", r$nbs_thr[k]), 0.05, colSums(r$nbs[[k]])) }
ns <- do.call(rbind, rows); write.csv(ns, "si_null_summary.csv", row.names = FALSE)
ns$Model <- factor(ns$model, levels = names(src), labels = c("Block model, 64 nodes", "Distance model, 64 electrodes"))
pal <- c("BrainNetTest, original" = "#9ec5ee", "BrainNetTest, combined" = "#1f5fae", "Fisher + BH" = "#3f9b5a", "NBS" = "#e0712c")
ns$Method <- factor(ifelse(grepl("^NBS", ns$method), "NBS", sub("BrainNetTest ", "BrainNetTest, ", ns$method)), levels = names(pal))
cur <- subset(ns, Method != "NBS"); nb <- subset(ns, method %in% c("NBS p<0.05", "NBS p<0.01", "NBS p<0.001"))
nb$x <- 0.05 * c("NBS p<0.05" = 0.85, "NBS p<0.01" = 1, "NBS p<0.001" = 1.17)[nb$method]
gA <- ggplot(cur, aes(param, fwer, colour = Method)) + geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(ymin = fwer_lo, ymax = fwer_hi), width = 0, linewidth = 0.3, position = position_dodge(width = 0.08)) +
  geom_line(linewidth = 0.4, position = position_dodge(width = 0.08)) + geom_point(size = 0.9, position = position_dodge(width = 0.08)) +
  geom_errorbar(data = nb, aes(x, ymin = fwer_lo, ymax = fwer_hi), width = 0, linewidth = 0.3) +
  geom_point(data = nb, aes(x, fwer, shape = method == "NBS p<0.01"), size = 1.4) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") + facet_grid(. ~ Model) +
  scale_colour_manual(values = pal, name = NULL) + scale_x_log10(breaks = c(0.001, 0.01, 0.1), labels = c("0.001", "0.01", "0.1")) +
  scale_y_continuous(limits = c(0, 0.16), breaks = seq(0, 0.15, 0.05)) +
  labs(x = expression("Nominal level ("*alpha*" or "*italic(q)*")"), y = "Family-wise error rate\n(any edge declared)") + base_theme + theme(legend.position = "top")
def <- subset(ns, (grepl("BrainNetTest", method) & param == 0.05) | (method == "Fisher + BH" & param == 0.05) | method == "NBS p<0.01")
gB <- ggplot(def, aes(Method, edges_if_error, fill = Method)) + geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(is.na(edges_if_error), "none", formatC(edges_if_error, format = "f", digits = 1))), vjust = -0.3, size = 2) +
  facet_grid(. ~ Model) + scale_fill_manual(values = pal, guide = "none") + scale_y_log10(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Edges declared when an\nerror occurs (mean)") + base_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig((gA / gB) + plot_annotation(tag_levels = list(c("(A)", "(B)"))), "si_null", 150, 120)
print(subset(ns, (grepl("BrainNetTest", method) & param %in% c(0.01, 0.05)) | (method == "Fisher + BH" & param == 0.05) | grepl("NBS", method))[, c("model","method","param","n_sims","fwer","fwer_lo","fwer_hi","edges_if_error")], digits = 3, row.names = FALSE)

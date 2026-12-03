## =============================================================================
## si_curves.R -- TPR against FDR for every method over its tuning range: block model
## (no per-graph variation; ../figura_bloques_v6/curves_summary.csv) and distance model with 64 electrodes
## (anatomical frame, ../figura_distancia_anat/curves_summary.csv). Large symbols:
## defaults (alpha = 0.05, q = 0.05, p < 0.01); open triangle: alpha = 0.01.
## =============================================================================
source("helpers.R")
b <- subset(read.csv("../figura_bloques_v6/curves_summary.csv"), model == "blocks")[, c("model", "effect", "method", "param", "tpr", "fdr")]
d <- subset(read.csv("../figura_distancia_anat/curves_summary.csv"), model == "m64")[, c("model", "effect", "method", "param", "tpr", "fdr")]
d$model <- "distance64"; cs <- rbind(b, d)
lev <- c("BrainNetTest combined", "Fisher + BH", "NBS"); lab <- c("BrainNetTest, combined (alpha)", "Fisher + BH (q)", "NBS (primary threshold)")
pal <- c("#1f5fae", "#3f9b5a", "#e0712c")
z <- subset(cs, method %in% lev); z$Method <- factor(z$method, levels = lev, labels = lab)
z$Model <- factor(z$model, levels = c("blocks", "distance64"), labels = c("Block, 64 nodes", "Distance, 64 electrodes"))
z$Level <- with(z, ave(effect, model, FUN = function(e) match(e, sort(unique(e)))))
z$Effect <- factor(z$Level, levels = 1:4, labels = c("Strongest (paper example)", "Weaker", "Weaker still", "Weakest"))
z <- z[order(z$model, z$effect, z$method, z$fdr), ]
def <- subset(z, (method == "BrainNetTest combined" & param == 0.05) | (method == "Fisher + BH" & param == 0.05) | (method == "NBS" & param == 0.01))
a01 <- subset(z, method == "BrainNetTest combined" & param == 0.01)
lbl <- unique(z[, c("Model", "Effect", "model", "effect")])
lbl$text <- ifelse(lbl$model == "blocks", sprintf("p[2] == %.2f", lbl$effect), sprintf("lambda[F] == %.2f", lbl$effect))
g <- ggplot(z, aes(fdr, tpr, colour = Method)) + geom_path(linewidth = 0.4) + geom_point(size = 0.7) +
  geom_point(data = def, size = 2.2, show.legend = FALSE) + geom_point(data = a01, shape = 2, size = 2.2, stroke = 0.6, show.legend = FALSE) +
  geom_text(data = lbl, aes(x = 0.6, y = 0.05, label = text), parse = TRUE, inherit.aes = FALSE, hjust = 1, size = 2.2) +
  facet_grid(Model ~ Effect) + scale_colour_manual(values = setNames(pal, lab), name = NULL) +
  scale_x_continuous(limits = c(0, 0.6), breaks = c(0, 0.2, 0.4, 0.6)) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Proportion of declared edges that are false (FDR)", y = "Proportion of altered edges detected (TPR)") + base_theme +
  theme(legend.position = "top", panel.spacing = unit(2.5, "mm"))
save_fig(g, "si_curves", 174, 95)

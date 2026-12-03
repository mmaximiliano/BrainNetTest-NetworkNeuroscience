## =============================================================================
## fig_summary.R -- Supporting Information Figure S12 (version 7; Figure 2 of version 5): detection power of every global test in
## the seven simulated scenarios (version 7 adds random altered edges, K = 32,
## ../figura_aristas_azar/power_summary.csv), summarised by the mean power over the alternatives
## simulated in each scenario (all levels except the null hypothesis).
## (A) mean power per scenario and test; (B) mean power relative to the best test
## of each scenario, with the worst case of each test.
## Data: ../figura_potencia_global/power_summary.csv (isolated), ../figura_bloques_v6/
## power_summary.csv (block model without per-graph variation) and
## ../figura_distancia_anat/power_summary.csv (distance, anatomical frame).
## Output: fig_summary.pdf/.png, fig_summary_data.csv
## =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
a <- read.csv("../figura_potencia_global/power_summary.csv"); b <- read.csv("../figura_distancia_anat/power_summary.csv")
bl <- read.csv("../figura_bloques_v6/power_summary.csv")
ra <- read.csv("../figura_aristas_azar/power_summary.csv")
d <- rbind(a[a$model %in% c("isolated64_K2", "isolated64_K8"), names(b)], ra[ra$model == "random64_K32", names(b)], bl[, names(b)], b)
TESTS <- c("BrainNetTest, T (original)", "BrainNetTest, combined", "minP (U alone)", "Fisher + BH, calibrated q", "NBS p<0.05", "NBS p<0.01")
LAB <- c("BrainNetTest, original (T)", "BrainNetTest, combined", "minP (most significant edge)",
         "Fisher + BH (q calibrated)", "NBS (p < 0.05)", "NBS (p < 0.01)")
PAL <- c("#9ec5ee", "#1f5fae", "#8c6bb1", "#3f9b5a", "#e0712c", "#e0712c"); SHP <- c(16, 16, 16, 16, 1, 16)
SC <- c(isolated64_K2 = "Isolated edges, K = 2", isolated64_K8 = "Isolated edges, K = 8", random64_K32 = "Random edges, K = 32", blocks = "Connected block",
        distance32 = "Distance model, 32 electrodes", distance64 = "Distance model, 64 electrodes",
        distance128 = "Distance model, 128 electrodes")
d <- d[d$test %in% TESTS & !d$null & d$model %in% names(SC), ]
m <- aggregate(rate ~ model + test, d, mean); nl <- aggregate(level ~ model, unique(d[, c("model", "level")]), length)
m$best <- ave(m$rate, m$model, FUN = max); m$rel <- m$rate / m$best
m$Scenario <- factor(SC[m$model], levels = rev(SC)); m$Test <- factor(LAB[match(m$test, TESTS)], levels = LAB)
write.csv(merge(m[, c("model", "test", "rate", "best", "rel")], setNames(nl, c("model", "n_levels"))), "fig_summary_data.csv", row.names = FALSE)
base <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        axis.text = element_text(colour = "black", size = 6.3), plot.tag = element_text(face = "bold", size = 8),
        legend.text = element_text(size = 6.3), legend.key.size = unit(3, "mm"), legend.position = "bottom",
        panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey90"))
gA <- ggplot(m, aes(rate, Scenario, colour = Test, shape = Test)) +
  geom_point(size = 1.9, stroke = 0.6, position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = setNames(PAL, LAB), name = NULL) + scale_shape_manual(values = setNames(SHP, LAB), name = NULL) +
  scale_x_continuous(limits = c(0, 0.65), breaks = seq(0, 0.6, 0.2), expand = expansion(mult = c(0.01, 0.03))) +
  labs(x = "Mean power (averaged over\nthe alternatives of each scenario)", y = NULL) + base +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE))
worst <- aggregate(rel ~ Test, m, min)
gB <- ggplot(m, aes(Test, rel, colour = Test, shape = Test)) +
  geom_col(data = worst, aes(Test, rel), inherit.aes = FALSE, fill = "grey88", width = 0.62) +
  geom_point(size = 1.5, stroke = 0.5, position = position_jitter(width = 0.15, height = 0, seed = 2)) +
  scale_colour_manual(values = setNames(PAL, LAB), guide = "none") + scale_shape_manual(values = setNames(SHP, LAB), guide = "none") +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_x_discrete(limits = rev(LAB), labels = rev(sprintf("%s  [%.2f]", c("BrainNetTest, original (T)", "BrainNetTest, combined", "minP", "Fisher + BH (q calibrated)", "NBS (p < 0.05)", "NBS (p < 0.01)"), worst$rel[match(LAB, worst$Test)]))) +
  coord_flip() + labs(x = NULL, y = "Mean power relative to the best test\n(bar and [ ]: worst scenario)") + base +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey90"))
g <- (gA | gB) + plot_layout(widths = c(1.15, 1), guides = "collect") + plot_annotation(tag_levels = list(c("(A)", "(B)"))) &
  theme(legend.position = "bottom")
W <- 178 / 25.4; H <- 90 / 25.4
cairo_pdf("fig_summary.pdf", width = W, height = H, family = "Helvetica"); print(g); invisible(dev.off())
ggsave("fig_summary.png", g, width = W, height = H, dpi = 300, bg = "white")
print(reshape(m[, c("model", "test", "rel")], idvar = "model", timevar = "test", direction = "wide"), digits = 2)
print(worst, digits = 2); print(nl)

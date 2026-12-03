## combined_figure.R -- original vs combined BrainNetTest test (Fisher-based local
## statistic) and FDR, from eval_extreme.R run with VARIANTS=BNT,Comb RES_DIR=results_comb
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
RES_DIR <- Sys.getenv("RES_DIR", "results_comb"); FIG <- Sys.getenv("FIG_NAME", "combined_test")
d <- do.call(rbind, lapply(list.files(RES_DIR, "^(single|isolated|null|ex1|ex2)_.*\\.csv$", full.names = TRUE), read.csv))
lev <- c("BNT", "Comb", "FDR")
lab <- c("BrainNetTest, original test", "BrainNetTest, combined test", "FDR (Fisher + BH)")
pal <- c("#9ec5ee", "#1f5fae", "#2e7d32")
d$Method <- factor(d$method, levels = lev)
summ <- function(x) { tp <- sum(x$true_pos); fp <- sum(x$false_pos); n <- nrow(x)
  k <- sum(x$any_detected); ci <- binom.test(k, n)$conf.int
  data.frame(mode = x$mode[1], nodes = x$nodes[1], param = x$param[1], Method = x$Method[1], n_sims = n,
             tpr = mean(x$tpr), tpr_se = sd(x$tpr) / sqrt(n), fdp = if (tp + fp) fp / (tp + fp) else NA,
             tp = tp / n, fp = fp / n, any = k / n, lo = ci[1], hi = ci[2],
             any_false = mean(x$false_pos > 0)) }
s <- do.call(rbind, lapply(split(d, list(d$mode, d$nodes, d$param, d$Method), drop = TRUE), summ))
s <- s[order(s$mode, s$nodes, s$param, s$Method), ]
write.csv(s, file.path(RES_DIR, "summary.csv"), row.names = FALSE)

dodge <- position_dodge(width = 0.85)
fs <- scale_fill_manual(values = pal, labels = lab, name = NULL, drop = FALSE)
base <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(colour = "black", size = 6.5), strip.background = element_blank(),
        strip.text = element_text(size = 7, face = "bold"), plot.tag = element_text(face = "bold", size = 9),
        legend.position = "top", legend.text = element_text(size = 7), legend.key.size = unit(3, "mm"),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25))
yl <- scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02)))
netlab <- function(p) factor(sprintf("%d nodes", p), levels = sprintf("%d nodes", sort(unique(p))))

## (a) one altered edge: detection
a <- s[s$mode == "single", ]; a$Net <- netlab(a$nodes); a$x <- factor(sprintf("%.2f", a$param))
gA <- ggplot(a, aes(x, tpr, fill = Method)) + geom_col(position = dodge, width = 0.8) +
  geom_errorbar(aes(ymin = pmax(tpr - 1.96 * tpr_se, 0), ymax = pmin(tpr + 1.96 * tpr_se, 1)),
                position = dodge, width = 0.3, linewidth = 0.2) +
  facet_wrap(~ Net) + fs + yl +
  labs(x = "One altered edge: probability in patients (0.20 in controls)", y = "Probability of\ndetecting the edge") + base
## (b, c) isolated edges: TPR and FDP
b <- s[s$mode == "isolated", ]; b$Net <- netlab(b$nodes); b$x <- factor(b$param)
gB <- ggplot(b, aes(x, tpr, fill = Method)) + geom_col(position = dodge, width = 0.8) +
  geom_errorbar(aes(ymin = pmax(tpr - 1.96 * tpr_se, 0), ymax = pmin(tpr + 1.96 * tpr_se, 1)),
                position = dodge, width = 0.3, linewidth = 0.2) +
  facet_wrap(~ Net) + fs + yl + labs(x = expression("Isolated altered edges ("*italic(K)*")"), y = "True positive rate") + base
gC <- ggplot(b, aes(x, fdp, fill = Method)) + geom_col(position = dodge, width = 0.8) +
  facet_wrap(~ Net) + fs + yl + labs(x = expression("Isolated altered edges ("*italic(K)*")"), y = "False discovery\nproportion") + base
## (d) paper examples: TPR with FDP printed on the bars
e <- s[s$mode %in% c("ex1", "ex2"), ]
e$x <- factor(ifelse(e$mode == "ex1", sprintf("Block\np = %.2f", e$param), sprintf("Distance\nlambda = %.2f", e$param)),
              levels = unique(ifelse(e$mode == "ex1", sprintf("Block\np = %.2f", e$param), sprintf("Distance\nlambda = %.2f", e$param))[order(e$mode, e$param)]))
gD <- ggplot(e, aes(x, tpr, fill = Method)) + geom_col(position = dodge, width = 0.8) +
  geom_text(aes(label = sprintf("%.2f", fdp)), position = dodge, angle = 90, hjust = -0.15, size = 1.7) +
  fs + scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0))) +
  scale_x_discrete(labels = function(l) parse(text = sub("^Block\\np = (.*)$", "atop(Block, italic(p) == '\\1')",
                     sub("^Distance\\nlambda = (.*)$", "atop(Distance, lambda == '\\1')", l)))) +

  labs(x = "Paper examples (numbers: false discovery proportion)", y = "True positive rate") + base
## (e) no difference: FWER
f <- s[s$mode == "null", ]; f$x <- factor(f$nodes)
gE <- ggplot(f, aes(x, any, fill = Method)) +
  geom_hline(yintercept = 0.05, linetype = 2, linewidth = 0.3, colour = "grey30") +
  geom_col(position = dodge, width = 0.8) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = dodge, width = 0.3, linewidth = 0.2) +
  fs + scale_y_continuous(limits = c(0, 0.2), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "No group difference: number of nodes", y = "Family-wise\nerror rate") + base
g <- gA / (gB | gC) / (gD | gE) + plot_layout(guides = "collect", heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = "a") & theme(legend.position = "top") & guides(fill = guide_legend(nrow = 1))
W <- 174 / 25.4; H <- 170 / 25.4
pdf(paste0(FIG, ".pdf"), width = W, height = H, family = "Helvetica", useDingbats = FALSE); print(g); invisible(dev.off())
ggsave(paste0(FIG, ".png"), g, width = W, height = H, dpi = 400, bg = "white")
print(format(s[, c("mode", "nodes", "param", "Method", "n_sims", "tpr", "fdp", "any", "any_false")], digits = 2), row.names = FALSE)

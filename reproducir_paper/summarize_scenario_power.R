# Reproduce the main article's comparison of detection power across seven scenarios.
# Run from reproducir_paper/ after rebuilding the four power_summary.csv files.
read_scenarios <- function(directory, models) {
  power <- read.csv(file.path(directory, "power_summary.csv"))
  subset(power, !null & model %in% models, select = c(model, level, test, rate))
}

scenarios <- c("isolated64_K2", "isolated64_K8", "random64_K32", "blocks",
               "distance32", "distance64", "distance128")
tests <- c("BrainNetTest, T (original)", "BrainNetTest, combined", "minP (U alone)",
           "Fisher + BH, calibrated q", "NBS p<0.05", "NBS p<0.01")
power <- rbind(
  read_scenarios("figura_potencia_global", c("isolated64_K2", "isolated64_K8")),
  read_scenarios("figura_aristas_azar", "random64_K32"),
  read_scenarios("figura_bloques_v6", "blocks"),
  read_scenarios("figura_distancia_anat", c("distance32", "distance64", "distance128"))
)
power <- subset(power, test %in% tests)
stopifnot(setequal(power$model, scenarios), !anyNA(power),
          !anyDuplicated(power[c("model", "level", "test")]),
          all(table(interaction(power$model, power$level, drop = TRUE),
                    factor(power$test, levels = tests)) == 1L))

# Give each non-null alternative equal weight within its scenario.
means <- aggregate(rate ~ model + test, power, mean)
names(means)[3] <- "mean_power"
counts <- aggregate(level ~ model, unique(power[c("model", "level")]), length)
names(counts)[2] <- "n_alternatives"
results <- merge(means, counts, by = "model")
results$best_mean_power <- ave(results$mean_power, results$model, FUN = max)
results$relative_mean_power <- results$mean_power / results$best_mean_power
results <- results[order(match(results$model, scenarios), match(results$test, tests)),
                   c("model", "test", "n_alternatives", "mean_power",
                     "best_mean_power", "relative_mean_power")]
write.csv(results, "scenario_power.csv", row.names = FALSE)

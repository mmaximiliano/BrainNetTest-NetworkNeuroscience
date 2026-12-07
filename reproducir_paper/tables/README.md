# Reproducing the tables

From the directory that contains `tables/`, run the following with base R. It writes [all six tables](paper_tables.md) without running simulations or downloading imaging data.

```sh
Rscript --vanilla tables/make_tables.R
```

| Tables | Source and calculation |
| --- | --- |
| 1, S2, S3 | `benchmark_tiempos/archived/benchmark_sbm_results.csv` contains the 120 original replicate records. Average the ten optimized times in each configuration, then divide its recorded naive time by that unrounded mean. The exact/estimated flag identifies the direct and extrapolated baselines. `benchmark_sbm_summary.csv` preserves the original summary for comparison. |
| 2 | The two `analisis_ABIDE/results/abide_*.rds` files contain the inferred critical edges. Count the endpoints of the combined-criterion edges, keep regions with degree ≥8, and use atlas order for ties. These are analyses of the networks of largest and smallest correlations, respectively. |
| S1 | `function_reference.csv` records the paper’s descriptions of 13 exported functions and four S3 methods. The renderer checks the names and method registrations in `paquete/BrainNetTest_0.3.0.tar.gz`. |
| S4 | Use all 10 accuracy replicates in each of the 12 network-size/sample-size combinations in `benchmark_v8`. Compute the arithmetic means of the replicate TPR and FPR. For N = 256 and n = 200, use the bounded-memory calculation. The separate bounded-memory validation for n = 100 duplicates a configuration and is excluded from the means. The paper prints a positive mean FPR below 0.001 as `<0.001` and an exactly zero mean as `0.000`. |

In the Supporting Information, Section S2 contains the function reference, Section S4.2 reports the timings and speedups, and Section S4.3 reports the accuracy results. The largest within-configuration standard deviation of the optimized runtime was 0.1672 seconds. The largest FPR in any accuracy replicate was 0.01068. For N = 32 and n = 200 all ten replicates had zero false positives.

## Rerun the timing and accuracy experiments

The original timing records were recovered from the authors’ earlier JSS replication materials (`JSS_submission/results`). The timing script supplied with the Network Neuroscience archive is byte-for-byte identical to that earlier script. Recalculation recovers all 12 time, speedup and extrapolation entries in each of the three manuscript tables. The timing experiment ran on an Apple M5 Max with 64 GB RAM, macOS 26.6.2, R 4.6.1, OpenBLAS 0.3.33 and igraph 2.3.3.

Both benchmarks used the original stopping criterion in BrainNetTest **0.2.2**. The timing study used per-graph probability variation of 0.02 within communities and 0.01 between communities. The accuracy study fixed these variations at zero. Both used master seed 20260908, ten replicates per cell and 1,000 permutations. The scripts record the formulas for the per-replicate seeds. Runtime depends on the machine, BLAS library and thread settings. Record `sessionInfo()` and those settings when comparing speed.

Section S3.3's separate comparison of sequential and matrix-based permutation calculations uses [benchmark_permutation.R](../benchmark_tiempos/benchmark_permutation.R). The main article also reports a runtime difference within 10% between the original and combined criteria in BrainNetTest 0.3.0 with 128 nodes and 100 graphs per group. The source materials give that comparison in prose only. The archived timing replicates above support Tables 1, S2 and S3.

Use a separate library for the historical version. Run these commands from the reproduction directory in the same shell. `igraph` must be installed for your R version. The archived benchmark package is included in `paquete/`. [CRAN archive for BrainNetTest 0.2.2](https://cran.r-project.org/src/contrib/Archive/BrainNetTest/BrainNetTest_0.2.2.tar.gz)

```sh
benchmark_lib=$(mktemp -d)
export R_LIBS_USER="$benchmark_lib"
R CMD INSTALL --library="$benchmark_lib" paquete/BrainNetTest_0.2.2.tar.gz
Rscript --vanilla -e 'stopifnot(as.character(packageVersion("BrainNetTest")) == "0.2.2")'
```

For a new timing run, use a working copy of the repository. The full grid includes 256-node networks and 200 graphs per group, with high memory requirements. `benchmark_tiempos/benchmark_sbm.R` records all optimized replicate timings and measures the naive implementation on the first replicate in each configuration. If the projected naive run exceeds 60 seconds, it estimates the total from a single iteration and the mean removal count. An asterisk in the table marks those estimates. The script’s header describes the protocol.

```sh
(cd benchmark_tiempos && Rscript --vanilla benchmark_sbm.R)
Rscript --vanilla tables/make_tables.R tables/local_timings.md benchmark_tiempos/results/benchmark_sbm_results.csv
```

For fresh accuracy simulations, run the following **in a working copy**. These commands replace the corresponding saved replicates. The first two commands use the package. The third runs the bounded-memory implementation for the largest configuration. To repeat its published cross-check against the package, also run `Rscript --vanilla bench_lowmem.R 256 100` in `benchmark_v8` and compare the replicate numbers, removal steps, TPR and FPR in `results_lowmem/benchmark_N256_n100.csv` with the matching rows of `results_b/benchmark_sbm_results.csv`.

```sh
(
  cd benchmark_v8 || exit 1
  Rscript --vanilla -e 'P_GRID <- c(32, 64, 128); res_path <- function(...) file.path("results_a", ...); source("benchmark_sbm.R")' &&
  Rscript --vanilla -e 'P_GRID <- 256; N_GRID <- c(50, 100); res_path <- function(...) file.path("results_b", ...); source("benchmark_sbm.R")' &&
  Rscript --vanilla bench_lowmem.R 256 200 &&
  Rscript --vanilla summarize_accuracy.R
)
Rscript --vanilla tables/make_tables.R
```

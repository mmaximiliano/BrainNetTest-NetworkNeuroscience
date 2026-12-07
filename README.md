# BrainNetTest paper reproduction materials

**BrainNetTest: Detecting and Localizing Differences Between Populations of Brain Networks**

Maximiliano Martino and Daniel Fraiman

This repository accompanies the final *Network Neuroscience* manuscript and its Supporting Information. It contains the fixed-seed R scripts, simulation replicates, fitted group-level ABIDE results and benchmark measurements. The [figure and table index](#figure-and-table-index) maps Figures 1–7 and S1–S10 and Tables 1–2 and S1–S4 to their scripts and outputs.

The main analyses use **BrainNetTest 0.3.0**, the version bundled with the study. The timing and scaled-block accuracy benchmarks use **0.2.2**. Both source packages are included. For current package releases, see [BrainNetTest on GitHub](https://github.com/mmaximiliano/BrainNetTest) and [CRAN](https://cran.r-project.org/package=BrainNetTest).

## Regenerate every figure and table

From the root of a fresh clone, run the following with Docker. The image uses Ubuntu 24.04 on x86-64, R 4.3.3, igraph 1.6.0, matrixStats 1.2.0, ggplot2 3.4.4, patchwork 1.2.0 and jsonlite 1.8.8. The Linux architecture, fonts and numerical libraries matter for reproducing the rendered pages and resolving tied statistics.

```sh
docker build --platform linux/amd64 -t brainnettest-paper:0.3.0 .
docker run --rm --platform linux/amd64 -v "$PWD:/paper" brainnettest-paper:0.3.0 \
  bash -ec 'bash figuras/hacer_todas_las_figuras.sh && Rscript --vanilla tables/make_tables.R'
```

This takes minutes using the saved simulation results and ABIDE fits. The plots are written beside the scripts listed below, the empirical plot is written to `reproducir_paper/analisis_ABIDE/figures/real_data.pdf`, and the table renderer writes `reproducir_paper/tables/paper_tables.md`. To compare the regenerated PDFs with the manuscript copies, run the following on a host with Python 3 and Poppler's `pdftoppm`. It compares page dimensions and rendered pixels at 135 dpi.

```sh
python3 verify_figures.py
```

With a native R installation, install the dependencies and the locally supplied package into a study-specific library. Run the following from the repository root in a single shell. The Docker recipe above provides the tested versions for an exact graphical comparison.

```sh
cd reproducir_paper
export R_LIBS_USER="$(mktemp -d)"
Rscript --vanilla -e 'install.packages(c("igraph","matrixStats","ggplot2","patchwork","jsonlite"), repos="https://cloud.r-project.org", lib=Sys.getenv("R_LIBS_USER"))'
R CMD INSTALL -l "$R_LIBS_USER" paquete/BrainNetTest_0.3.0.tar.gz
bash figuras/hacer_todas_las_figuras.sh
Rscript --vanilla tables/make_tables.R
```

## Regenerate results from the fixed seeds

The commands below use the same image and assume the shell is at the repository root. Each simulation run creates a new output directory beside the checkout's reference material. It copies code and fixed design inputs into that directory and generates its own replicates. Choose a new directory name for a second run.

```sh
# One fresh replicate per main simulation example, checked against the archived rows
docker run --rm --platform linux/amd64 -v "$PWD:/paper" brainnettest-paper:0.3.0 \
  bash rerun_simulations.sh /paper/paper-smoke smoke

# All simulation conditions used by the figures, followed by their summaries and plots
docker run --rm --platform linux/amd64 -v "$PWD:/paper" brainnettest-paper:0.3.0 \
  bash rerun_simulations.sh /paper/paper-rerun
```

Allow hours to days for the full simulation grid. The runner specifies group sizes, effects, independent null batches and replicate counts. Each underlying R script sets its own data-generating and permutation seeds. The analyses use 1,000 permutations per simulated data set. The block and distance examples archive the edge-removal paths used to study false discoveries under the null and to compare methods at the same false discovery rate. To recompute the intermediate CSVs and R objects directly from the saved replicates, run `bash rebuild_summaries.sh` from `reproducir_paper/` in the study environment.

The ABIDE application and computational benchmarks have their own reproduction instructions.

* **ABIDE I.** Figure 7 and Table 2 can be rebuilt offline from the two archived group-level fits. For a participant-level rerun, the preparation script retrieves the public C-PAC AAL time series and phenotype from the Preprocessed Connectomes Project. It reconstructs the study's 816 participants across 20 sites. The guide covers inclusion criteria, data credits, 5,000 within-site permutations and the negative controls. [ABIDE instructions](reproducir_paper/analisis_ABIDE/REPRODUCE.md)
* **Benchmarks.** Tables 1, S2 and S3 report timing measurements from the original machine. The renderer uses the recorded experiment. New timing runs will vary with hardware and BLAS. Table S4 is calculated from 120 accuracy replicates. Instructions include the historical package version, the full grids and the bounded-memory calculation for the largest configuration. [Table and benchmark instructions](reproducir_paper/tables/README.md)

## Figure and table index

Paths in the script column are relative to [reproducir_paper/](reproducir_paper/). Each script runs from its own directory. The quick-start command handles these working directories.

| Manuscript item | Script or calculation | Reference output |
| --- | --- | --- |
| Figure 1 · Worked simulation of edge removal | `figuras/fig_schematic.R`, fixed-seed block example | [PDF](figures/fig_schematic.pdf) |
| Figure 2 · Isolated altered edges | `figuras/fig_isolated.R`, global power and isolated-edge identification | [PDF](figures/fig_isolated.pdf) |
| Figure 3 · Connected block | `figuras/fig_block.R`, block-model power and identification | [PDF](figures/fig_block.pdf) |
| Figure 4 · Block detection frequencies | `figuras/figure3_blocks_heatmap.R`, saved detections | [PDF](figures/figure3_blocks_heatmap.pdf) |
| Figure 5 · Distance model, 64 electrodes | `figuras/fig_distance.R 64` | [PDF](figures/fig_distance64.pdf) |
| Figure 6 · Distance-model detection map | `figura_distancia_anat/figure_heatmap.R 64` | [PDF](figures/figure_heatmap_m64.pdf) |
| Figure 7 · ABIDE I | `analisis_ABIDE/render_cached.R`, largest- and smallest-correlation networks | [PDF](figures/real_data.pdf) |
| Figure S1 · Package example | `figuras/si_worked_example.R` | [PDF](figures/listing1_critical_edges.pdf) |
| Figure S2 · Original and combined tests | `figuras/make_combined_test.R`, combined-test runs and updated block panels | [PDF](figures/combined_test.pdf) |
| Figure S3 · Isolated endpoints | `figura_aisladas/figure_paper_isolated.R` | [PDF](figures/figure_paper_isolated_n100.pdf) |
| Figure S4 · Random altered edges | `figuras/fig_random.R` | [PDF](figures/fig_random.pdf) |
| Figure S5 · Electrode montages | `figura_distancia_anat/figure_montages.R` | [PDF](figures/figure_montages.pdf) |
| Figures S6 and S7 · 128 and 32 electrodes | `figuras/fig_distance.R 128` and `figuras/fig_distance.R 32` | [S6](figures/fig_distance128.pdf) · [S7](figures/fig_distance32.pdf) |
| Figure S8 · Null behavior | `figuras/si_null.R` | [PDF](figures/si_null.pdf) |
| Figure S9 · Weaker effects | `figuras/si_sweep.R` | [PDF](figures/si_sweep.pdf) |
| Figure S10 · Smaller samples (Section S7.3) | `figuras/fig_small_n.R` | [PDF](figures/fig_small_n.pdf) |
| Tables 1, S2 and S3 · Runtime and speedup | `tables/make_tables.R`, original timing replicates and benchmark summary | [Tables](reproducir_paper/tables/paper_tables.md) |
| Table 2 · ABIDE regional edge counts | `tables/make_tables.R`, endpoint counts from the two fitted networks | [Table](reproducir_paper/tables/paper_tables.md) |
| Table S1 · Package functions and methods | `tables/make_tables.R`, documented functions checked against the 0.3.0 namespace | [Table](reproducir_paper/tables/paper_tables.md) |
| Table S4 · Localization accuracy | `benchmark_v8/summarize_accuracy.R` and `tables/make_tables.R`, ten replicates per cell | [Table](reproducir_paper/tables/paper_tables.md) |

The main paper cites Section S7.5 for the smaller-sample experiment. In the final supplement this is Section S7.3, Figure S10. The unresolved panel references in the S3 and S4 captions refer to Figure 2 of the main paper.

## Numerical results reported in the text

The main paper’s “Summary across scenarios” averages each test’s detection power over the non-null alternatives within each of seven scenarios, then divides by the highest mean power in that scenario. From `reproducir_paper/`, run `Rscript --vanilla summarize_scenario_power.R` to regenerate the 42 scenario-by-test results. The combined test reaches 93–100% of the best mean power in six scenarios and 78% in the 128-electrode scenario. [Relative power by scenario](reproducir_paper/scenario_power.csv)

The Discussion also compares the proportion of altered edges recovered at the same false discovery rate. The block and distance studies each contain an `analyze_ident.R` script that computes the operating points and compares them at the combined test’s false discovery rate. Running `bash rebuild_summaries.sh` from `reproducir_paper/` regenerates both comparisons and the scenario summary. [Block-model comparison](reproducir_paper/figura_bloques_v6/matched_fdr.csv) · [Distance-model comparison](reproducir_paper/figura_distancia_anat/matched_fdr.csv)

## Verification

In the reference environment, the 17 regenerated figures matched the artwork embedded in the final manuscript and supplement, pixel for pixel at 135 dpi. The six regenerated tables matched the cells in those documents. Rebuilding the simulation summaries reproduced the archived CSV files byte for byte. The saved and rebuilt R objects also matched under `identical()` after loading them with `readRDS()`.

Both 5,000-permutation ABIDE analyses were rerun on the reconstructed 816-participant cohort. All fitted values, edge ranks and selected edges matched the archived fits. For the larger simulation grid, verification covered the condition and replicate counts and selected fresh runs, including one detection replicate from each of the three main examples. A complete rerun of the multi-day simulation grid remains available through the full command above.

To compare the package's selected edges and initial p-values with the study implementation in five fixed-seed cases under each stopping criterion, run `Rscript --vanilla paquete/validate_against_paper.R` from `reproducir_paper/`.

## Provenance and citation

The core analysis code and archived simulation results come from the authors' `reproducir_paper.zip` (SHA-256 `44bcb832316bc33b7c4186140085d2b311035f10955d9ce6d22654e1aabb52dc`). The reference PDFs contain the figures embedded in the final manuscript and Supporting Information. The historical timing records were recovered from the authors' earlier replication archive, which contains the same timing script as the paper bundle. The [Spanish reproduction guide](reproducir_paper/README.md) and study-specific READMEs document the designs.

The archive includes the results of 12 comparisons with the Brain Connectivity Toolbox. The three original drivers for that ancillary validation were unavailable. A runnable independent check on connected and null networks reproduces the methodological comparison with bctpy 0.6.0 using shared permutations. [NBS validation instructions](reproducir_paper/validacion_NBS/README.md)

For a reproducible citation, cite Maximiliano Martino and Daniel Fraiman, *BrainNetTest: Detecting and Localizing Differences Between Populations of Brain Networks*, and record the Git commit used (`git rev-parse HEAD`). Analyses using ABIDE should also credit the original investigators and preprocessing project as described in the [data guide](reproducir_paper/analisis_ABIDE/REPRODUCE.md).

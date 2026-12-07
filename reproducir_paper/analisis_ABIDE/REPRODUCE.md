# ABIDE I application

Figure 7 shows the critical connections for networks built from the largest and smallest correlations. Table 2 lists AAL regions incident to at least eight critical connections. Run the commands below from this directory (`reproducir_paper/analisis_ABIDE`). The study used BrainNetTest 0.3.0. Use the paper environment described in the repository README to reproduce numerical ties and graphics.

## Rebuild Figure 7 and Table 2 from the archived fits

```sh
Rscript render_cached.R
```

The script uses the region labels, combined-criterion edge sets and Fisher p-values in `results/abide_pos.rds` and `results/abide_neg.rds`. It writes `figures/real_data.pdf` and `results/table_2.csv`. The analysis found 205 critical edges among the largest correlations and 182 among the smallest. The highest-degree regions were the right middle temporal gyrus (17 edges) and the right thalamus (23 edges), respectively. Counts for all 116 regions in each network are in `results/top_regions.csv`.

## Rebuild the participant-level inputs

The ABIDE I investigators supplied the scans and phenotype. The Preprocessed Connectomes Project supplied the C-PAC time series. The script downloads the preprocessed phenotype file and the band-pass filtered, no-global-signal-regression AAL derivative (`cpac/filt_noglobal/rois_aal`) to a directory you choose. Keep this cache outside the repository. Allow about 350 MB for downloads and prepared inputs. See the [ABIDE I data terms and site acknowledgments](https://fcon_1000.projects.nitrc.org/indi/abide/abide_I.html) and [PCP derivative documentation](http://preprocessed-connectomes-project.org/abide/download.html).

```sh
CACHE="$HOME/brainnettest-abide-cache"
Rscript prepare_public.R "$CACHE"
export ABIDE_DIR="$CACHE/datos_ABIDE"
```

The phenotype filter retains 884 records with an available filename and finite mean framewise displacement of at most 0.2. The script checks the 116 AAL columns in atlas order and excludes time series with fewer than two observations, nonfinite entries, or constant columns. It retains 816 participants (374 ASD and 442 controls) across 20 acquisition-site labels. The script orders participants by site and numeric subject ID before the analysis groups them by diagnosis. Preserving this order matters for fixed-seed permutations. Downloads resume from files already in the cache. If you already have the original per-site time-series RDS and phenotype CSV files, point `ABIDE_DIR` at their directory.

## Rerun the statistical analysis

Use a new working directory to preserve the archived outputs. The negative-control script resumes from the number of rows already present, so an empty results directory is important for a full rerun.

```sh
RUN=$(mktemp -d)
mkdir "$RUN/results"
cp ./*.R "$RUN/"
cd "$RUN"
Rscript validate.R
Rscript run_abide.R pos 5000
Rscript run_abide.R neg 5000
Rscript run_negcontrol.R pos 200 1000
Rscript run_negcontrol.R neg 200 1000
Rscript make_outputs.R
Rscript render_cached.R
```

For each participant, `common.R` computes the Pearson correlation matrix and retains 667 of 6,670 undirected edges in each network. The analyses use 5,000 within-site permutations with seeds 2026101 and 2026102. Both networks gave a combined p-value of 2/5,001. Fisher with Benjamini–Hochberg adjustment at 0.05 selects 18 and 61 edges, all in the respective critical sets. NBS at primary threshold 0.01 selects 194 and 278 edges, of which 188 and 181 belong to the critical sets. The negative controls use 200 within-site relabelings per network and 1,000 permutations per relabeling. The combined test rejected in 9 of 200 relabelings (4.5%) in each network.

`make_outputs.R` regenerates both ranked edge lists, the degree rankings, `abide_summary.csv`, the manuscript numbers in `numbers.json`, and Figure 7. The 10% smallest correlations were all negative in 467 of the 816 participants. The other 349 had a nonnegative 10th percentile in `numbers.json`.

`validate.R` checks the unrestricted-permutation implementation against BrainNetTest 0.3.0 on subsets of the cohort, comparing initial p-values and critical edge sets under each stopping criterion. The results are in [the validation log](logs/validate.txt). Exact edge ranks and intermediate path values can differ across R and BLAS versions when floating-point calculations split ties.

## Data citation

Di Martino et al. (2014). The autism brain imaging data exchange: towards a large-scale evaluation of the intrinsic brain architecture in autism. *Molecular Psychiatry*. [Article](https://doi.org/10.1038/mp.2013.78)

Craddock et al. (2013). The Neuro Bureau Preprocessing Initiative: open sharing of preprocessed neuroimaging data and derivatives. *Neuroinformatics 2013*. [Project and credits](http://preprocessed-connectomes-project.org/abide/)

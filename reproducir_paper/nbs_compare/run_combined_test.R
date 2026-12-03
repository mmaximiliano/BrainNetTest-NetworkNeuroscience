## =============================================================================
## run_combined_test.R -- reproduces the evaluation of the combined test
## (Section "A combined test for concentrated differences", Figure fig:combined).
##
## Runs eval_extreme.R on the 21 conditions below with the original test
## ("BNT") and the combined test ("Comb"), plus FDR as reference, writes one CSV
## per condition to results_comb/, and then draws combined_test.pdf with
## combined_figure.R. Works on Windows, macOS and Linux (only needs Rscript).
##
## Usage (from this folder):   Rscript run_combined_test.R
##   QUICK <- TRUE below runs 2 simulations per condition (a few minutes) to
##   check that everything works, writing to results_comb_quick/ and
##   combined_test_quick.pdf; the paper uses QUICK <- FALSE.
## Time with QUICK <- FALSE: about 2 h on one core (128-node conditions take
## ~17 s per simulation). Interrupted runs resume from the last saved
## simulation when the script is run again.
## Requirements: R >= 4.0, BrainNetTest 0.2.2, ggplot2, patchwork.
## =============================================================================
QUICK   <- FALSE
RES_DIR <- if (QUICK) "results_comb_quick" else "results_comb"   # quick runs never touch the real results
FIG     <- if (QUICK) "combined_test_quick" else "combined_test"

conditions <- list(
  ## one altered edge (0.20 -> P1), nodes x P1
  c("single", "32", "0.5"),  c("single", "32", "0.7"),  c("single", "32", "0.9"),
  c("single", "64", "0.5"),  c("single", "64", "0.7"),  c("single", "64", "0.9"),
  c("single", "128", "0.5"), c("single", "128", "0.7"), c("single", "128", "0.9"),
  ## K isolated altered edges (0.20 -> 0.55), nodes x K
  c("isolated", "64", "2"),  c("isolated", "64", "8"),  c("isolated", "64", "32"),
  c("isolated", "128", "2"), c("isolated", "128", "8"), c("isolated", "128", "32"),
  ## paper examples (same data streams as the paper) at the paper's and a weaker effect
  c("ex1", "0.40"), c("ex1", "0.55"), c("ex2", "0.75"), c("ex2", "1.15"),
  ## no group difference (100 simulations)
  c("null", "64"), c("null", "128"))

Sys.setenv(RES_DIR = RES_DIR, VARIANTS = "BNT,Comb", FIG_NAME = FIG)   # read by the scripts
rscript <- file.path(R.home("bin"), "Rscript")
for (cnd in conditions) {
  n_sims <- if (QUICK) "2" else if (cnd[1] == "null") "100" else "30"
  args <- c("eval_extreme.R", cnd, n_sims)
  cat(format(Sys.time(), "%H:%M"), "running", paste(cnd, collapse = " "), "\n")
  status <- system2(rscript, args, stdout = FALSE)
  if (status != 0) stop("eval_extreme.R failed for: ", paste(cnd, collapse = " "))
}
cat("drawing the figure\n")
if (system2(rscript, "../figuras/combined_figure.R", stdout = FALSE) != 0) stop("combined_figure.R failed")
cat("done: results in", RES_DIR, "and figure in", paste0(FIG, ".pdf"), "\n")

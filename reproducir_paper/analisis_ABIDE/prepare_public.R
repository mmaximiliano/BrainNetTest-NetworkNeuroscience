# Prepare the ABIDE I C-PAC AAL data for the paper's common.R.
# Run from analisis_ABIDE: Rscript prepare_public.R /absolute/path/to/cache
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply a directory for the ABIDE downloads and prepared data")
dir.create(args[1], recursive = TRUE, showWarnings = FALSE)
cache <- normalizePath(args[1], mustWork = TRUE)
downloads <- file.path(cache, "public_time_series")
prepared <- file.path(cache, "datos_ABIDE")
dir.create(downloads, showWarnings = FALSE)
dir.create(prepared, showWarnings = FALSE)
base_url <- "https://s3.amazonaws.com/fcp-indi/data/Projects/ABIDE_Initiative"

fetch <- function(url, path) {
  if (file.exists(path)) return(path)
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  status <- download.file(url, tmp, mode = "wb", quiet = TRUE)
  if (status != 0L || !file.rename(tmp, path)) stop("Download failed for ", url)
  path
}

phenotype <- read.csv(fetch(paste0(base_url, "/Phenotypic_V1_0b_preprocessed1.csv"),
                            file.path(cache, "phenotype.csv")), stringsAsFactors = FALSE)
eligible <- subset(phenotype, !is.na(FILE_ID) & nzchar(FILE_ID) & FILE_ID != "no_filename" &
                     is.finite(func_mean_fd) & func_mean_fd <= 0.2)
eligible <- eligible[order(eligible$SITE_ID, eligible$SUB_ID, method = "radix"), ]
stopifnot(nrow(eligible) == 884L, !anyDuplicated(eligible$FILE_ID), !anyDuplicated(eligible$SUB_ID))
atlas <- read.csv("aal_regions.csv", stringsAsFactors = FALSE)
stopifnot(nrow(atlas) == 116L, !anyDuplicated(atlas$code), !anyDuplicated(atlas$region))

read_series <- function(path) {
  header <- scan(path, what = "", nlines = 1L, quiet = TRUE)
  if (!identical(header, atlas$code)) return(NULL)
  values <- scan(path, what = double(), skip = 1L, quiet = TRUE)
  if (!length(values) || length(values) %% nrow(atlas) != 0L) stop("Malformed time series: ", path)
  m <- matrix(values, ncol = nrow(atlas), byrow = TRUE, dimnames = list(NULL, atlas$region))
  if (nrow(m) < 2L || any(!is.finite(m)) || any(apply(m, 2, var) == 0)) return(NULL)
  m
}

derivative <- paste0(base_url, "/Outputs/cpac/filt_noglobal/rois_aal/")
cohort <- list()
for (site in unique(eligible$SITE_ID)) {
  per_site <- eligible[eligible$SITE_ID == site, ]
  series <- list()
  for (id in per_site$FILE_ID) {
    path <- fetch(paste0(derivative, id, "_rois_aal.1D"), file.path(downloads, paste0(id, ".1D")))
    ts <- read_series(path)
    if (!is.null(ts)) series[[id]] <- ts
  }
  rows <- match(names(series), per_site$FILE_ID)
  cols <- c("SUB_ID", "DX_GROUP", "AGE_AT_SCAN", "SEX", "func_mean_fd")
  write.csv(per_site[rows, cols], file.path(prepared, paste0("fenotipo_dani_", site, "_AAL116.csv")),
            row.names = FALSE)
  saveRDS(series, file.path(prepared, paste0("series_temporales_dani_", site, "_AAL116.rds")),
          compress = FALSE)
  cohort[[site]] <- per_site$DX_GROUP[rows]
  message(site, ": retained ", length(rows), " of ", nrow(per_site))
}
diagnoses <- unlist(cohort, use.names = FALSE)
stopifnot(length(cohort) == 20L, length(diagnoses) == 816L,
          sum(diagnoses == 1L) == 374L, sum(diagnoses == 2L) == 442L)
message("Prepared 816 participants across 20 sites in ", prepared)

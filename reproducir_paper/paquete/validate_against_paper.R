# Compare the five fixed-seed study cases under both stopping criteria.
# Run with the study package (0.3.0) or its published successor (0.3.1).
validar <- function() {
  version <- as.character(utils::packageVersion("BrainNetTest"))
  if (!version %in% c("0.3.0", "0.3.1")) stop("Install BrainNetTest 0.3.0 or 0.3.1")
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  estudio <- file.path(dirname(dirname(normalizePath(script))), "figura_distancia_anat")
  previo <- setwd(estudio)
  on.exit(setwd(previo), add = TRUE, after = FALSE)
  source("methods.R", local = TRUE)
  source("common.R", local = TRUE)

  bloque <- function(intra) {
    BrainNetTest::generate_category_graphs(
      n_graphs = 100, n_nodes = 64, n_communities = 5,
      community_sizes = c(15, 10, 12, 12, 15), base_intra_prob = intra,
      base_inter_prob = 0.05, intra_prob_variation = 0.02, inter_prob_variation = 0.01
    )
  }
  aisladas <- function(nodos, k, p1) {
    grupo <- function(p) lapply(seq_len(100L), function(g) {
      prob <- matrix(0.2, nodos, nodos)
      for (b in seq_len(k)) {
        i <- 2L * b - 1L
        prob[i, i + 1L] <- prob[i + 1L, i] <- p
      }
      A <- matrix(0L, nodos, nodos)
      sup <- upper.tri(A)
      A[sup] <- rbinom(sum(sup), 1L, prob[sup])
      A + t(A)
    })
    list(A = grupo(0.2), B = grupo(p1))
  }

  casos <- list(
    block040 = function() list(C = bloque(rep(0.7, 5)), P = bloque(c(0.40, rep(0.7, 4)))),
    block055 = function() list(C = bloque(rep(0.7, 5)), P = bloque(c(0.55, rep(0.7, 4)))),
    iso128K2 = function() aisladas(128, 2, 0.7),
    iso64K1  = function() aisladas(64, 1, 0.5),
    dist64   = function() make_pops(load_montage(64), 1.15)
  )
  semillas <- c(block040 = 11L, block055 = 12L, iso128K2 = 13L, iso64K1 = 14L, dist64 = 15L)
  cat("BrainNetTest", as.character(utils::packageVersion("BrainNetTest")), "|",
      R.version.string, "|", R.version$platform, "\n")
  cat("BLAS:", basename(unname(extSoftVersion()["BLAS"])), "\n")
  cat("1000 permutaciones por ajuste; semilla de permutación 7.\n\n")
  cat("Caso     Criterio Aristas_guion Aristas_paquete   p_guion p_paquete\n")
  for (nombre in names(casos)) {
    set.seed(semillas[[nombre]])
    poblaciones <- casos[[nombre]]()
    referencia <- run_bnt_both(poblaciones, alpha = 0.05, B = 1000, seed = 7)
    for (criterio in c("original", "combined")) {
      # Una muestra sin diferencia significativa produce una selección vacía.
      ajuste <- withCallingHandlers(
        BrainNetTest::identify_critical_links(poblaciones, alpha = 0.05,
          n_permutations = 1000, seed = 7, criterion = criterio),
        warning = function(w) {
          if (startsWith(conditionMessage(w), "Initial test is not significant"))
            invokeRestart("muffleWarning")
        }
      )
      ref <- referencia[[criterio]]
      aristas <- ajuste$critical_edges
      # La referencia usa el triángulo superior ordenado por columnas.
      i <- pmin(aristas$node1, aristas$node2)
      j <- pmax(aristas$node1, aristas$node2)
      indices <- as.integer((j - 1) * (j - 2) / 2 + i)
      p_ref <- attr(ref, "global_p")
      cat(sprintf("%-8s %-8s %12d %14d %9.6f %9.6f\n",
                  nombre, criterio, sum(ref), length(indices), p_ref, ajuste$p_value))
      if (!identical(sort(indices), which(as.logical(ref))) ||
          !isTRUE(all.equal(ajuste$p_value, p_ref, tolerance = 1e-12))) {
        stop("Diferencia con el guion del estudio en ", nombre, " / ", criterio)
      }
    }
  }
  cat("\n10 de 10 ajustes coincidieron en todas las aristas seleccionadas y en el p-valor inicial.\n")
}

validar()

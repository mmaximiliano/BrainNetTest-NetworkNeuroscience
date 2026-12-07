# Reproducción de "BrainNetTest: Detecting and Localizing Differences Between Populations of Brain Networks" (Network Neuroscience)

Esta carpeta reúne los scripts, las simulaciones con semillas fijas y los resultados que sustentan las Figuras 1–7 y S1–S10, las Tablas 1–2 y S1–S4 y las comparaciones numéricas del texto. El [índice del repositorio](../README.md#figure-and-table-index) enlaza cada figura y tabla con su script y su resultado de referencia.

## Requisitos

- R ≥ 4.3.
- Paquetes: `BrainNetTest` 0.3.0 (`R CMD INSTALL paquete/BrainNetTest_0.3.0.tar.gz`), `igraph`, `matrixStats`, `ggplot2`, `patchwork` y `jsonlite`.
- Se probó con R 4.3.3, igraph 1.6.0, matrixStats 1.2.0, ggplot2 3.4.4 y patchwork 1.2.0.

## Estructura

Los nombres de las carpetas son los de las carpetas de trabajo; se mantuvieron para que las rutas entre carpetas (`../figura_…`) sigan funcionando.

| Carpeta | Qué contiene |
|---|---|
| `paquete/` | BrainNetTest 0.3.0, con el criterio combinado y los p-valores con B + 1. |
| `figura_aisladas/` | Ejemplo 1 (aristas aisladas): identificación con 32, 64 y 128 nodos (Figura 2B–C) y la variante sin conexiones de fondo (Figura S3). |
| `figura_potencia_global/` | Detección en el Ejemplo 1 (Figura 2A). También aporta la hipótesis nula de las aristas aisladas, que usan `figura_aristas_azar` y `figura_n_chico`. |
| `figura_bloques_v6/` | Ejemplo 2. Modelo de bloques, detección e identificación (Figuras 1, 3 y 4), comparación de criterios (S2), hipótesis nula (S8), efectos débiles (S9) y comparación a igual tasa de falsos descubrimientos. |
| `figura_distancia_anat/` | Ejemplo 3. Modelo de distancia y montajes de 64, 128 y 32 electrodos (Figuras 5, 6 y S5–S9), con resultados de identificación a igual tasa de falsos descubrimientos. |
| `figura_aristas_azar/` | Aristas alteradas elegidas al azar (Figura S4). |
| `figura_n_chico/` | Comparación de 20, 50 y 100 redes por grupo (Figura S10, sección S7.3). |
| `nbs_compare/` | Test combinado: arista única, aristas aisladas y nula (Figura S2). |
| `benchmark_v8/` | Precisión del modelo de bloques escalado (Tabla S4). |
| `benchmark_tiempos/` | Scripts de los tiempos (Tablas 1, S2 y S3). Los tiempos dependen de la máquina. |
| `analisis_ABIDE/` | Aplicación a ABIDE I (Figura 7, Tabla 2). Los ajustes guardados permiten reproducir ambas salidas. La [guía de ABIDE](analisis_ABIDE/REPRODUCE.md) explica cómo reconstruir la cohorte y repetir las permutaciones. |
| `tables/` | Generador de las [seis tablas del artículo y del suplemento](tables/paper_tables.md). |
| `figuras/` | Scripts que dibujan las figuras a partir de los resultados, y `hacer_todas_las_figuras.sh`. |
| `validacion_NBS/` | Validación de la implementación de NBS contra bctpy. |

Cada carpeta de simulación tiene un README con el diseño, las semillas y el orden de ejecución. Los análisis principales usan BrainNetTest 0.3.0 y las mediciones de rendimiento y precisión de las tablas usan la versión 0.2.2.

## Tres niveles de reproducción

Desde esta carpeta, en el [entorno de reproducción](../README.md#regenerate-every-figure-and-table), se pueden ejecutar los siguientes pasos.

1. **Figuras y tablas.** `bash figuras/hacer_todas_las_figuras.sh` dibuja las 17 figuras y `Rscript --vanilla tables/make_tables.R` genera las seis tablas a partir de los resultados guardados.
2. **Resúmenes a partir de las réplicas guardadas.** `bash rebuild_summaries.sh` recalcula los resultados intermedios, incluidas la comparación de potencia entre escenarios y la comparación a igual tasa de falsos descubrimientos.
3. **Simulaciones desde las semillas.** `bash rerun_simulations.sh /ruta/nueva` repite la grilla completa en una carpeta nueva. Puede llevar horas o días. Para verificar una réplica de detección de cada ejemplo, se puede agregar `smoke` al final del comando.

## Figura por figura

| Figura | Script | Datos |
|---|---|---|
| 1 | `figuras/fig_schematic.R` | Simula él mismo (semilla de `figura_bloques_v6`). |
| 2 | `figuras/fig_isolated.R` | `figura_potencia_global/power_summary.csv`, `figura_aisladas/figure_isolated_bh_n100_data.csv` |
| 3 | `figuras/fig_block.R` | `figura_bloques_v6/power_summary.csv`, `results_ident/blocks_0.40/` |
| 4 | `figuras/figure3_blocks_heatmap.R` | `figura_bloques_v6/results_ident/blocks_0.40/` |
| 5, S6, S7 | `figuras/fig_distance.R 64` / `128` / `32` | `figura_distancia_anat/power_summary.csv`, `results_ident/m*_0.75/` |
| 6 | `figura_distancia_anat/figure_heatmap.R 64` | `figura_distancia_anat/results_ident/m64_0.75/` |
| 7, Tabla 2 | `analisis_ABIDE/render_cached.R` | `analisis_ABIDE/results/abide_pos.rds` y `abide_neg.rds` |
| S1 | `figuras/si_worked_example.R` | Simula él mismo. |
| S2 | `figuras/make_combined_test.R` (dibuja con `combined_figure.R`) | `nbs_compare/results_comb/`, `figura_bloques_v6/results_ident/blocks_0.40` y `0.55` |
| S3 | `figura_aisladas/figure_paper_isolated.R` | `figura_aisladas/results/`, `results_nbs_aislados/` |
| S4 | `figuras/fig_random.R` | `figura_aristas_azar/*.csv`, `figura_aisladas/…_data.csv`, `figura_n_chico/ident_summary.csv` |
| S5 | `figura_distancia_anat/figure_montages.R` | `figura_distancia_anat/data/` |
| S8 | `figuras/si_null.R` | `results_null/` de `figura_bloques_v6` y `figura_distancia_anat` |
| S9 | `figuras/si_sweep.R` | `results_ident/` de `figura_bloques_v6` y `figura_distancia_anat` |
| S10 | `figuras/fig_small_n.R` | `figura_n_chico/power_summary.csv` e `ident_summary.csv` |

El texto principal también compara la potencia media de seis pruebas en siete escenarios. `Rscript --vanilla summarize_scenario_power.R` regenera el [resultado por escenario y prueba](scenario_power.csv). Para la comparación de identificación a igual tasa de falsos descubrimientos, `analyze_ident.R` produce `curves_summary.csv` y `matched_fdr.csv` en las carpetas de los modelos de [bloques](figura_bloques_v6/matched_fdr.csv) y [distancia](figura_distancia_anat/matched_fdr.csv).

## Notas

- **Implementación de los métodos.** Las simulaciones implementan BrainNetTest (criterio original y combinado), minP, Fisher + BH y NBS en `methods.R` (`run_bnt_both()`, `run_nbs()`), con las funciones internas del paquete. `run_bnt_both()` reproduce exactamente a `identify_critical_links()`; ver `figura_aisladas/validate_methods.R` y `analisis_ABIDE/validate.R`.
- **ABIDE.** Las permutaciones son dentro de cada sitio (`analisis_ABIDE/bnt_strata.R`), porque el paquete todavía no tiene esa opción. Los datos (series AAL116 de CPAC sin regresión global, 816 participantes) no están incluidos; vienen del Preprocessed Connectomes Project.

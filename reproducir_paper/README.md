# Reproducción de "BrainNetTest: Detecting and Localizing Differences Between Populations of Brain Networks" (Network Neuroscience)

Esta carpeta tiene sólo los scripts y los datos que usa la versión final del artículo (NETN v13): las simulaciones, sus resultados, los scripts de las figuras y el análisis de ABIDE.

**Verificado:** en una copia nueva de esta carpeta, con BrainNetTest 0.3.0:
- los scripts de resumen regeneraron las mismas tablas de resultados;
- los scripts de figuras regeneraron las 18 figuras de simulación del artículo y del suplementario, idénticas píxel a píxel;
- `analisis_ABIDE` regeneró los mismos resultados de ABIDE;
- volver a correr simulaciones de muestra de los Ejemplos 2 y 3 dio exactamente los mismos resultados, con las mismas semillas.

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
| `figura_bloques_v6/` | Ejemplo 2 (bloque, sin variación por red): detección, identificación, hipótesis nula, efectos débiles y curvas TPR–FDR (Figuras 1, 3, 4, S8–S10). |
| `figura_distancia_anat/` | Ejemplo 3 (distancia, marco anatómico; 64, 128 y 32 electrodos): Figuras 5, 6, S5–S10. |
| `figura_aristas_azar/` | Aristas alteradas elegidas al azar (Figura S4). |
| `figura_n_chico/` | Muestras de 20 y 50 redes por grupo (Figura S12). |
| `nbs_compare/` | Test combinado: arista única, aristas aisladas y nula (Figura S2). |
| `benchmark_v8/` | Precisión del modelo de bloques escalado (Tabla S4). |
| `benchmark_tiempos/` | Scripts de los tiempos (Tablas 1, S2 y S3). Los tiempos dependen de la máquina. |
| `analisis_ABIDE/` | Aplicación a ABIDE I (Figura 7, Tabla 2). Necesita la carpeta `datos_ABIDE` al lado de esta carpeta, o la variable `ABIDE_DIR`. |
| `figuras/` | Scripts que dibujan las figuras a partir de los resultados, y `hacer_todas_las_figuras.sh`. |
| `validacion_NBS/` | Validación de la implementación de NBS contra bctpy. |

Cada carpeta de simulación tiene un README con el diseño, las semillas y el orden de ejecución.

## Tres niveles de reproducción
1. **Figuras** (minutos), a partir de los resultados guardados: `bash figuras/hacer_todas_las_figuras.sh`.
2. **Tablas de resultados** (minutos), a partir de las simulaciones guardadas: en cada carpeta de simulación, `Rscript analyze_ident.R` y `Rscript analyze_power.R` (`analyze.R` en `figura_n_chico`; `figure_isolated_bh.R` y `figure_paper_isolated.R` en `figura_aisladas`; `summarize_accuracy.R` en `benchmark_v8`).
3. **Simulaciones completas** (horas o días en una PC; ver cada README): `run_ident.R`, `run_power.R`, `run_isolated.R`, etc. Las semillas están fijadas, así que dan exactamente los mismos resultados.

## Figura por figura

| Figura | Script | Datos |
|---|---|---|
| 1 | `figuras/fig_schematic.R` | Simula él mismo (semilla de `figura_bloques_v6`). |
| 2 | `figuras/fig_isolated.R` | `figura_potencia_global/power_summary.csv`, `figura_aisladas/figure_isolated_bh_n100_data.csv` |
| 3 | `figuras/fig_block.R` | `figura_bloques_v6/power_summary.csv`, `results_ident/blocks_0.40/` |
| 4 | `figuras/figure3_blocks_heatmap.R` | `figura_bloques_v6/results_ident/blocks_0.40/` |
| 5, S6, S7 | `figuras/fig_distance.R 64` / `128` / `32` | `figura_distancia_anat/power_summary.csv`, `results_ident/m*_0.75/` |
| 6 | `figura_distancia_anat/figure_heatmap.R 64` | `figura_distancia_anat/results_ident/m64_0.75/` |
| 7, Tabla 2 | `analisis_ABIDE/make_outputs.R` | `analisis_ABIDE/results/` (de `run_abide.R` y `run_negcontrol.R`) |
| S1 | `figuras/si_worked_example.R` | Simula él mismo. |
| S2 | `figuras/make_combined_test.R` (dibuja con `combined_figure.R`) | `nbs_compare/results_comb/`, `figura_bloques_v6/results_ident/blocks_0.40` y `0.55` |
| S3 | `figura_aisladas/figure_paper_isolated.R` | `figura_aisladas/results/`, `results_nbs_aislados/` |
| S4 | `figuras/fig_random.R` | `figura_aristas_azar/*.csv`, `figura_aisladas/…_data.csv`, `figura_n_chico/ident_summary.csv` |
| S5 | `figura_distancia_anat/figure_montages.R` | `figura_distancia_anat/data/` |
| S8 | `figuras/si_null.R` | `results_null/` de `figura_bloques_v6` y `figura_distancia_anat` |
| S9 | `figuras/si_sweep.R` | `results_ident/` de `figura_bloques_v6` y `figura_distancia_anat` |
| S10 | `figuras/si_curves.R` | `curves_summary.csv` de `figura_bloques_v6` y `figura_distancia_anat` |
| S11 | `figuras/fig_summary.R` | `power_summary.csv` de `figura_potencia_global`, `figura_bloques_v6`, `figura_distancia_anat` y `figura_aristas_azar` |
| S12 | `figuras/fig_small_n.R` | `figura_n_chico/power_summary.csv` e `ident_summary.csv` |

## Notas
- **Implementación de los métodos.** Las simulaciones implementan BrainNetTest (criterio original y combinado), minP, Fisher + BH y NBS en `methods.R` (`run_bnt_both()`, `run_nbs()`), con las funciones internas del paquete. `run_bnt_both()` reproduce exactamente a `identify_critical_links()`; ver `figura_aisladas/validate_methods.R` y `analisis_ABIDE/validate.R`.
- **ABIDE.** Las permutaciones son dentro de cada sitio (`analisis_ABIDE/bnt_strata.R`), porque el paquete todavía no tiene esa opción. Los datos (series AAL116 de CPAC sin regresión global, 816 participantes) no están incluidos; vienen del Preprocessed Connectomes Project.

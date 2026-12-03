# Modelo de bloques sin variación por red (Ejemplo 2, versión 6)

Esta carpeta reemplaza, para el modelo de bloques, a `figura_bloques`, a la parte de bloques de `figura_efectos_debiles` y a la parte de bloques de `figura_potencia_global`. Esas carpetas quedan como estaban.

## Qué cambió

Antes, cada red se generaba con sus probabilidades corridas al azar. La probabilidad dentro de cada comunidad se movía un valor uniforme de hasta ±0.02, y la probabilidad entre comunidades uno de hasta ±0.01. Eso se hacía con `intra_prob_variation = 0.02` e `inter_prob_variation = 0.01`.

Ahora no hay corrimiento: todas las redes de una población tienen las mismas probabilidades, y cada arista es una Bernoulli independiente. Se usa `generate_category_graphs(..., intra_prob_variation = 0, inter_prob_variation = 0)`; ver `common.R`.

El resto del diseño no cambió:

- 64 nodos, en las comunidades F, C, LT, RT y O, con 15, 10, 12, 12 y 15 nodos;
- probabilidad 0.70 dentro de cada comunidad y 0.05 entre comunidades;
- en el grupo 2, la probabilidad intra-frontal es `INTRA`;
- 100 redes por grupo y B = 1000 permutaciones;
- semilla maestra 123; las permutaciones de la simulación b usan la semilla 123 + b.

## Archivos

| Archivo | Qué hace |
|---|---|
| `common.R` | Generador del modelo de bloques sin variación. |
| `methods.R` | Copia de `figura_distancia_anat/methods.R`: BrainNetTest original y combinado, Fisher + BH, NBS y minP. |
| `run_ident.R <INTRA>` | Identificación con 30 simulaciones. Guarda el camino de p-valores de BrainNetTest (sirve para cualquier α ≤ 0.10), los p-valores de Fisher (para BH con cualquier q) y la NBS con 6 umbrales → `results_ident/blocks_<INTRA>/curves_raw.rds`. Se corrió con 0.40 (el ejemplo), 0.50, 0.55 y 0.60. Bajo H0: `N_SIMS=500 OUT_ROOT=results_null Rscript run_ident.R 0.70`. |
| `run_power.R <INTRA>` | Potencia del test global, con los mismos tests que `figura_potencia_global`: T, combinado, minP, BH (Simes) y NBS. Escribe una fila por simulación → `results_power/blocks_<INTRA>.csv`. Se corrió con 300 simulaciones con 0.70 (H0) y 200 con 0.68, 0.66, 0.64 y 0.62. |
| `analyze_ident.R` | A partir de los `curves_raw.rds` arma `metrics.csv` y `detections.rds` con los valores por defecto (α = 0.05, q = 0.05, NBS p < 0.05/0.01/0.001). También escribe `curves_summary.csv` (cada método en todo su rango) y `matched_fdr.csv`. |
| `analyze_power.R` | Arma `power_summary.csv` y `q_calibrated.csv`. |
| `numbers_v6.R` | Calcula los números que se citan en el texto (`Rscript numbers_v6.R`). |
| `logs/` | La salida de cada corrida. |

**Sobre q calibrado.** q* es el mayor valor de p_simes bajo H0 cuya tasa de rechazo es ≤ 5%. Sin empates coincide con el cuantil 5% que usa `figura_potencia_global`. Acá 9 de las 300 simulaciones nulas tienen el mismo p_simes (0.3246) justo en el cuantil, y con el cuantil la tasa bajo H0 habría sido 7.3%. Con esta regla, q* = 0.311 y la tasa bajo H0 es 4.3%.

## Resultados (comparados con la versión con variación)

**Identificación en el ejemplo (0.40), 30 simulaciones, TPR / FDR:**

| Método | Sin variación (v6) | Con variación (antes) |
|---|---|---|
| BrainNetTest original | 0.908 / 0.024 | 0.913 / 0.036 |
| BrainNetTest combinado | 0.901 / 0.020 | 0.905 / 0.033 |
| Fisher + BH | 0.875 / 0.012 | 0.869 / 0.011 |
| NBS p < 0.01 | 0.958 / 0.084 | 0.961 / 0.094 |
| NBS p < 0.001 | 0.857 / 0.003 | 0.851 / 0.002 |
| NBS p < 0.05 | 0.991 / 0.439 | 0.991 / 0.446 |

**Potencia (proporción de rechazos al nivel 0.05):**

| Intra-frontal grupo 2 | T | Combinado | minP | BH calibrado | BH q = 0.05 | NBS p<0.05 | NBS p<0.01 |
|---|---|---|---|---|---|---|---|
| 0.70 (H0) | 0.047 | 0.043 | 0.040 | 0.043 | 0.003 | 0.020 | 0.047 |
| 0.68 | 0.065 | 0.070 | 0.045 | 0.060 | 0.005 | 0.045 | 0.030 |
| 0.66 | 0.325 | 0.275 | 0.090 | 0.095 | 0.015 | 0.080 | 0.035 |
| 0.64 | 0.865 | 0.815 | 0.155 | 0.170 | 0.030 | 0.275 | 0.170 |
| 0.62 | 1.000 | 1.000 | 0.305 | 0.345 | 0.080 | 0.560 | 0.550 |

Con la variación, en 0.64 los valores eran T 0.82, combinado 0.77, NBS 0.28 y 0.20, minP 0.18 y BH calibrado 0.10.

**Bajo H0, en las corridas de identificación (500 simulaciones):**

- tasa de error por familia, con α = 0.05: combinado 0.036 y original 0.034 (antes 0.058 y 0.052);
- Fisher + BH: 0.008;
- NBS p < 0.01: 0.032.

**Conclusión.** Las conclusiones del paper no cambian. Sin la variación, la potencia del test global de BrainNetTest sube un poco, y los conjuntos críticos traen menos aristas falsas.

# Modelo de distancia en el marco anatómico (Ejemplo 3 de la versión 4)

## Por qué existe esta carpeta: la orientación estaba rotada

El archivo de coordenadas original (`maxi_128_3D_electrodos.csv`) tiene:

- **x hacia la nariz** e **y hacia la oreja izquierda**.

La regla de regiones (y > 0.3 → Frontal, etc.) supone y hacia la nariz. Por eso, en todas las versiones anteriores las regiones estaban rotadas 90°:

- JSS, NETN v1–v3, `figura_distancia`, `figura_efectos_debiles`, `figura_potencia_global`;
- lo que se llamaba "Frontal" era en realidad el **lado izquierdo** de la cabeza.

Aquí las coordenadas se rotan a x = oreja derecha, y = nariz, z = vértice (x_anat = −y_csv, y_anat = x_csv). Las distancias no cambian; sólo cambia qué electrodos caen en cada región.

Todo el modelo de distancia se volvió a correr:

- identificación;
- mapas de calor;
- potencia;
- curvas;
- hipótesis nula.

Los resultados en el marco viejo **no deben usarse más**.

## Montajes

| Montaje | Origen | F | C | LT | RT | O | Aristas alteradas |
|---|---|---|---|---|---|---|---|
| 128 | gorro BioSemi 128 (A1–D32) | 41 | 19 | 12 | 12 | 44 | 4387 de 8128 |
| 64 | BioSemi 64 (10-20), texto principal | 22 | 6 | 8 | 8 | 20 | 1155 de 2016 |
| 32 | BioSemi 32 (10-20) | 11 | 3 | 4 | 4 | 10 | 286 de 496 |

Los montajes de 64 y 32 se construyen así:

- se toman las posiciones estándar de MNE (`make_standard_montage("biosemi64"/"biosemi32")`);
- cada posición se asigna al electrodo más cercano del gorro de 128;
- el desplazamiento máximo es 0.20 para 64 y 0.15 para 32.

Las coordenadas están en `data/electrodes_<n>.csv`. La columna `label` es la etiqueta del gorro de 128 y `standard` es la etiqueta 10-20.

La distancia mediana al vecino más cercano es 0.20 (128), 0.29 (64) y 0.42 (32).

## Modelo

- Probabilidad de arista exp(−1.5 d) en el grupo 1.
- En el grupo 2, las aristas con al menos un electrodo frontal usan exp(−λ_F d).
- 100 grafos por grupo y B = 1000.

## Scripts

| Archivo | Qué hace |
|---|---|
| `common.R` | Montajes, regiones y simulación de poblaciones. |
| `methods.R` | BrainNetTest original/combinado (con camino de p-valores para cualquier α), Fisher + BH y NBS. |
| `run_ident.R <n> <λF>` | Identificación con 30 simulaciones → `results_ident/m<n>_<λ>/curves_raw.rds`, `meta.rds`. Con `OUT_ROOT=results_null` y λF = 1.5 da la hipótesis nula. |
| `analyze_ident.R` | `metrics.csv` y `detections.rds` por carpeta, más `curves_summary.csv` y `matched_fdr.csv`. |
| `run_power.R <n> <λF>` | Potencia de los tests globales → `results_power/m<n>_<λ>.csv` (variables `N_SIMS`, `SEED_OFFSET`, `OUT_SUFFIX`). |
| `analyze_power.R` | `power_summary.csv` (tasa e IC exacto por test y nivel) y `q_calibrated.csv` (q de BH calibrado al 5% bajo H0). |
| `figure_heatmap.R <n>` | Mapa de detección → `figure_heatmap_m<n>.pdf/png`. Imprime los números del texto. |
| `figure_montages.R` | Los tres montajes vistos desde arriba → `figure_montages.pdf/png`. |
| `logs/` | Salida de cada corrida. |

Semillas:

- identificación: 456 + 100000·(1, 2, 3 para 128, 64, 32) + 1000·λ;
- potencia: 777 + …

## Simulaciones corridas

- **Identificación** (30 simulaciones):
  - m64 con λF = 0.75, 1.00, 1.15 y 1.25;
  - m128 y m32 con λF = 0.75.
- **Hipótesis nula** de identificación: m64 con λF = 1.5, 300 simulaciones (`results_null/`).
- **Potencia**:

  | Montaje | Nula | Niveles | Simulaciones por nivel |
  |---|---|---|---|
  | 64 | 500 | 1.47, 1.44, 1.42, 1.40 | 150 |
  | 128 | 100 | 1.46, 1.44, 1.42 | 60 |
  | 32 | 300 | 1.45, 1.40, 1.35, 1.30 | 150 |

## Resultados principales (λF = 0.75, media de 30 simulaciones)

| Montaje | BNT combinado TPR/FDR | Fisher + BH | NBS p < 0.01 |
|---|---|---|---|
| 64 | 0.927 / 0.020 | 0.904 / 0.013 | 0.866 / 0.008 |
| 128 | 0.929 / 0.025 | 0.897 / 0.014 | 0.863 / 0.010 |
| 32 | 0.919 / 0.015 | 0.913 / 0.013 | 0.873 / 0.009 |

## Versión 8: calibración de Fisher + BH

q* pasa a ser el mayor valor nulo de p_simes con tasa de rechazo ≤ 5%. Antes era el cuantil del 5%. Sólo cambia con 32 electrodos: de 0.1082 a 0.1047. Los resultados anteriores quedan en `power_summary_v7.csv` y `q_calibrated_v7.csv`.

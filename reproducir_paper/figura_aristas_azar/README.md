# Aristas alteradas elegidas al azar (sección S5.3 del suplementario)

Es una variante del Ejemplo 1. Allá las K aristas alteradas no comparten nodos; acá se eligen **al azar entre las 2016 aristas posibles**, de nuevo en cada simulación. Por eso pueden compartir nodos y formar componentes conexas de cualquier tamaño.

## Diseño

- **Red:** 64 nodos. Cada arista vale 0.20 en los dos grupos, salvo las K alteradas, que valen p₁ en el grupo 2.
- **Muestras:** 100 redes por grupo y B = 1000 permutaciones.
- **Métodos y ajustes:** los mismos del Ejemplo 1 (`methods.R`, copia de `figura_distancia_anat`):
  - BrainNetTest original y combinado, con α = 0.05;
  - Fisher + BH, con q = 0.05;
  - NBS, con umbral primario p < 0.05, 0.01 y 0.001;
  - para la detección, además: minP y Fisher + BH con q calibrado.
- **Identificación:** p₁ = 0.5; K = 8, 32 y 128; 30 simulaciones por K.
- **Detección:**
  - K = 8, con p₁ = 0.30, 0.35, 0.40 y 0.45 (los mismos niveles que el Ejemplo 1);
  - K = 32, con p₁ = 0.27, 0.30, 0.33 y 0.36;
  - 200 simulaciones por nivel.
- **Hipótesis nula (p₁ = 0.20).** Es el mismo modelo que en el Ejemplo 1, así que se usan sus 300 simulaciones (`../figura_potencia_global/results/isolated64_K2_0.20.csv`). Fisher + BH calibrado usa el mismo q* que el Ejemplo 1, 0.0917.

## Archivos

| Archivo | Qué hace |
|---|---|
| `common.R` | Generador de las redes (`make_random`) y tamaño de la componente de cada arista alterada. |
| `run_ident.R <K> <p1>` | Identificación → `results_ident/K<K>_P<p1>/curves_raw.rds`. Guarda los caminos de p-valores de BrainNetTest, los p-valores de Fisher, la NBS con 6 umbrales, y en cada simulación las aristas alteradas y el tamaño de sus componentes. |
| `run_power.R <K> <p1>` | Detección → `results_power/random64_K<K>_<p1>.csv`, una fila por simulación. |
| `analyze_ident.R` | Arma `metrics.csv`, `summary.csv` (TPR y FDR con su error estándar, y el FDP condicionado a que se declare algo), `components.csv` (estructura de las aristas alteradas) y `tpr_by_size.csv` (TPR de cada método según el tamaño de la componente de la arista). |
| `analyze_power.R` | Arma `power_summary.csv` y `q_calibrated.csv`. |
| `pilot/` | Las dos corridas piloto de 20 simulaciones que se usaron para elegir los niveles de K = 32. |
| `logs/` | La salida de cada corrida. |

## Resultados

**Estructura de las aristas alteradas** (media de 30 simulaciones):

| K | Componentes | Mayor componente (aristas) | Aisladas | En componentes de más de 10 aristas |
|---|---|---|---|---|
| 8 | 6.5 | 2.1 | 66% | 0% |
| 32 | 8.6 | 16 | 13% | 47% |
| 128 | 1.1 | 128 | 0.05% | 99.9% |

**Identificación con p₁ = 0.5** (TPR / FDR; entre paréntesis, el valor con aristas aisladas del Ejemplo 1):

| K | BT original | BT combinado | Fisher + BH | NBS p<0.01 | NBS p<0.001 |
|---|---|---|---|---|---|
| 8 | 0.33 / 0.012 (0.51) | 0.61 / 0.017 (0.61) | 0.69 / 0.028 (0.73) | 0.17 / 0.25 (0.13) | 0.08 / 0.08 |
| 32 | 0.77 / 0.017 (0.78) | 0.74 / 0.011 (0.76) | 0.84 / 0.019 (0.83) | **0.83** / 0.37 (0.36) | 0.66 / 0.04 |
| 128 | 0.89 / 0.016 | 0.88 / 0.014 | 0.92 / 0.023 | **0.97** / 0.13 | 0.89 / 0.016 |

Con K = 32 y p < 0.01, la NBS detecta el 0.98 de las aristas que están en componentes de más de 10 aristas y el 0.53 de las aisladas. Las aisladas sólo las detecta cuando aristas de fondo las conectan con otras aristas que también pasan el umbral.

**Detección (proporción de rechazos al nivel 0.05):**

| Escenario | T | Combinado | minP | BH calibrado | NBS p<0.05 | NBS p<0.01 |
|---|---|---|---|---|---|---|
| K = 8, p₁ = 0.40 | 0.45 | 0.64 | 0.68 | 0.68 | 0.11 | 0.16 |
| K = 8, p₁ = 0.45 | 0.74 | 0.96 | 0.97 | 0.98 | 0.13 | 0.24 |
| K = 32, p₁ = 0.33 | 0.79 | 0.79 | 0.42 | 0.44 | 0.48 | 0.37 |
| K = 32, p₁ = 0.36 | 0.97 | 0.98 | 0.77 | 0.79 | 0.69 | 0.64 |

## Conclusión

BrainNetTest, minP y Fisher + BH no dependen de cómo están dispuestas las aristas alteradas: sus resultados son los del Ejemplo 1, salvo el error de simulación. En identificación con K = 8, el criterio original da 0.33 contra 0.51, pero ese valor tiene mucha variabilidad.

La NBS sí gana cuando las aristas alteradas forman componentes, aunque sigue declarando muchas aristas de fondo.

Con K = 32, el test global T tiene la mayor potencia media sobre las cuatro alternativas simuladas. El criterio combinado alcanza el 96% de esa potencia en la comparación de siete escenarios del artículo. [Resultados por escenario y método](../scenario_power.csv)

## Versión 8

- **K = 8 con 100 simulaciones.** Se corrió `N_SIMS=100 Rscript run_ident.R 8 0.5`; las primeras 30 simulaciones son las mismas que antes, y la copia anterior quedó en `results_ident_K8_30sims_backup/`.
  - Con 100 simulaciones de cada diseño (el aislado está en `../figura_n_chico`, iso n = 100, p₁ = 0.5), al azar contra aisladas:
    - original: 0.44 contra 0.47;
    - combinado: 0.65 contra 0.59;
    - Fisher + BH: 0.73 contra 0.73.
  - Las diferencias son de como mucho dos errores estándar, aproximadamente. El 0.51 del Ejemplo 1, que tenía 30 simulaciones, era error de simulación.
  - Con K = 8: 63% de las aristas alteradas quedan aisladas, hay 6.3 componentes y la más grande tiene 2.3 aristas.
- **Calibración.** Fisher + BH usa la regla nueva (q* = 0.0851). Con K = 32 y p₁ = 0.33, el calibrado pasa de 44% a 40%.
- Los resúmenes anteriores quedan como `*_v7.csv`.

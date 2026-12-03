# Muestras más chicas: n = 20, 50 y 100 redes por grupo (sección S7.6 del suplementario)

Se repiten los tres ejemplos del paper con menos redes por grupo. Los modelos y los ajustes son los mismos que en el paper (`common.R`):

- B = 1000;
- α = 0.05;
- Fisher + BH con q = 0.05;
- NBS con umbral primario p < 0.05, 0.01 y 0.001.

| Ejemplo | Detección (alternativa) | Identificación (efecto) |
|---|---|---|
| 1, aristas aisladas (64 nodos, K = 8, fondo 0.20) | p₁ = 0.45 | p₁ = 0.7 |
| 2, bloque sin variación por red | probabilidad intra-frontal 0.62 | 0.40 |
| 3, distancia con 64 electrodos | λF = 1.35 | λF = 0.75 |

**Detección.**
- Con n = 20 y n = 50: 200 simulaciones en la alternativa y 500 bajo H0 (200 más 300 con otras semillas, en los archivos `*_b.csv`).
- Con n = 100 se usan las corridas del paper (`figura_potencia_global`, `figura_bloques_v6` y `figura_distancia_anat`).
- Fisher + BH calibrado usa q* = el mayor valor nulo de p_simes con tasa de rechazo ≤ 5%, para cada ejemplo y cada n.

**Identificación.** 30 simulaciones para cada n, n = 100 incluido (se volvió a correr con este mismo código).

**Extra:** `run_ident.R iso 100 0.50` con 100 simulaciones. Es el diseño de aristas aisladas con K = 8 y p₁ = 0.5, y sirve para comparar con las aristas al azar (Figura S4).

| Archivo | Qué hace |
|---|---|
| `common.R` | Los tres generadores (`make_data`). |
| `run_ident.R <ex> <n> <nivel>` | Identificación → `results_ident/`. |
| `run_power.R <ex> <n> <nivel>` | Detección → `results_power/`. |
| `analyze.R` | Arma `ident_summary.csv`, `ident_metrics.csv` y `power_summary.csv`. La salida queda en `analyze_output.txt`. |

## Resultados

**Bajo H0, con n = 20 y 50** (3000 conjuntos de datos):

| Test | Tasa de rechazo |
|---|---|
| Combinado | 4.2% (entre 2.4% y 6.4% según ejemplo y n) |
| T solo | 4.9% |
| Fisher + BH con q = 0.05 | 0.3% |

**Detección con n = 50:**

| Ejemplo | T | Mejor NBS | Fisher + BH calibrado |
|---|---|---|---|
| Bloque | 82% | 24% | 16% |
| Distancia | 74% | 62% | 10% |

En el caso de aristas aisladas, el combinado da 47%, minP 46% y Fisher + BH 50%.

**Identificación con n = 20** (combinado / Fisher + BH / NBS p<0.01):

| Ejemplo | TPR | FDR del combinado |
|---|---|---|
| Aisladas | 0.30 / 0.12 / 0.03 | 0.05 |
| Bloque | 0.36 / 0.01 / 0.24 | 0.18 |
| Distancia | 0.41 / 0.00 / 0.16 | 0.09 |

El orden de los métodos es el mismo que con n = 100. BrainNetTest pierde menos que Fisher + BH, pero su FDR sube.

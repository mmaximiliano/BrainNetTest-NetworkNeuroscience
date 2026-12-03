# Potencia para detectar que las poblaciones difieren (pregunta global)

**Pregunta.** Con la misma tasa de falsas alarmas bajo H0 (5 %), ¿qué método detecta más seguido que dos poblaciones difieren cuando la diferencia es débil y está repartida en muchas aristas?

## Diseño

Cada escenario se corre sin diferencia (bajo H0) y con diferencias cada vez más grandes, siempre débiles. Hay 100 grafos por grupo y B = 1000 permutaciones.

| Modelo | Bajo H0 | Niveles con diferencia | Simulaciones |
|---|---|---|---|
| Bloque, 64 nodos (Ejemplo 2) | probabilidad intra-frontal 0.70 en ambos grupos | grupo 2 con 0.68, 0.66, 0.64 y 0.62 | 300 bajo H0, 200 por nivel |
| Distancia, 32 electrodos (montaje 10-20) | λ = 1.5 en ambos grupos | aristas frontales del grupo 2 con λ = 1.45, 1.40, 1.35 y 1.30 | 500 bajo H0, 200 por nivel |
| Distancia, 128 electrodos (Ejemplo 3) | λ = 1.5 | λ = 1.48, 1.46, 1.44 y 1.42 | 200 bajo H0; 150 con 1.46 y 1.44, 120 con 1.42 y 60 con 1.48 (es caro) |
| Aristas aisladas, 64 nodos (Ejemplo 1) | fondo 0.20; las K aristas también con 0.20 | K = 2: p₁ = 0.35, 0.40, 0.45 y 0.50; K = 8: p₁ = 0.30, 0.35, 0.40 y 0.45 | 300 bajo H0 (sirven para los dos K), 200 por nivel |

Los modelos de distancia son más finos porque ya con λ = 1.40 los 128 electrodos detectan siempre.

## Tests globales comparados (todos a nivel 0.05)

| Test | Qué hace |
|---|---|
| BrainNetTest, T (original) | Usa el estadístico L1 global, que es una suma sobre todas las aristas. Lo calibra por permutación con la convención B + 1. |
| BrainNetTest, combinado | Usa T y U con las mismas permutaciones. |
| minP (U solo) | Usa el mínimo p de Fisher, calibrado con las mismas permutaciones. Es el test de máximo de Westfall–Young, el equivalente "arista por arista" de T. |
| Fisher + BH, q = 0.05 | Dice que las poblaciones difieren si declara al menos una arista. Equivale al test de Simes, `p_simes < 0.05`. |
| Fisher + BH, q calibrado | Usa el q* que, en las simulaciones bajo H0 del mismo modelo, da un 5 % de rechazos. Así se compara con todos los demás a igual error. |
| NBS | Dice que difieren si declara alguna componente. Se prueba con umbral primario p < 0.05, 0.01 y 0.001. |

## Archivos

| Archivo | Qué es |
|---|---|
| `methods.R` | El mismo de `figura_efectos_debiles`, más la variante `local` (minP) de `run_bnt_both()`. |
| `run_power.R` | La corrida: `N_SIMS=200 Rscript run_power.R blocks 0.64` o `... distance 1.35 32`. Escribe `results/<modelo>_<nivel>.csv`, con una fila por simulación y el p-valor de cada test. |
| `analyze_power.R` | Resume → `power_summary.csv` (proporción de rechazos con IC binomial exacto) y `q_calibrated.csv`. |
| `figure_power.R` | Dibuja → `figure_power.pdf/.png`. |
| `logs/` | La salida de las corridas. |

## Resultados

Lo que sigue es la probabilidad de declarar que las poblaciones difieren. La primera fila de cada modelo es la hipótesis nula. Todos los tests usan nivel 0.05; BH calibrado usa el q* que da un 5 % de rechazos bajo H0 (0.19 en el bloque, 0.10 en distancia 32 y 0.11 en distancia 128).

| Escenario | T | Combinado | minP | BH, q = 0.05 | BH calibrado | NBS p<0.01 | NBS p<0.05 |
|---|---|---|---|---|---|---|---|
| Bloque, H0 (0.70) | 0.050 | 0.047 | 0.083 | 0.007 | 0.053 | 0.047 | 0.043 |
| Bloque 0.66 | 0.35 | 0.28 | 0.11 | 0.01 | 0.07 | 0.09 | 0.14 |
| Bloque 0.64 | **0.82** | 0.77 | 0.18 | 0.02 | 0.11 | 0.20 | 0.29 |
| Bloque 0.62 | **0.99** | 0.99 | 0.30 | 0.06 | 0.22 | 0.56 | 0.51 |
| Dist. 32, H0 (1.50) | 0.054 | 0.054 | 0.054 | 0.024 | 0.050 | 0.026 | 0.048 |
| Dist. 32, 1.40 | 0.21 | 0.16 | 0.07 | 0.02 | 0.06 | 0.11 | 0.20 |
| Dist. 32, 1.35 | **0.68** | 0.61 | 0.13 | 0.05 | 0.12 | 0.22 | 0.55 |
| Dist. 32, 1.30 | **0.98** | 0.96 | 0.24 | 0.08 | 0.23 | 0.53 | 0.92 |
| Dist. 128, H0 (1.50) | 0.03 | 0.05 | 0.05 | 0.01 | 0.05 | 0.03 | 0.07 |
| Dist. 128, 1.46 | 0.18 | 0.10 | 0.07 | 0.02 | 0.05 | 0.12 | 0.20 |
| Dist. 128, 1.44 | **0.43** | 0.33 | 0.05 | 0.02 | 0.05 | 0.23 | 0.43 |

- **Bajo H0** todos están cerca del 5 %, salvo BH nominal, que es conservador (1–2 %). minP en el bloque dio 8.3 % con 300 simulaciones; está en el borde de lo esperable por azar.
- **Con diferencias débiles y difusas, el test global T de BrainNetTest es el más potente**, con el mismo error bajo H0. En el bloque con 0.64 detecta 82 %, contra 29 % de la mejor NBS y 11 % de BH calibrado. El combinado pierde un poco frente a T (es el precio de cubrir también los efectos concentrados), pero sigue muy arriba de los demás.
- **Los tests de tipo máximo**, como minP y BH (Simes), tienen poca potencia acá, porque ninguna arista por sí sola se destaca.
- **La NBS queda en el medio.** Con umbral laxo (p < 0.05) se acerca a T sólo en el modelo de distancia, donde las aristas alteradas forman una gran componente.
- En **distancia 128** se usaron sólo 60 simulaciones por nivel, así que los intervalos son anchos.

## Agregado: aristas aisladas y más simulaciones con 128 electrodos

- `run_power.R isolated <p1> <nodos> <K>` corre el escenario del Ejemplo 1. Los archivos `results/*_b.csv` suman simulaciones con semillas independientes al mismo nivel (variables `SEED_OFFSET` y `OUT_SUFFIX`); `analyze_power.R` los junta automáticamente.

**Resultados con aristas aisladas (64 nodos):**

| Escenario | T | Combinado | minP | BH calibrado | NBS p<0.01 |
|---|---|---|---|---|---|
| K = 2, p₁ = 0.50 | 0.24 | 0.84 | 0.87 | 0.85 | 0.08 |
| K = 8, p₁ = 0.40 | 0.43 | 0.64 | 0.72 | 0.68 | 0.14 |

Acá T es el más débil. Los tests basados en la arista más significativa son los mejores, y el combinado recupera casi toda esa potencia.

**Resultados con 128 electrodos y λ = 1.42:** T 0.78, combinado 0.72, NBS p<0.05 0.73, NBS p<0.01 0.44, BH calibrado 0.06.

## Versión 8: calibración de Fisher + BH

q* pasa a ser el mayor valor nulo de p_simes con tasa de rechazo ≤ 5%. Antes era el cuantil del 5%, que con empates daba 5.3% en el modelo de aristas aisladas. Para las aristas aisladas, q* pasa de 0.0917 a 0.0851. Los resultados anteriores quedan en `power_summary_v7.csv` y `q_calibrated_v7.csv`.

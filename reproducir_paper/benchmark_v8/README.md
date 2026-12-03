# Benchmark del modelo de bloques escalado, sin variación por red (Tabla S4, versión 8)

Parte de `replication/benchmark_sbm.R` (`benchmark_sbm_original.R`). En `benchmark_sbm.R` se cambió:

- `INTRA_VAR = INTER_VAR = 0`, para que el modelo sea el del Ejemplo 2;
- `ACCURACY_ONLY = TRUE`: se calcula sólo la TPR y la FPR del procedimiento optimizado (BrainNetTest 0.2.2, criterio original), sin la implementación directa.

Los tiempos y speedups de las Tablas 1, S2 y S3 son los de la corrida original. En esta máquina los tiempos dan unas 8 veces más lentos y no son comparables. La corrida con tiempos quedó abortada; está en `benchmark_aborted_timing.log`.

| Archivo | Qué es |
|---|---|
| `results_a/` | N = 32, 64 y 128, todos los n (paquete). |
| `results_b/` | N = 256, n = 50 y 100 (paquete). |
| `bench_lowmem.R` → `results_lowmem/` | N = 256 y n = 200. Con el paquete esta configuración necesita más de 4 GB y el proceso se cortó dos veces por memoria (`bench_256_200.log`, `mem_256_200.log`). `bench_lowmem.R` reproduce exactamente el paquete (mismas permutaciones y misma regla de corte) calculando las contribuciones permutadas por bloques de aristas. Validado con N = 256 y n = 100: el mismo k, TPR y FPR en las 10 réplicas. |
| `summarize_accuracy.R` → `accuracy_v8.csv` | La tabla S4. |
| `benchmark_sbm_withvar_check.R` → `results_withvar/` | La misma corrida con la variación vieja, para ver cuánto cambia la cantidad de pasos de remoción: como mucho un 7%. |

## Resultado (TPR / FPR)

| N | n = 50 | n = 100 | n = 200 |
|---|---|---|---|
| 32 | 0.71 / 0.004 | 0.91 / 0.002 | 0.97 / 0 |
| 64 | 0.73 / 0.005 | 0.91 / 0.002 | 0.98 / <0.001 |
| 128 | 0.76 / 0.008 | 0.94 / 0.003 | 0.99 / <0.001 |
| 256 | 0.77 / 0.009 | 0.94 / 0.003 | 0.99 / <0.001 |

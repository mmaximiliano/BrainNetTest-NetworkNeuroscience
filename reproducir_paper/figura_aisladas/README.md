# Identificación de aristas alteradas aisladas

El Ejemplo 1 compara dos grupos de redes en los que cambian las probabilidades de *K* aristas sin nodos en común. Los resultados de esta carpeta alimentan la Figura 2B–C del artículo y las Figuras S3 y S4 del suplemento.

| Figura | Datos y cálculo |
| --- | --- |
| 2B–C | `summarize_identification.R` calcula la proporción media de aristas alteradas identificadas (TPR) y la proporción media de falsos descubrimientos (FDR) con los datos de `results/`. El script [fig_isolated.R](../figuras/fig_isolated.R) combina esos resultados con la potencia de los tests globales de `figura_potencia_global/` (panel A). |
| S3 | `figure_paper_isolated.R` combina los resultados de BrainNetTest en `results/` y los de NBS en `results_nbs_aislados/`. Para NBS se suprimen las conexiones de fondo de los extremos de las aristas alteradas. La figura usa los casos con 2*K* menor que el número de nodos. |
| S4 | [fig_random.R](../figuras/fig_random.R) usa el resumen de esta carpeta para comparar 32 aristas aisladas con 32 elegidas al azar. La comparación para 8 aristas usa 100 simulaciones de [figura_n_chico](../figura_n_chico/). |

## Diseño y semillas

Cada grupo tiene 50 o 100 redes de 32, 64 o 128 nodos. Las aristas de fondo tienen probabilidad 0.20. En el segundo grupo las *K* aristas alteradas tienen probabilidad 0.50 o 0.70. Se sortean de nuevo en cada réplica. Los valores de *K* son 1, 2, 8, 16, 32 y 64, hasta la mitad del número de nodos. Hay 30 réplicas por condición y 60 condiciones en cada diseño. Las figuras descritas arriba usan 100 redes por grupo.

BrainNetTest usa los criterios original y combinado con α = 0.05. Fisher + Benjamini–Hochberg usa q = 0.05. NBS usa α = 0.05 por componente y se evalúa con umbrales primarios de 0.05, 0.01 y 0.001. Las figuras usan 0.01. Los tests por permutación usan 1.000 permutaciones. La FDR es la media entre réplicas de la fracción de descubrimientos falsos, que vale cero si no se declara ninguna arista.

Los dos generadores (`run_isolated.R` y `run_nbs_aislados.R`) fijan la misma semilla por tamaño muestral, número de nodos, *K*, probabilidad y número de réplica. De ese modo ambos diseños usan las mismas parejas de nodos para las aristas alteradas. Los CSV por condición guardan los conteos de verdaderos y falsos positivos por método y réplica.

## Reproducción

Los comandos se ejecutan desde esta carpeta, en el entorno del estudio con BrainNetTest 0.3.0. [Instalación y reproducción completa](../../README.md)

Para reconstruir los resultados a partir de los CSV guardados:

```sh
Rscript --vanilla summarize_identification.R
Rscript --vanilla figure_paper_isolated.R
```

El primer comando escribe [figure_isolated_bh_n100_data.csv](figure_isolated_bh_n100_data.csv), con las medias y sus errores estándar por condición y método. El segundo escribe [figure_paper_isolated_n100_data.csv](figure_paper_isolated_n100_data.csv) y la Figura S3 en PDF y PNG. [PDF de referencia](../../figures/figure_paper_isolated_n100.pdf)

Para regenerar las simulaciones desde sus semillas, el flujo completo de la guía principal crea un directorio nuevo. En él, `run_all.R` ejecuta las 60 condiciones del diseño con conexiones de fondo y genera el resumen de identificación. A continuación, `run_all_nbs_aislados.R` repite las 60 condiciones para NBS con los extremos aislados y dibuja la Figura S3. Ambos programas retoman las réplicas pendientes si ya existe un CSV para esa condición.

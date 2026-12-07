# Aplicación a ABIDE I (Figura 7 y Tabla 2)

Comparación de 374 participantes con TEA y 442 controles de los 20 sitios de ABIDE I, con FD medio ≤ 0.2. La aplicación usa las series temporales de las 116 regiones AAL, preprocesadas con C-PAC, con filtro pasabanda y sin regresión de la señal global. La guía explica cómo reconstruir la Figura 7 y la Tabla 2 con los resultados guardados y cómo repetir el análisis desde los datos públicos. [Instrucciones](REPRODUCE.md)

## Redes
Para cada participante se calcula la matriz de correlaciones de Pearson y se arman dos redes binarias con densidad 10%, es decir, 667 de las 6670 aristas posibles:

- **pos:** las correlaciones más altas.
- **neg:** las correlaciones más bajas. En 467 de los 816 participantes, las 667 correlaciones seleccionadas son todas negativas.

## Métodos
- **BrainNetTest:** criterio combinado y original, test de Fisher, α = 0.05, B = 5000, una arista por paso.
- **minP**, con las mismas permutaciones.
- **Fisher + BH** con q = 0.05.
- **NBS** con umbral primario p < 0.05, 0.01 y 0.001 y nivel 0.05 por componente.

Las permutaciones de las etiquetas son **dentro de cada sitio**, porque la proporción de TEA varía entre sitios (de 32% a 62% en los sitios con al menos 20 participantes). BrainNetTest, minP y NBS usan las mismas permutaciones. Fisher + BH usa los valores p del test exacto de Fisher.

`identify_critical_links()` no tiene permutaciones restringidas. Por eso `bnt_strata()` hace los mismos cálculos con una lista de permutaciones dada. Con permutaciones sin restricción reproduce exactamente a `identify_critical_links()` de BrainNetTest 0.3.0: los mismos p-valores y los mismos conjuntos críticos con los dos criterios (`validate.R`, `logs/validate.txt`).

## Archivos
| Archivo | Qué hace |
|---|---|
| `common.R` | Lectura de los datos, armado de las redes y permutaciones dentro de cada sitio. |
| `bnt_strata.R` | BrainNetTest y minP con permutaciones dadas; también una versión que sólo calcula el test global, para el control negativo. |
| `methods.R` | Fisher, BH y NBS (el mismo código de las simulaciones). |
| `validate.R` | Validación contra el paquete 0.3.0. |
| `run_abide.R <pos\|neg> <B>` | Análisis principal → `results/abide_<net>.rds`. |
| `run_negcontrol.R <pos\|neg> <R> <B>` | Control negativo: R reasignaciones de las etiquetas dentro de cada sitio, y para cada una el test global con B permutaciones dentro de sitio → `results/negcontrol_<net>.csv`. |
| `make_outputs.R` | Arma `results/abide_summary.csv`, `critical_edges_<net>.csv`, `top_regions.csv`, `numbers.json` y `figures/real_data.pdf`. |
| `aal_layout.R` | Coordenadas 2D de las regiones AAL y el dibujo de la cabeza (tomados de `replication/analisis_816_sujetos.R`). |

Orden para reproducir: `run_abide.R pos 5000`, `run_abide.R neg 5000`, `run_negcontrol.R pos 200 1000`, `run_negcontrol.R neg 200 1000` y por último `make_outputs.R`. La carpeta de datos se indica con la variable de entorno `ABIDE_DIR`.

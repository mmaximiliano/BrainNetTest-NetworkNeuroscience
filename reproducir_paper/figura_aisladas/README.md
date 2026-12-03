# Aristas alteradas aisladas: BrainNetTest (original y combinado), FDR y NBS

Este estudio compara cuatro métodos cuando la diferencia entre dos poblaciones de redes está en **K aristas aisladas** (sin nodos en común). Tiene una figura para **100 redes por grupo** y otra para **50 redes por grupo**.

## Diseño

- **Redes:** 32, 64 y 128 nodos. Cada conexión tiene probabilidad 0.20 en los dos grupos.
- **Aristas alteradas:** en el segundo grupo, K aristas aisladas tienen probabilidad p₁ = 0.5 o 0.7. Se sortean de nuevo en cada simulación.
- **Valores de K:** 1, 2, 8, 16, 32, 64. Como las aristas no comparten nodos, K ≤ nodos/2: con 32 nodos, hasta K = 16; con 64, hasta 32; con 128, hasta 64.
- **Repeticiones:** 30 simulaciones por condición. Son 60 condiciones en total (1800 simulaciones).
- **Métodos:**

| Método | Detalle |
|---|---|
| BrainNetTest, test original | Regla de parada de `identify_critical_links()` con el p-valor global con B + 1 del paper nuevo (Ec. pvalue); α = 0.05, 1000 permutaciones. |
| BrainNetTest, test combinado | Estadístico global L1 (T) + estadístico local U = mínimo p de Fisher, combinados por min-p y calibrados por permutación. Es la sección *"A combined test for concentrated differences"*. Mismas permutaciones que el original. |
| FDR | Test exacto de Fisher por arista + Benjamini–Hochberg, q = 0.05. |
| NBS | Network-Based Statistic con componentes exactas y tamaño en aristas; 1000 permutaciones, FWER por componente 0.05. Se calcula con umbral primario p < 0.05, 0.01 y 0.001; la figura muestra p < 0.01. |

## Archivos

| Archivo | Qué hace |
|---|---|
| `methods_isolated.R` | Los cuatro métodos. Autocontenido: no depende de otros scripts. |
| `run_isolated.R` | Corre una condición: `Rscript run_isolated.R <N> <nodos> <K> <p1> [n_sims]`. Guarda después de cada simulación y retoma si se corta. |
| `run_all.R` | Corre las 60 condiciones y dibuja las dos figuras: `Rscript run_all.R`. |
| `validate_methods.R` | Comprueba que el test original de `methods_isolated.R` coincide con `identify_critical_links()` corrido con α' = (α(B+1) − 1)/B, que es equivalente a usar el p-valor con B + 1: `Rscript validate_methods.R`. |
| `update_bnt.R` | Recalcula las filas de BrainNetTest (original y combinado) de una condición con los p-valores con B + 1, sobre los mismos datos. Las versiones anteriores quedan en `results_previous/`. |
| `figure_isolated.R` | Dibuja la figura de un tamaño muestral: `Rscript figure_isolated.R 100` o `Rscript figure_isolated.R 50`. |
| `results/` | Un CSV por condición (`n<N>_p<nodos>_K<K>_P<p1>.csv`, una fila por simulación y método) y los resúmenes `summary_n100.csv` y `summary_n50.csv`, que incluyen los tres umbrales de NBS. |
| `figure_isolated_n100.pdf/.png` | Figura con 100 redes por grupo. |
| `figure_isolated_n50.pdf/.png` | Figura con 50 redes por grupo. |

**Paneles de las figuras:**
- **a:** proporción de aristas alteradas detectadas (TPR), con intervalo del 95%;
- **b:** proporción de aristas declaradas que son falsas (FDP), sumando todas las simulaciones;
- **c:** proporción de simulaciones con al menos una arista falsa.

Las filas son p₁ = 0.5 y 0.7; las columnas, el tamaño de la red. "n.d." indica que el método no declaró ninguna arista, así que el FDP no está definido.

## Cómo reproducir

```
Rscript run_all.R
```

- **Tiempo:** unas 4.5 h en un núcleo (una simulación con 128 nodos tarda unos 17 s). Con `QUICK <- TRUE` hace una prueba de 2 simulaciones por condición (unos 15 min), en `results_quick/`, sin tocar los resultados reales.
- **En paralelo:** se puede llamar a `run_isolated.R` por condición desde varias sesiones de R a la vez; cada condición escribe su propio archivo.
- **Requisitos:** R ≥ 4.0, BrainNetTest 0.2.2, igraph, ggplot2 y patchwork.

## Verificaciones

- `run_bnt_both()` coincide con `identify_critical_links()` corrido con α' = (α(B+1) − 1)/B: mismas aristas críticas y el mismo p global, una vez transformado como (1 + B·p)/(B + 1). Se comprobó en 5 configuraciones con 32, 64 y 128 nodos y con 50 y 100 redes por grupo (`validate_methods.R`).
- El test combinado de `run_bnt_both()` da las mismas aristas que el prototipo usado en `combined_test.pdf` (`comparacion_NBS/bnt_extreme.R`) en esas 5 configuraciones.
- Las 60 condiciones tienen 30 simulaciones cada una, sin duplicados.
- La NBS es la misma función `run_nbs()` validada contra `nbs_bct` (bctpy, Zalesky) y contra `brainGraph::NBS` (ver `comparacion_NBS/VALIDACION_NBS_BCT.md`).

## NBS aislados (corrida adicional, sólo NBS)

**Diseño.** Las mismas 60 condiciones y las mismas aristas alteradas (mismas semillas), pero con las aristas **efectivamente aisladas en la red**: los dos nodos de cada arista alterada no tienen ninguna otra conexión, en ningún grafo de ninguno de los dos grupos (probabilidad 0 para todas las demás aristas que los tocan). El resto de la red mantiene el fondo de 0.20. Cuando K = nodos/2, todos los nodos son extremos y la red contiene sólo las K aristas alteradas. Sólo se corre la NBS (umbrales p < 0.05, 0.01 y 0.001).

| Archivo | Qué hace |
|---|---|
| `run_all_nbs_aislados.R` | Corre las 60 condiciones de NBS aislados y dibuja las dos figuras. |
| `run_nbs_aislados.R` | Corre una condición: `Rscript run_nbs_aislados.R <N> <nodos> <K> <p1> [n_sims]`. Verifica en cada simulación que ningún extremo tenga otra conexión. |
| `results_nbs_aislados/` | Un CSV por condición (método `NBS aislados`) y los resúmenes `summary_nbs_two_n100.csv` y `summary_nbs_two_n50.csv`, que juntan las dos versiones de NBS. |
| `figure_nbs_two.R` | Dibuja las dos NBS lado a lado, con los tres umbrales: `Rscript figure_nbs_two.R 100` (o `50`). |
| `figure_nbs_two_n100.pdf/.png`, `figure_nbs_two_n50.pdf/.png` | Figuras: en naranja la NBS con los datos originales; en violeta, NBS aislados. |

**Para reproducirlo**, después de `run_all.R` (la figura usa también la NBS de `results/`):

```
Rscript run_all_nbs_aislados.R     # 60 condiciones + las dos figuras (unos 80 min)
```

## Actualización: p-valores con B + 1

En el paper nuevo, el p-valor global (Ec. pvalue) y el del test combinado (Ec. pvalue_comb) cuentan el valor observado entre los B + 1 valores, así que nunca bajan de 1/(B+1). `update_bnt.R` recalculó con esa definición las filas de BrainNetTest de las 60 condiciones, sobre los mismos datos (en cada simulación se comprueba con la fila de FDR que los datos son los mismos). Las versiones anteriores, con el p-valor 1/B del paquete 0.2.2, quedan en `results_previous/`.

- **Test original:** cambió en 40 de las 1800 simulaciones.
- **Test combinado:** cambió en 22 de las 1800 simulaciones.
- En cada simulación que cambió, el procedimiento declara exactamente una arista menos, porque se detiene un paso antes.
- Ninguna cifra citada en los textos ni en los captions cambia.

Las filas de FDR y NBS no cambian. Correr `run_isolated.R` desde cero da el mismo resultado que la actualización.

## Test combinado con estadístico local de Simes (corrida adicional)

> **Nota:** esta variante exploratoria se corrió con la convención anterior (p-valores 1/B), y `figure_simes_n*.pdf` compara con el test combinado de entonces. No se usa en el paper y no se actualizó.

**Idea.** En el test combinado, la parte local usa U = mínimo p de Fisher de las aristas que quedan. Esta variante la reemplaza por el estadístico de Simes, S = mín_i m·π_(i)/i, que es la forma de Benjamini–Hochberg para testear la nula global. Todo lo demás no cambia: el estadístico global L1, la combinación por min-p, las mismas permutaciones y la eliminación iterativa de aristas. Se corrió sobre los mismos datos (mismas semillas). En cada simulación, el script verifica que el test original y el combinado den exactamente las mismas aristas que en `results/`.

| Archivo | Qué hace |
|---|---|
| `methods_isolated.R` | `run_bnt_both(..., variants = c("original", "combined", "combined_simes"))`. Por defecto calcula sólo las dos primeras, así que los resultados anteriores no cambian. |
| `run_simes.R` | Corre una condición: `Rscript run_simes.R <N> <nodos> <K> <p1> [n_sims]`. |
| `run_all_simes.R` | Corre las 60 condiciones y dibuja las dos figuras (unas 4 h en un núcleo). Para repartir el trabajo entre W procesos: `Rscript run_all_simes.R <w> <W>`. |
| `figure_simes.R` | Figura: original, combinado con U, combinado con Simes y FDR. Uso: `Rscript figure_simes.R 100` (o `50`). |
| `results_simes/` | Un CSV por condición y los resúmenes `summary_simes_n100.csv` y `summary_simes_n50.csv`. |
| `figure_simes_n100.pdf/.png`, `figure_simes_n50.pdf/.png` | Las figuras. |

**Resultado.** Simes prácticamente no cambia nada. La mayor ganancia es con 128 nodos, p₁ = 0.5 y K = 16 (n = 100): el TPR pasa de 0.51 a 0.55, mientras que FDR llega a 0.68. En el resto de las condiciones la diferencia es de 0 a 0.02, y la proporción de simulaciones con alguna arista falsa es idéntica.

El motivo es que el procedimiento es iterativo: saca las aristas más fuertes una por una y vuelve a testear las que quedan. Por eso la próxima candidata siempre ocupa el rango 1 entre las restantes, y para i = 1 Simes coincide con el mínimo p. La ventaja de BH (umbral i·q/m para la i-ésima arista) desaparece porque las aristas ya detectadas se eliminan en lugar de contarse. La diferencia con FDR viene del tipo de error que se controla (FWER paso a paso frente a FDR), no del estadístico local.

## Figura para el paper (aristas aisladas, n = 100)

`figure_paper_isolated.R` dibuja `figure_paper_isolated_n100.pdf/.png`. Tiene dos paneles: (A) TPR y (B) FDR, que es el promedio entre simulaciones de la proporción de aristas declaradas que son falsas (0 si no se declara ninguna), con intervalos del 95%. Compara BrainNetTest original, BrainNetTest combinado (datos de `results/`) y la NBS con p < 0.01 sobre los datos de NBS aislados (`results_nbs_aislados/`). No incluye K = nodos/2. Los valores graficados están en `figure_paper_isolated_n100_data.csv` y el caption en LaTeX, en `figure_paper_isolated_caption.tex`.

Uso: `Rscript figure_paper_isolated.R`.

## Figura de material suplementario (n = 100)

`supp_mat_figure_isolated.R` dibuja `supp_mat_figure_isolated_n100.pdf/.png`. Es la misma figura que la del paper, pero con el diseño original: las aristas alteradas no comparten nodos, pero sus extremos mantienen las conexiones del fondo, de modo que la NBS puede unirlas al fondo en una componente. Los tres métodos (BrainNetTest original, combinado y NBS con p < 0.01) usan los mismos datos, de `results/`, y se muestran todos los K. Los valores graficados están en `supp_mat_figure_isolated_n100_data.csv` y el caption, en `supp_mat_figure_isolated_caption.tex`.

Uso: `Rscript supp_mat_figure_isolated.R`.

## Figura con Fisher + BH (Ejemplo 1 de la versión NETN)

`figure_isolated_bh.R` dibuja `figure_isolated_bh_n100.pdf/.png`. Es la figura principal del Ejemplo 1 (la misma que `supp_mat_figure_isolated_n100`) con un cuarto método: tests de Fisher por arista con Benjamini–Hochberg (q = 0.05), en verde. Usa los mismos datos de `results/`, donde el método se llama "FDR". Los valores están en `figure_isolated_bh_n100_data.csv` y el caption, en `figure_isolated_bh_caption.tex`.

**Resultado:**

- Con p₁ = 0.7, Fisher + BH y el combinado detectan todas las aristas.
- Con p₁ = 0.5 y K ≤ 2 dan casi lo mismo. Con K ≥ 8, Fisher + BH detecta más; la mayor diferencia es con 128 nodos y K = 16: 0.68 contra 0.51.
- El FDR de Fisher + BH es como máximo 0.05; el del combinado queda por debajo de 0.09.

Uso: `Rscript figure_isolated_bh.R`.

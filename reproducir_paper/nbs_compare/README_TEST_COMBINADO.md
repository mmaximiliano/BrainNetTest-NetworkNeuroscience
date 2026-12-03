# Test combinado de BrainNetTest: cómo reproducir todo

Este archivo describe el material de la sección *"A combined test for concentrated differences"* (`seccion_test_combinado.tex`), de los cambios a la sección de optimización (`cambios_optimizacion.tex`) y de la figura `combined_test.pdf` (`fig:combined`).

## Para reproducirlo

Desde esta carpeta (`comparacion_NBS`):

```
Rscript run_combined_test.R      # simulaciones + figura (unas 2 h)
Rscript time_combined.R          # tiempos de cómputo (1 min)
```

- **Prueba rápida:** con `QUICK <- TRUE` en `run_combined_test.R` corre 2 simulaciones por condición en unos 6 minutos. Escribe en `results_comb_quick/` y `combined_test_quick.pdf`, así que nunca pisa los resultados reales.
- **Si se corta:** al volver a correrlo retoma desde la última simulación guardada.
- **Requisitos:** R ≥ 4.0, **BrainNetTest 0.2.2**, ggplot2 y patchwork. Probado con R 4.3.3 en Linux.

## Qué hace cada archivo

| Archivo | Qué hace |
|---|---|
| `run_combined_test.R` | Lanzador. Corre las 21 condiciones con el test original (`BNT`) y el combinado (`Comb`), más FDR como referencia, y después dibuja la figura. |
| `eval_extreme.R` | Genera los datos de una condición (mismas semillas que los estudios anteriores) y aplica los tres métodos. Escribe un CSV por condición y guarda después de cada simulación. |
| `bnt_extreme.R` | Prototipo del test. Ver el detalle abajo. |
| `methods.R` | Funciones comunes: p de Fisher por arista y Fisher + Benjamini–Hochberg (FDR). |
| `combined_figure.R` | Resume los CSV (`results_comb/summary.csv`) y dibuja `combined_test.pdf/png`. |
| `time_combined.R` | Mide el tiempo del original contra el combinado. |
| `data/maxi_128_3D_electrodos.csv` | Posiciones de los 128 electrodos (modelo de distancia, Ej. 2). |
| `results_comb/` | Resultados de la corrida del paper, con los p-valores con B + 1: un CSV por condición, más `summary.csv`. |
| `results_comb_previous/` | La corrida anterior, con los p-valores 1/B (sólo como referencia). |

**Detalle de `bnt_extreme.R`.** Usa las funciones internas de BrainNetTest 0.2.2, con las mismas permutaciones (misma semilla) y el mismo orden de aristas que `identify_critical_links()`, y sólo cambia el test global:
- `"BNT"` es el test original con el p-valor global con B + 1 (Ec. pvalue del paper nuevo). Coincide con `identify_critical_links()` corrido con α' = (α(B+1) − 1)/B.
- `"Comb"` es el test combinado, con las fórmulas del paper (Ec. pvalue_comb).
- Las variantes `"BNT+max"` (z²) y `"aSPU"` son antecedentes; no se usan en la figura.

## El algoritmo del test combinado (`"Comb"` en `bnt_extreme.R`)

1. **Ranking y conteos.** Se calculan los p de Fisher por arista y se ordenan las aristas, igual que el paquete. Con las funciones internas se obtienen las contribuciones $\Delta_e$ de cada arista y los conteos por grupo, para los datos observados y para las $B = 1000$ permutaciones.
2. **Tabla de Fisher.** Una tabla hipergeométrica $H(c, x)$ da el p de Fisher bilateral para cada total $c$ de grafos con la arista y cada cantidad $x$ de ellos en el grupo 1. Coincide con `fisher.test` hasta 10⁻¹⁵. Los p permutados se leen de la tabla, porque $c$ no cambia al permutar.
3. **Valores para cada paso de remoción $s$** (para el observado y cada permutación):
   - $T^{[s]}$: suma de los $\Delta_e$ de las aristas que quedan (suma acumulada desde el final);
   - $U^{[s]}$: mínimo p de Fisher entre las aristas que quedan (mínimo acumulado desde el final).
4. **p-valores en cada paso $s$:** el observado es el elemento $j = 0$ de un conjunto de $B + 1$ valores.
   - Para cada $j = 0, \dots, B$: $\hat p^{\,\mathrm{global}}_j = \frac{1}{B+1}\sum_{k=0}^{B} \mathbb I\{T_k \le T_j\}$ y $\hat p^{\,\mathrm{local}}_j = \frac{1}{B+1}\sum_{k=0}^{B} \mathbb I\{U_k \le U_j\}$. Las sumas incluyen $k = j$.
   - $Q_j = \min(\hat p^{\,\mathrm{global}}_j, \hat p^{\,\mathrm{local}}_j)$ y $\hat p^{\,\mathrm{comb}} = \frac{1}{B+1}\sum_{j=0}^{B} \mathbb I\{Q_j \le Q_0\}$, que nunca es menor que $1/(B+1)$.
   - $\hat p^{\,\mathrm{global}}_0$ es el p-valor del test original (Ec. pvalue).
5. **Regla de parada.** Si $\hat p^{\,\mathrm{comb},[0]} > \alpha$ no se declara nada. Si no, se quitan aristas en orden hasta el primer $s$ con $\hat p^{\,\mathrm{comb},[s]} > \alpha$, y el conjunto crítico son las primeras $s$ aristas.

## Las 21 condiciones

En todas: $n = 100$ grafos por grupo, 30 simulaciones (100 en el nulo), $B = 1000$ y $\alpha = 0.05$.

| Grupo | Condiciones | Semillas (las mismas que antes) |
|---|---|---|
| Una arista alterada (0.20 → p₁) | 32 / 64 / 128 nodos × p₁ = 0.50 / 0.70 / 0.90 | `single_edge.R` |
| K aristas aisladas (0.20 → 0.55) | 64 y 128 nodos × K = 2 / 8 / 32 | `showcase_nbs.R` (64), `isolated_p128.R` (128) |
| Ejemplos del paper | Ej. 1 bloque p = 0.40 (paper) y 0.55; Ej. 2 distancia λ = 0.75 (paper) y 1.15 | `replication/article.R` (semillas 123 y 456) |
| Sin diferencias | Erdős–Rényi 0.20, 64 y 128 nodos | `showcase_nbs.R` |

## Verificaciones hechas

- La versión `"BNT"` del prototipo y `run_bnt_both()` (en `figura_aisladas`, `figura_distancia` y `figura_bloques`) dan las mismas aristas críticas, tanto con el test original como con el combinado, en 4 configuraciones. Las dos coinciden con `identify_critical_links()` corrido con α' (`figura_aisladas/validate_methods.R`).
- En los ejemplos del paper, las tasas del test original no cambian con el p-valor con B + 1 (Ej. 1: TPR 0.913; Ej. 2: 0.935).
- Con la definición con B + 1, la única cifra citada en la sección que cambia es la del Ej. 1 débil con el test combinado: 0.422 → 0.421.
- La tabla de Fisher coincide con los p del paquete (diferencia máxima 6.7·10⁻¹⁶).
- Las filas del original y de FDR coincidieron 1540/1540 con una corrida anterior independiente (con los p-valores 1/B).
- Retomar una corrida cortada da exactamente lo mismo que correrla de una vez.
- Desde una carpeta vacía con sólo estos archivos, la prueba rápida reproduce las primeras 2 simulaciones de cada condición: 126/126 filas idénticas.

## Limitaciones del prototipo

- **Sólo dos grupos.** La tabla de Fisher vale para $m = 2$; con más grupos habría que recalcular el test por arista en cada permutación.
- **Depende de BrainNetTest 0.2.2.** Usa funciones internas del paquete (`.observed_edge_deltas`, `.permuted_edge_counts`, `.permuted_edge_deltas`, `.graph_edge_matrix`). Si cambian en otra versión, hay que adaptarlo.
- **Es un prototipo en R puro, fuera del paquete.** Para el paper habría que incorporarlo a `identify_critical_links()`.

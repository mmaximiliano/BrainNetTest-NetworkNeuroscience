# Validación de nuestra NBS contra la implementación de referencia (Zalesky, Brain Connectivity Toolbox)

**Referencia:** `bct.nbs_bct` de **bctpy 0.6.0** (PyPI), port a Python de `nbs_bct.m`, la NBS que Zalesky escribió para la Brain Connectivity Toolbox. La usamos sin modificar.

Define la NBS igual que el paper original:
- estadístico t de dos muestras en cada arista;
- umbral sobre el t;
- tamaño de componente = número de aristas;
- p = proporción de permutaciones cuyo componente máximo es ≥ al observado.

Las componentes las calcula con su propio algoritmo (unión de conjuntos), independiente de igraph.

**Procedimiento:**
1. `validate_nbs_bct_prep.R` genera los datos y las permutaciones.
2. `validate_nbs_bct_run.py` corre bctpy inyectándole **las mismas permutaciones**.
3. `validate_nbs_bct_compare.R` compara con `run_nbs()`.

## Resultado (`validation/nbs_vs_bctpy.csv`)

| Caso | Umbral | Permutaciones | Componentes | Mayor | Mismos tamaños | Mismos p | Nula idéntica | Aristas declaradas | Mismas aristas |
|---|---|---|---|---|---|---|---|---|---|
| Bloque (Ej. 1, sim 1 del paper) | 0.05 | 1000 | 1 | 193 | sí | sí | 1000/1000 | 193 | sí |
| | 0.01 | 1000 | 6 | 110 | sí | sí | 1000/1000 | 110 | sí |
| | 0.001 | 1000 | 1 | 90 | sí | sí | 1000/1000 | 90 | sí |
| 16 aristas aisladas (64 nodos) | 0.05 | 1000 | 1 | 112 | sí | sí | 1000/1000 | 0 | sí |
| | 0.01 | 1000 | 9 | 25 | sí | sí | 1000/1000 | 25 | sí |
| | 0.001 | 1000 | 17 | 2 | sí | sí | 1000/1000 | 0 | sí |
| Distancia (Ej. 2, 128 electrodos) | 0.05 | 200 | 1 | 4697 | sí | sí | 200/200 | 4697 | sí |
| | 0.01 | 200 | 1 | 4056 | sí | sí | 200/200 | 4056 | sí |
| | 0.001 | 200 | 1 | 3063 | sí | sí | 200/200 | 3063 | sí |
| Nulo, 128 nodos | 0.05 | 200 | 1 | 414 | sí | sí | 200/200 | 0 | sí |
| | 0.01 | 200 | 11 | 65 | sí | sí | 200/200 | 0 | sí |
| | 0.001 | 200 | 6 | 1 | sí | sí | 200/200 | 0 | sí |

**Conclusión:** 12/12 casos idénticos en todo: componentes, distribución nula (7200/7200 permutaciones), p-valores y aristas declaradas.

Nota: en la columna "Mismos p", la primera versión del script de comparación daba falsas diferencias. `run_nbs()` también lista los nodos aislados como "componentes" de tamaño 0, con p = 1 y sin aristas. Al filtrarlos coincide todo; las aristas declaradas ya coincidían desde el principio.

## Resumen de la validación de la NBS

| Implementación de referencia | Relación con Zalesky | Resultado |
|---|---|---|
| **bctpy `nbs_bct`** | port del código del autor | **12/12 idénticos** |
| brainGraph `NBS` (con su error corregido) | independiente | 9/9 idénticos |
| NBR `nbr_lm` | independiente | idéntico en lo observado; difiere sólo por su error de etiquetado en las permutaciones |

# Validación de la implementación de NBS

La NBS del paper es `run_nbs()`, que está en `methods.R` de cada carpeta de simulación. Se comparó con `nbs_bct` del Brain Connectivity Toolbox (bctpy) en datos de prueba, y dio las mismas componentes y los mismos p-valores.

- **Resultado:** `nbs_vs_bctpy.csv`.
- **Detalle:** `VALIDACION_NBS_BCT.md`.
- **Scripts:** `validate_nbs_bct_prep.R`, `validate_nbs_bct_run.py` y `validate_nbs_bct_compare.R` quedaron en la carpeta `comparacion_NBS` de Dropbox. Dependen de otros archivos de esa carpeta y se corren desde ahí.

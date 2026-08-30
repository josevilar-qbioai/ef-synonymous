# Changelog

Todas las versiones notables de `ef-synonymous`. Formato basado en
[Keep a Changelog](https://keepachangelog.com/); versionado
[SemVer](https://semver.org/).

## [0.3.0] — 2026-08-30

### Added
- **Canal de conservación (opcional).** `score()` y `predict_proba()` aceptan
  `phylop=` (phyloP100way, hg38, en la posición genómica de la variante) y usan
  entonces un modelo de **3 features** (`model_phylop.json`): σ + G>A + phyloP.
  Leave-one-gene-out sobre el mismo conjunto gene-matched (n=774, 261P/513B,
  168 genes): **0.699 → 0.809**, Δ +0.110 [+0.076, +0.146], p<1e-4.
- CLI: `--phylop VALOR` y `--phylop-at chrN:POS` (descarga el valor de la API de
  UCSC; comodidad interactiva, no vía de producción).
- Plugin VEP: parámetro `phylop_field=NOMBRE` para leer la conservación de una
  anotación `--custom`, y campo de salida `EF_phyloP`.
- Bloque `conservation` en el dossier: declara si se usó conservación, con qué
  valor y, si no, por qué. El modelo empleado aparece en `model.features`.

### Changed
- El paquete incluye ahora dos modelos. Sin `phylop`, **el comportamiento es
  idéntico a 0.2.2** (mismo `model.json`, mismos números: la variante de
  referencia sigue dando 0.688068). Añadir conservación no mueve en silencio
  ningún resultado publicado.

### Notes
- La conservación **no se puede calcular desde la secuencia**: hay que anotarla.
  Por eso es opcional — obligarla rompería la inferencia offline y sin
  dependencias, que es la propiedad que define al paquete.
- Honestidad sobre el reparto de mérito: phyloP sola da 0.788 en ese conjunto.
  La física aporta **+0.021 [+0.005, +0.037] (p=0.006)** sobre la conservación
  sola. σ aporta, pero el eje dominante es la conservación.
- Los umbrales ACMG ilustrativos **no** se han recalibrado para el modelo de 3
  features; se mantienen porque ambos se entrenan sobre conjuntos gene-matched
  de escala comparable (~1:2), no porque estén validados.

## [0.2.2] — 2026-07-24

### Changed
- Actualizada la referencia de la CNN dedicada del Paper 1 tras reentrenar con
  parámetros Turner (RNA): **AUC 0.683 → 0.709** (out-of-fold 0.693). El modelo
  σ+G>A de 2 variables (0.671 pooled / 0.680 leave-genes-out) recupera la mayor
  parte y queda a la par con la CNN en el set gene-matched (CNN 0.659).
- `model.json`: `reference_cnn_auc` 0.683 → 0.709 (aparece en el dossier auditable).
- README y docstrings actualizados. El motor σ+G>A no cambia — solo la cifra de referencia.

## [0.2.1] — 2026-07-18

### Changed
- README bilingüe (English + Español) para la ficha de PyPI.
- `pip install ef-synonymous` como instalación principal (ya publicado en PyPI).

## [0.2.0] — 2026-07-18

### Added
- Motor self-contained `engine.py` (numpy-only): parámetros Turner embebidos,
  `stacking_profile`, `sigma_signed`, `is_g_to_a`, `synonymy`. Sin dependencia de
  `core/` ni PyTorch.
- `SynonymousSigmaPredictor` con `predict_proba` y `score` (dossier auditable
  completo: features, z-scores, contribuciones al logit, ACMG, sinonimia,
  applicability, versión y coeficientes del modelo).
- CLI `ef-syn score`: entrada por CDS literal, FASTA o descarga por transcrito
  (Ensembl REST); salida humana o `--json`.
- Plugin Ensembl VEP `EFSynonymous.pm` (`EF_sigma`, `EF_score`, `EF_acmg` para
  variantes `synonymous_variant`).
- Tests de ground truth (CACNA1C c.213G>A → σ=1.67, P=0.688068), verificados
  también contra la implementación JS del prototipo web (tolerancia 1e-6).
- Empaquetado `pyproject.toml` (entry point `ef-syn`, `model.json` como
  package-data), CI GitHub Actions (Python 3.8/3.10/3.12).

### Model
- σ + G>A (regresión logística de 2 variables, parámetros Turner de RNA).
  Entrenado sobre ClinVar sinónimas v2 (n=1957; 657P/1300B; 456 genes).
  AUC 0.671 pooled / 0.680 leave-genes-out ≈ CNN dedicada del Paper 1 (0.683).

### Notes
- Research use only. Umbrales de mapeo ACMG ilustrativos, sin calibrar.
- Método cubierto por patente P202630522 (OEPM); código bajo MIT.

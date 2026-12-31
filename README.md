# ef-synonymous

[![CI](https://github.com/josevilar-qbioai/ef-synonymous/actions/workflows/ci.yml/badge.svg)](https://github.com/josevilar-qbioai/ef-synonymous/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/ef-synonymous.svg)](https://pypi.org/project/ef-synonymous/)
[![Python](https://img.shields.io/pypi/pyversions/ef-synonymous.svg)](https://pypi.org/project/ef-synonymous/)
[![License: MIT](https://img.shields.io/badge/License-MIT-teal.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/Paper-10.5281%2Fzenodo.20275792-blue)](https://doi.org/10.5281/zenodo.20275792)

**English** · [Español](#español)

---

## English

**Glass-box** pathogenicity scoring for **synonymous** variants from a single
interpretable physical observable: the signed nearest-neighbor stacking ΔΔG
(Turner RNA parameters) plus the G>A mutational bias.

A **2-variable** model that reproduces the dedicated CNN of Paper 1
(AUC 0.671 pooled / 0.680 leave-genes-out; dedicated CNN 0.709, on par on the gene-matched set). Inference is
**numpy-only** — no PyTorch, no GPU, no external services. It is the same logic
as the web prototype and `core/synonymous_sigma_predictor.py`, verified to 1e-6.

> ⚠ **Research use only.** Not a medical device. The ACMG mapping thresholds are
> illustrative and not clinically calibrated.

### Install

```bash
pip install ef-synonymous
```

### CLI

```bash
# literal CDS + HGVS
ef-syn score --cds ATGGTC...TAG --hgvs c.213G>A --gene CACNA1C

# from a local FASTA
ef-syn score --cds-file NM_000719.cds.fasta --pos 213 --ref G --alt A

# fetching the CDS of a transcript (Ensembl REST, user's network)
ef-syn score --transcript ENST00000399655 --hgvs c.213G>A

# auditable JSON dossier (the SaMD argument)
ef-syn score --cds-file cds.fasta --hgvs c.213G>A --json

# with the conservation channel (leave-one-gene-out AUC 0.699 -> 0.809)
ef-syn score --cds-file cds.fasta --hgvs c.213G>A --phylop 4.31
ef-syn score --cds-file cds.fasta --hgvs c.213G>A --phylop-at chr12:2170000
```

Human-readable output:

```
EF-Synonymous  ·  c.213G>A  (CACNA1C)
  score_sigma (P pathogenic): 0.688
  ACMG: PP3 (supporting pathogenic)  [illustrative thresholds, uncalibrated]
  codon: GCG(A) -> GCA(A)  — synonymous ✓
  glass-box (contributions to the logit):
    intercept             -0.062
    sigma_signed    1.67  +0.071
    is_GtoA            1  +0.782
    logit = 0.791  ->  P = 0.688
```

### Library

```python
from ef_synonymous import SynonymousSigmaPredictor
clf = SynonymousSigmaPredictor.load()
clf.predict_proba(cds, cds_pos=213, ref="G", alt="A")               # 0.688... (2 features)
clf.predict_proba(cds, 213, "G", "A", phylop=4.31)                  # 0.798... (3 features)
clf.score(cds, 213, "G", "A", gene="CACNA1C", phylop=4.31)          # full dossier (dict)
```

`phylop` is optional. Omit it and you get exactly the v0.2.x numbers; supply it
and the model switches to three features. The dossier's `conservation` block
always states which model ran and why.

### Ensembl VEP plugin

```bash
cp vep_plugin/EFSynonymous.pm ~/.vep/Plugins/
vep -i input.vcf --plugin EFSynonymous

# with conservation (recommended)
vep -i input.vcf \
    --custom file=hg38.phyloP100way.bw,short_name=phyloP,format=bigwig,type=exact \
    --plugin EFSynonymous,phylop_field=phyloP
```

Adds `EF_sigma`, `EF_phyloP`, `EF_score` and `EF_acmg` to `synonymous_variant` records. The
plugin delegates to the CLI (same engine). At scale, the production path is a
precomputed per-transcript cache or a REST endpoint — this plugin is the
reference implementation of the integration.

### How it works (and what it is not)

The model is a logistic regression over **two physical observables** that matches
the dedicated CNN of Paper 1 (AUC 0.709, Turner RNA):

- **σ (sigma_signed):** signed sum of nearest-neighbor stacking ΔΔG (Turner RNA
  parameters) over ±10 nt around the variant — local thermodynamic
  destabilization of the mRNA.
- **is_GtoA:** G>A transition (CpG mutational bias, 2.60× enriched in pathogenic).

**Conservation channel (optional, v0.3.0).** Supply `phylop` — phyloP100way at
the variant's genomic position — and a three-feature model runs instead.
Leave-one-gene-out on the same gene-matched set (n=774; 261P/513B; 168 genes):

| model | AUC (leave-one-gene-out) |
|---|---|
| σ + G>A | 0.699 |
| phyloP alone | 0.788 |
| **σ + G>A + phyloP** | **0.809** |

Conservation adds +0.110 [+0.076, +0.146] over σ+G>A; the physics adds
+0.021 [+0.005, +0.037] over conservation alone. Both are real, but the dominant
axis is conservation — we say so rather than hiding it. Conservation cannot be
computed from sequence, so it stays optional: forcing it would break the offline,
dependency-free inference that defines this package.

Everything runs locally with numpy. Each prediction is reproducible, auditable
and traceable variant by variant — the **glass-box argument for SaMD/ACMG**.
AUC ~0.68 = supporting evidence, not a verdict; wide gray zone; illustrative,
uncalibrated ACMG thresholds. Do not use for clinical decisions.

### Method and license

Code under the MIT license. The **method** (mRNA nearest-neighbor thermodynamic
fingerprinting) is free to use: a patent application (**P202630522**, OEPM, April
2026) was filed and is not being pursued, so no separate licence is needed.
Paper 1: [Zenodo 10.5281/zenodo.20275792](https://doi.org/10.5281/zenodo.20275792).

QMetrika Labs · Jose Antonio Vilar Sánchez.

---

## Español

Scoring **glass-box** de patogenicidad de variantes **sinónimas** a partir de un
único observable físico interpretable: el ΔΔG de apilamiento *nearest-neighbor*
con signo (parámetros Turner de RNA) más el sesgo mutacional G>A.

Un modelo de **2 variables** que reproduce a la CNN dedicada del Paper 1
(AUC 0.671 pooled / 0.680 leave-genes-out; CNN dedicada 0.709, a la par en el set gene-matched). Inferencia **solo con
numpy** — sin PyTorch, sin GPU, sin servicios externos. Es la misma lógica del
prototipo web y de `core/synonymous_sigma_predictor.py`, verificada a 1e-6.

> ⚠ **Research use only.** No es un dispositivo médico. Los umbrales de mapeo
> ACMG son ilustrativos y no están calibrados clínicamente.

### Instalación

```bash
pip install ef-synonymous
```

### CLI

```bash
# CDS literal + HGVS
ef-syn score --cds ATGGTC...TAG --hgvs c.213G>A --gene CACNA1C

# desde un FASTA local
ef-syn score --cds-file NM_000719.cds.fasta --pos 213 --ref G --alt A

# descargando el CDS de un transcrito (Ensembl REST, red del usuario)
ef-syn score --transcript ENST00000399655 --hgvs c.213G>A

# dossier auditable JSON (el argumento SaMD)
ef-syn score --cds-file cds.fasta --hgvs c.213G>A --json

# con el canal de conservación (AUC leave-one-gene-out 0.699 -> 0.809)
ef-syn score --cds-file cds.fasta --hgvs c.213G>A --phylop 4.31
ef-syn score --cds-file cds.fasta --hgvs c.213G>A --phylop-at chr12:2170000
```

Salida humana:

```
EF-Synonymous  ·  c.213G>A  (CACNA1C)
  score_sigma (P patogénica): 0.688
  ACMG: PP3 (supporting pathogenic)  [umbrales ilustrativos, sin calibrar]
  codón: GCG(A) -> GCA(A)  — sinónima ✓
  glass-box (contribuciones al logit):
    intercepto            -0.062
    sigma_signed    1.67  +0.071
    is_GtoA            1  +0.782
    logit = 0.791  ->  P = 0.688
```

### Librería

```python
from ef_synonymous import SynonymousSigmaPredictor
clf = SynonymousSigmaPredictor.load()
clf.predict_proba(cds, cds_pos=213, ref="G", alt="A")            # 0.688... (2 features)
clf.predict_proba(cds, 213, "G", "A", phylop=4.31)               # 0.798... (3 features)
clf.score(cds, 213, "G", "A", gene="CACNA1C", phylop=4.31)       # dossier completo (dict)
```

`phylop` es opcional. Si lo omites obtienes exactamente los números de v0.2.x; si
lo aportas, el modelo pasa a tres features. El bloque `conservation` del dossier
declara siempre qué modelo se usó y por qué.

### Plugin Ensembl VEP

```bash
cp vep_plugin/EFSynonymous.pm ~/.vep/Plugins/
vep -i input.vcf --plugin EFSynonymous

# con conservación (recomendado)
vep -i input.vcf \
    --custom file=hg38.phyloP100way.bw,short_name=phyloP,format=bigwig,type=exact \
    --plugin EFSynonymous,phylop_field=phyloP
```

Añade `EF_sigma`, `EF_phyloP`, `EF_score` y `EF_acmg` a las variantes `synonymous_variant`. El
plugin delega en la CLI (mismo motor). Para escala, la vía de producción es una
cache precomputada por transcrito o un endpoint REST — este plugin es la
implementación de referencia de la integración.

### Cómo funciona (y qué NO es)

El modelo es una regresión logística de **dos observables físicos** que iguala a
la CNN dedicada del Paper 1 (AUC 0.709, Turner RNA):

- **σ (sigma_signed):** suma con signo del ΔΔG de apilamiento nearest-neighbor
  (parámetros Turner de RNA) en ±10 nt alrededor de la variante — desestabilización
  termodinámica local del mRNA.
- **is_GtoA:** transición G>A (sesgo mutacional CpG, enriquecido 2.60× en patogénicas).

**Canal de conservación (opcional, v0.3.0).** Si aportas `phylop` — phyloP100way
en la posición genómica de la variante — corre un modelo de tres features.
Leave-one-gene-out sobre el mismo conjunto gene-matched (n=774; 261P/513B; 168 genes):

| modelo | AUC (leave-one-gene-out) |
|---|---|
| σ + G>A | 0.699 |
| phyloP sola | 0.788 |
| **σ + G>A + phyloP** | **0.809** |

La conservación aporta +0.110 [+0.076, +0.146] sobre σ+G>A; la física aporta
+0.021 [+0.005, +0.037] sobre la conservación sola. Las dos cosas son reales,
pero el eje dominante es la conservación — lo decimos en vez de esconderlo. La
conservación no se puede calcular desde la secuencia, así que se queda opcional:
obligarla rompería la inferencia offline y sin dependencias, que es la propiedad
que define a este paquete.

Todo corre en local con numpy. Cada predicción es reproducible, auditable y
trazable variante a variante — el **argumento glass-box para SaMD/ACMG**.
AUC ~0.68 = evidencia de apoyo, no un veredicto; zona gris amplia; umbrales ACMG
ilustrativos y sin calibrar. No usar para decisiones clínicas.

### Método y licencia

Código bajo licencia MIT. El **método** (huella termodinámica nearest-neighbor del
mRNA) es de uso libre: se presentó una solicitud de patente (**P202630522**, OEPM,
abril de 2026) que no se prosigue, así que no requiere licencia aparte.
Paper 1: [Zenodo 10.5281/zenodo.20275792](https://doi.org/10.5281/zenodo.20275792).

QMetrika Labs · Jose Antonio Vilar Sánchez.

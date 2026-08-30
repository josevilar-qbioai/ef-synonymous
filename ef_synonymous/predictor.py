"""
Predictor glass-box de patogenicidad de variantes SINÓNIMAS.

Dos modelos, mismo motor y misma trazabilidad:

  · σ + G>A            (`model.json`, v2) — self-contained: solo necesita el CDS.
  · σ + G>A + phyloP   (`model_phylop.json`, v3) — añade **conservación** en la
    posición genómica de la variante. Es el modelo por defecto **cuando quien
    llama aporta el valor de phyloP**; si no lo aporta, se recae en el de 2
    features y el dossier lo declara.

Por qué opcional y no obligatorio: la conservación no se puede calcular desde la
secuencia — hay que anotarla (bigWig de UCSC, dbNSFP, VEP…). Hacerla obligatoria
rompería la propiedad que define a este paquete: inferencia offline, sin
dependencias y auditable. Un pipeline que ya corre VEP la tiene delante; un
usuario con solo un CDS, no.

Qué aporta cada eje (LOGO sobre el mismo conjunto gene-matched, n=774):
    σ + G>A                0.699
    phyloP sola            0.788
    σ + G>A + phyloP       0.809   (+0.110 sobre σ+G>A; +0.021 sobre phyloP sola)

Inferencia solo-numpy. `score` devuelve el dossier completo, auditable y
trazable variante a variante (argumento SaMD/ACMG).
"""
import json
import os

import numpy as np

from .engine import sigma_signed, is_g_to_a, synonymy

_MODEL_PATH = os.path.join(os.path.dirname(__file__), "model.json")
_MODEL_PHYLOP_PATH = os.path.join(os.path.dirname(__file__), "model_phylop.json")


def _pkg_version():
    try:
        from . import __version__
        return __version__
    except Exception:
        return "unknown"


# Umbrales ACMG ILUSTRATIVOS (sin calibrar clínicamente). No se han recalibrado
# para el modelo de 3 features: se mantienen porque ambos se entrenan sobre
# conjuntos gene-matched de la misma escala (~1:2), no porque estén validados.
ACMG_BENIGN_LE = 0.35
ACMG_PATHOGENIC_GE = 0.65


def _acmg(prob):
    if prob >= ACMG_PATHOGENIC_GE:
        return {"code": "PP3", "interpretation": "supporting pathogenic"}
    if prob <= ACMG_BENIGN_LE:
        return {"code": "BP4", "interpretation": "supporting benign"}
    return {"code": "—", "interpretation": "indeterminate"}


class _Fit(object):
    """Un ajuste logístico estandarizado: coeficientes + escalado + metadatos."""

    def __init__(self, d):
        self.features = list(d.get("features", ["sigma_signed", "is_GtoA"]))
        self.coef = np.asarray(d["coef"], dtype=float)
        self.intercept = float(d["intercept"])
        self.mean = np.asarray(d["mean"], dtype=float)
        self.std = np.asarray(d["std"], dtype=float)
        self.meta = {k: d[k] for k in ("params", "version", "training", "auc",
                                       "reference_cnn_auc", "window", "local_w",
                                       "conservation", "note") if k in d}

    def apply(self, x):
        z = (x - self.mean) / self.std
        contrib = {f: float(self.coef[i] * z[i]) for i, f in enumerate(self.features)}
        logit = self.intercept + sum(contrib.values())
        return z, contrib, logit, float(1.0 / (1.0 + np.exp(-logit)))


class SynonymousSigmaPredictor:
    """σ + G>A, con canal opcional de conservación (phyloP).

    >>> clf = SynonymousSigmaPredictor.load()
    >>> clf.predict_proba(cds, 213, "G", "A")                 # 2 features
    >>> clf.predict_proba(cds, 213, "G", "A", phylop=4.31)    # 3 features
    """

    FEATURES = ["sigma_signed", "is_GtoA"]
    FEATURES_PHYLOP = ["sigma_signed", "is_GtoA", "phylop100way"]

    def __init__(self, coef, intercept, mean, std, meta=None, phylop_fit=None):
        self.coef = np.asarray(coef, dtype=float)
        self.intercept = float(intercept)
        self.mean = np.asarray(mean, dtype=float)
        self.std = np.asarray(std, dtype=float)
        self.meta = meta or {}
        self._base = _Fit({"features": self.FEATURES, "coef": self.coef.tolist(),
                           "intercept": self.intercept, "mean": self.mean.tolist(),
                           "std": self.std.tolist(), **self.meta})
        self._phylop = phylop_fit

    # ── carga ────────────────────────────────────────────────────────────────
    @classmethod
    def load(cls, path=_MODEL_PATH, phylop_path=_MODEL_PHYLOP_PATH):
        d = json.load(open(path))
        meta = {k: d[k] for k in ("params", "version", "training", "auc",
                                  "reference_cnn_auc", "window", "local_w") if k in d}
        phylop_fit = None
        if phylop_path and os.path.exists(phylop_path):
            phylop_fit = _Fit(json.load(open(phylop_path)))
        return cls(d["coef"], d["intercept"], d["mean"], d["std"], meta, phylop_fit)

    @property
    def has_conservation_model(self):
        return self._phylop is not None

    # ── featurización ────────────────────────────────────────────────────────
    def featurize(self, cds, cds_pos, ref, alt, phylop=None):
        s = sigma_signed(cds, cds_pos, ref, alt)
        if s is None:
            return None
        base = [s, is_g_to_a(ref, alt)]
        if phylop is None:
            return np.array(base, dtype=float)
        return np.array(base + [float(phylop)], dtype=float)

    def _fit_for(self, phylop):
        """Elige el modelo y dice si hubo fallback (para que el dossier lo declare)."""
        if phylop is not None and self._phylop is not None:
            return self._phylop, False
        fallback = phylop is not None and self._phylop is None
        return self._base, fallback

    # ── inferencia ───────────────────────────────────────────────────────────
    def predict_proba(self, cds, cds_pos, ref, alt, phylop=None):
        fit, fallback = self._fit_for(phylop)
        x = self.featurize(cds, cds_pos, ref, alt,
                           None if len(fit.features) == 2 or fallback else phylop)
        if x is None:
            return None
        return fit.apply(x)[3]

    def score(self, cds, cds_pos, ref, alt, gene=None, transcript=None, phylop=None):
        """Dossier completo (glass-box). Devuelve dict, o None si mismatch de CDS.

        `phylop`: valor de phyloP100way (UCSC hg38) en la posición genómica de la
        variante. Si se omite, se usa el modelo de 2 features y el bloque
        `conservation` del dossier explica que no se aportó.
        """
        fit, fallback = self._fit_for(phylop)
        used_phylop = (len(fit.features) == 3) and not fallback
        x = self.featurize(cds, cds_pos, ref, alt, phylop if used_phylop else None)
        if x is None:
            return None
        z, contrib, logit, prob = fit.apply(x)
        aa = len(cds) // 3
        features = {"sigma_signed_kcal_mol": float(x[0]), "is_GtoA": int(x[1])}
        zscores = {"sigma_signed": float(z[0]), "is_GtoA": float(z[1])}
        if used_phylop:
            features["phylop100way"] = float(x[2])
            zscores["phylop100way"] = float(z[2])
        return {
            "tool": "ef-synonymous", "tool_version": _pkg_version(),
            "use": "RESEARCH USE ONLY — not a medical device",
            "model": {
                "name": ("synonymous sigma+G>A+phyloP (glass-box logistic)" if used_phylop
                         else "synonymous sigma+G>A (glass-box logistic)"),
                "features": list(fit.features),
                "params": fit.meta.get("params", "Turner (RNA)"),
                "version": fit.meta.get("version"),
                "coef": fit.coef.tolist(), "intercept": fit.intercept,
                "mean": fit.mean.tolist(), "std": fit.std.tolist(),
                "training": fit.meta.get("training"), "auc": fit.meta.get("auc"),
                "reference_cnn_auc": fit.meta.get("reference_cnn_auc"),
                "patent": "P202630522 (OEPM)",
                "paper": "Zenodo 10.5281/zenodo.20275792",
            },
            "input": {
                "gene": gene, "transcript": transcript,
                "cds_pos": cds_pos, "ref": ref.upper(), "alt": alt.upper(),
                "cds_length": len(cds),
                "phylop100way": None if phylop is None else float(phylop),
            },
            "conservation": {
                "used": used_phylop,
                "value": float(x[2]) if used_phylop else None,
                "track": fit.meta.get("conservation") if used_phylop else "phyloP100way (UCSC hg38)",
                "reason": (None if used_phylop else
                           ("no conservation model bundled — falling back to sigma+G>A"
                            if fallback else
                            "no phyloP supplied — scored with sigma+G>A only; supplying it "
                            "raises leave-one-gene-out AUC from 0.699 to 0.809")),
            },
            "features": features,
            "zscores": zscores,
            "contributions_to_logit": dict({"intercept": fit.intercept}, **contrib),
            "logit": logit, "score_sigma": prob,
            "acmg": dict(_acmg(prob), thresholds={"benign_le": ACMG_BENIGN_LE,
                        "pathogenic_ge": ACMG_PATHOGENIC_GE}, calibrated=False,
                        note="illustrative thresholds, not clinically calibrated; "
                             "not recalibrated for the 3-feature model"),
            "synonymy": synonymy(cds, cds_pos, ref, alt),
            "applicability": {"protein_aa": aa, "reduced_reliability": aa > 2500,
                              "basis": "P-L1b length"},
            "disclaimer": ("Supporting computational evidence "
                           "(AUC ~0.81 with conservation, ~0.70 without). "
                           "Do not use for clinical decisions."),
        }

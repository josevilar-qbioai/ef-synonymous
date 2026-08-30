"""
Canal de conservación (v0.3.0): modelo σ + G>A + phyloP.

Dos cosas que estos tests protegen:

1. **Compatibilidad hacia atrás.** Sin `phylop`, el score debe ser EXACTAMENTE el
   de v0.2.x (0.688068 en la variante de referencia). Añadir un canal no puede
   mover en silencio los números que ya se han publicado y citado.

2. **Trazabilidad.** El dossier tiene que declarar qué modelo se usó y por qué —
   es el argumento SaMD del paquete. Un score de 3 features que no se distingue
   de uno de 2 no vale.

Variante de referencia: CACNA1C c.213G>A (GCG->GCA, Ala, sinónima), σ = 1.67.
"""
import os
import pytest
from ef_synonymous import SynonymousSigmaPredictor

CDS = open(os.path.join(os.path.dirname(__file__), "cacna1c_cds.txt")).read().strip()
POS, REF, ALT = 213, "G", "A"
PHYLOP = 4.31          # conservado
PHYLOP_LOW = -2.51     # no conservado


@pytest.fixture(scope="module")
def clf():
    return SynonymousSigmaPredictor.load()


def test_conservation_model_is_bundled(clf):
    assert clf.has_conservation_model, "falta model_phylop.json en el paquete"


def test_backward_compatible_without_phylop(clf):
    # el número publicado de v0.2.x, intacto
    assert abs(clf.predict_proba(CDS, POS, REF, ALT) - 0.688068) < 1e-5


def test_probability_with_phylop(clf):
    assert abs(clf.predict_proba(CDS, POS, REF, ALT, phylop=PHYLOP) - 0.797735) < 1e-5


def test_conservation_moves_the_score_in_both_directions(clf):
    base = clf.predict_proba(CDS, POS, REF, ALT)
    alto = clf.predict_proba(CDS, POS, REF, ALT, phylop=PHYLOP)
    bajo = clf.predict_proba(CDS, POS, REF, ALT, phylop=PHYLOP_LOW)
    assert bajo < base < alto
    assert bajo < 0.35 <= alto        # cruza los umbrales ilustrativos


def test_monotonic_in_phylop(clf):
    probs = [clf.predict_proba(CDS, POS, REF, ALT, phylop=v)
             for v in (-4.0, -1.0, 0.0, 1.0, 4.0, 8.0)]
    assert probs == sorted(probs)


def test_dossier_declares_which_model_was_used(clf):
    con = clf.score(CDS, POS, REF, ALT, phylop=PHYLOP)
    sin = clf.score(CDS, POS, REF, ALT)

    assert con["conservation"]["used"] is True
    assert con["conservation"]["value"] == PHYLOP
    assert con["model"]["features"] == ["sigma_signed", "is_GtoA", "phylop100way"]
    assert "phylop100way" in con["contributions_to_logit"]
    assert "phylop100way" in con["features"]

    assert sin["conservation"]["used"] is False
    assert sin["conservation"]["reason"]           # explica por qué no
    assert sin["model"]["features"] == ["sigma_signed", "is_GtoA"]
    assert "phylop100way" not in sin["contributions_to_logit"]


def test_contributions_sum_to_logit(clf):
    d = clf.score(CDS, POS, REF, ALT, phylop=PHYLOP)
    assert abs(sum(d["contributions_to_logit"].values()) - d["logit"]) < 1e-9


def test_mismatch_still_returns_none(clf):
    assert clf.score(CDS, POS, "A", "G", phylop=PHYLOP) is None


def test_fallback_when_no_conservation_model():
    """Si el modelo de 3 features no está, aportar phyloP no rompe: se recae."""
    clf2 = SynonymousSigmaPredictor.load(phylop_path="/nonexistent/model_phylop.json")
    assert not clf2.has_conservation_model
    d = clf2.score(CDS, POS, REF, ALT, phylop=PHYLOP)
    assert d["conservation"]["used"] is False
    assert "falling back" in d["conservation"]["reason"]
    assert abs(d["score_sigma"] - 0.688068) < 1e-5

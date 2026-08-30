"""EF-Synonymous — glass-box scoring de variantes sinónimas.

σ + G>A, con **canal opcional de conservación** (phyloP100way): si quien llama
aporta el valor, se usa el modelo de 3 features (AUC leave-one-gene-out 0.809);
si no, el de 2 features de siempre (0.699), con resultados idénticos a v0.2.x.

Motor self-contained (numpy-only). Comparte exactamente la lógica del prototipo
web y de core/synonymous_sigma_predictor.py, verificada a 1e-6.
"""
__version__ = "0.3.0"

from .engine import sigma_signed, is_g_to_a, stacking_profile, synonymy, STACKING_TURNER
from .predictor import SynonymousSigmaPredictor

__all__ = ["SynonymousSigmaPredictor", "sigma_signed", "is_g_to_a",
           "stacking_profile", "synonymy", "STACKING_TURNER"]

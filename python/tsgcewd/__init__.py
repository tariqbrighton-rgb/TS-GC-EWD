"""TS-GC-EWD: trial-stable graph-coherence empirical wavelet decomposition for motor-imagery EEG."""
from .model import TSGCEWD, evidence, filter_bank, decompose, ModeCSPClassifier, balanced_accuracy
__version__ = "1.0.0"
__all__ = ["TSGCEWD", "evidence", "filter_bank", "decompose", "ModeCSPClassifier", "balanced_accuracy"]
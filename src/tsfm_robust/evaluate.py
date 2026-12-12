"""Metrics. No point-adjust anywhere.

Primary: VUS-PR (TSB-AD's recommendation). Also AUC-PR, VUS-ROC and
Affiliation-F. Scored on the test segment only, because that is the part
the perturbations touch; the training segment is normal by construction.
"""
from __future__ import annotations

import numpy as np

KEYS = ["VUS-PR", "AUC-PR", "VUS-ROC", "Affiliation-F"]


def sliding_window(X_clean: np.ndarray) -> int:
    try:
        from TSB_AD.utils.slidingWindows import find_length_rank
        return int(find_length_rank(X_clean[:, 0].reshape(-1, 1), rank=1))
    except ImportError:
        return 100


def metrics(score: np.ndarray, y: np.ndarray, test_start: int, window: int) -> dict:
    s = np.nan_to_num(np.asarray(score, float)[test_start:], nan=0.0, posinf=0.0, neginf=0.0)
    lab = np.asarray(y)[test_start:]
    if lab.sum() == 0:
        return {k: np.nan for k in KEYS}
    try:
        from TSB_AD.evaluation.metrics import get_metrics
        m = get_metrics(s, lab, slidingWindow=window)
        return {k: float(m.get(k, np.nan)) for k in KEYS}
    except ImportError:
        # Fallback so the pipeline can be smoke-tested without TSB-AD.
        from sklearn.metrics import average_precision_score, roc_auc_score
        return {"VUS-PR": np.nan, "AUC-PR": float(average_precision_score(lab, s)),
                "VUS-ROC": float(roc_auc_score(lab, s)), "Affiliation-F": np.nan}

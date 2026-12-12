"""Detectors: one-liner baselines, TSB-AD wrappers and channel-wise foundation models.

Every detector has the same signature:
    score = detector(X, test_start, **params)  ->  1-D array, length T,
higher = more anomalous.

Why a channel-wise wrapper for foundation models?
TSB-AD only tunes Chronos / TimesFM / MOMENT_ZS for the univariate track.
Its Chronos wrapper loops over channels and averages the raw squared errors,
so a channel with a large unit dominates the score. Here every channel's
score is first normalised against its own training segment, then merged.
That choice is itself something to report (see ablation `agg`).
"""
from __future__ import annotations

import numpy as np


# ---------------------------------------------------------------- helpers

def _rolling_var(x: np.ndarray, w: int) -> np.ndarray:
    """Trailing moving-window variance of a 1-D series, same length as x."""
    x = np.asarray(x, float)
    c1 = np.cumsum(np.insert(x, 0, 0.0))
    c2 = np.cumsum(np.insert(x * x, 0, 0.0))
    out = np.empty_like(x)
    for t in range(len(x)):
        a = max(0, t - w + 1)
        n = t + 1 - a
        m = (c1[t + 1] - c1[a]) / n
        out[t] = (c2[t + 1] - c2[a]) / n - m * m
    return np.maximum(out, 0.0)


def _normalise_by_train(S: np.ndarray, test_start: int) -> np.ndarray:
    """Robust z-score of each column against its training part."""
    ref = S[:test_start] if test_start > 10 else S
    med = np.median(ref, axis=0)
    iqr = np.subtract(*np.percentile(ref, [75, 25], axis=0))
    iqr[iqr == 0] = 1.0
    return (S - med) / iqr


def _merge(S: np.ndarray, test_start: int, agg: str) -> np.ndarray:
    Z = _normalise_by_train(S, test_start)
    if agg == "max":
        return Z.max(axis=1)
    if agg == "mean":
        return Z.mean(axis=1)
    if agg == "raw_mean":  # TSB-AD behaviour, for the ablation
        return S.mean(axis=1)
    raise ValueError(agg)


def _zscore_channels(X, test_start):
    mu = X[:test_start].mean(axis=0)
    sd = X[:test_start].std(axis=0)
    sd[sd == 0] = 1.0
    return (X - mu) / sd


# ---------------------------------------------------------------- one-liners
# The ICLR 2026 "one-liners" paper names moving-window variance and squared
# difference as the simple baselines foundation models fail to beat.

def moving_variance(X, test_start, window: int = 50, agg: str = "max"):
    Xz = _zscore_channels(X, test_start)
    S = np.column_stack([_rolling_var(Xz[:, c], window) for c in range(X.shape[1])])
    return _merge(S, test_start, agg)


def squared_diff(X, test_start, agg: str = "max"):
    Xz = _zscore_channels(X, test_start)
    D = np.vstack([np.zeros((1, X.shape[1])), np.diff(Xz, axis=0) ** 2])
    return _merge(D, test_start, agg)


# ---------------------------------------------------------------- TSB-AD

def tsbad(X, test_start, name: str, **params):
    """Any detector from the TSB-AD package, with its own multivariate setup."""
    from TSB_AD.model_wrapper import (Semisupervise_AD_Pool, Unsupervise_AD_Pool,
                                      run_Semisupervise_AD, run_Unsupervise_AD)
    if name in Semisupervise_AD_Pool:
        out = run_Semisupervise_AD(name, X[:test_start], X, **params)
    elif name in Unsupervise_AD_Pool:
        out = run_Unsupervise_AD(name, X, **params)
    else:
        raise ValueError(f"{name} not in TSB-AD")
    if not isinstance(out, np.ndarray):
        raise RuntimeError(f"TSB-AD {name} failed: {out}")
    return np.asarray(out, float).ravel()


def channelwise_tsbad(X, test_start, name: str, agg: str = "max", **params):
    """Run a univariate TSB-AD detector (e.g. Chronos, MOMENT_ZS, TimesFM)
    on each channel, then merge with train-normalised scores."""
    S = np.column_stack([tsbad(X[:, [c]], test_start, name, **params)
                         for c in range(X.shape[1])])
    return _merge(S, test_start, agg)


# ---------------------------------------------------------------- registry

def build(spec: dict):
    """spec from config: {"id": ..., "kind": ..., "params": {...}}"""
    kind = spec["kind"]
    params = dict(spec.get("params", {}))
    if kind == "moving_variance":
        return lambda X, s: moving_variance(X, s, **params)
    if kind == "squared_diff":
        return lambda X, s: squared_diff(X, s, **params)
    if kind == "tsbad":
        return lambda X, s: tsbad(X, s, **params)
    if kind == "channelwise_tsbad":
        return lambda X, s: channelwise_tsbad(X, s, **params)
    raise ValueError(f"unknown detector kind: {kind}")

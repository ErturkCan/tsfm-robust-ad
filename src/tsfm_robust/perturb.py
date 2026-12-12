"""Test-time sensor perturbations for multivariate time series.

Every function takes the full series X (T x C), the index where the test
segment starts, and a numpy Generator, and returns a perturbed copy.
Only rows >= test_start are changed: the training segment stays clean,
which matches the protocol of arXiv 2605.28103 (perturb at test time only).

Noise is scaled per channel by the standard deviation of the clean training
segment, so sigma=0.1 means "10% of that sensor's normal spread" on every
channel, whatever its unit.
"""
from __future__ import annotations

import numpy as np


def _train_std(X: np.ndarray, test_start: int) -> np.ndarray:
    std = X[:test_start].std(axis=0)
    std[std == 0] = 1.0
    return std


def pick_channels(n_channels: int, rate: float, rng: np.random.Generator) -> np.ndarray:
    """Indices of the channels to corrupt. At least one channel once rate > 0."""
    if rate <= 0:
        return np.array([], dtype=int)
    k = max(1, int(round(rate * n_channels)))
    k = min(k, n_channels)
    return np.sort(rng.choice(n_channels, size=k, replace=False))


def gaussian_noise(X, test_start, rng, sigma: float):
    """Additive Gaussian noise, sigma relative to each channel's train std."""
    out = X.astype(float).copy()
    std = _train_std(X, test_start)
    n = out.shape[0] - test_start
    out[test_start:] += rng.normal(0.0, 1.0, size=(n, X.shape[1])) * sigma * std
    return out


def channel_dropout(X, test_start, rng, rate: float, mode: str = "zero"):
    """A fraction of sensors fails for the whole test segment.

    mode="zero"   : channel set to 0 (protocol of arXiv 2605.28103).
    mode="freeze" : channel stuck at its last training value (a frozen sensor,
                    the more common failure in industrial plants).
    mode="mean"   : channel replaced by its training mean (naive imputation).
    """
    out = X.astype(float).copy()
    chans = pick_channels(X.shape[1], rate, rng)
    for c in chans:
        if mode == "zero":
            out[test_start:, c] = 0.0
        elif mode == "freeze":
            out[test_start:, c] = X[test_start - 1, c]
        elif mode == "mean":
            out[test_start:, c] = X[:test_start, c].mean()
        else:
            raise ValueError(f"unknown dropout mode: {mode}")
    return out


def missing_blocks(X, test_start, rng, rate: float, block_len: int = 50, impute: str = "ffill"):
    """Random contiguous gaps on random channels, then imputed.

    Roughly `rate` of the test cells (time x channel) end up missing.
    Most detectors cannot take NaN, so gaps are filled: "ffill" repeats the
    last observed value, "linear" interpolates.
    """
    out = X.astype(float).copy()
    T, C = out.shape
    n = T - test_start
    if rate <= 0 or n <= 0:
        return out
    target = int(rate * n * C)
    mask = np.zeros((n, C), dtype=bool)
    tries = 0
    while mask.sum() < target and tries < 100_000:
        c = rng.integers(C)
        s = rng.integers(0, max(1, n - block_len))
        mask[s : s + block_len, c] = True
        tries += 1
    seg = out[test_start:]
    seg[mask] = np.nan
    for c in range(C):
        col = seg[:, c]
        if not np.isnan(col).any():
            continue
        if impute == "ffill":
            last = X[test_start - 1, c] if test_start > 0 else np.nanmean(col)
            for t in range(n):
                if np.isnan(col[t]):
                    col[t] = last
                else:
                    last = col[t]
        elif impute == "linear":
            idx = np.arange(n)
            ok = ~np.isnan(col)
            col[~ok] = np.interp(idx[~ok], idx[ok], col[ok]) if ok.any() else 0.0
        else:
            raise ValueError(f"unknown impute: {impute}")
    out[test_start:] = seg
    return out


def time_shift(X, test_start, rng, shift: int):
    """Misaligned sensors: a random half of the channels lag by `shift` steps."""
    out = X.astype(float).copy()
    if shift <= 0:
        return out
    chans = pick_channels(X.shape[1], 0.5, rng)
    for c in chans:
        seg = X[test_start:, c]
        out[test_start:, c] = np.concatenate([np.full(shift, seg[0]), seg[:-shift]])[: len(seg)]
    return out


PERTURBATIONS = {
    "clean": lambda X, s, rng, level=None, **kw: X.astype(float).copy(),
    "noise": lambda X, s, rng, level, **kw: gaussian_noise(X, s, rng, sigma=level),
    "dropout": lambda X, s, rng, level, **kw: channel_dropout(X, s, rng, rate=level, **kw),
    "missing": lambda X, s, rng, level, **kw: missing_blocks(X, s, rng, rate=level, **kw),
    "shift": lambda X, s, rng, level, **kw: time_shift(X, s, rng, shift=int(level)),
}


def apply(name: str, X, test_start: int, seed: int, level=None, **kw):
    """Same (file, perturbation, level, seed) always gives the same corruption,
    so every detector sees exactly the same broken data."""
    rng = np.random.default_rng(seed)
    return PERTURBATIONS[name](X, test_start, rng, level=level, **kw)

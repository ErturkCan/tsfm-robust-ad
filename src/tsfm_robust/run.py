"""Run the grid: file x perturbation x level x seed x detector.

    python -m tsfm_robust.run --config configs/default.yaml
    python -m tsfm_robust.run --config configs/smoke.yaml   # synthetic, no download

Every finished cell is appended to results/runs.csv right away, and cells
already in that file are skipped, so a crashed or interrupted run resumes.
"""
from __future__ import annotations

import argparse
import os
import time

import numpy as np
import pandas as pd
import yaml

from . import data, detectors, evaluate, perturb


def synthetic_series(seed: int = 0, T: int = 3000, C: int = 8, train_end: int = 1000):
    """Sine sensors with correlated noise and three injected anomalies."""
    rng = np.random.default_rng(seed)
    t = np.arange(T)
    base = np.sin(2 * np.pi * t / 100)
    X = np.column_stack([(c + 1) * (base * (1 + 0.1 * c) + 0.1 * rng.normal(size=T)) + 10 * c
                         for c in range(C)])
    y = np.zeros(T, int)
    for s, kind in [(1500, "spike"), (2000, "level"), (2500, "freq")]:
        e = s + 40
        c = rng.integers(C)
        if kind == "spike":
            X[s:s + 5, c] += 6 * (c + 1)
            e = s + 5
        elif kind == "level":
            X[s:e, :3] += 2.0 * np.arange(1, 4)
        else:
            X[s:e, c] = (c + 1) * np.sin(2 * np.pi * t[s:e] / 10) + 10 * c
        y[s:e] = 1
    return data.Series(f"synthetic_{seed}", "SYN", X, y, train_end)


def iter_series(cfg):
    src = cfg["data"]
    if src.get("synthetic"):
        for i in range(src.get("n_synthetic", 2)):
            yield synthetic_series(seed=i)
        return
    names = data.file_list(src["file_list"], src.get("datasets"), src.get("max_per_dataset"))
    for n in names:
        yield data.load(os.path.join(src["dir"], n))


def _lv(x) -> str:
    """Level as a stable string: 0, 0.0 and '0' are the same key."""
    return f"{float(x):g}"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", default="results/runs.csv")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(open(args.config))
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    done = set()
    if os.path.exists(args.out):
        prev = pd.read_csv(args.out)
        done = set(zip(prev.file, prev.detector, prev.perturbation, prev.level.map(_lv), prev.seed))

    dets = [(d["id"], detectors.build(d)) for d in cfg["detectors"]]
    # (label, perturbation fn name, level, kwargs). The label keeps variants
    # apart, e.g. dropout_zero vs dropout_freeze at the same rate.
    grid = [("clean", "clean", 0, {})]
    for p in cfg["perturbations"]:
        kw = p.get("kwargs", {})
        label = p.get("label") or (f"{p['name']}_{kw['mode']}" if "mode" in kw else p["name"])
        for lvl in p["levels"]:
            grid.append((label, p["name"], lvl, kw))
    seeds = cfg.get("seeds", [0])

    for ser in iter_series(cfg):
        window = evaluate.sliding_window(ser.X)
        for pname, fn_name, lvl, kw in grid:
            for seed in (seeds if pname != "clean" else [0]):
                Xp = perturb.apply(fn_name, ser.X, ser.test_start, seed, level=lvl, **kw)
                for det_id, fn in dets:
                    key = (ser.name, det_id, pname, _lv(lvl), seed)
                    if key in done:
                        continue
                    t0 = time.perf_counter()
                    try:
                        score = fn(Xp, ser.test_start)
                        err = ""
                    except Exception as e:  # keep the grid going, log the failure
                        score, err = None, f"{type(e).__name__}: {e}"[:300]
                    dt = time.perf_counter() - t0
                    m = (evaluate.metrics(score, ser.y, ser.test_start, window)
                         if score is not None else {k: np.nan for k in evaluate.KEYS})
                    row = {"file": ser.name, "dataset": ser.dataset, "detector": det_id,
                           "perturbation": pname, "level": lvl, "seed": seed,
                           "n_channels": ser.X.shape[1], "length": len(ser.y),
                           "seconds": round(dt, 3), "error": err, **m}
                    pd.DataFrame([row]).to_csv(args.out, mode="a", index=False,
                                               header=not os.path.exists(args.out))
                    print(f"{ser.name:45s} {det_id:16s} {pname:8s} {str(lvl):6s} s{seed} "
                          f"VUS-PR={m['VUS-PR']:.3f} AUC-PR={m['AUC-PR']:.3f} {dt:.1f}s {err}")


if __name__ == "__main__":
    main()

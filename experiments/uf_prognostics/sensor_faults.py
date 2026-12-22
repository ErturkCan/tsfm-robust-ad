"""How much does a sensor fault hurt a similarity-based RUL model for UF membranes?

Re-implementation IN SPIRIT of Khaled, Genga & Kaymak (arXiv 2602.00659), not a
reproduction: their exact cycle definition, run segmentation and fuzzy
similarity are not reproduced here. What is kept:
  - physics-informed health index with their weights and feature definitions
        HI = 0.30(1-Rm*) + 0.25(1-TMP*) + 0.30 J* + 0.15 Rec*
        Rm = TMP / (J * mu_rel + eps), mu_rel = 1 - 0.02 (T - 20)
        Rec = TMP_max - TMP_min within a cycle
    (* = min-max per run)
  - similarity-based RUL: match the recent HI trajectory against historical
    runs, take the top-k most similar windows, weight their RUL by similarity.

Data: UF field study, Port Hueneme CA (Zhou, Khan, Gu, Christofides, Cohen),
doi:10.5068/D1310B, CC0. Cycles from extract_cycles.py.

Sensor mapping used here (our inference from the signals, to confirm with the
data owners): TMP = PT-103 - PT-102, flux = FE/FT-100, backwash = FE/FT-104.

Evaluation: leave-one-run-out over runs with >= MIN_CYCLES cycles. In the
held-out run a fault starts at 30% of the run and lasts to the end. The
health index of the held-out run is normalised on the corrupted data, as a
deployed system would see it.

    python sensor_faults.py cycles.csv figures/
"""
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

MIN_CYCLES, W, K, ONSET = 10, 5, 10, 0.3
SEEDS = range(5)


EPS = 1e-6


def mu_rel(T):
    """Linear viscosity correction, Eq. 2 of arXiv 2602.00659."""
    return 1 - 0.02 * (T - 20)


def features(r: pd.DataFrame) -> pd.DataFrame:
    """Cycle features exactly as defined in Sec. 3.1 of the paper (Eqs. 1-3)."""
    return pd.DataFrame({"tmp": r.tmp.values, "flux": r.flux.values,
                         "rm": (r.tmp / (r.flux * mu_rel(r.temp) + EPS)).values,
                         "rec": (r.tmp_max - r.tmp_min).values})


def mm(x):
    lo, hi = np.nanmin(x), np.nanmax(x)
    return np.zeros_like(x) if hi - lo < 1e-12 else (x - lo) / (hi - lo)


def mm_causal(x):
    """Expanding min-max: cycle t is scaled with cycles 0..t only (deployable online)."""
    lo, hi = np.minimum.accumulate(x), np.maximum.accumulate(x)
    span = hi - lo
    return np.where(span < 1e-12, 0.5, (x - lo) / np.where(span < 1e-12, 1, span))


def health_index(r: pd.DataFrame, causal: bool = False) -> np.ndarray:
    f = mm_causal if causal else mm
    r = features(r)
    return (0.30 * (1 - f(r.rm.values)) + 0.25 * (1 - f(r.tmp.values))
            + 0.30 * f(r.flux.values) + 0.15 * f(r.rec.values))


def windows(hi: np.ndarray):
    """Feature per cycle t: last W HI values and their first differences."""
    out = []
    for t in range(W - 1, len(hi)):
        w = hi[t - W + 1: t + 1]
        out.append(np.r_[w, np.diff(w)])
    return np.array(out)


# ----------------------------------------------------------------- faults
def apply_fault(r: pd.DataFrame, kind: str, rng) -> pd.DataFrame:
    """Corrupt the raw readings from cycle s on. Derived features (resistance,
    recovery) are recomputed from the corrupted readings in features()."""
    r = r.copy()
    n = len(r)
    s = max(W, int(ONSET * n))
    after = r.index[s:]
    if kind == "clean":
        return r
    if kind in ("tmp_frozen", "tmp_frozen_end"):
        # transmitter stuck: every reading in the cycle is the same value, so the
        # within-cycle TMP range (recovery) collapses to zero
        v = r.tmp.iloc[s - 1] if kind == "tmp_frozen" else r.tmp_end.iloc[s - 1]
        r.loc[after, ["tmp", "tmp_max", "tmp_min"]] = v
    elif kind == "tmp_drift":         # slow calibration offset, +15% of the run's TMP range by the end
        off = np.linspace(0, 0.15 * (r.tmp.max() - r.tmp.min()), n - s)
        for c in ("tmp", "tmp_max", "tmp_min"):
            r.loc[after, c] += off
    elif kind == "tmp_noise":         # noise on the cycle-mean reading only (effect on max-min not modelled)
        e = rng.normal(0, 0.2 * r.tmp.std(), n - s)
        for c in ("tmp", "tmp_max", "tmp_min"):
            r.loc[after, c] += e
    elif kind == "flow_frozen":       # flowmeter stuck
        r.loc[after, "flux"] = r.flux.iloc[s - 1]
    else:
        raise ValueError(kind)
    return r


# ----------------------------------------------------------------- model
def predict(train_feats, train_rul, q):
    d = np.linalg.norm(train_feats - q, axis=1)
    idx = np.argsort(d)[:K]
    w = np.exp(-d[idx] / (d[idx].mean() + 1e-9))
    return float(np.sum(w * train_rul[idx]) / np.sum(w))


def main(path, figdir):
    cyc = pd.read_csv(path).dropna(subset=["tmp", "flux", "temp", "tmp_max", "tmp_min"])
    runs = {k: g.sort_values("cycle").reset_index(drop=True)
            for k, g in cyc.groupby("run") if len(g) >= MIN_CYCLES}
    print(f"runs used: {len(runs)}, cycles: {sum(len(r) for r in runs.values())}")

    base = {k: (windows(health_index(r)), np.arange(len(r))[::-1][W - 1:].astype(float))
            for k, r in runs.items()}

    kinds = ["clean", "tmp_frozen", "tmp_frozen_end", "tmp_drift", "tmp_noise", "flow_frozen"]
    rows = []
    for k, r in runs.items():
        tf = np.vstack([base[o][0] for o in runs if o != k])
        tr = np.concatenate([base[o][1] for o in runs if o != k])
        s = max(W, int(ONSET * len(r)))
        before, after = np.arange(len(r)) < s, np.arange(len(r)) >= s
        hi_c, hic_c = health_index(r), health_index(r, causal=True)
        true = np.arange(len(r))[::-1][W - 1:].astype(float)
        aft_w = np.arange(W - 1, len(r)) >= s
        for kind in kinds:
            for seed in (SEEDS if kind == "tmp_noise" else [0]):
                rb = apply_fault(r, kind, np.random.default_rng(seed))
                hi_f, hic_f = health_index(rb), health_index(rb, causal=True)
                pred = np.array([predict(tf, tr, q) for q in windows(hi_f)])
                rows.append({
                    "run": k, "fault": kind, "seed": seed, "n": len(r),
                    "hi_err_before": np.abs(hi_f - hi_c)[before].mean(),
                    "hi_err_after": np.abs(hi_f - hi_c)[after].mean(),
                    "hi_bias_after": (hi_f - hi_c)[after].mean(),
                    "causal_hi_err_before": np.abs(hic_f - hic_c)[before].mean(),
                    "causal_hi_err_after": np.abs(hic_f - hic_c)[after].mean(),
                    # paper's failure threshold: HI <= 0.01
                    "failure_after": float((hi_f[after] <= 0.01).any()),
                    "rul_mae_after": np.abs(pred - true)[aft_w].mean(),
                })
    res = pd.DataFrame(rows).groupby(["run", "fault"]).mean(numeric_only=True).reset_index()
    res.to_csv(f"{figdir}/per_run_results.csv", index=False)
    clean_rul = res[res.fault == "clean"].set_index("run").rul_mae_after
    res["rul_mae_change_pct"] = res.apply(lambda x: 100 * (x.rul_mae_after / clean_rul[x.run] - 1), axis=1)

    summ = res.groupby("fault").agg(
        hi_err_before=("hi_err_before", "mean"),
        hi_err_after=("hi_err_after", "mean"),
        hi_bias_after=("hi_bias_after", "mean"),
        causal_hi_err_before=("causal_hi_err_before", "mean"),
        causal_hi_err_after=("causal_hi_err_after", "mean"),
        runs_hi_past_changed=("hi_err_before", lambda v: int((v > 0.02).sum())),
        runs_failure_after=("failure_after", lambda v: int((v > 0).sum())),
        rul_mae_change_pct_median=("rul_mae_change_pct", "median"),
    ).reindex(kinds).round(3)
    summ.to_csv(f"{figdir}/summary.csv")
    pd.set_option("display.width", 200)
    print("\nMean absolute change of the health index (0-1 scale) vs. the clean run,"
          f" {len(runs)} runs, leave-one-run-out. Fault starts at {int(ONSET*100)}% of each run.")
    print("hi_* = per-run min-max (as in the paper); causal_* = min-max over past cycles only.\n")
    print(summ.to_string())

    # ---------------- figure: the run whose past-HI change is closest to the
    # average over all runs (a typical case, not a cherry-picked one)
    fr = res[res.fault == "tmp_frozen"].set_index("run").hi_err_before
    k = (fr - fr.mean()).abs().idxmin()
    r = runs[k]
    s = max(W, int(ONSET * len(r)))
    rf = apply_fault(r, "tmp_frozen", None)
    x = np.arange(len(r))
    blue, red = "#2b6cb0", "#c53030"
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    ax[0].plot(x, r.tmp, color=blue, label="true TMP")
    ax[0].plot(x, rf.tmp, color=red, ls="--", label="TMP sensor frozen")
    ax[0].set(title="TMP reading (cycle mean)", xlabel="filtration cycle", ylabel="psi")
    ax[1].plot(x, health_index(r), color=blue, label="clean")
    ax[1].plot(x, health_index(rf), color=red, ls="--", label="TMP sensor frozen")
    ax[1].axvspan(0, s, color="#f6e05e", alpha=0.15, label="before the fault")
    ax[1].set(title="Health index, per-run min-max", xlabel="filtration cycle", ylim=(-0.05, 1.05))
    ax[2].plot(x, health_index(r, causal=True), color=blue, label="clean")
    ax[2].plot(x, health_index(rf, causal=True), color=red, ls="--", label="TMP sensor frozen")
    ax[2].axvspan(0, s, color="#f6e05e", alpha=0.15, label="before the fault")
    ax[2].set(title="Health index, min-max over past cycles only", xlabel="filtration cycle",
              ylim=(-0.05, 1.05))
    for a in ax:
        a.axvline(s, color="grey", lw=0.8, ls=":")
        a.grid(alpha=0.3)
        a.legend(fontsize=8, loc="upper right")
    fig.suptitle(f"UF field data (Port Hueneme), run {k}: TMP transmitter freezes at cycle {s}. "
                 "Health index weights from arXiv 2602.00659. Run chosen as the one closest to "
                 f"the average effect over {len(runs)} runs.", fontsize=10)
    plt.tight_layout()
    plt.savefig(f"{figdir}/frozen_tmp_example.png", dpi=150)
    print(f"\nfigure run: {k} ({len(r)} cycles), fault onset at cycle {s}")


if __name__ == "__main__":
    main(*sys.argv[1:])

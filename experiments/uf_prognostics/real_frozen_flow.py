"""Look for a real frozen flow reading in the UF field data (no injected faults).

Total flow FE/FT-100 is compared with the sum of the element flowmeters
FE/FT-101..103, which measure the same water (sensor mapping is inferred).
A flat reading is not proof of a broken meter: during the flat period the element
sum also sits near the same value, so a logged setpoint is possible too.

    python real_frozen_flow.py "<path to 'data in UF-RO system'>" figures/
"""
import glob
import os
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TOTAL = "FE/FT-100"
ELEMENTS = ["FE/FT-101", "FE/FT-102", "FE/FT-103"]


def read(path):
    df = pd.read_csv(path, skiprows=[1], on_bad_lines="skip", low_memory=False, encoding="latin-1")
    df = df.apply(pd.to_numeric, errors="coerce")
    if TOTAL not in df or not set(ELEMENTS) <= set(df):
        return None
    df = df.dropna(subset=["Time", TOTAL]).reset_index(drop=True)
    return df if len(df) >= 100 else None


def longest_repeat(df):
    """(rows, hours, value, start row) of the longest identical flow reading above 5 gpm."""
    v = df[TOTAL].to_numpy()
    b = np.where(np.r_[True, v[1:] != v[:-1]])[0]
    n = np.where(v[b] > 5, np.diff(np.r_[b, len(v)]), 0)
    i = n.argmax()
    t = df["Time"].to_numpy()
    return int(n[i]), (t[b[i] + n[i] - 1] - t[b[i]]) * 24, v[b[i]], int(b[i])


def main(root, out):
    rows, keep = [], {}
    for f in sorted(glob.glob(os.path.join(root, "**", "*.csv"), recursive=True)):
        df = read(f)
        if df is None:
            continue
        name = os.path.basename(f)[:-4]
        rows.append((name, *longest_repeat(df)))
        if name in ("20150323", "20150330"):
            keep[name] = df
        if name in ("20150317", "20150323", "20150330", "20150401"):
            total = df.loc[df[TOTAL] > 10, ELEMENTS].sum(axis=1)
            near = ((total - 18.5595).abs() < 0.05).mean()
            print(f"{name}: element sum within 0.05 gpm of 18.559 for {near:.0%} of the readings")
    r = pd.DataFrame(rows, columns=["file", "rows", "hours", "value", "start"])
    r = r.sort_values("rows", ascending=False)
    print(len(r), "files\n", r.head(6).round(3).to_string(index=False))

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True, facecolor="#ffffff")
    titles = {"20150323": "The week before (from 23 March 2015)", "20150330": "From 30 March 2015"}
    for ax, (name, df) in zip(axes, sorted(keep.items())):
        h = (df["Time"] - df["Time"].iloc[0]) * 24
        d = df[h <= 41]
        h = h[h <= 41]
        ax.plot(h, d[ELEMENTS].sum(axis=1), color="#eb6834", lw=0.6, label="Sum of the element flowmeters")
        ax.plot(h, d[TOTAL], color="#2a78d6", lw=0.6 if name == "20150323" else 2, label="Total flowmeter FE/FT-100")
        ax.set(ylim=(14, 23), xlim=(0, 41), xlabel="Hours since start of file", facecolor="#ffffff")
        ax.set_title(titles[name], loc="left", fontsize=10, color="#191919")
        ax.grid(axis="y", color="#e7e7e7", lw=0.6)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(colors="#666666", length=0)
    n, hrs, val, _ = longest_repeat(keep["20150330"])
    axes[1].text(1, 14.5, f"{val:.3f} gpm, {n:,} identical readings, {hrs:.0f} hours", fontsize=9, color="#191919")
    axes[0].set_ylabel("Flow (gpm)", color="#666666")
    leg = fig.legend(*axes[1].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False, fontsize=9)
    for line in leg.get_lines():
        line.set_linewidth(2)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(out, "real_frozen_flow.png"), dpi=170)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

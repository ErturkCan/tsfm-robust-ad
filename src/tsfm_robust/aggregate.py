"""Turn results/runs.csv into the paper's main table and degradation curves.

    python -m tsfm_robust.aggregate results/runs.csv

Reports ABSOLUTE scores under perturbation, not only retention ratios:
arXiv 2605.28103 shows retention rewards weak detectors (a detector near
random barely drops). Retention is printed next to it for reference.
"""
from __future__ import annotations

import sys

import pandas as pd


def main(path="results/runs.csv", metric="VUS-PR"):
    df = pd.read_csv(path)
    df = df[df["error"].isna() | (df["error"] == "")]
    # mean over seeds first, then over files
    per_file = (df.groupby(["detector", "perturbation", "level", "file"])[metric]
                .mean().reset_index())
    table = (per_file.groupby(["detector", "perturbation", "level"])[metric]
             .agg(["mean", "std", "count"]).round(3).reset_index())

    clean = table[table.perturbation == "clean"].set_index("detector")["mean"]
    table["retention"] = table.apply(lambda r: round(r["mean"] / clean.get(r.detector, float("nan")), 3), axis=1)

    pd.set_option("display.width", 160)
    print(f"\n=== {metric}: mean over files (seeds averaged first) ===")
    print(table.to_string(index=False))

    wide = table.pivot_table(index="detector", columns=["perturbation", "level"], values="mean")
    if ("clean", 0) in wide.columns:  # clean first, then perturbations
        wide = wide[[("clean", 0)] + [c for c in wide.columns if c != ("clean", 0)]]
    print(f"\n=== main table ({metric}) ===")
    print(wide.round(3).to_string())

    rt = df.groupby("detector")["seconds"].median().round(2)
    print("\n=== median seconds per series ===")
    print(rt.to_string())

    table.to_csv(path.replace(".csv", f"_summary_{metric}.csv"), index=False)


if __name__ == "__main__":
    main(*sys.argv[1:])

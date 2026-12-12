"""Load TSB-AD-M series.

File names look like 032_GHL_id_1_Sensor_tr_50000_1st_65001.csv:
  dataset = GHL, domain = Sensor, train segment = rows [0, 50000),
  first anomaly at row 65001. Last column is `Label`.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
import pandas as pd


@dataclass
class Series:
    name: str
    dataset: str
    X: np.ndarray        # T x C, float
    y: np.ndarray        # T, int {0,1}
    test_start: int      # first row of the test segment


def parse_name(fname: str) -> dict:
    stem = os.path.basename(fname).rsplit(".", 1)[0]
    parts = stem.split("_")
    return {"dataset": parts[1], "domain": parts[-5], "train_end": int(parts[-3]),
            "first_anomaly": int(parts[-1])}


def load(path: str) -> Series:
    meta = parse_name(path)
    df = pd.read_csv(path).dropna()
    X = df.iloc[:, :-1].to_numpy(float)
    y = df["Label"].astype(int).to_numpy()
    return Series(os.path.basename(path), meta["dataset"], X, y, meta["train_end"])


def file_list(list_csv: str, datasets: list[str] | None = None,
              max_per_dataset: int | None = None) -> list[str]:
    names = pd.read_csv(list_csv)["file_name"].tolist()
    if datasets:
        names = [n for n in names if parse_name(n)["dataset"] in datasets]
    if max_per_dataset:
        seen: dict[str, int] = {}
        keep = []
        for n in names:
            d = parse_name(n)["dataset"]
            if seen.get(d, 0) < max_per_dataset:
                keep.append(n)
                seen[d] = seen.get(d, 0) + 1
        names = keep
    return names

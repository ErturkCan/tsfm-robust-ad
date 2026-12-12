# tsfm-robust-ad

What happens to industrial ML models when the sensors themselves fail?
Frozen transmitters, flowmeter dropouts, calibration drift, noise and missing
blocks are common in the field, but most anomaly-detection and prognostics
benchmarks assume clean sensors. This repo tests models under realistic
sensor faults.

## Pilot result: one frozen sensor vs. a membrane health index

On public field data from a seawater UF plant (Port Hueneme, CA), I
re-implemented the physics-informed health index (same features and weights) of
[arXiv 2602.00659](https://arxiv.org/abs/2602.00659) and injected single-sensor
faults into 25 runs:

- **A TMP transmitter frozen at a normal-looking value shifts the health index by
  0.21 on average** (0–1 scale). A range check would not catch it, and because
  recovery is computed from TMP, the membrane looks more fouled than it is.
- **It can trigger false end-of-life calls.** Frozen at an end-of-cycle reading,
  the index crosses the paper's failure threshold in 18 of 25 runs; without the
  fault, none does.
- **Per-run min-max lets the fault rewrite the past.** If the range covers the
  whole run, the index of cycles *before* the fault also changes in 21 of 25 runs.
- **Past-only (causal) normalisation removes the last effect, not the first two.**
  Detecting the failed sensor itself is the open problem.

![frozen TMP example](experiments/uf_prognostics/figures/frozen_tmp_example.png)

Details, full table and caveats (this is an independent re-implementation, not
a reproduction): [experiments/uf_prognostics](experiments/uf_prognostics/README.md).

## Benchmark toolkit: foundation models under sensor faults

Do time-series foundation models degrade more or less gracefully than simple
baselines when sensors fail? The toolkit runs zero-shot multivariate anomaly
detection under channel dropout, frozen sensors, noise, missing blocks and time
shift on TSB-AD-M, scored without point-adjust.

Why this gap:

- TSB-AD (NeurIPS 2024) runs Chronos, TimesFM and MOMENT_ZS only on the
  univariate track; they are absent from its multivariate hyperparameter list.
- arXiv 2605.28103 tests multivariate detectors under noise, dropout and
  time-shift, and writes: "we leave a careful foundation-model evaluation to
  future work."
- ICLR 2026 "When Foundation Models are One-Liners" finds foundation models no
  better than moving-window variance on clean data. Whether that changes when
  the data is broken is untested.

### Setup

```bash
python3.11 -m venv .venv && source .venv/bin/activate
pip install -e . pytest
pytest -q
python -m tsfm_robust.run --config configs/smoke.yaml --out results/smoke.csv
python -m tsfm_robust.aggregate results/smoke.csv
```

Real data (TSB-AD-M, from the TSB-AD authors):

```bash
mkdir -p data && cd data
curl -LO https://www.thedatum.org/datasets/TSB-AD-M.zip && unzip TSB-AD-M.zip
mkdir -p File_List && curl -L -o File_List/TSB-AD-M-Eva.csv \
  https://raw.githubusercontent.com/TheDatumOrg/TSB-AD/main/Datasets/File_List/TSB-AD-M-Eva.csv
cd .. && python -m tsfm_robust.run --config configs/default.yaml
```

Foundation models need extra installs (see TSB-AD `TSB_AD/models/README.md`):
`pip install momentfm` (Python 3.11), `pip install timesfm[torch]`, Chronos via
autogluon. Then uncomment them in `configs/default.yaml`.

### Layout

| File | What |
|---|---|
| `src/tsfm_robust/perturb.py` | test-time sensor faults; train segment never touched; seeded so every detector sees the same broken data |
| `src/tsfm_robust/detectors.py` | one-liner baselines, TSB-AD wrappers, channel-wise foundation-model wrapper |
| `src/tsfm_robust/evaluate.py` | VUS-PR (primary), AUC-PR, VUS-ROC, Affiliation-F; test segment only |
| `src/tsfm_robust/run.py` | grid runner, appends to CSV, resumes after a crash |
| `src/tsfm_robust/aggregate.py` | main table, absolute scores + retention, runtime |
| `experiments/uf_prognostics/` | pilot on UF field data (above) |

### Protocol

1. Perturb the test segment only; train stays clean (as in 2605.28103).
2. Noise sigma is relative to each channel's train std: {0.05, 0.1, 0.2, 0.5}.
3. Dropout in two modes: `zero` (as in 2605.28103) and `freeze`, a stuck sensor,
   the more common real failure. Rates {0.1, 0.25, 0.5}.
4. Missing blocks of 50 steps, forward-filled, {5, 10, 20}% of test cells.
5. Foundation models run per channel; channel scores are robust-z-normalised on
   the train segment and merged with `max`. TSB-AD's own merge (raw mean) is
   kept as an ablation, because it lets large-unit channels dominate.
6. Report absolute VUS-PR under perturbation, not only retention (2605.28103
   shows retention flatters weak detectors).
7. Seeds {0, 1, 2}; seeds averaged per file before averaging over files.

### Status

- [x] Fault injection, one-liner baselines, TSB-AD baselines, runner, aggregation, tests
- [x] Pilot on UF field data
- [ ] Baselines on the industrial subset of TSB-AD-M
- [ ] MOMENT_ZS, Chronos, TimesFM under all fault types

## Data and credits

- UF field data: Zhou, Khan, Gu, Christofides, Cohen, "Performance Data for
  Ultrafiltration Treatment of Seawater Reverse Osmosis Feedwater",
  [doi:10.5068/D1310B](https://doi.org/10.5068/D1310B), CC0. Not redistributed here.
- TSB-AD: Liu & Paparrizos, NeurIPS 2024, https://github.com/TheDatumOrg/TSB-AD.
- Health index weights: Khaled, Genga & Kaymak, arXiv 2602.00659.

Code under the MIT License.

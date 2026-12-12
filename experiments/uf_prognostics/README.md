# Sensor faults vs. a UF membrane health index (pilot, 12 Dec 2026)

**Question.** The UF membrane prognostics model in Khaled, Genga & Kaymak
([arXiv 2602.00659](https://arxiv.org/abs/2602.00659)) builds a physics-informed
health index (HI) from TMP, flux, resistance and recovery, min-max normalised per
run. What happens to that HI when one field sensor fails?

**Data.** UF pre-treatment of seawater RO feedwater, Port Hueneme CA (Zhou, Khan,
Gu, Christofides, Cohen), CC0, [doi:10.5068/D1310B](https://doi.org/10.5068/D1310B),
mirror on [Zenodo 4630769](https://zenodo.org/records/4630769). 1 Hz sensor logs.

## Result

25 runs with ≥10 filtration cycles (1,057 cycles). The fault starts at 30% of
each run and lasts to the end. The table shows the mean absolute change of the HI
(0–1 scale) compared with the same run without the fault.

| Fault | HI change before the fault | HI change after the fault | Runs whose past HI changed (>0.02) |
|---|---|---|---|
| TMP transmitter frozen at a normal value | **0.093** | **0.183** | **21 / 25** |
| TMP frozen at an end-of-cycle reading | 0.197 | 0.216 | 24 / 25 |
| TMP calibration drift (+15% of range) | 0.038 | 0.026 | 18 / 25 |
| TMP noise (σ = 20% of std) | 0.012 | 0.022 | 2 / 25 |
| Flowmeter frozen | 0.035 | 0.095 | 14 / 25 |
| *Any fault, past-only (causal) min-max* | *0.000* | *0.03–0.23* | *0 / 25* |

**Findings**

1. **A frozen TMP transmitter is the worst single fault.** It moves the HI by 0.18 on average, and the frozen value sits inside the normal range, so a simple range check would not catch it.
2. **Per-run min-max lets a future fault rewrite the past.** The normalisation sees the whole run, so the broken readings after the fault also change the HI of earlier, healthy cycles (21 of 25 runs). Online this cannot happen, because future cycles are not available yet. Offline, it means test-time HI depends on data the model should not have seen.
3. **The direction of the error is not consistent.** Depending on the run, the frozen sensor makes the membrane look healthier or less healthy (bias −0.32 to +0.31). A fixed correction will not fix it.
4. **Past-only (causal) normalisation removes finding 2, but not finding 1.** The fault still corrupts every cycle after it starts. Detecting the failed sensor itself is needed.

![frozen TMP example](figures/frozen_tmp_example.png)

## What this is not

- **Not a reproduction of the paper.**
  - Cycles here are filtration periods between backwash sequences (median ~14 min). The paper reports a mean cycle of 121 s and 12,501 cycles in 373 runs, so its segmentation is different.
  - Only 25 of 180 files give ≥10 such cycles, mostly from March and June 2013.
  - "Run" = one data file.
- **The sensor mapping is our inference** from signal behaviour: TMP = PT-103 − PT-102 (rises within each filtration cycle and resets after backwash), flux = FE/FT-100 (UF inflow) and backwash = FE/FT-104 > 15 gpm, as in the paper. To confirm with the authors or the data owners.
- **The RUL numbers in `summary.csv` are not meaningful.** Our similarity-based RUL uses "cycles until end of file" as the target, which is not a maintenance event, and it performs poorly even on clean data. The pilot therefore reports HI distortion, which does not depend on the RUL target.
- **"Per-run min-max" is taken from the paper's text.** Whether the authors normalise over the full run at test time should be checked with them.
- **The data contains real-looking frozen readings.** In some files FE/FT-100 stays at exactly 18.559 gpm for hours. They were not filtered out and are worth a closer look.

## Reproduce

```bash
# data: https://zenodo.org/records/4630769 (356 MB RAR), extract to DATA/
python extract_cycles.py "DATA/data in UF-RO system" cycles.csv
python sensor_faults.py cycles.csv figures
```

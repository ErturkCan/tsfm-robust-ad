# Sensor faults vs. a UF membrane health index (pilot, Dec 2026)

**Question.** The UF membrane prognostics model in Khaled, Genga & Kaymak
([arXiv 2602.00659](https://arxiv.org/abs/2602.00659)) builds a physics-informed
health index (HI) from TMP, flux, resistance and recovery, min-max normalised per
operational run (Sec. 3.1). What happens to that HI when one field sensor fails?

**Data.** UF pre-treatment of seawater RO feedwater, Port Hueneme CA (Zhou, Khan,
Gu, Christofides, Cohen), CC0, [doi:10.5068/D1310B](https://doi.org/10.5068/D1310B),
mirror on [Zenodo 4630769](https://zenodo.org/records/4630769). The logging interval
differs per file: of the 97 runs used here, 25 are logged at about 1 s, 63 at 10 s and
9 at 1–2 minutes.

**Health index.** Features and weights follow Eqs. 1–4 of the paper:

- TMP = P_feed − P_filtrate
- Rm = TMP / (J · μ_rel + ε), μ_rel = 1 − 0.02 (T − 20)
- Recovery = TMP_max − TMP_min within a filtration cycle
- HI = 0.30 (1 − Rm\*) + 0.25 (1 − TMP\*) + 0.30 J\* + 0.15 Rec\*, with \* = min-max per run

Faults are injected into the raw readings; resistance and recovery are
recomputed from the corrupted readings, as they would be in the plant.

## Result

97 runs with ≥10 filtration cycles (15,151 cycles). The fault starts at 30% of
each run and lasts to the end. "HI change" is the mean absolute change of the HI
(0–1 scale) compared with the same run without the fault.

| Fault | HI change before the fault | HI change after the fault | Runs whose past HI changed (>0.02) | Runs hitting HI ≤ 0.01 ("failure") after the fault |
|---|---|---|---|---|
| TMP transmitter frozen at a normal value | **0.083** | **0.159** | **83 / 97** | 5 / 97 |
| TMP transmitter frozen at an end-of-cycle reading | 0.229 | 0.306 | 95 / 97 | **54 / 97** |
| TMP calibration drift (+15% of range) | 0.039 | 0.026 | 75 / 97 | 1 / 97 |
| TMP noise (σ = 20% of std, cycle level) | 0.009 | 0.017 | 2 / 97 | 1 / 97 |
| Flowmeter frozen | 0.027 | 0.071 | 43 / 97 | 1 / 97 |
| *No fault* | | | | *1 / 97* |
| *Any fault, past-only (causal) min-max* | *0.000* | *0.02–0.31* | *0 / 97* | |

The end-of-cycle freeze depends on how the file was logged: 18 of the 25 runs
logged at 1 s cross the threshold, and 36 of the 72 slower ones.

**Findings**

1. **A frozen TMP transmitter is the worst single fault.** It moves the HI by 0.16 on average when it freezes at a normal value. The frozen value sits inside the normal range, so a range check would not catch it. Most of the effect comes through TMP and resistance; recovery (TMP max − min) also drops to zero, but keeping recovery intact only lowers the effect to 0.14.
2. **It can trigger false end-of-life calls.** When the transmitter freezes at an end-of-cycle reading, the HI crosses the paper's failure threshold (≤ 0.01) in 54 of 97 runs. One of those also crosses it without the fault. In the paper, that threshold defines both the RUL target and where a run ends.
3. **Per-run min-max lets a future fault rewrite the past.** If the min-max range is taken over the whole run, the broken readings after the fault also change the HI of earlier, healthy cycles (83 of 97 runs). An online system cannot see future cycles, so test-time HI would depend on data it should not have.
4. **Past-only (causal) normalisation removes finding 3, but not findings 1 and 2** (with it, the end-of-cycle freeze still crosses the failure threshold in 51 of 97 runs, and no run does without the fault). The fault still corrupts every cycle after it starts. Detecting the failed sensor itself is needed.

![frozen TMP example](figures/frozen_tmp_example.png)

## What this is not

- **Not a reproduction of the paper.**
  - Cycles here are filtration periods between backwash sequences (median ~16 min). The paper reports a mean cycle of 121 s and 12,501 cycles in 373 runs, so its segmentation is different.
  - The paper splits runs at HI jumps > 0.5 or 24 h gaps and ends them at HI ≤ 0.01. Here a run is one data file.
  - **Correction (23 Dec 2026):** the first version of `extract_cycles.py` counted every row as one second and dropped most cycles in files logged at 10 s or slower, so this page reported 25 runs and 1,057 cycles (18 of 25 false failures). It now uses the time stamps. The direction of the results is the same; the average effects are somewhat smaller.
- **The sensor mapping is our inference** from signal behaviour: TMP = PT-103 − PT-102 (rises within each filtration cycle and resets after backwash), flux = FE/FT-100 (UF inflow; the paper uses "the filtrate flowmeter") and backwash = FE/FT-104 > 15 gpm, as in the paper. To confirm with the authors or the data owners.
- **Recovery uses the raw max − min**, as written in the paper, so single-sample spikes can affect it, and files logged at a slower rate can miss the true peak.
- **Noise is added to cycle-level values**, so its effect on recovery (max − min) is not modelled.
- **The RUL numbers in `summary.csv` are not meaningful.** Our similarity-based RUL uses "cycles until end of file" as the target, which is not a maintenance event, and it performs poorly even on clean data. The pilot therefore reports HI distortion, which does not depend on the RUL target.
- **"Per-run min-max" is quoted from the paper** ("Min–max normalization is applied per operational run", Sec. 3.1). The paper does not say whether the range for a test run comes from the whole run or from past cycles only. Finding 3 assumes the whole run; findings 1, 2 and 4 hold either way.
- **The faults in the table are injected.** For a flat reading that is already in the data, see the next section. The two files with that flat reading are among the 97 runs.

## A 40-hour flat reading that is already in the data

![Total flow stays at one value while the element flowmeters move](figures/real_frozen_flow.png)

In the file from 30 March 2015, FE/FT-100 reads exactly 18.559 gpm for 40 hours
(14,401 identical readings). In the file from 1 April it holds the same value for
another 9 hours. In the other 144 files that could be read, the longest repeated
flow reading above 5 gpm lasts less than a minute. The dataset's readme does not
mention it.

**We don't know the cause.** During the flat periods, the sum of the element
flowmeters (FE/FT-101 to 103) is within 0.05 gpm of 18.559 for about 60% of the
readings. In the two files before that, it is 0% (rounded). A stuck meter or logging
channel would fit, but so would a setpoint logged in place of the measurement, or
a plant that was controlled on the stuck value. If you worked on this system and
remember, please open an issue.

## Reproduce

```bash
# data: https://zenodo.org/records/4630769 (356 MB RAR), extract to DATA/
python extract_cycles.py "DATA/data in UF-RO system" cycles.csv
python sensor_faults.py cycles.csv figures
python real_frozen_flow.py "DATA/data in UF-RO system" figures
```

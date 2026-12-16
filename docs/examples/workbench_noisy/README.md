# Workbench example: noisy set

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/noisy.zip`. The sample is the brass phantom with five times the detector noise and a noisy AFM. The set has 7 channels, each 256 × 256, over a 60 µm field:

- SE
- BSD A, B, C and D
- EDS Cu
- AFM height

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as tuned on 17 December 2026 (smoother EDS and AFM registration, 1 px slope and phase smoothing; see [WORKBENCH_TUNING.md](../../WORKBENCH_TUNING.md)). Its accuracy score here is 0.966, against 0.907 with the 16 December version. The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. The other examples are [brass](../workbench_brass_512/) and [polymer](../workbench_polymer_low_contrast/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (−1.894, 2.218) | (−1.9, 2.2) | 0.83 |
| EDS offset (µm) | (−0.765, 0.576) | (−0.75, 0.56) | 1.00, contrast inverted |
| SE offset (µm) | (−0.007, −0.021) | (0, 0) | 1.00 |

- **BSD-derived height vs AFM:**
  - r 0.932, RMSE 2.18, on 45.6 units of relief.
  - Calibrated on one half and scored on the other: r 0.924, RMSE 2.62.
  - The composition leak correction was applied; it cut that RMSE from 2.81 to 2.62.
- **Pixels the AFM covers:**
  - BSD and AFM agree on 91%.
  - Z-biased: 1%.
  - AFM needed: 8%.
- **Plan:**
  - Composition is the main source of uncertainty in 10 of the 16 regions, which range from 0.32 (R10) down to 0.19 (R1).
  - The schedule is 13 measurements in 54.3 of the 60 min:
    - AFM frames on R9, R10 and R14
    - ten point EDS spectra

## What the noise does

- **AFM** is still found within 0.019 µm.
- **EDS** was the channel that suffered: 0.153 µm out with the 16 December version. The tuned workbench blurs EDS by 2 px and whitens it less before matching, which keeps the grain shapes and drops the pixel noise. EDS is now 0.022 µm out, about 0.1 px, and its score rose from 0.674 to 0.953.
- **The BSD height is less hurt too:** 1 px slope smoothing before integration raised r from 0.911 to 0.932.
- **EDS confidence stays at 1.00 regardless.** Confidence comes from how far the correlation peak stands above the rest of the correlation surface, and noise spread evenly over the image does not lower that ratio. On noisy data, check EDS by eye with the wipe view on the Results tab.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.966 (1 = exact), against 0.907 before the 17 December tuning. An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.960 | 0.019 µm |
| EDS offset | 0.953 | 0.022 µm |
| BSD height vs true height | 0.980 | 1.11 nm |
| AFM after registration vs true height | 0.945 | 1.86 nm |
| Heavy phase from BSD vs true phase | 0.995 | — |

The heavy-phase check compares the BSD composition map, smoothed by 1 px before thresholding, with the true phase map: IoU 0.985, precision 0.986, recall 0.999, F1 0.992.

## Files

| File | What it is |
|---|---|
| `report.md`, `report.json` | Offsets, confidences, height agreement, plan and settings |
| `regions.csv` | One row per region: uncertainty parts and the score of every action |
| `schedule.csv` | The time-budget schedule |
| `maps.png` | All maps side by side |
| `regions.png` | Region map with ranks |
| `results.zip` | The full bundle as downloaded, including aligned channels and derived maps as 256 × 256 float32 `.npy` |

![maps](maps.png)

![regions](regions.png)

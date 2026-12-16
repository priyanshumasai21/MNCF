# Workbench example: low-contrast polymer set

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/polymer_low_contrast.zip`. The sample is a PS/LDPE-like blend: the two phases are almost the same brightness, and there is very little surface relief. The set has 7 channels, each 256 × 256, over a 60 µm field:

- SE
- BSD A, B, C and D
- EDS Cu
- AFM height

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as tuned on 17 December 2026 (smoother EDS and AFM registration, 1 px slope and phase smoothing; see [WORKBENCH_TUNING.md](../../WORKBENCH_TUNING.md)). Its accuracy score here is 0.978, against 0.948 with the 16 December version. The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. For the brass example, see [workbench_brass_512](../workbench_brass_512/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (1.401, 0.910) | (1.4, 0.9) | 0.83 |
| EDS offset (µm) | (0.404, −0.304) | (0.4, −0.3) | 0.97, contrast inverted |
| SE offset (µm) | (−0.007, 0.007) | (0, 0) | 1.00 |

- **BSD-derived height vs AFM:**
  - r 0.934, RMSE 0.51, on 10.1 units of relief.
  - Calibrated on one half and scored on the other: r 0.928, RMSE 0.53.
  - The composition leak correction was not needed.
- **Pixels the AFM covers:**
  - BSD and AFM agree on 91%.
  - Z-biased: 1%.
  - AFM needed: 8%.
- **Plan:**
  - Composition is the main source of uncertainty in 15 of the 16 regions, which range from 0.34 (R9) down to 0.19 (R16).
  - The schedule is 13 measurements in 54.3 of the 60 min:
    - AFM frames on R5, R9 and R13
    - ten point EDS spectra

## Compared with brass

The set's README predicts three things, and the run shows all three:

- **Registration still works:** AFM is found within 0.010 µm and EDS within 0.005 µm, as close as on brass (0.007 µm EDS). Before tuning, EDS here was 0.03 µm out.
- **BSD height is weaker:** r 0.93 against 0.99, because the relief is small. Slope smoothing raised it from 0.89.
- **Composition uncertainty is high:** composition drives the uncertainty in 15 of the 16 regions, so the plan leans on cheap point spectra.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.978 (1 = exact), against 0.948 before the 17 December tuning. An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.980 | 0.010 µm |
| EDS offset | 0.988 | 0.005 µm |
| BSD height vs true height | 0.961 | 0.37 nm |
| AFM after registration vs true height | 0.969 | 0.34 nm |
| Heavy phase from BSD vs true phase | 0.992 | — |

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

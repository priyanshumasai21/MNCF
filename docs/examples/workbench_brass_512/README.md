# Workbench example: 512 px brass set

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/brass_512_correlative.zip`. That set contains 7 channels, each 512 × 512:

- SE
- BSD A, B, C and D
- EDS Cu
- AFM height

The field is 60 µm wide. Its answer key, `brass_512_correlative_truth.zip` (true height and Zn mask), was loaded after it so the workbench could score itself; the grain labels in it are skipped.

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as tuned on 17 December 2026 (smoother EDS and AFM registration, 1 px slope and phase smoothing; see [WORKBENCH_TUNING.md](../../WORKBENCH_TUNING.md)). Its accuracy score here is 0.991, against 0.992 with the 16 December version. The set was opened with its Load button, so `truth.json` and the truth maps came in with the images.

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (2.184, −1.309) | (2.18, −1.31) | 0.55 |
| EDS offset (µm) | (−0.750, 0.553) | (−0.75, 0.56) | 1.00, contrast inverted |
| SE offset (µm) | (−0.003, −0.013) | (0, 0) | 1.00 |

- **BSD-derived height vs AFM:**
  - r 0.992, RMSE 1.41, on 54.3 units of relief.
  - Calibrated on one half and scored on the other: r 0.984, RMSE 2.60.
  - The composition leak correction was applied; it cut that RMSE from 3.12 to 2.60.
- **Pixels the AFM covers:**
  - BSD and AFM agree on 89%.
  - Z-biased: 1%.
  - AFM needed: 10%.
- **Plan:**
  - Composition is the main source of uncertainty in 9 of the 16 regions, which range from 0.49 (R16) down to 0.24 (R3).
  - The schedule is 6 measurements in 51.4 of the 60 min:
    - AFM frames on R16, R13 and R1
    - three point EDS spectra

The AFM confidence is 0.55, lower than on the 256 px sets, but the offset is still within 0.004 µm of the truth.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.991 (1 = exact), against 0.992 before the 17 December tuning. An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.991 | 0.004 µm |
| EDS offset | 0.985 | 0.007 µm |
| BSD height vs true height | 0.985 | 1.89 nm |
| AFM after registration vs true height | 1.000 | 0.23 nm |
| Heavy phase from BSD vs true phase | 0.997 | — |

The heavy-phase check compares the BSD composition map, smoothed by 1 px before thresholding, with the true phase map: IoU 0.992, precision 0.993, recall 1.000, F1 0.996.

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

# Workbench example: brass, shifted (the standard test)

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/brass_shifted.zip`. It is the standard brass test. The set has 7 channels, each a 256 × 256 TIFF, over a 60 µm field:

- SE
- BSD A, B, C and D
- EDS Cu
- AFM height

The AFM is about 2.5 µm off and the EDS about 0.9 µm off.

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as tuned on 17 December 2026 (smoother EDS and AFM registration, 1 px slope and phase smoothing; see [WORKBENCH_TUNING.md](../../WORKBENCH_TUNING.md)). Its accuracy score here is 0.986, against 0.989 with the 16 December version. The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. The other examples are [brass 512](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/), [Zn map](../workbench_zn_map_large_shift/), [mixed formats](../workbench_mixed_formats_sizes/) and [no quadrants](../workbench_no_quadrants/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (2.186, −1.311) | (2.18, −1.31) | 1.00 |
| EDS offset (µm) | (−0.740, 0.546) | (−0.75, 0.56) | 1.00, contrast inverted |
| SE offset (µm) | (−0.005, −0.012) | (0, 0) | 1.00 |

The set's README makes three predictions, and all three held:

- **AFM and EDS recovered within about 0.05 µm:** AFM came within 0.005 µm and EDS within 0.017 µm.
- **BSD height vs AFM r above 0.9:** r 0.994, and 0.984 calibrated on one half and scored on the other. The composition leak correction cut that RMSE from 2.41 to 1.65.
- **Most pixels agree:** of the pixels the AFM covers, 90% agree, 1% are Z-biased and 8% need AFM.

**Plan:**
- Composition is the main source of uncertainty in 12 of the 16 regions, which range from 0.35 (R13) down to 0.16 (R2).
- The schedule is 15 measurements in 55.1 of the 60 min:
  - AFM frames on R1, R13 and R4
  - twelve point EDS spectra

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.986 (1 = exact), against 0.989 before the 17 December tuning. An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.988 | 0.005 µm |
| EDS offset | 0.963 | 0.017 µm |
| BSD height vs true height | 0.987 | 1.30 nm |
| AFM after registration vs true height | 0.999 | 0.33 nm |
| Heavy phase from BSD vs true phase | 0.993 | — |

The heavy-phase check compares the BSD composition map, smoothed by 1 px before thresholding, with the true phase map: IoU 0.984, precision 0.984, recall 1.000, F1 0.992.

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

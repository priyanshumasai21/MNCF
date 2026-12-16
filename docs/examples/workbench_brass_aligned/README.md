# Workbench example: brass, aligned (the control)

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/brass_aligned.zip`. It is the control for the brass tests: the same sample as the
[shifted brass set](../workbench_brass_shifted/), but with no offsets added. The set has 7 channels, each a 256 × 256 TIFF, over a 60 µm field:

- SE
- BSD A, B, C and D
- EDS Cu
- AFM height

Every channel already lines up, so the workbench should find nothing to move.

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as tuned on 17 December 2026 (smoother EDS and AFM registration, 1 px slope and phase smoothing; see [WORKBENCH_TUNING.md](../../WORKBENCH_TUNING.md)). Its accuracy score here is 0.992, against 0.993 with the 16 December version. The set was opened with its Load button, so `truth.json` and the truth maps came in with the images.

The other examples are [brass 512](../workbench_brass_512/), [brass shifted](../workbench_brass_shifted/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/), [Zn map](../workbench_zn_map_large_shift/), [mixed formats](../workbench_mixed_formats_sizes/) and [no quadrants](../workbench_no_quadrants/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (0.005, 0.001) | (0, 0) | 1.00 |
| EDS offset (µm) | (0.002, −0.004) | (0, 0) | 1.00, contrast inverted |
| SE offset (µm) | (−0.005, −0.012) | (0, 0) | 1.00 |

The set's README predicts offsets close to (0, 0) µm for every channel, and that held: no channel moved more than 0.012 µm.
There were no false shifts.

The rest matches the shifted set, as it should for the same sample:

- **BSD height vs AFM:**
  - r 0.992, RMSE 0.99, on 46.6 units of relief.
  - Calibrated on one half and scored on the other: r 0.983, RMSE 1.69.
  - The composition leak correction was applied; it cut that RMSE from 2.51 to 1.69.
- **Per-pixel verdict:** of the pixels the AFM covers, 90% agree, 2% are Z-biased and 8% need AFM. The AFM covers more of the field here than in the shifted set (87.5% against 82.1%), because it is not offset.

**Plan:**
- Composition is the main source of uncertainty in 13 of the 16 regions, which range from 0.31 (R5) down to 0.16 (R2).
- The schedule is 14 measurements in 54.7 of the 60 min:
  - AFM frames on R5, R14 and R4
  - eleven point EDS spectra
- The shifted set books 15 measurements in 55.1 min. Both plans put three AFM frames on the top-ranked regions and spend the rest on point spectra; which regions rank top differs a little because the AFM covers a different part of the field.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.992 (1 = exact), against 0.993 before the 17 December tuning. An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.989 | 0.005 µm |
| EDS offset | 0.990 | 0.005 µm |
| BSD height vs true height | 0.987 | 1.30 nm |
| AFM after registration vs true height | 0.999 | 0.39 nm |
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

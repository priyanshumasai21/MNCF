# Workbench example: mixed formats and sizes

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/mixed_formats_sizes.zip`. It tests whether the workbench copes with inputs that differ in file format and image size. The field is 60 µm wide.

| File | Format | Size |
|---|---|---|
| `SE.png` | 8-bit PNG | 520 × 400, not square |
| `BSD_A.tif` … `BSD_D.tif` | 16-bit TIFF | 400 × 400 |
| `EDS_Cu.csv` | CSV matrix | 400 × 400 |
| `AFM.tif` | float32 TIFF | 300 × 300 |

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as tuned on 17 December 2026 (smoother EDS and AFM registration, 1 px slope and phase smoothing; see [WORKBENCH_TUNING.md](../../WORKBENCH_TUNING.md)). Its accuracy score here is 0.990, against 0.991 with the 16 December version. The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. The other examples are [brass](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/) and [Zn map](../workbench_zn_map_large_shift/).

## Results against the known answer

Every file loaded, and every channel was resampled to 256 × 256. The status line shows "opened mixed_formats_sizes.zip · ground truth from truth.json", and under the Run analysis button the page shows the note "1 channel(s) are not square; they are stretched onto a square grid" (the 520 × 400 SE image). The note appears whether the set is opened as a zip, as here, or the files are dropped in one by one.

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm), float TIFF, 300 px | (2.182, −1.311) | (2.18, −1.31) | 1.00 |
| EDS offset (µm), CSV | (−0.744, 0.565) | (−0.75, 0.56) | 1.00, contrast inverted |
| SE offset (µm), 8-bit PNG, not square | (0.002, 0.002) | (0, 0) | 1.00 |

The set's README makes three predictions, and all three held:

- every file loads
- the non-square note appears
- the offsets are still recovered

**BSD-derived height vs AFM:**
- r 0.992, RMSE 0.54, on 25.4 units of relief.
- Calibrated on one half and scored on the other: r 0.989, RMSE 0.64.
- The composition leak correction was applied; it cut that RMSE from 1.20 to 0.64.

**Pixels the AFM covers:**
- BSD and AFM agree on 89%.
- Z-biased: 1%.
- AFM needed: 10%.

**Plan:**
- Composition is the main source of uncertainty in 10 of the 16 regions, which range from 0.40 (R14) down to 0.06 (R2).
- The schedule is 15 measurements in 56.3 of the 60 min:
  - AFM frames on R14, R15 and R1
  - ten point EDS spectra
  - zoomed BSD on R3 and R2
- The zoomed BSD frames use the minutes too few for another AFM frame.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.990 (1 = exact), against 0.991 before the 17 December tuning. An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.996 | 0.002 µm |
| EDS offset | 0.983 | 0.008 µm |
| BSD height vs true height | 0.974 | 0.99 nm |
| AFM after registration vs true height | 0.998 | 0.26 nm |
| Heavy phase from BSD vs true phase | 0.999 | — |

The heavy-phase check compares the BSD composition map, smoothed by 1 px before thresholding, with the true phase map: IoU 0.997, precision 0.998, recall 0.999, F1 0.999.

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

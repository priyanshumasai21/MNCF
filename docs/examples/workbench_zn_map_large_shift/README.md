# Workbench example: Zn map, large AFM shift

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/zn_map_large_shift.zip`. It tests two things:

- The EDS map is Zn, which is bright on the heavy phase. The other sets use Cu, which is dark there.
- The AFM is about 6 µm off.

The set has 7 channels, each 256 × 256, over a 60 µm field:

- SE
- BSD A, B, C and D
- EDS Zn
- AFM height

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as tuned on 17 December 2026 (smoother EDS and AFM registration, 1 px slope and phase smoothing; see [WORKBENCH_TUNING.md](../../WORKBENCH_TUNING.md)). Its accuracy score here is 0.991, against 0.995 with the 16 December version. The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. The other examples are [brass](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/) and [noisy](../workbench_noisy/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence | Note |
|---|---|---|---|---|
| AFM offset (µm) | (5.202, −3.095) | (5.2, −3.1) | 0.91 |  |
| EDS Zn offset (µm) | (0.999, 0.709) | (1.0, 0.7) | 1.00 | no "contrast inverted" |
| SE offset (µm) | (−0.007, −0.002) | (0, 0) | 1.00 |  |

The set's README makes two predictions, and both held:

- **The Zn map registers without the "contrast inverted" note.** Every Cu map gets that note.
- **The AFM offset is about (+5.2, −3.1) µm.** The workbench found it within 0.005 µm, even though at 6.04 µm it is the largest shift in any set.

**BSD-derived height vs AFM:**
- r 0.995, RMSE 0.68, on 34.9 units of relief.
- Calibrated on one half and scored on the other: r 0.985, RMSE 1.29.
- The composition leak correction was applied; it cut that RMSE from 1.77 to 1.29.

**Pixels:**

- Because the AFM is shifted 6 µm, 25% of the field has no AFM coverage.
- Of the pixels the AFM covers, BSD and AFM agree on 91.1%; 1.1% are Z-biased and 7.7% need AFM.

**Plan:**
- Composition is the main source of uncertainty in 11 of the 16 regions, which range from 0.30 (R10) down to 0.11 (R9).
- The schedule is 15 measurements in 55.7 of the 60 min:
  - AFM frames on R7, R4 and R13
  - eleven point EDS spectra
  - zoomed BSD on R9

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.991 (1 = exact), against 0.995 before the 17 December tuning. An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.988 | 0.005 µm |
| EDS offset | 0.980 | 0.009 µm |
| BSD height vs true height | 0.991 | 0.93 nm |
| AFM after registration vs true height | 0.999 | 0.32 nm |
| Heavy phase from BSD vs true phase | 0.997 | — |

The heavy-phase check compares the BSD composition map, smoothed by 1 px before thresholding, with the true phase map: IoU 0.994, precision 0.994, recall 1.000, F1 0.997.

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

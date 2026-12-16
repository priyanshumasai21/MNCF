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

This run used the workbench as updated on 16 December 2026 (sub-pixel Gauss-Newton registration and scoring against the correct answer). The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. Analysis took 250 ms in the browser. The other examples are [brass](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/) and [noisy](../workbench_noisy/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence | Note |
|---|---|---|---|---|
| AFM offset (µm) | (5.201, −3.097) | (5.2, −3.1) | 1.00 | |
| EDS Zn offset (µm) | (0.997, 0.700) | (1.0, 0.7) | 1.00 | no "contrast inverted" |
| SE offset (µm) | (−0.007, −0.002) | (0, 0) | 1.00 | |

The set's README makes two predictions, and both held:

- **The Zn map registers without the "contrast inverted" note.** Every Cu map gets that note.
- **The AFM offset is about (+5.2, −3.1) µm.** The workbench found it within 0.003 µm, even though at 6.04 µm it is the largest shift in any set.

**BSD-derived height vs AFM:**

- r 0.993, RMSE 0.76, on 34.9 units of relief.
- Calibrated on one half and scored on the other: r 0.981, RMSE 1.48.
- The composition leak correction was applied; it cut that RMSE from 1.91 to 1.48.

**Pixels:**

- Because the AFM is shifted 6 µm, 25% of the field has no AFM coverage.
- Of the pixels the AFM covers, BSD and AFM agree on 90.5%; 1.0% are Z-biased and 8.5% need AFM.

**Plan:**

- Uncertainty runs from 0.28 (R5) down to 0.09 (R9).
- Composition is the main source of uncertainty in the top 11 regions.
- The schedule is 15 measurements in 55.1 of the 60 min: 12 point EDS spectra and AFM frames on R7, R4 and R13.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.995 (1 = exact). An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.994 | 0.003 µm |
| EDS offset | 0.993 | 0.003 µm |
| BSD height vs true height | 0.990 | 0.94 nm |
| AFM after registration vs true height | 0.999 | 0.32 nm |
| Heavy phase from BSD vs true phase | 0.997 | — |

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

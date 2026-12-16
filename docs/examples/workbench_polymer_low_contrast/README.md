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

Analysis took 344 ms in the browser. For the brass example, see [workbench_brass_512](../workbench_brass_512/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (1.403, 0.899) | (1.4, 0.9) | 0.94 |
| EDS offset (µm) | (0.422, −0.374) | (0.4, −0.3) | 0.97 |
| SE offset (µm) | (−0.009, 0.004) | (0, 0) | 1.00 |

- **BSD-derived height vs AFM:**
  - r 0.886, RMSE 0.65, on 10.0 units of relief.
  - Calibrated on one half and scored on the other: r 0.865, RMSE 0.73.
  - The composition leak correction was not needed.
- **Pixels the AFM covers:**
  - BSD and AFM agree on 91%.
  - Z-biased: 1%.
  - AFM needed: 8%.
- **Plan:**
  - Composition is the main source of uncertainty in 14 of the 16 regions, with uncertainties between 0.21 and 0.33.
  - The schedule is 14 measurements in 54.7 of the 60 min: AFM frames on R2, R5 and R11, and eleven point EDS spectra.

## Compared with brass

The set's README predicts three things, and the run shows all three:

- **Registration still works:** AFM is found as precisely as on brass. EDS is 0.07 µm out in y, against about 0.01 µm on brass.
- **BSD height is weaker:** r 0.89 against 0.99, because the relief is small.
- **Composition uncertainty is high:** composition drives the uncertainty in almost every region, so the plan leans on cheap point spectra.

The `ground_truth` field in `report.json` is empty because only the image files were loaded, not `truth.json`. The truth column above comes from the set's `truth.json`.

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

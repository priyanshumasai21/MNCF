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

This run used the workbench as updated on 16 December 2026 (sub-pixel Gauss-Newton registration and scoring against the correct answer). The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. Analysis took 241 ms in the browser. The other examples are [brass](../workbench_brass_512/) and [polymer](../workbench_polymer_low_contrast/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (−1.898, 2.211) | (−1.9, 2.2) | 0.96 |
| EDS offset (µm) | (−0.820, 0.696) | (−0.75, 0.56) | 1.00 |
| SE offset (µm) | (−0.007, −0.021) | (0, 0) | 1.00 |

- **BSD-derived height vs AFM:**
  - r 0.911, RMSE 2.48, on 45.3 units of relief.
  - Calibrated on one half and scored on the other: r 0.898, RMSE 3.12.
  - The composition leak correction was applied; it cut that RMSE from 3.37 to 3.12.
- **Pixels the AFM covers:**
  - BSD and AFM agree on 91%.
  - Z-biased: 1%.
  - AFM needed: 8%.
- **Plan:**
  - Composition is the main source of uncertainty in the top-ranked regions, with uncertainties between 0.20 and 0.30.
  - The schedule is 16 measurements in 39.3 of the 60 min: 14 point EDS spectra and AFM frames on R9 and R6.
  - It stops early because no further measurement scores above zero.

## What the noise does

- **AFM** is still found within about 0.01 µm.
- **EDS** is the channel that suffers: about 0.07 µm out in x and 0.14 µm in y, roughly 0.6 px.
- **EDS confidence stays at 1.00 regardless.** Confidence comes from how far the correlation peak stands above the rest of the correlation surface, and noise spread evenly over the image does not lower that ratio.
- **So check EDS by eye on noisy data:** use the wipe view on the Results tab rather than trusting the confidence alone.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.907 (1 = exact). An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.977 | 0.011 µm |
| EDS offset | 0.674 | 0.153 µm |
| BSD height vs true height | 0.958 | 1.61 nm |
| AFM after registration vs true height | 0.946 | 1.85 nm |
| Heavy phase from BSD vs true phase | 0.979 | — |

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

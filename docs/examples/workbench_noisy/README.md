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

Analysis took 361 ms in the browser. The other examples are [brass](../workbench_brass_512/) and [polymer](../workbench_polymer_low_contrast/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (−1.896, 2.178) | (−1.9, 2.2) | 0.96 |
| EDS offset (µm) | (−0.819, 0.697) | (−0.75, 0.56) | 1.00 |
| SE offset (µm) | (−0.004, −0.004) | (0, 0) | 1.00 |

- **BSD-derived height vs AFM:**
  - r 0.903, RMSE 2.60, on 46.0 units of relief.
  - Calibrated on one half and scored on the other: r 0.890, RMSE 3.21.
  - The composition leak correction was applied; it cut that RMSE from 3.46 to 3.21.
- **Pixels the AFM covers:**
  - BSD and AFM agree on 91%.
  - Z-biased: 1%.
  - AFM needed: 8%.
- **Plan:**
  - Composition is the main source of uncertainty in the top-ranked regions, with uncertainties between 0.20 and 0.30.
  - The schedule is 16 measurements in 39.3 of the 60 min: 14 point EDS spectra and AFM frames on R9 and R6.
  - It stops early because no further measurement scores above zero.

## What the noise does

- **AFM** is still found within about 0.02 µm.
- **EDS** is the channel that suffers: about 0.07 µm out in x and 0.14 µm in y, roughly 0.6 px.
- **EDS confidence stays at 1.00 regardless.** Confidence comes from how far the correlation peak stands above the rest of the correlation surface, and noise spread evenly over the image does not lower that ratio.
- **So check EDS by eye on noisy data:** use the wipe view on the Results tab rather than trusting the confidence alone.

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

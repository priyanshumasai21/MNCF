# Workbench example: 512 px brass set

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/brass_512_correlative.zip`. That set contains 7 channels, each 512 × 512:

- SE
- BSD A, B, C and D
- EDS Cu
- AFM height

The field is 60 µm wide.

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

Analysis took 349 ms in the browser.

## Results against the known answer

| | Found | Truth (`truth.json`) |
|---|---|---|
| AFM offset (µm) | (2.181, −1.307) | (2.18, −1.31) |
| EDS offset (µm) | (−0.740, 0.548) | (−0.75, 0.56) |
| SE offset (µm) | (−0.012, −0.004) | (0, 0) |

- **BSD-derived height vs AFM:** r 0.991, RMSE 1.44.
- **Cross-validated, with the composition leak corrected:** r 0.983, RMSE 2.71. Without the correction the RMSE is 3.23.
- **Pixels the AFM covers:**
  - BSD and AFM agree on 91%.
  - Z-biased: 1%.
  - AFM needed: 9%.
- **Plan:** 10 measurements in 53.0 of the 60 min. The schedule is three AFM frames (R16, R13, R1), then seven point EDS spectra.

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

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

This run used the workbench as updated on 16 December 2026 (sub-pixel Gauss-Newton registration and scoring against the correct answer). The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. Analysis took 247 ms in the browser.

## Results against the known answer

| | Found | Truth (`truth.json`) |
|---|---|---|
| AFM offset (µm) | (2.183, −1.308) | (2.18, −1.31) |
| EDS offset (µm) | (−0.753, 0.554) | (−0.75, 0.56) |
| SE offset (µm) | (−0.003, −0.013) | (0, 0) |

- **BSD-derived height vs AFM:** r 0.991, RMSE 1.44.
- **Cross-validated, with the composition leak corrected:** r 0.983, RMSE 2.71. Without the correction the RMSE is 3.23.
- **Pixels the AFM covers:**
  - BSD and AFM agree on 91%.
  - Z-biased: 1%.
  - AFM needed: 9%.
- **Plan:** 10 measurements in 53.0 of the 60 min. The schedule is three AFM frames (R16, R13, R1), then seven point EDS spectra.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.992 (1 = exact). An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.991 | 0.004 µm |
| EDS offset | 0.986 | 0.006 µm |
| BSD height vs true height | 0.985 | 1.88 nm |
| AFM after registration vs true height | 1.000 | 0.23 nm |
| Heavy phase from BSD vs true phase | 0.998 | — |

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

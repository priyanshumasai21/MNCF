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

This run used the workbench as updated on 16 December 2026 (sub-pixel Gauss-Newton registration and scoring against the correct answer). The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. Analysis took 260 ms in the browser.

The other examples are [brass 512](../workbench_brass_512/), [brass shifted](../workbench_brass_shifted/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/), [Zn map](../workbench_zn_map_large_shift/), [mixed formats](../workbench_mixed_formats_sizes/) and [no quadrants](../workbench_no_quadrants/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (0.002, 0.001) | (0, 0) | 1.00 |
| EDS offset (µm) | (0.001, −0.004) | (0, 0) | 1.00, contrast inverted |
| SE offset (µm) | (−0.005, −0.012) | (0, 0) | 1.00 |

The set's README predicts offsets close to (0, 0) µm for every channel, and that held: no channel moved more than 0.015 µm.
There were no false shifts.

The rest matches the shifted set, as it should for the same sample:

- **BSD height vs AFM:** r 0.993 with RMSE 0.98 on 46.7 of relief. Calibrated on one half and scored on the other, r 0.98 and RMSE 1.67. The composition leak correction cut that RMSE from 2.51 to 1.67.
- **Per-pixel verdict:** of the pixels the AFM covers, 91% agree, 1% are Z-biased and 8% need AFM. The AFM covers more of the field here than in the shifted set (87.5% against 82.1%), because it is not offset.

**Plan:**

- Composition is the main source of uncertainty in 13 of the 16 regions, which range from 0.30 (R5) down to 0.16.
- The schedule is 16 measurements in 55.6 of the 60 min: 13 point EDS spectra and AFM frames on R5, R4 and R1.
- This differs from the shifted set, which books 14 point spectra and AFM frames on R1 and R4 in 39.3 min. Here the updated workbench also books an AFM frame on R5, the top-ranked region, where it buys 0.33 gain for 16.7 min against 0.12 for a point spectrum.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.993 (1 = exact). An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.994 | 0.003 µm |
| EDS offset | 0.990 | 0.004 µm |
| BSD height vs true height | 0.987 | 1.30 nm |
| AFM after registration vs true height | 0.999 | 0.39 nm |
| Heavy phase from BSD vs true phase | 0.994 | — |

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

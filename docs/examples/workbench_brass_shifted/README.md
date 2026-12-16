# Workbench example: brass, shifted (the standard test)

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/brass_shifted.zip`. It is the standard brass test. The set has 7 channels, each a 256 × 256 TIFF, over a 60 µm field:

- SE
- BSD A, B, C and D
- EDS Cu
- AFM height

The AFM is about 2.5 µm off and the EDS about 0.9 µm off.

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as updated on 16 December 2026 (sub-pixel Gauss-Newton registration and scoring against the correct answer). The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. Analysis took 261 ms in the browser. The other examples are [brass 512](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/), [Zn map](../workbench_zn_map_large_shift/), [mixed formats](../workbench_mixed_formats_sizes/) and [no quadrants](../workbench_no_quadrants/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (2.183, −1.309) | (2.18, −1.31) | 1.00 |
| EDS offset (µm) | (−0.745, 0.546) | (−0.75, 0.56) | 1.00, contrast inverted |
| SE offset (µm) | (−0.005, −0.012) | (0, 0) | 1.00 |

The set's README makes three predictions, and all three held:

- **AFM and EDS recovered within about 0.05 µm:** AFM came within 0.003 µm and EDS within 0.015 µm.
- **BSD height vs AFM r above 0.9:** r 0.993, and 0.982 calibrated on one half and scored on the other. The composition leak correction cut that RMSE from 2.46 to 1.70.
- **Most pixels agree:** of the pixels the AFM covers, 90% agree, 2% are Z-biased and 8% need AFM.

**Plan:**

- Composition is the main source of uncertainty in 13 of the 16 regions, which range from 0.31 (R13) down to 0.16.
- The schedule is 16 measurements in 39.3 of the 60 min: 14 point EDS spectra and AFM frames on R1 and R4.
- It stops early because nothing else scores above zero: with the AFM already matching the BSD height at r 0.99, more AFM gains little.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 5 of 5 checks correct, accuracy score 0.989 (1 = exact). An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.994 | 0.003 µm |
| EDS offset | 0.969 | 0.015 µm |
| BSD height vs true height | 0.987 | 1.30 nm |
| AFM after registration vs true height | 0.999 | 0.33 nm |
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

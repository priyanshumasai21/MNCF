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

The other examples are [brass 512](../workbench_brass_512/), [brass shifted](../workbench_brass_shifted/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/), [Zn map](../workbench_zn_map_large_shift/), [mixed formats](../workbench_mixed_formats_sizes/) and [no quadrants](../workbench_no_quadrants/).

## Results against the known answer

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm) | (0.000, −0.003) | (0, 0) | 1.00 |
| EDS offset (µm) | (0.003, −0.002) | (0, 0) | 1.00, contrast inverted |
| SE offset (µm) | (−0.006, −0.006) | (0, 0) | 1.00 |

The set's README predicts offsets close to (0, 0) µm for every channel, and that held: no channel moved more than 0.01 µm.
There were no false shifts.

The rest matches the shifted set, as it should for the same sample:

- **BSD height vs AFM:** r 0.993 with RMSE 0.97 on 46.7 of relief. Calibrated on one half and scored on the other, r 0.984 and RMSE 1.66. The composition leak correction cut that RMSE from 2.52 to 1.66.
- **Per-pixel verdict:** of the pixels the AFM covers, 91% agree, 1% are Z-biased and 8% need AFM. The AFM covers more of the field here than in the shifted set (87.5% against 82.1%), because it is not offset.

**Plan:**

- Composition is the main source of uncertainty in 13 of the 16 regions, which range from 0.30 (R5) down to 0.16.
- The schedule is 16 measurements in 39.3 of the 60 min: 14 point EDS spectra and AFM frames on R1 and R4. These are the same 16 measurements as the shifted set's, in a different order: here the point spectra come first and the R1 AFM frame 11th, where the shifted set books it first.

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

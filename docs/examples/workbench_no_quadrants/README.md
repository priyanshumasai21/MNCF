# Workbench example: no BSD quadrants

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/no_quadrants.zip`. The set has only four channels, all NumPy `.npy`, 256 × 256, over a 60 µm field:

- SE
- one combined BSD image
- EDS Cu
- AFM height

The set also carries two truth maps (`truth_height.npy`, `truth_composition.npy`). The workbench recognises them and uses them only to score its own result, not as input channels.

There are no BSD quadrants, so the workbench cannot reconstruct a height map from BSD. Composition comes from the single BSD image.

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

This run used the workbench as tuned on 17 December 2026 (smoother EDS and AFM registration, 1 px slope and phase smoothing; see [WORKBENCH_TUNING.md](../../WORKBENCH_TUNING.md)). Its accuracy score here is 0.970, against 0.871 with the 16 December version. The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. The other examples are [brass](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/), [Zn map](../workbench_zn_map_large_shift/) and [mixed formats](../workbench_mixed_formats_sizes/).

## Results against the known answer

| | Registered to | Found (µm) | Truth (`truth.json`) | Confidence | Match r | Note |
|---|---|---|---|---|---|---|
| AFM | SE vs AFM slope \|∇h\| | (2.159, −1.338) | (2.18, −1.31) | 1.00 | 0.87 |  |
| EDS Cu | BSD.npy | (−0.739, 0.546) | (−0.75, 0.56) | 1.00 | 0.85 | contrast inverted |
| SE | BSD.npy | (0.139, 0.124) | (0, 0) | 0.51 | 0.11 | images look different: check by eye |

**What missing quadrants cost:**

- **AFM** has no BSD height to match. The tuned workbench tries two references and keeps the sharper peak: SE against the AFM image, and SE against the AFM's slope magnitude |∇h|. SE shows slopes, so the slope match wins here, with match r 0.87. AFM lands 0.035 µm off, against 0.22 µm with the 16 December version, which matched SE to the raw AFM height (match r 0.00).
- **EDS** is still found within 0.018 µm, because it is matched to the composition image directly.
- **SE** is about 0.19 µm off, with a "check by eye" note. With no quadrants there is no BSD slope image to match it to.
- **There is no BSD-vs-AFM height check.** The report's `height_check` is empty and it notes that there is no BSD-derived height.

**Scoring:** the AFM offset check now scores 0.926, up from 0.531, and the set's accuracy score is 0.970, up from 0.871.

**Plan:**
- Composition is the main source of uncertainty in 12 of the 16 regions, which range from 0.34 (R11) down to 0.08 (R1).
- The schedule is 16 measurements in 56.7 of the 60 min:
  - AFM frames on R10, R11 and R2
  - eleven point EDS spectra
  - zoomed BSD on R1 and R4
- There is no "rough topography" warning, because the planner takes slope from the AFM map. That warning only appears when there is no AFM either.

The bundle has 11 files instead of 18, because the quadrant channels and the height maps do not exist for this set.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 4 of 4 checks correct, accuracy score 0.970 (1 = exact), against 0.871 before the 17 December tuning. An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.926 | 0.035 µm |
| EDS offset | 0.962 | 0.018 µm |
| AFM after registration vs true height | 0.999 | 0.36 nm |
| Heavy phase from BSD vs true phase | 0.993 | — |

The heavy-phase check compares the BSD composition map, smoothed by 1 px before thresholding, with the true phase map: IoU 0.983, precision 0.983, recall 1.000, F1 0.992.

## Files

| File | What it is |
|---|---|
| `report.md`, `report.json` | Offsets, confidences, plan and settings |
| `regions.csv` | One row per region: uncertainty parts and the score of every action |
| `schedule.csv` | The time-budget schedule |
| `maps.png` | All maps side by side |
| `regions.png` | Region map with ranks |
| `results.zip` | The full bundle as downloaded, including the aligned channels and the composition map as 256 × 256 float32 `.npy` |

![maps](maps.png)

![regions](regions.png)

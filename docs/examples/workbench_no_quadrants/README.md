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

This run used the workbench as updated on 16 December 2026 (sub-pixel Gauss-Newton registration and scoring against the correct answer). The set was opened with its Load button, so `truth.json` and the truth maps came in with the images. Analysis took 102 ms in the browser. The other examples are [brass](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/), [Zn map](../workbench_zn_map_large_shift/) and [mixed formats](../workbench_mixed_formats_sizes/).

## Results against the known answer

| | Registered to | Found (µm) | Truth (`truth.json`) | Confidence | Match r | Note |
|---|---|---|---|---|---|---|
| AFM | SE | (2.278, −1.113) | (2.18, −1.31) | 1.00 | 0.00 | contrast inverted; check by eye |
| EDS Cu | BSD | (−0.743, 0.545) | (−0.75, 0.56) | 1.00 | 0.86 | contrast inverted |
| SE | BSD | (0.139, 0.125) | (0, 0) | 0.51 | 0.11 | check by eye |

**What missing quadrants cost:**

- **AFM** has no BSD height to match, so it is matched to SE instead. It lands about 0.22 µm off, against 0.02 µm or better on every set with quadrants.
- **The AFM confidence still reads 1.00** next to a match r of 0.00: the correlation peak is sharp, but the aligned images do not look alike. Trust the "check by eye" note over the confidence here.
- **EDS** is still found within 0.02 µm, because it is matched to the composition image directly.
- **SE** is about 0.19 µm off, with a "check by eye" note.
- **There is no BSD-vs-AFM height check.** The report's `height_check` is empty and it notes that there is no BSD-derived height.

**Scoring:** the AFM offset check still passes, because 0.22 µm is just inside the 0.234 µm tolerance, but it scores only 0.53. That is the lowest score of any check in the example sets.

**Plan:**

- Uncertainty runs from 0.37 (R11) down to 0.07.
- Without a BSD height to check against, the BSD-vs-height ambiguity stays high, so the planner leans on AFM.
- The schedule is 15 measurements in 56.3 of the 60 min:
  - AFM frames on R10, R11 and R2
  - ten point EDS spectra
  - zoomed BSD on R1 and R4
- There is no "rough topography" warning, because the planner takes slope from the AFM map. That warning only appears when there is no AFM either.

The bundle has 11 files instead of 18, because the quadrant channels and the height maps do not exist for this set.

`report.json` carries the truth in `ground_truth` (from `truth.json`) and the scores in `accuracy`.

## Accuracy against the correct answer

The workbench scores its own result against the set's truth: 4 of 4 checks correct, accuracy score 0.871 (1 = exact). An offset check passes when it is within 0.234 µm, one grid pixel.

| Check | Score | Error |
|---|---|---|
| AFM offset | 0.531 | 0.220 µm |
| EDS offset | 0.965 | 0.017 µm |
| AFM after registration vs true height | 0.996 | 0.74 nm |
| Heavy phase from BSD vs true phase | 0.993 | — |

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

# Workbench example: no BSD quadrants

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/no_quadrants.zip`. The set has only four channels, all NumPy `.npy`, 256 × 256, over a 60 µm field:

- SE
- one combined BSD image
- EDS Cu
- AFM height

There are no BSD quadrants, so the workbench cannot reconstruct a height map from BSD. Composition comes from the single BSD image.

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

Analysis took 187 ms in the browser. The other examples are [brass](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/), [Zn map](../workbench_zn_map_large_shift/) and [mixed formats](../workbench_mixed_formats_sizes/).

## Results against the known answer

| | Registered to | Found (µm) | Truth (`truth.json`) | Confidence | Match r | Note |
|---|---|---|---|---|---|---|
| AFM | SE | (2.275, −1.112) | (2.18, −1.31) | 1.00 | 0.00 | contrast inverted; check by eye |
| EDS Cu | BSD | (−0.716, 0.548) | (−0.75, 0.56) | 1.00 | 0.83 | contrast inverted |
| SE | BSD | (0.138, 0.127) | (0, 0) | 0.51 | 0.11 | check by eye |

**What missing quadrants cost:**

- **AFM** has no BSD height to match, so it is matched to SE instead. It lands about 0.22 µm off, against 0.02 µm or better on every set with quadrants.
- **The AFM confidence still reads 1.00** next to a match r of 0.00: the correlation peak is sharp, but the aligned images do not look alike. Trust the "check by eye" note over the confidence here.
- **EDS** is still found within 0.03 µm, because it is matched to the composition image directly.
- **SE** is about 0.19 µm off, with a "check by eye" note.
- **There is no BSD-vs-AFM height check.** The report's `height_check` is empty and it notes that there is no BSD-derived height.

**Plan:**

- Uncertainty runs from 0.37 (R11) down to 0.07.
- Without a BSD height to check against, the BSD-vs-height ambiguity stays high, so the planner leans on AFM.
- The schedule is 15 measurements in 56.3 of the 60 min:
  - AFM frames on R10, R11 and R2
  - ten point EDS spectra
  - zoomed BSD on R1 and R4
- There is no "rough topography" warning, because the planner takes slope from the AFM map. That warning only appears when there is no AFM either.

The bundle has 11 files instead of 18, because the quadrant channels and the height maps do not exist for this set.

The `ground_truth` field in `report.json` is empty because only the image files were loaded, not `truth.json`. The truth column above comes from the set's `truth.json`.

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

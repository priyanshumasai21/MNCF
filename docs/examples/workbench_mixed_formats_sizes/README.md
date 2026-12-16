# Workbench example: mixed formats and sizes

This folder holds the output of the [live workbench](https://priyanshumasai21.github.io/MNCF/workbench/) on the test set
`site/workbench/samples/mixed_formats_sizes.zip`. It tests whether the workbench copes with inputs that differ in file format and image size. The field is 60 µm wide.

| File | Format | Size |
|---|---|---|
| `SE.png` | 8-bit PNG | 520 × 400, not square |
| `BSD_A.tif` … `BSD_D.tif` | 16-bit TIFF | 400 × 400 |
| `EDS_Cu.csv` | CSV matrix | 400 × 400 |
| `AFM.tif` | float32 TIFF | 300 × 300 |

The workbench was run with its default settings:

- cost weight λ = 0.012 per minute
- time budget 60 min
- 4 × 4 regions

Analysis took 347 ms in the browser. The other examples are [brass](../workbench_brass_512/), [polymer](../workbench_polymer_low_contrast/), [noisy](../workbench_noisy/) and [Zn map](../workbench_zn_map_large_shift/).

## Results against the known answer

Every file loaded. The page showed the note "1 channel(s) are not square; they are stretched onto a square grid", and every channel was resampled to 256 × 256.

| | Found | Truth (`truth.json`) | Confidence |
|---|---|---|---|
| AFM offset (µm), float TIFF, 300 px | (2.177, −1.308) | (2.18, −1.31) | 1.00 |
| EDS offset (µm), CSV | (−0.718, 0.567) | (−0.75, 0.56) | 1.00, contrast inverted |
| SE offset (µm), 8-bit PNG, not square | (0.000, 0.002) | (0, 0) | 1.00 |

The set's README makes three predictions, and all three held:

- every file loads
- the non-square note appears
- the offsets are still recovered

**BSD-derived height vs AFM:**

- r 0.988, RMSE 0.65, on 25.4 units of relief.
- Calibrated on one half and scored on the other: r 0.986, RMSE 0.70.
- The composition leak correction was applied; it cut that RMSE from 1.23 to 0.70.

**Pixels the AFM covers:**

- BSD and AFM agree on 87%.
- Z-biased: 2%.
- AFM needed: 11%.

**Plan:**

- Uncertainty runs from 0.39 (R14) down to 0.07 (R2).
- The schedule is 15 measurements in 56.3 of the 60 min:
  - AFM frames on R14, R15 and R1
  - ten point EDS spectra
  - zoomed BSD on R3 and R2, to use the minutes too few for another AFM frame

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

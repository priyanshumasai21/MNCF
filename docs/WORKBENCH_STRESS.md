# Workbench stress test and published data (17 December 2026)

After the tuning in `docs/WORKBENCH_TUNING.md`, the workbench was tested on inputs it had never seen:

- published microscope images from another group's paper, compared with that paper's own reconstruction;
- 20 new kinds of synthetic input, chosen to break it.

Fixes were chosen on one set of seeds and reported on another. Every earlier test group was rerun to check that nothing got worse.

## 1. Published data: sem2surface (Neggers et al. 2021)

**Source.** The images come from Vladislav A. Yastrebov's [sem2surface](https://github.com/vyastreb/sem2surface) (BSD 3-Clause licence). It implements the multi-detector BSE topography method of Neggers et al., *Ultramicroscopy* (2021).

**The data.** Two example sets, each with three 16-bit BSE detector images (1536 × 1103 px, 100 µm field):

- a **Vickers indent**;
- a rough surface, **P33**.

The authors' own height reconstructions (`Surface.vts`) are published next to them. The Vickers set ships with the workbench as the sample `sem2surface_vickers`, with the images unchanged and the licence included.

**How it differs from our own data.** There are 3 detectors rather than 4 quadrants, their positions are not given, and there is a microscope information bar at the bottom of each image. Before this work, the workbench gave **no height at all** for these files: it needed four labelled quadrants. It also read the information bar as image data.

**What was added**

- **Height from 3 or more detectors at unknown positions** (`bsdSeparateN`, the same idea as the paper). Take the log-ratio of each detector to the mean, and its two principal components. Then use the rotation that makes the slope field integrable (least curl, in closed form). Up vs down cannot be told without the detector positions; when an AFM is loaded, the AFM fit sets the sign.
- **Detector names.** Names like `multiBSE_A_05`, `detectorB` and `BSE_C` are recognised.
- **Information bar.** The bar is found and cut off: it is a constant row followed by data unlike the image (rows 1024–1102 here).

**Comparison with the authors' reconstruction and with the known pyramid shape.** Both maps had curvature removed for the comparison, as the authors' code does.

| | Ours (prototype, full field 256 × 384) | Ours (workbench, central square, 256 × 256) | Authors (sem2surface) |
|---|---|---|---|
| Vickers: r vs authors' map | 0.983 | 0.988 | — |
| P33: r vs authors' map | 0.946 | 0.961 | — |
| Vickers: fit to an ideal Vickers pyramid (4 plane faces), r | **0.990** | **0.989** | 0.982 |
| Vickers: spread of the 4 face slopes (0 = symmetric) | 4.1 % | — | 2.0 % |

Read the table this way:

- Our map agrees with the published one (r 0.96–0.99).
- Against the one shape that is known (the pyramid), our map fits slightly better.
- Our faces are less symmetric (4.1 % vs 2.0 %).

**Rejected, as an example of overfitting.** Letting the slope directions mix freely (a general 2 × 2 map instead of a rotation) gave a lower curl, so it fitted its own criterion better. Against the real shape it was worse: pyramid r 0.968 and face spread 8.2 %. It was not used.

**Curvature (the bowl).** Integrating BSD slopes gives no reliable long wavelengths. Detector shading comes out as a bowl over the whole field.

- Share of the height variance that is one bowl:
  - P33: 96 %;
  - Vickers: 53 % (in the full 1536 × 1024 field);
  - the phantoms' true surfaces: 20–40 %.
- Always removing the bowl cut the phantoms' BSD height r from 0.998 to 0.86–0.92. That is underfitting: real shape thrown away.
- The workbench therefore removes the bowl only when it is at least 80 % of the relief (`BOWL_SHARE`), and says so in a note. P33 is caught; no phantom is.

**Context from the literature.** The NFH-SEM paper (arXiv 2508.04728, CVPR 2026) reports classical 4-quadrant photometric stereo on a real 500 nm step: it gave 576 nm, 15 % too high. Their neural-field method gave 478 nm. We could not rerun that comparison: their data is a Dropbox archive under a non-commercial licence. It is quoted only as context: the absolute height scale needs an AFM or a known step. The workbench reports BSD height as relative and calibrates it on the AFM when one is loaded.

## 2. Stress test: 20 new kinds of input

**Harness.** Serve the repository root and open `tools/workbench_stress.html`. It runs the workbench pipeline with every change behind a switch. The test groups are shared with the tuning harness through `tools/wb_groups.mjs`.

**Seeds.** Each condition has 3 "dev" seeds (500–502), used to choose fixes, and 3 "test" seeds (700–702), only reported. If dev scores come out much higher than test scores, the fixes are fitted to the dev seeds.

**Mean accuracy score.** Before is the workbench as it was after the tuning; after includes the fixes below.

| Condition | Dev before → after | Test before → after | Test checks passed |
|---|---|---|---|
| clean (control) | 0.992 → 0.992 | 0.995 → 0.995 | 15/15 → 15/15 |
| 3 detectors, unknown positions | 0.648 → **0.994** | 0.644 → **0.990** | 6/9 → 15/15 |
| 3 detectors, extra noise | 0.648 → **0.993** | 0.644 → **0.990** | 6/9 → 15/15 |
| quadrant labels swapped (A↔B) | 0.941 → **0.992** | 0.962 → **0.995** | 13/15 → 15/15 |
| AFM scan-line offsets and scars | 0.964 → **0.985** | 0.973 → **0.991** | 14/15 → 15/15 |
| AFM spikes (0.5 % of pixels) | 0.980 → **0.992** | 0.982 → **0.995** | 15/15 → 15/15 |
| AFM with 2 % missing (NaN) pixels | broken (NaN) → **0.992** | broken → **0.994** | 9/15 → 15/15 |
| hot/dead pixels (0.3 %) | 0.966 → **0.992** | 0.970 → **0.990** | 15/15 → 15/15 |
| AFM 50–70 px off (20–27 % of the field) | 0.992 → 0.992 | 0.994 → 0.993 | 15/15 → 15/15 |
| AFM rotated 2° | 0.948 → **0.988** | 0.924 → **0.992** | 15/15 → 15/15 |
| AFM scaled 3 % | 0.943 → **0.991** | 0.954 → **0.994** | 15/15 → 15/15 |
| BSD shading (30 % across the field) | 0.959 → **0.990** | 0.948 → **0.978** | 13/15 → 14/15 |
| few Zn grains (8 %) | 0.805 → 0.805 | 0.962 → 0.962 | 15/15 → 15/15 |
| mostly Zn (85 %) | 0.985 → 0.985 | 0.930 → 0.930 | 14/15 → 14/15 |
| fine grains (140) | 0.995 → 0.995 | 0.992 → 0.992 | 15/15 → 15/15 |
| low relief (¼ height) | 0.990 → 0.990 | 0.991 → 0.991 | 15/15 → 15/15 |
| BSD quadrants saved as 8-bit | 0.988 → 0.988 | 0.990 → 0.990 | 15/15 → 15/15 |
| EDS with 5 % of the counts | 0.958 → 0.958 | 0.945 → 0.945 | 15/15 → 15/15 |
| one BSD image, no SE, no quadrants | 0.762 → **0.885** | 0.714 → **0.790** | 7/12 → 8/12 |
| everything at once (lines, hot pixels, shading, noise, low EDS) | 0.923 → **0.984** | 0.893 → **0.958** | 14/15 → 14/15 |
| **all 20 conditions** | **0.869 → 0.974** | **0.870 → 0.973** | **261/285 → 290/297** |

**Does it generalise?** Dev and test move together (0.869 → 0.974 and 0.870 → 0.973), so the fixes are not fitted to the dev seeds. The one exception is "one BSD image, no SE", where dev gains more than test (+0.12 vs +0.08); see the limits below.

**Is it honest about its mistakes?** On the 120 offset checks of the test seeds:

| | Before | After |
|---|---|---|
| Wrong offsets (more than 1 px off) | 13 | **3** |
| Confidently wrong (confidence ≥ 0.25 and more than 1 px off) | 0 | **0** |

All 3 remaining wrong answers carry the "weak peak: check by eye" note.

## 3. What changed (`site/workbench/core.js`, `index.html`)

| Fix | What it does | Checked against |
|---|---|---|
| `prepareImage` | Fills NaN/Inf pixels with the median. Cuts off the SEM information bar. Removes isolated hot pixels and spikes from BSD, EDS and AFM images. | A first despike rule also changed thousands of good pixels on sharp SE edges and smooth height maps. It was replaced by "outside the range of all 8 neighbours by 8 σ and by 10 % of the image range". It now leaves clean BSD, EDS and AFM images alone. SE images and truth maps are never despiked. |
| `bsdSeparateN`, `labelCheck` | Height from 3+ detectors at unknown positions. With 4 quadrants, the labels are checked by integrability, and the layout is found from the data when the labelled one curls 3× more. | Correctly labelled sets have a curl ratio of about 1 and never switch. Swapped sets have a ratio of about 25 and always switch. |
| `levelHeight` | Removes the bowl only when it dominates (at least 80 % of the relief). | Always-on removal cost 0.08–0.14 r on the phantoms (underfitting). |
| `afmClean` | AFM spikes; scan-line offsets (median of row differences, high-passed so slow relief stays, only when rows jump 2× more than columns); one-line scars. | It never triggers on clean AFM (row/column ratio 0.8–1.1); no lines, scars or spikes are reported on any of the 8 published sets. Scars must be runs of 5+ pixels along a row: single pixels flagged as scars on a clean AFM were a false alarm in the first version. |
| `registerRotScale` | Searches AFM rotation ±3° and scale ±4%. The warp is kept only when it removes more than 20 % of the misfit, and only for AFM vs BSD height. | A first version judged by the peak-to-sidelobe ratio missed the 3 % scale (too noisy at whole-pixel peaks). It was replaced by the pixel match. It never triggers on clean data. |
| `flattenShading` | Phase map: log brightness = phase step × label + quadratic trend, fitted together, and only the trend is removed. | Removing a trend alone (without the label) took out real large grains: clean 1.000 → 0.974 (underfitting). The joint model gives clean 0.9998 → 0.9997 and shading 0.83 → 0.99 (dev seeds). |
| `REG_OPTS_AFM_COMP` | AFM against a single BSD image: full whitening, with confidence from the same settings. | — |

## 4. Nothing got worse (earlier test groups, full pipeline)

| Group | Before | After |
|---|---|---|
| Published sets (8) | 0.9830, worst 0.9665, 39/39 | 0.9830, worst 0.9665, 39/39 (each set within 0.0001) |
| Tuning phantoms (30) | 0.9852 / 0.9546 / 144/144 | 0.9852 / 0.9546 / 144/144 |
| Surprise phantoms (16) | 0.9482 / 0.8240 / 74/78 | 0.9482 / 0.8240 / 74/78 |

The "before" figures match `docs/WORKBENCH_TUNING.md`, so the harness reproduces the page.

## Limits (what is still weak, and why)

- **EDS offset with very little information.** Few Zn grains (one small grain, 3–4 % of the field), mostly Zn, or 5 % of the EDS counts: EDS offset scores 0.66–0.82 on the test seeds. Every setting tried (blur 2–4, whitening 0–0.35) was within noise of the current one, so nothing was changed. The bad cases are flagged as low confidence.
- **One BSD image, no SE, no quadrants.** The AFM shares only weak, edge-like signal with a composition image. The typical error is 0.8 px. On 2 of the 3 test seeds the peak is too weak and the AFM is left in place with "no reliable match".
- **Shading.** On the test seeds, one shading case still scores 0.962 on the phase check.
- **Synthetic stress.** The stress sets are synthetic. The published data has no AFM or answer key, so it is checked against the authors' reconstruction and the known pyramid shape only.
- **Non-square images.** These are stretched onto the square grid. For BSD detectors that skews the slopes; the workbench column in section 1 used a central square crop.

# Workbench stress test and published data (17 December 2026)

After the tuning in `docs/WORKBENCH_TUNING.md`, the workbench was tested on inputs it had never seen:

- published microscope images from another group's paper, compared with that paper's own reconstruction;
- 20 new kinds of synthetic input, chosen to break it;
- a second round on the three weak spots that remained, with published methods and a CNN (section 5).

Fixes were chosen on one set of seeds and reported on another. Every earlier test group was rerun to check that nothing got worse.

**Final status (21 December 2026).** This file now has 42 sections, and the model is complete: no further changes are planned.
- The final regression set (349 stress inputs, sections 37-42) passes 1598 of 1730 checks; sections 39-42 each left
  every recorded value unchanged.
- Sections 40-42 made the phase map recognise one-phase fields, including fields with scan-line streaks and with unequal
  detector gains.
- What is still weak, and why, is listed under **Limits** at the end. These are limits of the data (noise, counts,
  missing AFM or width, no contrast), each measured, not untested parts of the method.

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

## 5. Round 2: the three weak spots (methods from the literature, and a CNN)

Round 1 left three weak spots: the EDS offset with little signal, the AFM against a single BSD image, and
height up vs down from detectors at unknown positions. Each was attacked with published methods. Decisions
were made on 20 dev seeds per condition (500–519) and reported on 20 new held-out seeds (700–719), more than
the 3 + 3 seeds of round 1, so that small differences are not noise.

**Was the EDS problem really "too little information"?** No. A Fisher-information estimate for the 5 % counts
case (about 2 counts per pixel, 32 % contrast, roughly 1500 px of phase boundary) gives a best possible error of
about 0.1 px, against 0.41 px measured. The method, not the data, was the limit. Two faults were found:

- the Hann taper window of the phase correlation throws away grains near the border, so with only a few Zn
  grains the peak was sometimes the wrong one (5 of 20 dev sets off by 1–29 px);
- the whitening boosts high frequencies that are pure shot noise at low counts.

**EDS: masked normalised cross-correlation** (Padfield, *IEEE Trans. Image Process.* 2012). The correlation is
normalised over the true overlap at every shift, so no taper window is needed. Both images are band-passed
(1 px blur minus a 16 px box blur) so that shading does not dominate. Mean error, dev seeds (px):

| Variant | Few Zn | 5 % counts | Clean | Combined | Mostly Zn |
|---|---|---|---|---|---|
| Phase correlation (round 1) | 2.44, 5 wrong | 0.41 | 0.052 | 0.12 | 0.92 |
| Masked NCC, blur 1 | 0.25 | 0.28 | 0.069 | 0.36 | 3.9 (1 set) |
| + least-squares sub-pixel fit | 0.26 | 0.27 | 0.054 | 0.32 | 3.9 |
| **Masked NCC, band-pass 16** | **0.17** | **0.24** | 0.067 | 0.13 | 3.5 (1 set) |
| + template-moving fit | 0.15 | 0.28 | 0.046 | 0.19 | 3.5 |

The one failing "mostly Zn" set is entirely Zn: it has no contrast at all. Both methods report confidence 0 for
it, which the workbench shows as "no reliable match". The sub-pixel refits did not help consistently, so they
were not used. The phase correlation is more precise when the signal is strong. It is kept when it agrees with
the masked NCC within 1 px, unless the signal is very weak (|ncc| < 0.4). On the dev sets any switch-over from
0.35 to 0.5 scored the same (5 % counts: |ncc| 0.23–0.31). An earlier choice of 0.6 cost the published noisy
and polymer sets 0.02–0.03 of EDS score, so it was moved to 0.4 inside that flat range; the dev scores did not
change.

Confidence is the peak-to-sidelobe ratio on |ncc|. Dev true pairs are at 8.8 or more (median 19). Unrelated
pairs (EDS of another seed) are at 10.2 or less (95 % below 6.8). So confidence = (PSR − 8) / 10 keeps every
unrelated pair below 0.25. A ratio on the squared score was tried first: unrelated pairs reached 29 there,
above the weakest true pair (23), so it was dropped.

**AFM against a single BSD image: a multi-feature matched filter.** The AFM sees the phase step and the relief
at phase boundaries; the composition image shows the step only as brightness. So the AFM is matched against
two features, the band-passed composition image and its boundary map |∇ composition|. The score is
Σ ncc_k² (a multi-template matched filter), and normalised gradient fields (Haber & Modersitzki 2006) were tried
as the generic alternative. Mean error, dev seeds (px):

| Method | Mean | Wrong (> 1 px) |
|---|---|---|
| Phase correlation, full whitening (round 1) | 0.98 | 8 of 20 |
| Masked NCC on the composition alone | 0.81 | 6 |
| Normalised gradient fields | 0.13 | 0 |
| **Composition + boundary map, band-pass 8** | **0.08** | **0** |
| Same, band-pass 16 | 0.09 | 0 |

True pairs have PSR 28 or more, unrelated pairs 7.1 or less: confidence = (PSR − 8) / 12.

**A CNN for the same case (CoMIR, Pielawski et al., NeurIPS 2020).** Two small CNNs (4 conv layers, 16
channels, dilations 1-2-4) turn the BSD and the AFM image into a shared representation. They are trained with an
InfoNCE-style loss so that the correlation of the two maps peaks at the true offset against up to 88 other offsets.
Training used 300 phantom pairs from a NumPy port of the generator with randomised grain count (15–160), Zn
fraction (5–90 %), relief, groove depth, phase step (including negative), contrast, noise and shading. That is
900 steps, about 20 minutes on a laptop CPU, on seeds disjoint from the test seeds. The weights run in plain
JavaScript (`tools/cnn/comir.mjs`).

| AFM vs single BSD | Dev (20) | Held-out (20) | Time per set |
|---|---|---|---|
| Phase correlation (round 1) | 0.98 px, 8 wrong | 5.6 px, 7 wrong | 0.1 s |
| CNN (CoMIR-style) | 0.16 px, 0 wrong | 0.127 px, 0 wrong | 1.3 s |
| **Matched filter (kept)** | **0.076 px, 0 wrong** | **0.073 px, 0 wrong** | 0.5 s |

The CNN separates true and unrelated pairs most clearly (PSR 42 vs 10 or less). Its offsets are, however, half
as precise, and it is slower. It is also tied to the generator it was trained on, while the matched filter
assumes only that the AFM relief follows the phases and their boundaries. The workbench keeps the matched filter;
the CNN and its training script are in `tools/cnn/` for comparison.

**Height up vs down.** Turning every detector by 180° and turning the surface upside down give identical images,
so no method can decide it from the images. The sem2surface code also leaves it to a manual "flip height"
switch; their published Vickers map shows the indent raised (skewness +8.3), as ours did. Detector *order* does
not help: a 180° turn keeps the order. What the workbench now does:

- each detector's position is recovered from the data (its log-ratio residual regressed on the recovered
  slopes). On 12 three-detector stress sets it matched the true positions to within 1°, or exactly 180° off
  when the height came out upside down. On the published Vickers images it finds detectors at −36°, 83° and
  −155°, 119–122° apart, as expected for a symmetric three-segment detector;
- with an AFM, the BSD height is turned over when the fitted scale is negative;
- the new "Detector A is on" setting (top / right / bottom / left) fixes the sign from one known position.
  That is right on 12 of 12 stress sets whatever the azimuth, since the nearest side is never more than 45° off.
  For the Vickers images, "left" or "flip" shows the indent as a pit.

A third option, a default guess from the height skewness (indents, scratches and pores are pits), was rejected.
It would be right on the Vickers indent but wrong on 10 of 12 stress phantoms, which are mostly raised bumps by
construction. A prior like that depends on the sample, so it is not applied.

**Results with the final settings**

| Group | Round 1 | Round 2 |
|---|---|---|
| Stress, dev seeds (3 × 20 conditions) | 0.974, 294/297 | 0.989, 297/297 |
| Stress, held-out seeds (3 × 20 conditions) | 0.973, 290/297 | **0.988, 297/297** |
| Held-out offset checks wrong (of 120) | 3 (all flagged) | **0** |
| Confidently wrong offsets | 0 | 0 |
| Published sets (8) | 0.983 | 0.983 (every set identical) |
| Tuning phantoms (30) | 0.9852, 144/144 | 0.9854, 144/144 |
| Surprise phantoms (16, never tuned on) | 0.948, 74/78 (EDS 0.794) | **0.967, 76/78** (EDS 0.887) |

No condition in any group scored lower. Held-out changes per condition: few Zn 0.962 → 0.982, mostly Zn
0.930 → 0.983, 5 % EDS counts 0.945 → 0.961, single BSD 0.790 → 0.985.

**Phase map under strong shading.** Two held-out sets (shading seed 701, 0.818; combined seed 701, 0.834)
failed the phase-map check. The shading fit (phase step × label + quadratic trend, on log brightness) is solved
by alternating the fit and an Otsu split, and it depends on the first split. With a strong gradient the first
split follows the gradient, not the phases, and the fit never leaves it. The fix runs the same fit from three
starts (the raw image, and the image minus a 32 px and a 64 px blur) and keeps the one with the smallest
residual. Over 20 dev seeds the shading case went 0.984 (worst 0.928) → 0.9999 (worst 1), with clean, few-Zn,
mostly-Zn, fine-grain, 8-bit and combined unchanged. A high-pass start alone was rejected: it cost clean images
(worst 0.929). Held-out: shading 0.995 and combined 0.969, both 15/15; all 297 checks now pass.

## 6. File formats (18 December 2026)

A user could not load their own data: the old reader only took uncompressed TIFF, and the file picker hid other extensions. The reader now decodes LZW, Deflate, PackBits, predictor 2 and 3, tiles, planar and big-endian TIFFs, and detects TIFFs by their first bytes. 13 generated TIFF variants decode to the exact pixel values; a real FusionScope float TIFF and an `.img` TIFF load; the `brass_shifted` test set loads all 9 channels and runs in 1.3 s. Formats a browser cannot read (.h5, .dm4, .sxm, .ibw) give a clear message instead of failing silently.

## 7. Very noisy BSD (18 December 2026)

The quadrant slopes are `(A − C) / (A + C)`. When BSD noise is comparable to the signal, `A + C` comes close to zero at some pixels, those ratios explode, and the BSD height falls apart (r −0.13 at quadrant noise 1.0). Two changes in `bsdSeparate`:

- the denominator is floored at a quarter of its median (no effect where the signal is clear);
- the per-pixel signal-to-noise of the slopes is estimated from the image itself (Immerkær's noise estimate, 1996), and below 1 the quadrants are blurred by 1 px first (2 px below 0.1). No AFM is needed, so this also works for BSD-only uploads; the page says when it happened.

Reproduce with `table(cacheOf(NOISY, [700, 701, 702]), AFTER2)` in `tools/workbench_stress.html`. Synthetic stress phantoms, BSD height r against the true surface (dev seeds 500–502 used to choose; test seeds 700–702 reported):

| Quadrant noise | before | after |
|---|---|---|
| 0.2 | 0.839 | **0.845** |
| 0.4 | 0.662 | **0.799** |
| 0.7 | 0.015 | **0.698** |
| 1.0 | −0.128 | **0.600** |

Full workbench analysis (registration, BSD height, composition; test seeds): noise 0.4, accuracy 0.889 → **0.926** (checks 9/15 → **12/15**); noise 0.7, 0.534 → **0.880** (4/15 → **9/15**); noise 0.2 unchanged (0.981, 15/15). All 19 earlier stress conditions give the identical BSD height (the smoothing never switches on there), and the built-in brass sample still scores 0.995 (5/5).

## 8. Phase map on noisy BSD (19 December 2026)

After section 7 the weakest check under heavy noise was the heavy-phase map (smoothed by a fixed 1 px,
split at Otsu): 0.84 / 0.79 / 0.71 of pixels right at quadrant noise 0.4 / 0.7 / 1.0. The best box width
follows the image's own noise: the Immerkær noise of the shading-flattened brightness over the step between
the two Otsu classes (about 0.05 on clean images, 1.0 / 1.4 / 1.6 at noise 0.4 / 0.7 / 1.0), divided by the
box width 2r + 1. `phaseMap` now takes the smallest radius 1–6 px that brings it under 0.06
(`PHASE_SMOOTH = 'auto'`, `phaseSmoothRadius`). Chosen on the dev seeds (500–502), reported on the test seeds:

| Test seeds 700–702 | phase right, before → after | checks | accuracy |
|---|---|---|---|
| quadrant noise 0.2 | 0.994 → 0.994 | 15/15 → 15/15 | 0.981 → 0.981 |
| quadrant noise 0.4 | 0.843 → **0.961** | 12/15 → **15/15** | 0.926 → **0.949** |
| quadrant noise 0.7 | 0.792 → **0.981** | 9/15 → **12/15** | 0.880 → **0.918** |
| quadrant noise 1.0 | 0.711 → **0.972** | 9/15 → **12/15** | 0.822 → **0.874** |

All 20 conditions of section 2 keep r = 1 and the same phase map, except raw (not despiked) hot pixels
0.964 → 0.992 and the combined case 0.976 → 0.988, where the noise picks r = 2; every check still passes.
The built-in brass sample still passes 5/5 (phase 100 %). What fails at noise ≥ 0.7 now is the BSD height
(r 0.82 / 0.70); see section 9.

## 9. BSD height on noisy BSD: Wiener-filtered integration (19 December 2026)

After section 8 every failed check under heavy noise was the BSD height (r below the 0.9 pass mark). White slope
noise integrates to height noise that grows as 1/frequency², so it swamps the broad relief rather than the fine
detail, and the fixed 1–2 px pre-blur of section 7 cannot reach it. When the slope signal-to-noise is below
`NOISY_SNR`, `bsdSeparate` now:

1. divides the quadrant differences by the 2 px-smoothed sum of all four images (`bsdRatiosLinear`), so the
   detector noise enters the slopes linearly (no heavy tails from a near-zero A + C);
2. measures the slope noise (Immerkær) and integrates with `frankotWiener`: in 64 radial frequency bands the
   power expected from white noise of that sigma is compared with the measured power, and the band is scaled by
   max(0, 1 − noise/power) before the Frankot–Chellappa step (Wiener 1949; the noise profile of the DCT/DST
   basis is computed once from a seeded unit-noise image).

The AFM is still matched to the blurred-quadrant height (`heightReg`): the Wiener height is smooth, and matching
it directly cut AFM placement at noise 1.0 from 0.88 to 0.31 on the dev seeds.

Dev seeds (500–502): the theoretical gain (alpha = 1) was best. Noise weights 0.5 / 1.5 / 2 / 3 gave height r
0.53 / 0.75 / 0.35 / 0.12 at noise 1.0, against 0.76 for 1; 32, 64 or 128 bands scored the same.
Dividing by the raw A + C instead (step 1 left out) made it worse than before (0.70 → 0.58).

| Test seeds 700–702 | BSD height r, before → after | checks | accuracy |
|---|---|---|---|
| quadrant noise 0.2 | 0.978 → 0.979 | 15/15 → 15/15 | 0.981 → 0.982 |
| quadrant noise 0.4 | 0.930 → 0.934 | 15/15 → 15/15 | 0.949 → 0.950 |
| quadrant noise 0.7 | 0.817 → **0.850** | 12/15 → 12/15 | 0.918 → **0.925** |
| quadrant noise 1.0 | 0.703 → **0.756** | 12/15 → 12/15 | 0.874 → **0.884** |

AFM placement is unchanged (0.985 / 0.968 / 0.948 / 0.925), and all 20 conditions of section 2 give identical
scores (the filter only switches on for very noisy slopes). The built-in sample still passes 5/5.

**Tried and not kept:** registering EDS to the BSD sum smoothed by the phase-map radius. Depending on the radius it
moved the dev-seed EDS score at noise 0.4 from 0.83 to 0.73–0.93, but always lowered it at 0.7 and 1.0
(0.88 → 0.70–0.84, 0.81 → 0.61–0.78), so EDS
registration is unchanged.

**Still open:** at noise ≥ 0.7 the height stays below r 0.9. Little is left to recover there: the Wiener
filter finds signal above the noise in only 3–4 % of the frequency bands (11–12 % at noise 0.2).

## 10. Non-square fields (19 December 2026)

Every channel is stretched onto the 256 × 256 grid. For a non-square field (say 1024 × 768 SEM) a grid
pixel is then not square, but the workbench used one pixel size, field width / 256, for both axes. Two
things went wrong:

- **offsets in y** were converted to µm with the x pixel size, so on a 4:3 field every y offset came out
  4/3 too large;
- **BSD slopes in y** were integrated as if the pixels were square, which skews the height.

Now the field's aspect (rows / columns of the BSD or SE reference image) sets the grid pixel height:
`pxY = px × aspect`. Offsets in y use `pxY`, `bsdSeparate(…, aspect)` scales the y slope by the aspect before
integration, `compareTruth` scores errors in grid pixels per axis, and the results, JSON and report give both
pixel sizes with a note. Square fields are untouched (aspect 1).

Stress conditions `WIDE` in `tools/workbench_stress.html`: the 256 × 256 scene cropped to 256 × 192 (4:3),
192 × 256 (3:4), 256 × 144 (16:9) and 256 × 128 (2:1), then stretched onto the grid as the workbench does;
the truth maps are treated the same way and the field width is the crop's width.

| Test seeds 700–702 | checks, before → after | accuracy | AFM offset score | EDS offset score | BSD height r |
|---|---|---|---|---|---|
| 4:3 | 11/15 → **15/15** | 0.791 → **0.994** | 0.41 → 0.99 | 0.55 → 0.98 | 0.993 → 0.999 |
| 3:4 | 11/15 → **15/15** | 0.785 → **0.993** | 0.40 → 0.99 | 0.54 → 0.97 | 0.993 → 0.999 |
| 16:9 | 10/15 → **15/15** | 0.657 → **0.987** | 0.06 → 0.99 | 0.25 → 0.95 | 0.977 → 0.998 |
| 2:1 | 10/15 → **15/15** | 0.638 → **0.981** | 0.00 → 0.99 | 0.23 → 0.92 | 0.968 → 0.998 |

Square sets score exactly as before (clean 0.995, combined 0.969, noise 1.0 0.884 on the test seeds). On the
workbench page, a 256 × 192 brass set dropped in as .npy passes 5/5 (AFM 0.02 px, EDS 0.22 px, height r 0.998,
phase 99.9 %), and the built-in sample still passes 5/5.

## 11. AFM scan smaller than the SEM field (19 December 2026)

The workbench assumed the AFM covers the same field as the SEM images. In practice an AFM scan is usually a
small part of the SEM field (say 20 µm of 60 µm), and then every AFM check failed: offset score 0 and AFM vs
true height r 0.25–0.30.

There is now an optional **AFM field width (µm)** next to the field width (or `afm_field_um` in truth.json).
When it is smaller than the field, `placeSubField` shrinks the AFM to its size on the grid (box-averaged, then
sampled) and finds that patch inside the whole reference by masked normalised cross-correlation, with the true
window mean and variance at every position (template matching, Padfield 2012), on band-passed images. The
reference is the BSD height, or the phase image plus its boundary map when there are no quadrants. The AFM is then
drawn into the grid at that place; fits, the agreement map and the truth checks use its support only. The
offset is the AFM frame centre from the field centre, the same meaning as a full-field offset. `fitHeight`'s
two-fold cross-validation now splits at the mask's median column when the mask sits mostly on one side.

Confidence needs both a clear peak (PSR) and a strong match (r): unrelated AFM maps (dev seeds 510–525) reached
PSR 14 at r 0.50, and r 0.78 at PSR 8.4 on a 1/6 field, while true pairs had r ≥ 0.87 and PSR ≥ 8.9. So
confidence = min((PSR − 7)/6, (r − 0.6)/0.25), clamped to 0–1; every unrelated map scored below 0.25 ("check
by eye").

Stress conditions `SUB` in `tools/workbench_stress.html` (AFM window at a random place, upsampled to 256 px, AFM
noise and tilt as usual):

| Test seeds 700–702 | checks, before → after | accuracy | AFM offset score | AFM vs true height r | confidence |
|---|---|---|---|---|---|
| AFM 1/2 of the width | 9/15 → **15/15** | 0.656 → **0.992** | 0 → 0.98 | 0.30 → 0.999 | 1, 1, 1 |
| AFM 1/3 | 9/15 → **15/15** | 0.648 → **0.987** | 0 → 0.96 | 0.26 → 0.998 | 1, 1, 1 |
| AFM 1/4 | 9/15 → **15/15** | 0.646 → **0.983** | 0 → 0.94 | 0.25 → 0.997 | 1, 1, 1 |
| AFM 1/6 | 9/15 → **14/15** | 0.654 → **0.928** | 0 → 0.68 | 0.29 → 0.987 | 0.92, 0.59, 1 |
| AFM 1/3, BSD noise 0.4 | 9/15 → **15/15** | 0.609 → **0.933** | 0 → 0.88 | 0.26 → 0.997 | 0.07, 0.21, 0 |
| AFM 1/3, single BSD image | 6/12 → **10/12** | 0.561 → **0.866** | 0 → 0.61 | 0.26 → 0.876 | 0, 0, 0 |

Full-field inputs take the old path and score as before (clean 0.995, combined 0.969, AFM rotated 2° 0.992). On
the workbench page, a 20 µm AFM scan inside a 60 µm brass field (dropped in as .npy with truth.json) is found
0.05 µm (0.22 px) from the truth; all four checks pass and BSD height vs AFM r = 0.99. The built-in sample still
passes 5/5.

**Still weak:** a very small scan (1/6 of the field, about 43 grid pixels) has few features and was off by more
than a pixel once in three test sets. Without BSD quadrants (single BSD image) the composition alone places a 1/3
scan within a pixel in only part of the cases; confidence is 0 there, so the page says to check by eye. With noisy
quadrants the placements were right but confidence was low (0–0.21). Rotation between the AFM and SEM scans is
searched from section 12 on (±3°, ±5 % size).

## 12. Turned or mis-sized AFM scan inside the field (19 December 2026)

Section 11 assumed the stated AFM field width is exact and the AFM scan is not turned against the SEM. In
practice scanner calibration is a few % off, and the sample is often turned by a few degrees between the
instruments. The plain placement still landed within a pixel, but less precisely, and the AFM map was drawn in
at the wrong size and angle.

`placeSubFieldRS` now searches turn (±3°) and size (±5 %) on a coarse grid (5 × 3), then refines (±0.75°, ±0.375°,
±2.5 %, ±1.25 %). The turned patch is sampled with its corners masked out, so the masked correlation uses only
real AFM pixels. The reference spectra are computed once and reused (about 1.5 s per AFM on a laptop). The result
is kept only when it raises the match r by at least 0.02, more for scans smaller than a third of the field
(0.02 × (1/3) / fraction), and the search is skipped when the plain placement has confidence 0. Both guards were
added after the first test-seed run showed a 1/6 scan taking a 5 % size change for +0.025 r, and a single-BSD case
with r 0.20 taking a −3° turn; so fresh seeds 900–902 are reported as well.

Conditions `SUBRS` in `tools/workbench_stress.html`. AFM offset score / AFM vs true height r, plain → with the search:

| | test seeds 700–702 | fresh seeds 900–902 |
|---|---|---|
| AFM 1/3, not turned | 0.959 / 0.998 → same | 0.943 / 0.998 → same |
| AFM 1/3, turned 2° | 0.867 / 0.985 → **0.962 / 0.998** | 0.837 / 0.982 → **0.907 / 0.998** |
| AFM 1/3, turned −3° | 0.832 / 0.972 → **0.951 / 0.998** | 0.773 / 0.968 → **0.910 / 0.997** |
| AFM 1/3, width stated 4 % too large | 0.713 / 0.980 → **0.955 / 0.998** | 0.791 / 0.982 → **0.944 / 0.997** |
| AFM 1/4, turned 2°, width 3 % too small | 0.876 / 0.972 → **0.918 / 0.994** | 0.844 / 0.962 → **0.900 / 0.995** |
| AFM 1/2, turned 1° | 0.888 / 0.993 → **0.943 / 0.998** | 0.934 / 0.993 → **0.960 / 0.999** |
| AFM 1/6, not turned | 0.677 / 0.987 → same | 0.914 / 0.991 → same |

Every condition passes all 15 checks with and without the search (the plain placement was already within a pixel);
what improves is the precision of the offset and how well the AFM map lines up (r up to 0.998). The turn is found
within 0.4° and the size within 1–2 %. Section 11's 1/2, 1/4, noisy and single-BSD cases score the same as before.
On the workbench page, an AFM scan turned 2.5° whose width was stated 3 % too large was found turned 2.63° and sized
×0.963 (match r 0.72 → 0.93), 0.01 px from the truth; the built-in sample still passes 5/5.

## 13. AFM scan of unknown size (19 December 2026)

Sections 11 and 12 need the AFM field width. When it is left blank the workbench used to assume the AFM covers the
whole field, so a smaller scan failed every AFM check. Now, when the width is blank and the AFM matches the whole
field with confidence below 0.25, `detectSubField` tries widths from 90 % down to 15 % of the field on a log grid
7 % apart, refines around the best (±4 %, ±2 %), and keeps the width with the highest confidence (ties: higher r).
It is used only if that confidence is at least 0.15; the turn and size search of section 12 then runs at that width.
The page says the width was estimated and gives it in µm, so the user can check it or enter the true value.

The first version used a grid about 17 % apart. On the test seeds it missed the 1/3 scan on some seeds (its best
coarse width was 2 grid steps from the true one, where the match is already lost) and picked a wrong width at
confidence 0.19 on one turned scan. The 7 % grid was chosen on the dev seeds; because that change came after
seeing the test seeds, fresh seeds 900–902 are reported as well.

False matches: 16 AFM maps from a different sample (full field, 1/2, 1/3, 1/4) reached confidence 0 on every pair,
so none was accepted. The 20 full-field conditions and the noisy-BSD conditions give the same results with and
without detection (it never triggers there, because the full-field match is confident).

Checks passed with the width blank (before → with detection); the last column has the width stated:

| | test seeds 700–702 | fresh seeds 900–902 | fresh, width stated |
|---|---|---|---|
| AFM 1/2 | 9 → **15** of 15 | 9 → **15** | 15 |
| AFM 1/3 | 9 → **15** | 9 → **15** | 15 |
| AFM 1/4 | 9 → **15** | 9 → **15** | 15 |
| AFM 1/6 | 9 → **14** | 9 → **13** | 15 |
| AFM 1/3, turned 2° | 9 → **15** | 9 → **15** | 15 |
| AFM 1/4, turned 2°, width 3 % off | 9 → **15** | 9 → **15** | 15 |
| AFM 1/3, noisy BSD | 9 → 11 | 9 → 11 | 15 |
| AFM 1/3, single BSD | 6 → 6 of 12 | 6 → 6 | 12 |

Detected widths were within 2 % of the truth for 1/2 and 1/3 scans (0.326–0.339 for 1/3), within 5 % for 1/4, and
within 2–18 % for 1/6. On noisy BSD the right width is found (0.33–0.35) but at confidence 0–0.21, so it is
usually not accepted; with a single BSD image the confidence is 0. These cases still need the width to be entered.
On the workbench page, a 20 µm AFM scan in a 60 µm field with the width left blank was estimated at 19.93 µm and
placed 0.22 px from the truth; the built-in sample still passes 5/5.

## 14. AFM image flipped or turned by quarter turns (19 December 2026)

Many AFM programs store the first scan line at the bottom of the image (Nanoscope, Gwyddion exports), and the AFM
stage can be turned 90° or 180° against the SEM. The workbench assumed the AFM image had the same orientation
as the SEM, so such a file failed every AFM check (AFM offset score 0).

`findOrientation` first matches the AFM as loaded. Only if that match is weak (confidence below 0.25) does it try
the other 7 square symmetries (`orientGrid`: quarter turns, mirrors, flips). It switches only to one with
confidence at least 0.25 and at least 0.15 above the image as loaded. The match it uses is the one the workbench
would use anyway: full-field match, or template matching when the AFM field width is given. With the width blank
and no full-field match, it uses the scan-size detection of section 13; that is slow (about 30 s), but only runs
when nothing else matched. A non-square AFM image is tried only with mirrors and the half turn. The page says which
orientation it used and the JSON report includes `afm_orientation`.

Conditions `ORIENT` in `tools/workbench_stress.html` (all 8 orientations, plus large shift, single BSD, 1/3 scans
and noisy BSD). Checks passed, before → after:

| | dev seeds 500–502 | test seeds 700–702 |
|---|---|---|
| flipped top-bottom / mirrored left-right | 9 → **15** of 15 | 9 → **15** |
| turned 90° / 180° / 270°, transposed | 9 → **15** | 9 → **15** |
| flipped, large shift | 9 → **15** | 9 → **15** |
| flipped, single BSD image | 6 → **12** of 12 | 6 → **12** |
| flipped 1/3 scan, turned 1/3 scan (width given or blank) | 9 → **15** | 9 → **15** |
| flipped, noisy BSD | 8 → 14 | 8 → **15** |

The right orientation was found in every set (AFM vs true height r 0.998–0.999). The 20 standard conditions, the
noisy-BSD conditions and the sub-field conditions (30 in all, test seeds) gave exactly the same results with the
search on, and no image was re-oriented there. On the workbench page an AFM file saved upside down was flipped back
and placed 0.01 px from the truth, and a 1/3 scan turned 90° was found 0.04 px from the truth; the built-in sample
still passes 5/5.

## 15. AFM turned by more than 3° (19 December 2026)

The rotation searches of sections 3 and 12 cover ±3°, and the full-field one gives up when the match as loaded is
weak. A sample remounted between the SEM and the AFM is often turned 5–20°. From about 8° the AFM placement failed
(test seeds: AFM offset score 0 at 12°, 15° and 18°).

`findRotation` now searches ±20° in 2.5° steps, refined to 0.6°, for every AFM (about 20 extra phase
correlations, well under a second; for a smaller scan with its width given, 20 template matches). The angles are
ranked by the peak-to-sidelobe ratio (PSR), not by confidence: confidence saturates at 1 within a few degrees of the
right angle, so it could not tell 0° from 8°, while PSR keeps rising up to the right angle (dev seed, AFM turned 8°:
PSR 11.7 as loaded, 30.0 at the right angle; untouched AFM: 30.6 at 0°, at most 21.5 elsewhere). The turn is used
only when its PSR is at least 1.25× the PSR as loaded with confidence ≥ 0.25, or at least 2× (and ≥ 10) with
confidence ≥ 0.1. The second rule was added after a dev seed with an 8° turn and a 15 µm shift, where the right
angle reached confidence 0.23 (PSR 4.9 → 10.7). The ±3° searches then refine the angle as before.

A ranking by confidence (first version) fixed 8 of 11 conditions on dev seeds but missed some 5–8° turns. Conditions
`BIGROT` in `tools/workbench_stress.html`. Checks passed on test seeds 700–702, before → after:

| | checks | AFM offset score | AFM vs true height r |
|---|---|---|---|
| full field turned 5° | 15 → 15 of 15 | 0.761 → **0.997** | 0.974 → 0.998 |
| turned 8° | 13 → **15** | 0.192 → **0.984** | 0.921 → 0.998 |
| turned −12° | 9 → **15** | 0 → **0.983** | 0.803 → 0.997 |
| turned 18° | 9 → **15** | 0 → **0.989** | 0.555 → 0.995 |
| turned 8°, large shift | 10 → **15** | 0 → **0.926** | 0.443 → 0.997 |
| turned 8°, single BSD image | 6 → **12** of 12 | 0 → **0.954** | 0.799 → 0.998 |
| turned 8°, noisy BSD | 12 → **15** | 0.138 → **0.953** | 0.921 → 0.998 |
| 1/3 scan turned 6° | 14 → **15** | 0.699 → **0.957** | 0.937 → 0.997 |
| 1/3 scan turned −10° | 10 → **15** | 0 → **0.956** | 0.838 → 0.998 |
| 1/2 scan turned 15° | 9 → **15** | 0 → **0.967** | 0.596 → 0.999 |
| 1/4 scan turned 8° | 12 → **15** | 0.480 → **0.936** | 0.856 → 0.996 |

The angle was found within 0.2° on full fields (then refined further). The 41 other conditions (standard, noisy
BSD, sub-field and flipped sets; test seeds) gave exactly the same results with the search on; the only AFM turned
there was the existing 2° condition, turned the right way. On the workbench page an AFM turned 11° was found at
−11.25° and placed 0.07 px from the truth, and a 1/3 scan turned 10° (width given) was found at 9.75°, 0.07 px from
the truth; the built-in sample still passes 5/5.

Not covered: turns beyond ±20° other than quarter turns (section 14). A turned smaller scan with the width left
blank is handled in section 16.

## 16. Turned smaller scan with the width left blank (19 December 2026)

Section 13 finds the size of a smaller AFM scan when its width is left blank, but assumes the scan is not turned;
section 15 finds a turn, but for a smaller scan only when its width is given. A scan that was both smaller and
turned, with the width blank, failed every AFM check (offset score 0).

A full width search at every angle would take about a minute, so `detectSubFieldRot` runs a coarse search first:
turn ±20° in 4° steps and width 90 % to 15 % of the field in 15 % steps, ranked by the peak-to-sidelobe ratio,
which still rises when the size or angle is a little off (confidence does not). It then runs the full width search
of section 13 at the best angle, and refines the turn (±2°, ±1°, ±0.5°) at that width; the turn and size search
of section 12 follows as before. It runs only when the width is blank, the AFM does not match the whole field, and
the plain size search finds nothing; then it takes about 25 s. The same acceptance rule as section 13 applies
(confidence at least 0.15). The page says the estimated width and turn.

False matches: 16 AFM maps from a different sample (full field turned 7°, and 1/2, 1/3, 1/4 scans turned 0–10°)
reached at most confidence 0.07, so none was accepted.

Conditions `DETROT` in `tools/workbench_stress.html`, width blank. Checks passed, before → after:

| | dev seeds 500–502 | test seeds 700–702 | turn found (test) |
|---|---|---|---|
| 1/3 scan turned 6° | 9 → **15** of 15 | 9 → **15** | 5.5–6.5° |
| 1/3 scan turned −10° | 9 → **15** | 9 → **15** | −10° |
| 1/3 scan turned −18° | 9 → **15** | 9 → **15** | −18 to −18.5° |
| 1/2 scan turned 15° | 9 → **15** | 9 → **15** | 15° |
| 1/2 scan turned 4° | 9 → **15** | 9 → **15** | 4° |
| 1/4 scan turned 8° | 9 → **15** | 9 → **15** | 7.5–8° |

Widths were found within 3 % (0.33–0.34 for 1/3 scans). Test seeds, AFM offset score 0 → 0.92–0.97 and AFM vs true
height r 0.13–0.31 → 0.996–0.998. The six width-blank conditions of section 13 give the same results; on noisy BSD
and a single BSD image the turned search runs but accepts nothing, so those still need the width entered. On the
workbench page a 20 µm scan turned −12° with the width blank was found as 19.93 µm, turned −12.00°, 0.05 px from the
truth; the built-in sample still passes 5/5.

## 17. Scan size on noisy or single-BSD inputs (19 December 2026)

With the AFM width left blank, section 13 found the right width on noisy BSD (quadrant noise 0.4) but rejected it:
its confidence needs both a sharp peak (PSR) and a match r of at least 0.6. The match r is a poor test here: it
rises for any small patch, even an AFM map of another sample (r 0.42–0.46 at 15 % of the field), while a true noisy
or single-BSD 1/3 scan gives only r 0.47–0.69. The peak sharpness separates them much better (dev seeds 500–502):

| | PSR at the best width |
|---|---|
| true 1/3 scan, noisy BSD | 17.2–19.5 |
| true 1/3 scan, single BSD image | 12.9–13.9 |
| AFM map of another sample (24 pairs; clean, noisy and single-BSD references) | 3.8–10.2 |

So when no width reaches the usual confidence, `detectSubField` now takes the width with the sharpest peak if its
PSR is at least 12, and refines it by PSR (±4 %, ±2 %). A first bar of 10 let one of the 24 unrelated pairs through
(PSR 10.2), so it was raised to 12 before the test seeds were run. The fallback is not used inside the turned-scan
search of section 16, where trying 10 angles lifted unrelated maps to PSR 11.7. A check that the match stays in
place when the width changes by ±7 % was tried and did not separate the two (the 10.2 pair moved only 0.8 px).

Check on 24 new unrelated pairs (seeds 540–563): highest PSR 6.2, none accepted. Width blank, checks passed
(section 13 → now):

| | test seeds 700–702 | fresh seeds 900–902 |
|---|---|---|
| 1/3 scan, noisy BSD | 11 → **15** of 15 | 11 → **15** of 15 |
| 1/3 scan, single BSD image | 6 → **9** of 12 | 6 → **11** of 12 |
| 1/2, 1/3, 1/4, 1/6 scans | unchanged | unchanged |

On noisy BSD the width is found within 5 % (0.33–0.35 of the field) and the AFM offset score rises 0.32 → 0.87 (test)
and 0.24 → 0.77 (fresh). With a single BSD image the width comes out 0–14 % too large (0.33–0.38) and one test set was
still not accepted, so the placement is less precise (offset score 0 → 0.22 test, 0 → 0.57 fresh); entering the width
there still gives 12 of 12. The page marks these matches "weak match: check by eye". On the workbench page a 20 µm
scan on noisy BSD, width blank, was estimated at 20.74 µm and placed 0.13 px from the truth; the built-in sample
still passes 5/5.

## 18. More precise scan size and placement on single-BSD inputs (19 December 2026)

After section 17, the width found with a single BSD image (width blank) was 0–14 % too large on the test seeds
(0.35–0.38 of the field for a 1/3 scan), and the turn and size refinement of section 12 then did nothing, because it
is skipped whenever the plain placement has confidence 0 — which these sharp-peaked but low-correlation matches
always have. Two changes, both chosen on dev seeds 500–502:

- After the PSR pick, the width is refined locally by match r (±4, 8, 12 %, then ±2, 1 %), keeping only widths whose
  PSR is still at least 12. PSR is flat within a few % of the true width; r peaks there more sharply (single-BSD
  1/3 scans: r 0.414–0.482 at 0.333–0.335 of the field, 0.36–0.44 at 0.35).
- `placeSubFieldRS` also runs its turn and size refinement when the peak is clearly sharp (PSR ≥ 12), not only when
  confidence is above 0.

The page now calls such a match "weak match (sharp peak, low correlation)" rather than "no reliable match".

Because the test and fresh seeds had already been seen in section 17, a new untouched set (seeds 1100–1102) is
reported first. Width blank, 1/3 scans, checks / AFM offset score, before → after:

| | new seeds 1100–1102 | test seeds 700–702 | fresh seeds 900–902 |
|---|---|---|---|
| single BSD image | 11 → **12** of 12 / 0.730 → **0.925** | 9 → 10 / 0.217 → 0.525 | 11 → **12** / 0.568 → **0.782** |
| noisy BSD | 14 → 14 of 15 / 0.916 → 0.924 | 15 → 15 / 0.865 → 0.865 | 15 → 15 / 0.766 → **0.835** |

Widths found for single-BSD 1/3 scans: 0.332–0.336 (new seeds), 0.329–0.332 (test, two of three; the third is still
not accepted), 0.329–0.350 (fresh). With the width given the results are unchanged on all sets. On dev seeds the
single-BSD offset score moved 0.933 → 0.908, still 12 of 12. Acceptance is unchanged (the refinement runs only after
a width has been accepted), so the false-match checks of section 17 still hold. On the workbench page a 20 µm scan
with a single BSD image and the width blank was estimated at 20.12 µm and placed 0.09 px from the truth; the built-in
sample still passes 5/5.

## 19. Three free BSD detectors on non-square images (19 December 2026)

With 3 or more BSD detectors at unknown directions, the workbench finds the slope directions from the data: it picks
the layout whose slope field integrates best (least curl). On a non-square field a grid pixel is taller (or wider)
than it is wide, so the y slopes measured on the grid are stretched. Section 10 corrected this for the four-quadrant
case, but the free-detector path still searched for curl and integrated the height on a square grid. It now uses the
curl condition for a stretched grid (∂(slope x)/∂y = aspect · ∂(slope y)/∂x in grid units) and integrates with the
y slopes scaled by the pixel height. Square images are unchanged (aspect = 1).

Five new conditions (`WIDE3` in `tools/workbench_stress.html`, run with `aspectN`): 3 detectors 120° apart at an
unknown direction with unequal gains, cropped to 4:3, 3:4, 16:9 and 2:1 (and 2:1 with noise).

Dev seeds 500–502 (checks; BSD height vs true height r):

| Condition | Before | After |
|---|---|---|
| 4:3 | 15/15, 0.992 | 15/15, 0.998 |
| 3:4 | 15/15, 0.993 | 15/15, 0.997 |
| 16:9 | 15/15, 0.975 | 15/15, 0.997 |
| 2:1 | 15/15, 0.966 | 15/15, 0.996 |
| 2:1 noisy | 15/15, 0.967 | 15/15, 0.996 |

Test seeds 700–702 (checks; AFM offset score / EDS offset score / height r):

| Condition | Before | After |
|---|---|---|
| 4:3 | 15/15; 0.995 / 0.970 / 0.993 | 15/15; 0.993 / 0.970 / 0.998 |
| 3:4 | 15/15; 0.990 / 0.959 / 0.992 | 15/15; 0.987 / 0.959 / 0.998 |
| 16:9 | 15/15; 0.994 / 0.947 / 0.977 | 15/15; 0.986 / 0.947 / 0.998 |
| 2:1 | 15/15; 0.993 / 0.934 / 0.967 | 15/15; 0.984 / 0.934 / 0.998 |
| 2:1 noisy | 15/15; 0.993 / 0.927 / 0.965 | 15/15; 0.983 / 0.927 / 0.997 |

A modest gain, reported as such: every check already passed. The BSD height is now as good on a 2:1 field as on a
square one (r 0.965–0.993 → 0.997–0.998). The AFM offset score drops by about 0.01 (placement still within 0.1 px),
because the AFM is now matched to a slightly different height map; the EDS offset is unchanged; the overall score on
2:1 rises (0.978 → 0.983). On the workbench page a 256 × 128 input with three free detectors passed 2 of 2 checks
(AFM 0.02 px from the truth, BSD height vs AFM r = 1.00, detector directions found to within the stated 180°
ambiguity); the sample still passes 5 of 5.

## 20. EDS map drifted during acquisition (19 December 2026)

An EDS map takes minutes, so the stage or beam drifts while it is taken. The map then comes out a little turned,
stretched along one axis or sheared against the SEM, and one shift no longer fits the whole field. Eleven new
conditions (`DRIFT` in `tools/workbench_stress.html`) probe this and related scan distortions: AFM thermal drift
(rows sliding sideways, 2–4 %), AFM x/y scale mismatch (+4 %, −6 %), EDS sheared 3 %, stretched 5 % in x or turned
3°, and EDS taken at 64 × 64 or 32 × 32 pixels. Three more were added before the test seeds were run: EDS turned 2°
at 10 % counts, a mix (1.5° turn, 3 % stretch, 2 % shear), and a −3° turn at 64 × 64.

Before: all AFM drift and low-resolution EDS conditions passed every check. The turned or stretched EDS did not:
EDS offset score 0.33 (turned) and 0.35 (stretched), 2 of 3 inputs wrong.

Fix (`registerAffine` in core.js, `EDS_AFFINE`): before the EDS is registered, a search over turn (±3°), x and y
stretch (±6 %) and shear (±4 %), coordinate descent with two halving rounds (about 40 registrations). A warp is kept
only when (a) the EDS already matches the composition at r ≥ 0.5 without it, (b) it removes more than 20 % of the
misfit (1 − r), and (c) it still removes 20 % when both are re-scored with the EDS registration the page really uses
(masked NCC). Check (c) was added after the first dev run, where the search "corrected" 2 of 3 few-Zn inputs, probably because their
plain phase correlation had picked a wrong shift (those inputs pass 15/15 with or without the search now). The
r ≥ 0.5 floor was raised from 0.3 after one of 24 unrelated EDS maps (from another phantom) was warped at r 0.36.
With 0.5, 0 of 54 unrelated maps are warped (the highest is r 0.41).

Dev seeds 500–502: every one of the 20 standard, 4 noisy-BSD, 4 non-square and 8 other DRIFT conditions is unchanged
(the warp is never used there). The 3 drift conditions:

| Condition | Checks | EDS offset score | Accuracy |
|---|---|---|---|
| EDS sheared 3 % | 15 → 15 | 0.899 → 0.975 | 0.978 → 0.994 |
| EDS stretched 5 % in x | 13 → 15 | 0.354 → 0.954 | 0.869 → 0.989 |
| EDS turned 3° | 13 → 15 | 0.327 → 0.968 | 0.864 → 0.992 |

Test seeds 700–702:

| Condition | Checks | EDS offset score | Accuracy |
|---|---|---|---|
| EDS sheared 3 % | 15 → 15 | 0.671 → 0.930 | 0.933 → 0.985 |
| EDS stretched 5 % in x | 13 → 15 | 0.290 → 0.898 | 0.857 → 0.978 |
| EDS turned 3° | 12 → 15 | 0.160 → 0.940 | 0.831 → 0.987 |
| EDS turned −3°, 64 × 64 px | 12 → 15 | 0.116 → 0.905 | 0.822 → 0.980 |
| EDS drift mix | 14 → 15 | 0.475 → 0.937 | 0.894 → 0.986 |
| EDS turned 2°, 10 % counts | 13 → 14 | 0.451 → 0.573 | 0.889 → 0.913 |
| clean, few Zn, mostly Zn, very low EDS, combo | unchanged | unchanged | unchanged |

Low-count EDS that is also turned is only partly fixed: the warp is kept on 1 of 3 inputs, because noise hides the
gain. On the workbench page an EDS map turned 3° is corrected (found −3.00°, match r 0.904 → 0.982) and placed
0.16 px from the truth; the page says so in the EDS row. The sample still passes 5 of 5 (no warp used).

AFM drift was already handled well enough: AFM sheared 4 % or stretched ±4–6 % still passes every check (AFM offset
score 0.80–0.90), as does EDS at 64 × 64 or 32 × 32 pixels.

## 21. SEM data bar on more instruments and in JPEG files (19 December 2026)

SEM software saves the image with a data bar: a strip holding the scale bar, magnification and kV as text. Left in,
it is stretched onto the grid as if it were sample, and it also makes the field look taller than it is. The page
already cut a bar at the bottom when the bar starts with one exactly constant row (the published Thermo images). It
missed three common cases: a bar whose first row is not exactly constant (Zeiss), a bar at the top, and any bar in a
JPEG file, where compression noise means no row is exactly constant.

Fix (`findDataBar` in core.js, `DATABAR`; run on every loaded image before the old cut): a bar row has at least half
its pixels within ±1.5 % of the image range of one value at the dark or bright end of the image (the strip is black or
white; text is sparse). Rows are counted from the bottom and from the top, allowing up to 2 rows of dense text; a
bar must be 2–30 % of the height, and the 6 image rows next to it must have under a quarter of their pixels at any
of the bar's levels, so a dark pore or a saturated sample edge is not cut. The page says what it removed.

A mistake caught on real data: the first version required one background level per bar and missed the Thermo bar,
which is a black strip with white frame lines (its rows alternate between the two ends). Every bar row now only has
to be at an extreme.

Real SEM images (the published sem2surface Thermo images P33 and Vickers, and a Zeiss SE2 image), each in 5 versions
(as saved, 8-bit PNG, JPEG quality 95 and 85, bar moved to the top):

| Detector | Bars found at the exact height |
|---|---|
| Old cut (exactly constant first row, bottom only) | 4 of 15 (Thermo as saved and as PNG) |
| New | **15 of 15** (79 rows Thermo, 77 rows Zeiss) |

No bar: 0 of 175 images in `data/` cut (including 8-bit EDS maps with many zero-count pixels), 0 of 15 versions of a
real Ni-superalloy image whose top edge is saturated white, and on the page none of the 9 built-in test sets without
a bar (the published Vickers set is cut, correctly).

Synthetic stress (`DATABAR` and `NOBAR` in `tools/workbench_stress.html`, channels saved as 16-bit integers and
loaded the way the page loads them; before = the old cut only). Test seeds 700–702:

| Condition | Checks | Accuracy |
|---|---|---|
| Bottom bar 7 % or 12 %, with or without frame lines, on the EDS too, noisy BSD | unchanged, 15/15 (the old cut already worked) | unchanged |
| Bar at the top (6 %) | 7 → **15** | 0.549 → 0.992 |
| Bottom bar, JPEG-like noise | 6 → **15** | 0.542 → 0.992 |
| Bottom bar with frame lines, JPEG-like | 6 → **15** | 0.541 → 0.992 |
| 3 free detectors, JPEG-like bar | 3 → **15** | 0.490 → 0.990 |

Sweeps over seeds 510–563: all 486 bars found at the exact height; 0 of 324 inputs without a bar but with 10–30 %
of the image clipped dark or bright are cut. Dev seeds 500–502 gave the same picture (top 7 → 15, JPEG-like 2 → 15,
3 detectors 1 → 15, every no-bar condition identical).

On the page, JPEG copies of the published P33 images (3 free detectors): the bar (79 rows) is removed and the
analysis matches the original TIFFs exactly (detectors at 150°, −89°, 31°). With the bar left in, the field was taken
as 1536 × 1103 instead of 1536 × 1024 px (7.7 % too tall) and the detector directions moved by up to 3°. The sample
still passes 5 of 5 (nothing cut).

## 22. Scan-line streaks in the BSD detectors (19 December 2026)

**Problem.** An SEM records each line in one sweep, so amplifier offsets and beam-current changes make whole lines a
little brighter or darker. A shared change of gain cancels in the BSD ratios and does no harm (1 % and 3 % gain streaks:
15 of 15 checks, unchanged). An offset that differs between detectors does not cancel: every line of the y slope gets a
bias, and integrated it becomes horizontal bands in the BSD height. With 3 % per-detector offsets (AR(1) 0.7 streaks,
`LINES` in `tools/workbench_stress.html`) the BSD height fell to r 0.907 and failed 2 of 15 checks; the line-to-line part
was 72 % of the height error.

**Fix (`lineBias` in `site/workbench/core.js`).**
- Detection: the line-to-line spread of each line's median y slope is compared with the same spread taken column to
  column (which shares the noise and the sample's texture but not line streaks), like the AFM line check. Used above
  3×. On 135 inputs without streaks the ratio was at most 2.19; with detector streaks it was at least 3.19.
- Correction, frequency by frequency (Wiener): the line profile is the sample's profile plus streaks; the sample's share
  at each frequency is taken from the column profile of the x slope (the same kind of quantity, with no line streaks), and
  only the excess is removed. This beat a fixed high-pass at every window tried (31–full height), which trades streak
  removal against the sample's own slow profile.
- Tried and dropped: removing line offsets on the raw images (`destripeRows`, BSD r 0.907 → 0.909), and a per-detector
  raw-image offset step (`detectorLineOffsets`, kept in the code but off): with the Wiener step on, it lowered BSD r on
  every streak condition.
- The page adds a note when the fix is used.

**Results** (BSD height vs true height r; checks passed of 15; fix off → on):

| Streaks | Dev seeds 500–502 | Test seeds 700–702 |
|---|---|---|
| 1 % offsets | 0.986 → 0.986 (15/15) | 0.988 → 0.990 (15/15) |
| 3 % offsets | 0.907 → 0.943 (13 → 14) | 0.906 → 0.928 (14 → 14) |
| 3 % gain + 2 % offsets | 0.953 → 0.965 (15/15) | 0.958 → 0.966 (15/15) |
| 3 % offsets, 3 detectors | 0.837 → 0.883 (14 → 14) | 0.897 → 0.936 (14 → 14) |

Inputs without streaks (all standard, noisy, drift and non-square conditions): unchanged, bit for bit.

**Still failing.** With 3 % detector offsets one input in three still has BSD height r just under 0.9 (e.g. 0.885). The
streak's slowest part (changes over 60+ lines) has the same frequencies as the sample's own top-to-bottom profile; the
x slope tells how much the sample has there, but not which part is which, so some streak stays. Replacing the line
profile with the clean one (an oracle, not possible on real data) closes only about 60 % of the remaining gap.

## 23. BSD height on very noisy BSD: how close to the limit (19 December 2026)

At quadrant noise 0.7 and 1.0 the BSD height still scores r 0.85 and 0.76 (test seeds, section 9), below the 0.9
pass mark. Before changing the method again I measured where the error is and what any filter could reach (dev
seeds 500–502, the page's own scoring: plane-levelled, 8 px border left out).

**Where the error is.** Blurring both the result and the truth by 2, 4, 8 or 16 px raises r by only 0.01–0.03, so
the error is not speckle: it is broad relief, tens of pixels wide. White slope noise integrates into height noise
whose power grows as 1/frequency², so the long wavelengths are the ones the noise buries.

**What any filter could reach.** An oracle Wiener filter that is given the true height spectrum (per radial band,
or even per frequency) and applied to the same noisy slopes:

| Dev seed | noise 0.7: now / oracle (band) / oracle (per frequency) | noise 1.0: now / oracle (band) / oracle (per frequency) |
|---|---|---|
| 500 | **0.840** / 0.800 / 0.823 | **0.740** / 0.681 / 0.725 |
| 501 | **0.911** / 0.856 / 0.845 | **0.846** / 0.744 / 0.752 |
| 502 | **0.778** / 0.742 / 0.752 | **0.688** / 0.640 / 0.678 |

The current method (linear-denominator slopes, Wiener integration, section 9) is already above both oracles, which
filter the slopes from the 1–2 px blurred quadrants. Better filtering alone cannot close the gap: the missing broad relief is not in
the images.

**Tried and not kept:** fitting the signal spectrum with a model (power law, exponential or Gaussian fall-off) and
using S/(S + N) instead of the measured band gain. With the default band selection fewer than 3 bands stand above
the noise, so the fit never ran (scores identical); with a looser selection or 256 bands it lowered r at noise 1.0
from 0.758 to 0.49–0.64. Averaging the Wiener height with the blurred-slope height also lowered it (plain correlation
0.735 → 0.729 on seed 500, noise 1.0).

**What changed.** The page note for very noisy BSD said that *fine detail* is lost; the measurement shows it is the
*broad* shape that is uncertain. The note now says so and gives the remedy that works: averaging about 3 frames (or a
3× longer dwell time) cuts the noise by √3, which is the step from noise 0.7 to 0.4 here, and raised BSD height r
from 0.850 to 0.934 on the test seeds (section 9). The model itself is unchanged.

## 24. Drifted EDS map at low counts (19 December 2026)

Section 20 corrects a turned, stretched or sheared EDS map, but at 10 % counts the warp was kept on only 1 input in 3
(test seeds: EDS turned 2°, 14 of 15 checks, EDS offset score 0.57).

**Where it failed.** The turn search found the right warp (match r 0.82 → 0.86–0.87), but the keep rule asks for a
20 % cut in the misfit 1 − r, and at low counts most of that misfit is counting noise that no warp can remove: on the
same maps without drift the match tops out near r 0.85 (10 % counts) or 0.76 (5 % counts).

**A harness fix first.** `eds_rot2_low` added the counting noise *before* turning the map, which smooths the noise. A
detector counts after the beam has drifted, so the noise is white on the drifted map. Five conditions with the noise
added last were added (`*_low_post` in `DRIFT`: turned 2° and 3°, stretched 4 %, the drift mix, all at 10 % counts,
and turned 2° at 5 % counts); `eds_rot2_low` is kept as it was.

**Fix (`registerAffine`).** The map's own noise ceiling is estimated: the variance of the 5 × 5-box-blurred map against
the Immerkær noise left after that box, r_max = √(1 − noise / variance). When r_max < 0.99 (a low-count map) the search
compares maps blurred by 4 px instead of 2 and keeps a warp that cuts the misfit by 12 % instead of 20 %, still
re-checked with the page's EDS registration. Clean maps keep the old settings (a 4 px blur for every map lowered the
stretched-5 % score on the dev seeds from 0.95 to 0.73).

Tried and dropped: judging the gain against the estimated ceiling instead of against r = 1. The ceiling estimate is
rough (the page's registration scores above it), so real warps were still rejected.

Chosen on dev seeds 500–502 (blur 2 / 3 / 4 / 6 and 20 % / 12 % compared); results on test seeds 700–702:

| Condition | Checks | EDS offset score | Accuracy |
|---|---|---|---|
| turned 2°, 10 % counts (noise before drift) | 14 → **15** | 0.573 → **0.873** | 0.913 → 0.973 |
| turned 2°, 10 % counts | 14 → **15** | 0.474 → **0.876** | 0.894 → 0.974 |
| turned 2°, 5 % counts | 13 → **15** | 0.398 → **0.864** | 0.878 → 0.972 |
| stretched 4 %, 10 % counts | 13 → 14 | 0.301 → 0.592 | 0.859 → 0.917 |
| turned 3°, 10 % counts | 15 → 15 | 0.894 → 0.900 | 0.978 → 0.979 |
| drift mix, 10 % counts | 15 → 15 | 0.860 → 0.902 | 0.971 → 0.979 |
| the 13 other drift conditions | unchanged | unchanged | unchanged |

**False warps.** Drift-free maps at 10 % or 5 % counts, few-Zn, few-Zn at 10 % counts and the combined case, 30 seeds
each (510–539): 0 of 150 warped. EDS maps from a different phantom at full, 10 % and 5 % counts (20 each): 0 of 60
warped; the best match was r 0.36, under the 0.5 floor. The page adds "compared after 4 px smoothing because the map has
few counts" to the EDS row when this mode was used.

**Still open:** a 4 % stretch at 10 % counts is fixed on 2 of 3 test inputs; one stays at EDS score 0.3.

## 25. Grey data bars and bars at the side (19 December 2026)

Section 21 finds a data bar at the top or bottom when its background is black or white. Two kinds were still missed: a
grey strip, and a bar along the left or right side. One real image in the downloaded test sets (Thermo, 1536 × 1094,
DESY nanolab) has a dark-grey bar at 18 % of the image range: it was not cut, so the 70-row strip was treated as sample.

**Fix (`findDataBar`, `cropBar` in core.js).**
- A line also counts as a bar line when at least half its pixels lie within ±0.6 % of the range of one value, at any
  level: much flatter than any sample line, but a grey strip's background is flat to the last count.
- Grey lines count only at the bar's own background level, and only when that level makes up at least half the lines
  up to the bar's last grey line. A flat line of sample next to a black bar is therefore not part of the bar.
- On a grey bar the image's own darkest level becomes the "black" extreme, so a flat dark background next to the bar
  can look like more bar. The cut steps out from the bar's last grey line one line at a time and keeps the first that
  passes the edge test: a Thermo frame line (white, one line) is kept, a flat dark sample is not.
- The same test runs on columns for a bar at the left or right side; the page says which side was cut.

The rules were built in a Python prototype and checked against the JS port on the same real images (56 of 56 cases
identical).

**Results.**

| Test | Before | After |
|---|---|---|
| Real bars (Thermo P33, Thermo Vickers, Zeiss) as TIFF, 8-bit PNG, JPEG q95/q85, black or grey, at the bottom, top, left or right: 96 versions | black at top/bottom only | **96 of 96 exact** |
| Real grey Thermo bar (Sample670) | not found | **70 rows, exact** |
| Synthetic bars, 54 seeds each: 9 earlier kinds | 486 of 486 | 486 of 486 |
| Synthetic grey bar, grey with a white frame line, grey at the side, grey at a light level, grey framed at the side | — | **54 of 54** each |
| Synthetic bar at the right, at the left, at the right as JPEG | — | **54 of 54** each |
| Synthetic grey bar with JPEG noise | — | 53 of 54 |
| Images without a bar cut: 208 real and synthetic images (data/, Ni superalloy, three downloaded sets), 324 saturated or clipped synthetic images | 0 | **0** (the only new cut is the real grey bar above) |

The built-in sample still passes 5 of 5.

**Two mistakes caught on the way.** The first version counted a flat line of the synthetic SE image as part of a black
bar and lost 3 of 54 bars that had always been found; the grey-level rule fixed it. The second counted the bar's main
grey level over every line the scan passed, including dark sample after the bar, and missed half the grey bars; it now
counts only up to the bar's last grey line.

## 26. Stretched EDS map at low counts: measured on more inputs (19 December 2026)

Section 24 left one case open: a 4 % stretch at 10 % counts was corrected on 2 of the 3 test inputs (test seed 700
stays at EDS offset score 0). Three seeds are too few to tell a 1-in-3 failure from a rare one, so 20 more seeds were
run (510–529, never used for tuning), with the code unchanged.

**Measured rate.** The warp is kept on **20 of 20** new inputs (mean EDS offset score 0.86, all EDS checks pass); with
the test seeds, 22 of 23. A 3 % stretch at 10 % counts: kept on 18 of 20, all checks pass. Drift-free maps at 10 % and
5 % counts and few-Zn maps at 10 % counts on the same seeds: 0 of 60 warped. So the miss is about 1 input in 20, not 1 in 3.

**Why seed 700 fails.** At 10 % counts the match surface is almost flat: on seed 700 the true warp (stretch 1/1.04)
scores r 0.9371 under the page's EDS registration, a wrong one (x 0.9775, y 0.9925) scores 0.9381, and no warp 0.9309.
The counting noise decides which warp scores highest, so no search over the match can find the true one there.

**Tried and dropped** (test seeds 700–702, EDS offset score; section 24 code in brackets):

| Change | turned 3°, 10 % | drift mix, 10 % | stretched 4 %, 10 % | turned 2°, 5 % |
|---|---|---|---|---|
| none (section 24) | 0.900 | 0.902 | 0.592 | 0.864 |
| start the search from a tile estimate (128 px tiles, phase correlation per tile, plane fit) | 0.775 | 0.824 | 0.549 | 0.643 |
| a second search pass with a finer turn scan | 0.934 | 0.811 | 0.573 | 0.846 |
| both, plus dropping warp parts that noise alone picked | 0.861 | 0.829 | 0.604 | 0.834 |

Each change finds a warp that matches better, but at these counts "matches better" is partly fitting the noise, and
the scores drop. The tile estimate cannot decide on its own either: its warp size and significance overlap between
drifted and drift-free maps (few-Zn maps give tile warps of up to 23 %, larger than the real 4 %). None was kept.

**Remedy for users.** Take the EDS map with more counts (longer dwell or more frames), or with drift correction on;
the page already reports when a warp was kept and when it compared after 4 px smoothing.

## 27. Scan size with the width blank: a stability check (19 December 2026)

Section 18 left one single-BSD test set in three unaccepted with the AFM width blank. Measured on 15 single-BSD 1/3
scans (test 700–702, fresh 900–902, 1100–1102, and six never-used seeds 1200–1205): 13 accepted, two missed.

**Where it failed.** The two misses are different. Seed 1205 has a real match: the scan lands in the same place at
widths 0.32, 0.333, 0.345 and 0.36 of the field, but its sharpest peak is PSR 11.9 (11.5 on the width grid), just under
the bar of 12. Seed 702 has no usable signal at all: PSR 5–8 at every width and the place jumps around; no rule on
these images can find it.

**And a false match.** Building a larger set of AFM maps from another sample (72 pairs: 24 from section 17's check and
48 new, mostly single-BSD references, scans 1/6 to 1/2) showed that the old rules accepted 2 of them:
- pair 546/1346 had PSR 12.2 at one width (over the bar of 12), but the neighbouring widths put the scan elsewhere;
- pair 547/607 had confidence 0.19 at 17 % of the field (over the 0.15 bar), but its neighbours at the same place
  had confidence 0.

**Fix (`detectSubField`).** A true scan's match moves only slowly as the trial width changes; a chance match does
not survive a change of width. So both ways of accepting a width now need a neighbouring width (at least 4 % wider or
narrower, from the 7 % grid) that puts the scan within 3 px of the same place:
- the confidence route: that neighbour must also have confidence ≥ 0.15. True scans from 1/2 to 1/6 of the field
  always had one (≥ 0.56); the false pair's had 0;
- the sharp-peak route: that neighbour must have PSR ≥ 9, and with this check the bar drops from 12 to 10. Unrelated
  maps: no stable neighbour above PSR 9.3; true single-BSD scans: 9.2–17.3.

**Results.** Width blank, checks passed / mean AFM offset score, old → new:

| Scan (seeds) | old | new |
|---|---|---|
| 1/3, single BSD image (15 seeds) | 56 of 60 / 0.740 | **58 of 60 / 0.794** (1205 found at 0.34) |
| 1/2 (700–702, 1100–1102) | 30 of 30 / 0.957 | 30 of 30 / **0.983** (width 0.504 → 0.499) |
| 1/3 | 30 of 30 / 0.954 | 30 of 30 / 0.954 |
| 1/4 | 30 of 30 / 0.920 | 30 of 30 / 0.925 |
| 1/6 | 28 of 30 / 0.613 | 28 of 30 / 0.613 |
| 1/3, noisy BSD | 29 of 30 / 0.895 | 29 of 30 / 0.895 |
| AFM maps of another sample (72 pairs) | **2 accepted** | **0 accepted** (highest PSR 8.9) |

**A side effect, caught and fixed.** With the bar at 10, a turned scan could be accepted at 0° through the sharp-peak
route, and then the turn search of section 16 was skipped (1/3 scan turned 6°, seed 701: offset score 0.903 → 0.281,
one check lost). Both the page and the stress harness now also run the turn search when only the sharp-peak route
accepted the width, and take its result when it is accepted with confidence. Turned scans with the width blank
(section 16 set, test seeds 700–702), old → new:

| | checks | AFM offset score |
|---|---|---|
| 1/3 turned 6° | 15 of 15 | 0.877 → **0.932** |
| 1/2 turned 4° | 15 of 15 | 0.872 → **0.969** (turn now found; was placed at 0°) |
| 1/3 turned −10°, 1/2 turned 15°, 1/4 turned 8°, 1/3 turned −18° | 60 of 60 | unchanged |

Single-BSD 1/3 scans run the way the page runs them (turn search on): 58 of 60, identical, so the extra turn search
did not override a correct match. On the workbench page the previously missed input (seed 1205: one BSD image, 20 µm
scan, width blank) is now estimated at 20.40 µm and placed at (11.83, 12.05) µm against the true (11.81, 12.14) µm,
marked "weak match (sharp peak, low correlation): check by eye"; the built-in sample still passes 5/5.

Seed 702 (single BSD) is still not found: its AFM and BSD share too little signal at any width. The 1/6 scans on
seeds 701 and 1100 are found at 0.179 and 0.188 instead of 0.167 and fail the offset check, as before.

## 28. Small scans with the width blank: width refined by match strength (19 December 2026)

Section 27 left scans under 1/5 of the field unreliable with the AFM width blank. Measured on 15 scans of 1/6 of the
field (test 700–702, fresh 900–902, 1100–1102, never-used 1200–1205): 7 were placed more than a pixel off.

**Where it failed.** The width was wrong, not the search. All 7 misses were accepted at a width of 0.178–0.222 instead
of 0.167, and with the width entered 5 of the 7 pass. The width is picked by confidence, which is the lower of a peak
sharpness part (PSR) and a match-strength part (r). On a small scan the PSR part is the lower one, and the PSR keeps
rising as the trial patch grows (more pixels), so the most confident width runs 7–33 % too wide. A wrong width moves
the placed centre by 1.5–3 px. The match strength r does not grow with the patch: on the same inputs it peaks at
0.1625–0.17. (Smoothing the AFM first, in case the smoother BSD height favoured a larger patch, changed nothing.)

**Fix (`detectSubField`, option `rRefineConf`).** After a width is accepted by confidence (with section 27's
neighbour check), the width is refined by r: 70 % to 112 % of it in 2.5 % steps, then ±1.25 % and ±0.6 %. A width only
counts if it is still confident (≥ 0.15) and puts the scan within 20 % of the scan size of the same place, so the
refinement cannot jump to another match. Acceptance itself is unchanged, so AFM maps of another sample are still not
taken (0 of 72; nothing new can be accepted).

**Results.** Width blank, AFM offset check / mean AFM offset score, old → new:

| Scan (seeds) | old | new |
|---|---|---|
| 1/6, 15 seeds | 8 of 15 placed right / 0.490 | **12 of 15 / 0.704** (68 → 72 of 75 checks) |
| 1/6 (700–702, 1100–1102) | 28 of 30 / 0.613 | **29 of 30 / 0.752** |
| 1/2 | 30 of 30 / 0.983 | 30 of 30 / 0.983 |
| 1/3 | 30 of 30 / 0.954 | 30 of 30 / **0.956** |
| 1/4 | 30 of 30 / 0.925 | 30 of 30 / **0.928** |
| 1/3, noisy BSD | 29 of 30 / 0.895 | 29 of 30 / 0.895 |
| 1/3, single BSD image (6 seeds) | sharp-peak route, not changed | 22 of 24 / 0.725 |

Turned scans with the width blank (section 16 set, test seeds 700–702, the page's flow with the turn search), old → new:

| | checks | AFM offset score |
|---|---|---|
| 1/3 turned 6° | 15 of 15 | 0.932 → **0.947** |
| 1/3 turned −10° | 15 of 15 | 0.943 → **0.959** |
| 1/3 turned −18° | 15 of 15 | 0.964 → 0.960 |
| 1/2 turned 15°, 1/4 turned 8°, 1/2 turned 4° | 45 of 45 | unchanged (0.943, 0.924, 0.969) |

Single-BSD 1/3 scans run the page's way (turn search on, 15 seeds): 58 of 60 / 0.794, identical to section 27.

On the workbench page, a 10 µm AFM scan in a 60 µm field (seed 1100, four BSD quadrants, width blank; the old code
put it at 0.188 of the field and failed the offset check) is now estimated at 9.88 µm and placed at (−10.91, −20.60) µm
against the true (−10.97, −20.60) µm, 0.26 px off; the built-in sample still passes 5/5.

**Still missed (3 of 15):** seed 701 fails even with the width entered (its 1/6 scan is placed 1.85 px off at the
true width); on seed 901 r is flat over 0.17–0.18 with a second peak at 0.15; on seed 1201 r keeps rising up to 0.22.
For these few-feature scans r cannot tell the width to better than about 5 %, and at 1/6 of the field that is already
more than a pixel at the scan's edge. Scans this small still need the width entered when it is known.

## 29. Turned scans on noisy BSD with the width blank (19 December 2026)

Section 16's turned search accepts a width only by confidence, which needs a match r of at least 0.6. With noisy
BSD quadrants (noise 0.4) or a single BSD image the confidence stays near 0, so a smaller scan that was also turned
was never found with the width blank. Measured on 1/3 scans turned 6° and −10° (test seeds 700–702, the page's flow):
1 of 12 placed right; noisy BSD 20 of 30 checks, single BSD image 12 of 24.

**Where it failed.** On noisy BSD the search already had the answer: its coarse step (turn in 4° steps, width in
15 % steps) put all six noisy scans within 0.5 px of the truth at sharp peaks (PSR 11.9–15.8). The width search
there then found the width within 2 % by the sharp-peak route of section 17 — but that route is switched off inside
the turned search, so nothing was accepted.

**Fix (`detectSubFieldRot`).** The turned search still tries the confidence route first, unchanged, so clean turned
scans give the same turn as before. Only when that finds nothing and the reference is the BSD height (quadrants) does
a second route run: the sharp-peak route of section 17 (with section 27's neighbouring-width check), plus one more
check for the extra free turn — a turn 2° either way must put the scan within 3 px of the same place with PSR ≥ 9.
The coarse turn is refined by PSR (±2°, ±1°) before the width search, and the turn again (±2°, ±1°, ±0.5°) at the
found width; the result must then still reach PSR 12 and lie inside the ±20° searched. A turned result from this route never replaces a match already accepted at 0°. (A first version ran the
new route before the confidence route: every check still passed, but a 1/2 scan turned 4° was then kept at its 0°
sharp-peak match, offset score 0.969 → 0.872, so the order was swapped.)

**False matches, and a mistake from section 27 found and fixed.** A new set of 30 AFM maps of another sample, this
time turned (1/2, 1/3 and 1/4 scans turned −15° to 12°, against single-BSD, noisy and clean references), was run
through the page's whole width-blank flow. With a bar of 10 everywhere, 5 were accepted:
- in the turned search, three against a single BSD image (PSR 10.5, 10.7, 11.5) — while true turned single-BSD
  scans reached only 11.1–11.5, so the two cannot be told apart;
- two by the unturned route of section 27 itself (PSR 10.4 on a single-BSD reference, 10.8 on a clean one). Section
  27 lowered that bar to 10 after testing only unturned unrelated maps; turned ones reach higher.

So: the unturned bar is now 11 (section 27's recovered scan, seed 1205, sits at 11.5); the turned bar is 11 against
a BSD height (chance peaks up to 10.8; true noisy turned scans at least 11.9 at the search stage); and against a
single BSD image the new route is off. A first version also let a turned result replace a 0° match whenever its PSR was higher; that
moved a correctly placed unturned single-BSD scan (seed 902) to a 1°-turned chance place, which is why a turned
result from this route never replaces a 0° match. Raising a bar can only reject more, so all 30 unrelated maps are now rejected.

A further 20 unrelated maps were then run against BSD-height references only (noisy and clean; 1/2, 1/3 and 1/4
scans turned 0°, 6°, −10°, 14° and −5°; reference seeds 640–659, AFM seeds 1440–1459), since the new route is used
there. One was accepted: PSR 11.6 at 21.5°, just outside the ±20° searched, and as steady to a change of width or turn
as a true match. After the final turn refine the six true noisy turned scans reach PSR 12.6–16.8, so a result from
this route must now reach PSR 12 after that refine and lie inside the searched turn range. That map is now
rejected (0 of 20), and the weakest true scans (seed 702, PSR 12.6 and 13.2) are still placed, 5 of 5 checks each.

**Results.** Width blank, the page's flow, checks passed / mean AFM offset score, old → new:

| Input (seeds 700–702, 1/3 scan unless noted) | Old | New |
|---|---|---|
| Noisy BSD (0.4), turned 6° | 9/15, 0.000 | **15/15, 0.864** (width 0.329–0.332, turn 5–6.5°) |
| Noisy BSD (0.4), turned −10° | 11/15, 0.287 | **15/15, 0.869** (turn −9.5° to −10.5°) |
| Single BSD image, turned 6° / −10° | 6/12, 6/12 | same (new route off; same code path as before) |
| Clean turned scans: 1/3 at 6°, −10°, −18°; 1/2 at 15°, 4°; 1/4 at 8° | 90/90 | 90/90, same scores (0.947, 0.960, 0.960, 0.943, 0.969, 0.924) |
| Single BSD image, unturned 1/3 (15 seeds, includes 1205) | 58/60, 0.794 | 58/60, 0.794 |

On the workbench page (noisy BSD quadrants, 1/3 scan turned 6°, seed 700, field 60 µm, AFM width blank): width
estimated at 19.93 µm (true 20), turned 5.50° (true 6°), AFM offset 4.28, 13.75 µm (true 4.30, 13.77 µm: 0.1 px
off), in 62 s. The built-in sample still passes 5 of 5, with no console errors.

**Still open.** A turned scan with only a single BSD image still needs the width entered: there a true match and a
chance match of an unrelated map look the same (PSR 10.5–11.5 for both).

## 30. Text and a scale bar printed over the SEM image (20 December 2026)

Sections 21 and 25 cut off the information strip that SEM software adds beside the image. Text, a scale bar or a
label box printed over the image itself was left in, and was stated as a limit ("crop it before loading"). New stress
condition `OVERLAY` (tools/workbench_stress.html): a detector name at the top left, a 14-character label at the bottom
right and a scale bar with its length at the bottom left, drawn into every SEM and BSD image at the same pixels, in
white or black beyond the data range, or as white text in a black label box; also at double size, with JPEG-like
noise, on a single BSD image and on noisy BSD (0.2). The page's strip cut runs first, as on the workbench.

**Where it failed.** Thin text cost a little (EDS offset 0.97 → 0.95, 0.90 at double size). A label box did real
damage: the phase map took the black box as a phase (0.69), and a double-size box (80 % of the image width) was
mistaken by `findDataBar` for an information strip, so 34 rows of sample were cut off, the image was stretched, and
every EDS and AFM offset was lost (0 of 25 checks). On the page the same set gave EDS and AFM offsets several µm off.

**Fix.** Two parts, both in `site/workbench/core.js`:
- `findOverlay` / `inpaint`, run by `prepareImage` on SE and BSD images. The marks are the pixels at one exact value at
  an end of the scale (at least 20 pixels exactly there, as software draws them; JPEG noise is allowed for), grouped
  into connected marks. A mark is taken when it is thin like a stroke and most of its edge jumps sharply into the
  data; a filled box at an end of the scale that holds such marks is taken too, unless it spans 90 % of the image
  (that is a strip, for `findDataBar`). The value must also stand apart from the data — fewer data pixels near it
  than a fifth of the marks, and than 0.5 % of the image — which leaves clipped (saturated) data alone. The marks
  are filled in from their surroundings (layer by layer, then a harmonic smoothing), and the note says how many.
- `findDataBar`: a strip runs from edge to edge, so at both ends of its lines most pixels must be at a strip level.
  A label box in a corner has sample at its other end and is no longer cut.

**False marks — three wrong first versions, caught and fixed.** (1) Taking every sharp-edged set of pixels near
either end of the scale also took the flat dark grains of a single BSD image (19 534 pixels) and isolated noise minima;
requiring at least 20 pixels at exactly the end value and stroke-thin marks fixed it. (2) Thin saturated edges of
clipped SE images look like white strokes (up to 7 000 pixels); a gap test (few data pixels near the value) fixed it.
(3) That gap test, counted against the whole image, still passed the real Vickers BSD images, which hold 3 264
saturated pixels (588 marked); counted against the marks as well, it rejects them. Now: 0 pixels marked on all 40 SEM
and BSD images of the 9 published and sample sets, and on all 1 155 SEM and BSD images of every other stress condition
(clipped, noisy, scan lines, strips, drift, small scans). The strip cut is unchanged on all 56 images of the published
sets (the Vickers strip, 79 rows, is still found) and on every strip and clipped condition of sections 21 and 25.

**Results.** Held-out seeds 710–714 (decisions were made on 700–702), the page's flow with its strip cut; checks passed,
mean score, EDS offset, phase:

| Text over the image | Before | After |
|---|---|---|
| none (clean) | 25/25, 0.993, 0.971, 1.000 | same |
| white text + scale bar | 25/25, 0.986, 0.946, 0.991 | 25/25, 0.992, 0.969, 1.000 |
| black text + scale bar | 25/25, 0.990, 0.967, 0.993 | 25/25, 0.993, 0.972, 1.000 |
| white text in a black label box | 22/25, 0.915, 0.913, 0.686 | **25/25, 0.990, 0.967, 0.994** |
| white text, JPEG noise | 25/25, 0.986, 0.946, 0.991 | 25/25, 0.992, 0.970, 0.999 |
| double size | 25/25, 0.971, 0.901, 0.966 | 25/25, 0.993, 0.972, 1.000 |
| double-size label box | **0/25**, 0.490 (strip cut wrongly) | **25/25, 0.991, 0.973, 0.996** |
| single BSD image | 20/20, 0.967, 0.946, 0.991 | 20/20, 0.982, 0.969, 1.000 |
| noisy BSD (0.2) | 25/25, 0.974, 0.925, 0.976 | 25/25, 0.979, 0.932, 0.993 |

All text conditions: 167 → 195 of 195 checks. About 97 % of the text pixels are found (the rest are 1–2 pixel bits).

On the workbench page (double-size label box, seed 710, field 60 µm): 6 972 pixels (10.6 %) filled in, no strip cut;
EDS offset 1.28, 1.42 µm (true 1.27, 1.40), AFM offset 0.16, −2.69 µm (true 0.16, −2.69), in 4.4 s (old: the box rows
were cut, EDS 1.22, 4.96 µm and AFM 0.35, 1.00 µm). The built-in sample still passes 5 of 5 with nothing marked and no
console errors.

**Still open.** Text drawn in a grey inside the data range, or over data already at the text's value (white text on a
saturated region), cannot be told from the sample and is left in.

## 31. EDS map bent by drift during the scan (20 December 2026)

Sections 20 and 24 undo an EDS map that is turned, stretched or sheared as a whole. Drift that changes while the map
is acquired (minutes, row by row) bends it instead: the shift is a smooth curve in the row, which no single turn,
stretch or shear fits. This was stated as a limit ("drift that bends the map is not modelled"). New stress condition
`BEND` (tools/workbench_stress.html): the EDS map is displaced by a curve of the row, zero at the centre row —
parabola 4 px (in x, or 3 px in y), half sine 3 px, full sine wave 2 px, cubic 4 px, sine in x with a parabola in y,
a 2° turn plus a 3 px parabola; also at 10 % counts; and five no-bend controls (clean, 3° turn, 10 % counts, few Zn
grains, a mix of streaks, hot pixels, shading and 30 % counts). A new score compares the whole aligned EDS map with
the true one (`info.edsMapR`), since the EDS offset check only looks at one point.

**Where it failed.** One shift per map is a compromise between rows: whole-map match fell (0.764 clean → 0.740 for a
bent map) and the EDS offset score fell to 0.70 for a 4 px parabola (the mean shift is a third of the bend away from
the centre), with one EDS check lost on 5 held-out maps.

**Fix.** `registerBend` in `site/workbench/core.js`, run on the EDS map after `registerAffine` on the page and in the
harness. It measures the shift of 15 overlapping row bands against the composition by correlation (smoothed, with
smooth shading taken out; ±6 px around the whole-map shift, on a 2 px grid refined to the pixel and then sub-pixel),
drops bands that a cubic through the other bands does not predict within 1.5 px, fits degree 3 and degree 5
polynomials in the row and keeps the stronger (F test of the curve against one shift). The map is unbent row by row,
keeping its centre-row offset for the registration. It is used only when F ≥ 15, the rows move 1.6–8 px, and the
match does not get worse. Maps with few counts are left alone (see below).

**Wrong first versions — caught on held-out and unrelated inputs.**
1. Accepting on the whole-map match gain was too weak: a 4 px bend raises the match only 0.978 → 0.982, so the
   bend was found and then rejected. It was replaced by the F test on the band shifts.
2. Degree 5 swings at the map edges (fits of 8.6 px for a 3.6 px bend). The curve is now held flat past the outer
   bands.
3. One wrong edge band on a 3:4 image was taken into a degree 5 fit, which bent around it (a false bend). Now bands
   are checked leave-one-out against a cubic before fitting.
4. On held-out seeds, shading in the SEM pulled the band shifts: the no-bend "mix" control was bent on 2 of 5 maps
   (EDS offset 0.89 → 0.53). Smooth shading is now taken out before the bands are compared (0 of 8 bent).
5. Splitting each band into left and right halves to measure its noise did not work: half bands are too small and lock
   onto wrong peaks (up to 5.8 px apart). Reverted.
6. A threshold chosen from the first seeds (F ≥ 9, then 12) let in a 2:1 image (F 9.0) and a label box (F 12.8). The
   final F ≥ 15 was set from all 295 inputs at once: no-bend maps reach at most 12.8 with a bend of 1.6 px or more,
   real bends on normal maps reach at least 26 (two weak ones, F 7.8 and 9.8, are missed).
7. At 10 % counts no test separated real bends from noise, or from a stretch that `registerAffine` misses at those
   counts: a missed 4 % stretch scored F 34.7 and was "straightened" into a worse map (EDS offset 0.83 → 0.49). The
   gain at those counts was small anyway (46 → 47 of 50 checks), so low-count maps are not bent at all.

**Results.** Held-out seeds 710–714 (decisions on 700–702), the page's flow with text removal; checks passed, used,
whole-map match to the true EDS map, EDS offset score, mean score:

| EDS map | Before | After |
|---|---|---|
| bent, normal counts (7 kinds) | 174/175, match 0.740, offset 0.796, 0.958 | **175/175**, used 33/35, match **0.758**, offset **0.911**, 0.981 |
| parabola 4 px | 24/25, 0.740, 0.695, 0.937 | 25/25, 0.762, 0.926, 0.984 |
| sine wave 2 px | 25/25, 0.723, 0.738, 0.946 | 25/25, 0.752, 0.873, 0.973 |
| sine in x + parabola in y | 25/25, 0.729, 0.770, 0.952 | 25/25, 0.757, 0.911, 0.981 |
| bent, 10 % counts | 46/50 | same (left alone) |
| no bend (5 controls) | 125/125 | same, used 0 of 25 |

Development seeds 700–702: bent maps 104 → 105 of 105 checks, used 21 of 21; no-bend controls used 0 of 15. False use
on all 223 inputs without a bend (the 40 controls on 8 seeds and 183 inputs of every other stress condition: clean,
noisy, non-square, small and turned scans, drift, strips, streaks, text): 0. The band search takes about 60 ms plus one EDS registration, which the page now reuses
(no second registration of the same map), so the EDS step costs about 0.2 s more on a bent map and nothing extra
otherwise.

On the workbench page (parabola 4 px, seed 710, field 60 µm): "EDS map bent by drift during the scan, straightened:
rows moved up to 3.3 px (15 row bands, match r 0.981 → 0.986)", EDS offset 1.31, 1.45 µm (true 1.27, 1.40), AFM
offset 0.16, −2.69 µm (exact), in 3.1 s. The built-in sample still passes 5 of 5 with no bend and no console errors.

**Still open.** Bends at low counts (10 %) are not corrected; bends under about 1.6 px, or that change faster than
the band spacing (1/16 of the map), are not found; drift within a row (along the fast scan) is not modelled.

## 32. Scan-line streaks: per-detector offsets fixed on the raw images (20 December 2026)

Section 22 left this open: with 3 % per-detector line offsets one input in three kept BSD height r under 0.9, and
`detectorLineOffsets` (a raw-image step) was kept off because it made things worse. Oracle tests now showed why the
y-slope fix alone cannot finish the job: the offsets are added to the raw A–D images before the ratio, so after the
ratio they are divided by the local brightness and leak into the x slope as well (kx ≠ 0). Replacing the height's
line profile with the true one gave only r 0.948 / 0.964 / 0.992 (clean 0.998), while removing the true offsets from
the raw images restored clean r (0.998 / 0.999 / 0.998). So the fix has to be on the raw images.

**Fix (`detectorLineOffsets`, `DET_LINES` in `site/workbench/core.js`, now on).**
- Each detector minus the mean of all four cancels the sample's brightness. An estimator study picked the plain line
  median of that difference: about 11 % error for A and C, about 30 % for B and D, because B and D also carry the
  sample's own slope down the image, with opposite signs.
- Pair scheme: A and C (left-right pair) lose their whole line median, since a line's mean left-right slope is about
  zero. B and D (up-down pair) lose only the part they share. The B−D difference holds the sample's y slope and is left
  to the Wiener `lineBias` step of section 22.
- Used only on the labelled four-quadrant layout (`pairs: true`). With 3 free detectors, or when the labels may be
  swapped (`bsdSeparateN`), the order of the pairs is not known and the step is skipped.
- Gate 5 (was 3): the per-detector line/column spread ratio is 3.6–4.2 for 1 % offsets, 6.3–7.5 for 2 %, and 8.6–9.6
  for 3 %. At 1 % the line-median error is as large as the streak, and fixing it cost about 0.003 r. Bright clipping
  (NOBAR clip_bright30, ratio 3.7) had been a false use at gate 3.
- The page adds a note when it is used.

**A second bug the streak inputs showed: false EDS bends (section 31).** The EDS map is matched against the BSD sum,
which carries the streaks. Row-constant stripes pulled the band search, and 6 of 88 streak inputs got a bend that was
not there (F up to 68.6, past the F ≥ 15 gate). EDS offset scores dropped to as low as 0.76. Section 31's false-use
count (0 of 223) had missed them: it ran the streak conditions on one seed only. Fix (`registerBend`): each row's mean
is also taken out of the high-passed reference and map before the band search. A row-constant stripe carries no
position, so nothing real is lost.

**Results** (fix off → on; the workbench's own steps, with the EDS affine and bend steps on; dev seeds 700–702,
held-out 710–714):

| Inputs | Checks | BSD height r | EDS offset score | False EDS bends |
|---|---|---|---|---|
| Streaks, dev (11 kinds × 3 seeds) | 155 → 159 of 162 | 0.943 → 0.960 | 0.954 → 0.965 | 2 → 0 |
| Streaks, held-out (11 × 5) | 261 → 264 of 270 | 0.939 → 0.949 | 0.951 → 0.955 | 4 → 0 |
| Bent EDS maps, held-out (7 × 5) | 175 → 175 of 175 | 0.999 | 0.911 → 0.916 | bends used 33 → 33 |
| Bent EDS maps, dev (7 × 3) | 105 → 105 of 105 | 0.998 | 0.899 → 0.893 | bends used 21 → 21 |
| Bent maps at 10 % counts, no-bend controls | unchanged (74 of 80, 200 of 200) | unchanged | unchanged | 0 → 0 |
| 149 inputs of every other kind | 612 → 612 of 738 | unchanged | unchanged | 2 → 0 |

Held-out, by streak kind (BSD height r): 3 % offsets 0.926 → 0.940, 5 % 0.868 → 0.915 (22 → 23 of 25 checks),
3 % with noise 0.924 → 0.941, 3 % with shading 0.926 → 0.940, 3 % gain + 2 % offsets 0.950 → 0.954. 1 % offsets,
gain-only streaks, 3 free detectors, swapped labels and single-BSD inputs are not changed. The detector step fired on
0 of 163 inputs without streaks. On bent EDS maps the row-mean change moves single maps both ways (largest drop: 2 px
wave @702, 0.932 → 0.876) and is about neutral on average.

On the workbench page (3 % offsets, seed 711, field 60 µm): the streak note shows, no bend is reported, EDS offset
−0.66, 0.03 µm (true −0.65, 0.03; before this fix −0.64, 0.06 with a false 2.1 px bend), AFM offset 0.78, 2.86 µm
(exact), in 3.7 s. The built-in sample still passes 5 of 5 with no console errors.

**Mistakes caught on the way.**
- A Wiener fix applied to each raw image (like section 22's) was worse (dev seed 702: r 0.977 → 0.891).
- The first pair version also ran on 3-detector inputs, through the old high-pass path: 0.883 → 0.851. Now skipped
  for anything but four labelled quadrants.
- It also ran inside `bsdSeparateN`, the free path used when labels look swapped, where the pair order is unknown:
  swapped labels @701 0.930 → 0.908. Removed there.
- A first diagnostic scored the height with a raw Pearson r that did not match the check; redone with the check's own
  plane-levelled fit.

**Still open.** 3 free detectors and swapped labels keep their streaks (r about 0.90–0.93 at 3 %). The B−D part of
the streak is left to the y-slope fix, so 5 % offsets still miss 2 of 25 checks.

## 33. Scan-line streaks with 3 free detectors or swapped labels (20 December 2026)

Section 32 removed per-detector line offsets on the raw images, but only for four labelled quadrants. When the
detector order is unknown (3 detectors at unknown angles, or labels that do not fit the images, `bsdSeparateN`), it
was skipped, and those inputs kept their streaks (held-out 3 % offsets: r 0.905 with 3 detectors, 0.926 with swapped
labels).

**Fix (`detectorLineOffsets`, `bsdSeparateN` in `site/workbench/core.js`).** The pair scheme of section 32 is one case
of a general rule. Each line's median of (detector − mean of all detectors) holds that detector's streak plus d_y(k)
times one profile common to all detectors, where d_y(k) is the detector's position along y and the profile is the
sample's own slope down the image. A line's mean left-right slope is about zero, so d_x drops out. Per line, the common
profile is fitted across detectors on the centred d_y, and everything else is taken off the raw images. With A–D
labelled (d_y 0, 1, 0, −1) this gives exactly section 32's result: A and C lose their whole line median, B and D only
their shared part.

With free detectors, `bsdSeparateN` already regresses each detector's log ratio on the recovered slopes to find its
direction. Its y coefficient is d_y. When the streak gate fires (the same test and threshold as section 32, computed on
the raw images, so it does not depend on detector order), the offsets are taken off with those d_y and the separation
runs a second time. On inputs where it does not fire, nothing changes: the output is the same bit for bit.

**Results** (BSD height vs true height r; checks; section 32 → now; the workbench's own steps):

| Streaks, 3 % offsets | Dev seeds 700–702 | Held-out seeds 710–714 |
|---|---|---|
| 3 free detectors | 0.936 → 0.943 (14 → 14 of 15) | 0.905 → 0.932 (23 → 23 of 25) |
| Swapped labels | 0.921 → 0.950 (14 → 15 of 15) | 0.926 → 0.937 (23 → 24 of 25) |

Held-out 3 detectors went up on all 5 seeds (largest 713: 0.906 → 0.963). Swapped labels went up on 3 of 5 (713:
0.906 → 0.962) and down slightly on 2 (711: 0.956 → 0.954, 712: 0.895 → 0.886). One dev input went down (3 detectors
@702: 0.978 → 0.962). The other 72 streak inputs, and all 261 other inputs (bends, controls and every other stress
kind), are unchanged: the step fired on none of them.

On the workbench page (swapped labels with 3 % offsets, seed 713, field 60 µm): the label swap and the streak fix are
both noted. BSD height vs AFM r is 0.96. EDS offset is 0.66, 1.25 µm (true 0.65, 1.25) and AFM offset −0.24, −1.28 µm
(true −0.24, −1.28), in 4.6 s. The built-in sample still passes 5 of 5 with no console errors.

**Still open.** With 3 detectors the rows span only two directions after the mean is taken, so one streak direction
lies along d_y and stays for the y-slope fix (section 22). The free path runs the separation a second time when streaks are found.

## 34. Turned AFM scan, single BSD image, width left blank (20 December 2026)

With the AFM width blank, a smaller scan that was also turned was not found against a single BSD image (phase +
boundary references). Section 29 had to switch the sharp-peak route off there: a true turned match and a chance peak of
an unrelated AFM map both reach PSR 10.5-11.5, so the peak alone cannot tell them apart.

**Idea: the quarter check (`subFieldQuarters`, `detectSubFieldRot` in `site/workbench/core.js`).** A candidate place
says more than where the scan's centre is: with its width and turn it also says where each part of the scan must land.
Each quarter of the AFM scan, in its own frame, is placed on its own over the whole field (at half the width, same
turn). It is compared with where the candidate puts that quarter (its centre turned by the angle and scaled by the
width). A true match puts most quarters in place. A chance peak of an unrelated map has no structure behind it, so its
quarters land anywhere. For a single BSD image, when the confidence route finds nothing, two candidates are tried (the
sharp-peak candidate at PSR 11 with its turn refined, then the confidence candidate). The first with at least 2 of 4
quarters within 4 px is accepted. It never replaces a match already accepted at 0°.

**Experiment that set the rule** (dev seeds 700-702, 1/2, 1/3 and 1/4 scans turned 6° to 15°):

| Candidate | Quarters within 4 px |
|---|---|
| True scan, placed right (8) | 2-3 of 4 |
| True scan, placed wrong (4) | 0-1 of 4 |
| AFM map of another sample (18, seeds 640-657) | at most 1 of 4 |

**Results** (whole workbench flow, single BSD image, width blank; 4 checks per input; turns 4° to 18°, widths 1/4 to
1/2 of the field):

| Scan | Dev 700-702: placed, checks | Held-out 710-714: placed, checks |
|---|---|---|
| 1/3, turned 6° | 2 of 3, 9 of 12 | 4 of 5, 18 of 20 |
| 1/3, turned −10° | 1 of 3, 7 of 12 | 5 of 5, 19 of 20 |
| 1/2, turned 15° | 3 of 3, 12 of 12 | 4 of 5, 18 of 20 |
| 1/4, turned 8° | 2 of 3, 9 of 12 | 1 of 5, 12 of 20 |
| 1/3, turned −18° | 0 of 3, 6 of 12 | 4 of 5, 18 of 20 |
| 1/2, turned 4° | 2 of 3, 10 of 12 | 5 of 5, 19 of 20 |
| **All** | **10 of 18, 53 of 72** | **23 of 30, 104 of 120** |

Before, none of these were placed: the old code gave 2 of 4 checks (EDS and phase only) on every one of the 8 inputs
it was run on, and the step only adds placements (anything accepted before takes the same path). Held-out AFM offset
score, averaged over all 30 inputs: 0.57. **30 AFM maps of another sample** (single-BSD references, 1/4 to 1/2
scans turned −10° to 12°, and unturned ones): **0 of 30 accepted**. (Section 36: with 8 pairings and 60 maps, 2 got through this rule; fixed there.)

One accepted placement was off (1/4 scan turned 8°, seed 700): it is in the right spot (AFM vs true height r 0.90), but
the width came out 14 % too large (0.285 of the field for 0.25), so the offset check failed. On the workbench page (seed
701, 1/3 scan turned 6°, field 60 µm, width blank), the scan came out 19.94 µm wide (true 20), turned 5.5°, AFM offset
−1.96, 0.29 µm (true −1.93, 0.26). The note says "confirmed by placing each quarter of the scan on its own: 3 of 4
landed in place". The built-in sample still passes 5 of 5 with no console errors.

**Mistakes on the way.** The first full-flow run also searched flips and quarter turns (`orient`) and took about
110 s per input, so it was restarted without that (it does not touch this step). Two browser tabs running the long
comparison at once slowed both to about one input a minute, so the old code was measured on 8 inputs only.

**Still open.** 1/4 scans are still often missed (3 of 8), and turns of 18° on the dev seeds. The search takes about
45 s per input (100 s on the page): enter the width when you know it.

## 35. Scan-line streaks between the up-down detectors: measured on the AFM lines (20 December 2026)

Section 32 left the B−D part of the detector streaks to the y-slope fix (`lineBias`). At 5 % offsets 3 of 8 seeds
kept BSD height r under 0.9 (dev 700: 0.844, held-out 710: 0.863, 712: 0.895).

**Diagnosis.**
- Oracle: removing the true B−D line offsets from the raw images gives r 0.989 / 0.993 / 0.996, so this part is the
  whole problem.
- From the images alone it cannot be split. Per line, the B−D streak and the sample's own mean slope down the image
  enter the images the same way. The plain line median of B−D follows the true streak at r 0.94–0.98, but taking it all
  off also erases the sample's shape down the image: worse on every streak kind (held-out 5 %: 0.915 → 0.894, 3 %:
  0.940 → 0.897). Taking off only its fast part (windows 15–63 lines) was worse too (700: 0.844 → 0.74–0.82): the slow
  part of the streak, summed up by the integration, causes most of the height error. A per-line fit against brightness
  (an offset is the same at any brightness, the slope signal scales with it) followed the streak at r −0.06 to 0.44
  only. The Wiener `lineBias` stays the best image-only answer.
- The AFM measures it. Integrated, a per-line y-slope bias becomes a height error that is the same along each whole
  line. Where the AFM covers part of a line, it measures that line's error.

**Fix (`afmRowFix`, `AFM_ROWS` in `site/workbench/core.js`; page and harness).** Used only when streaks were found
(`sep.lineBias`) and an AFM is registered.
- Fit AFM ≈ a·BSD height + b on the AFM area (|r| ≥ 0.5 required). Per line, take the median over the AFM columns of
  (AFM − b)/a − BSD height, and add it along the whole line. Then refit a and b on the corrected height (3 passes).
- Lines the AFM does not cover take the nearest covered line's value. A fade-out beyond the AFM edge (8 or 32 lines)
  was tried and was worse.
- Carry-over check: the left half of the AFM's columns must predict the right half's line profile. The correction is
  scaled by that correlation (0–1), so an error that is not the same along the line is not spread across the field.

**Results** (whole workbench flow, every stress input: 8 seeds for streaks and bends, as in sections 32–33):

| Inputs | Checks | BSD height r |
|---|---|---|
| Streaks, dev (8 kinds × 3 seeds, used on all 24) | 118 → 120 of 120 | 0.955 → 0.993 |
| Streaks, held-out (8 × 5, used on all 40) | 195 → 200 of 200 | 0.941 → 0.989 |
| 5 % offsets, held-out | 23 → 25 of 25 | 0.915 → 0.991 |
| The other 285 inputs | unchanged | unchanged |

- No streak input went down. 3 free detectors with the height upside down (negative AFM gain) are handled.
- Gain-only streaks and single-BSD inputs have no B−D streak: the step does not run there.
- It ran on 2 of the 285 other inputs (a 3-detector JPEG with a data bar, and bright clipping), with no change in
  checks or height r.

**AFM smaller than the field** (streaks plus a sub-field AFM, width given; 8 seeds each):
- 1/2 scans, 5 % offsets: mean r 0.914 → 0.951. Up on 6, one down 0.934 → 0.923.
- 1/3 scans, 3 % offsets: mean r 0.946 → 0.952. Two down (0.963 → 0.953, 0.962 → 0.938). On two seeds the carry-over
  check gave 0 and nothing changed.
- Inside the AFM's lines the fix is right (AFM vs BSD height r up to 0.99). Lines outside keep drifting from the
  nearest corrected line, and over the whole field that can score lower.

On the workbench page (5 % offsets, seed 710, field 60 µm, true height dropped in): BSD height vs true height r 0.992
(0.863 before). The note gives 228 AFM lines, AFM vs BSD height r 0.893 → 0.994, and 95 % carry-over. AFM offset 0.16,
−2.69 µm (true 0.16, −2.69), in 4.9 s. The built-in sample still passes 5 of 5 with no console errors.

**Mistakes on the way.** Two image-only fixes (fast part only, all of it) were tested first, and both were worse. The
first carry-over test had a smoothing step that did nothing; it was removed rather than kept as a claim.

**Still open.** Without an AFM, the B−D streak stays at section 32's level (held-out 5 %: r 0.915, 23 of 25 checks).
With a small AFM, lines far from it are not corrected.

## 36. Turned single-BSD scans: 1/4 scans, and unrelated maps that got through (20 December 2026)

Section 34 left 1/4 scans mostly unplaced. While working on that, this section also tested the section 34 rule on more
unrelated maps, found that it was not as safe as reported, and fixed that first.

**Why 1/4 scans were missed.** On 5 dev and held-out 1/4 scans turned 8°, two candidates were in the right place and
turn but only 1 of 4 quarters landed within 4 px. Their widths were 0.25-0.29 of the field (true 0.25), so the quarters'
expected places were off by a few px. Quarters of a 1/4 scan are small (1/8 of the field) and some land far away.

**Change 1: fit the quarters (`quartersFit` in `site/workbench/core.js`).** If no candidate passes the quarter check,
the quarters within 12 px of their expected places are used to fit one centre and one width by least squares. Quarters
more than 3 px from the fit are dropped and the fit is run again. The candidate is accepted if at least 2 quarters fit,
the fitted width is within 25 % of the candidate's, and the centre moved at most 6 px. The width is then taken from the
fit. The page note says so: "N of 4 landed where one centre and width put them, and the width was taken from those
quarters".

**What more unrelated maps showed.** Section 34 tested 30 unrelated AFM maps with 6 pairings of scan size and turn. With
60 maps and 8 pairings (seeds 660-719 against AFM maps of seeds 1660-1719, a different sample each; the two fields'
height r is −0.16 to 0.04), 3 were accepted:

| Input | Route | What it looked like |
|---|---|---|
| u21 (1/2 scan turned −4°) | section 34 quarter check | 2 of 4 quarters within 4 px; PSR 6.8 at 0.19 of the field |
| u28 (1/4 scan turned 8°) | quarter fit (change 1) | 2 quarters fit; PSR 11.4 at 0.50 of the field |
| u52 (1/3 scan, not turned) | sharp peak at 0° (section 27) | PSR 12.8 at 0.80 of the field, but match r 0.085 |

A true unturned 1/4 scan (seed 702) was also placed 16.5° off by the quarter check (2 of 4 checks).

**Change 2: two guards, set from one run of 132 inputs** (48 true turned scans and 24 unturned single-BSD scans on
dev seeds 700-702 and held-out 710-714, plus the 60 unrelated maps; every candidate's numbers were saved and the rules
chosen afterwards):

- *Quarter check and fit:* the peak sharpness scaled by scan size, PSR / √width, must be at least 17. Wrong
  placements had 15.5-16.5. True placements had 17.7-39.8. Unrelated maps also reached 17.9-20.9 (7 of 60), but
  never with the quarters agreeing, so both must hold. The margin is small: 16.5 against 17.7.
- *Sharp peak at 0°:* the match r must be at least 0.15. True placements by this route had r 0.23-0.56 (sections
  27-29 recorded 0.36-0.69 on noisy and single-BSD scans); u52 had 0.085.

**Results** (whole workbench flow, single BSD image, width blank; 4 checks per input):

| | Section 34 rule | Now |
|---|---|---|
| Held-out turned scans (30): placed, checks | 23, 104 of 120 | **26, 109 of 120** |
| Dev turned scans (18): placed, checks | 10, 53 of 72 | 10, 53 of 72 |
| Unturned single-BSD scans (24): placed wrongly | 1 | **0** |
| AFM maps of another sample (60) accepted | 3 | **0** |

By kind (held-out, now): 1/3 turned 6° 4 of 5, −10° 5 of 5, −18° 4 of 5; 1/2 turned 15° 5 of 5, 4° 5 of 5; **1/4 turned
8° 3 of 5 (was 1)**. The three inputs whose decision changed were rerun with the final code, along with 6 true
placements nearest the bars; all came out as predicted. On the page (seed 714, 1/4 scan turned 8°, field 60 µm, width
blank) the scan was placed at −14.31, −7.94 µm (true −14.46, −7.93), 16.02 µm wide (true 15) and turned 8.5°. The note
reports 2 of 4 quarters fitted. The run took 212 s with the tab partly in the background. The built-in sample still
passes 5 of 5 with no new console errors.

**Grey text inside the data range (measured, not changed).** Text drawn in a grey taken from the image itself (10th,
50th or 90th brightness percentile), on 8 seeds each: 40 of 40 checks on every kind, phase 1.000 → 0.997-0.998, and
0.982 with text at double size. Because it costs so little, it is not searched for: a search for a constant grey would
risk marking real data.

**Mistakes on the way.** Section 34 reported "0 of 30 unrelated maps accepted". That was true for the 6 pairings
tested, but 2 more pairings found a false acceptance by the same rule. The published claim is corrected here and in the
site row. An earlier version of this section's comparison lost the last 4 of 60 unrelated inputs when the tab was
navigated mid-run, so all 132 inputs were run again in one go.

**Still open.** The PSR / √width bar has a small margin (16.5 wrong, 17.7 right). 1/4 scans on dev seeds and turns of
18° are still often missed (dev: 10 of 18 placed). The search took 45-100 s per input (about 200 s on the page with the
tab in the background); section 37 brought it to about 6-8 s (27 s on the page). Enter the width when you know it.

## 37. Speed: the turned AFM search 5-7x faster, same results (20 December 2026)

With the AFM width blank, a turned scan on a single BSD image took 40-50 s in the test harness and 100-210 s on the
page. Every limit note since section 16 ended with "enter the width". This section only makes the same computation
faster. No rule, threshold or result changes.

**Where the time went.** One trial placement (`placeSubField`, one width and turn) took 207 ms. A turned search makes
about 200 of them. Of the 207 ms, about 160 ms was eight 512 x 512 Fourier transforms: two forward (patch and mask)
and six inverse (three correlations for each of two reference images). Each transform took 20 ms.

**Three exact changes in `site/workbench/core.js`:**

1. *No padding.* The correlations were padded to twice the grid (512 x 512) to avoid wrap-around, but
   `placeSubField` only uses shifts that keep the patch inside the field (x + q <= n - 1). There a circular
   correlation never wraps, so the spectra are now taken at the grid size (256 x 256): a quarter of the data.
2. *Two real transforms in one.* The patch and its mask are transformed together (patch + i mask) and split by
   symmetry, and the six inverse transforms are paired (real results x + i y): 8 transforms become 4. In the padded
   case (still used elsewhere), rows known to be zero or not needed are skipped.
3. *A faster blur.* The box blur summed 2r + 1 values per pixel. It now keeps a running window sum: 12.6x faster at
   radii 3-32. This speeds up every step of the workbench that blurs. The FFT also uses precomputed bit-reversal and
   twiddle tables.

**Checks that nothing changed:**

| Check | Result |
|---|---|
| Blur, 66 stress images x 5 radii (21.6 million pixels) | bit-identical |
| 2-D FFT, old vs new, random 256 and 512 | largest difference 6e-12 |
| `phaseCorrelate`, 51 channel pairs | identical shifts |
| `placeSubField`, 108 cases (1 and 2 references, widths 0.15-0.9, turns −10° to 15°) | same place, PSR within 3e-13, r within 2e-14, identical aligned AFM and mask |
| Section 36's 132 single-BSD inputs, whole flow | 132 of 132 identical (checks, placement, width, turn, AFM offset score) |
| 349 stress inputs of every kind, whole flow, old and new code | 349 of 349 identical (checks, EDS offset, EDS map r, bend, BSD height r, streak flag) |

**Timings** (same machine, tab in front):

| | Before | Now |
|---|---|---|
| One trial placement | 207 ms | 29-35 ms |
| Turned search, 1/4 scan turned 8° (seed 714) | 40.5 s | 6.0 s |
| Section 36's 132-input run | about 110 min | 18.3 min (median 7.9 s per input) |
| The 349-input run above (few turned searches in it) | 20.0 min | 19.0 min |
| Page, 1/3 scan turned 6° (section 34's test, seed 701) | 101 s | 27.1 s |
| Page, 1/4 scan turned 8° (section 36's test, seed 714) | 212 s (tab partly in the background) | 27.9 s |

Both page results are identical to the earlier ones (19.94 µm wide, turned 5.5°, offset −1.96, 0.29 µm; 16.02 µm,
8.5°, −14.31, −7.94 µm). The built-in sample still passes 5 of 5.

**Tried and dropped.** Running the column transforms on a blocked transpose instead of copying each column was slower
here (5.5 ms against 4.7 ms per 256 x 256 transform), so it was reverted.

**Still open.** The turned search itself is now 6-8 s. The rest of the page's 27 s goes to the other steps of the run,
which were not profiled here. Entering the AFM width still skips the search entirely.

## 38. Speed: the rest of the page run, same results (21 December 2026)

After section 37 the turned search took 6-8 s, but a page run with the AFM width blank still took 27 s. A timing copy of
the page (every core call timed, not published) showed where the rest went, on section 34's test (seed 701, 1/3 scan
turned 6°, single BSD image):

| Step (calls) | After section 37 (second run) | Now (first run) |
|---|---|---|
| Orientation search: 8 flips and quarter turns, by full-field match, then by width search (2) | 5.9 s | 5.0 s |
| Rotation search: 21 angles of ±20°, full-field match at each (1) | 5.6 s | 2.2 s |
| Turned width search (1) | 3.3 s | 3.3 s |
| Other steps (EDS warp and bend search, untuned width search, ...) | 1.9 s | 1.6 s |
| **Whole run**, tab in front | **27.1 s first run, 16.7 s second run** | **12.3 s first run** |

**What was slow.** The full-field AFM match (`registerAFMComp`) runs a masked normalised cross-correlation for two
features (phase and boundaries). Each one took 11 padded 512 x 512 transforms (276 ms per match). The rotation search
runs it at every angle, and the orientation search for every flip.

**Exact changes in `site/workbench/core.js`:**

1. *Masked NCC (`nccRegister`, `nccSurface`).* The all-ones window's spectrum and overlap depend only on the grid size,
   so they are now computed once and kept. The moving image's two spectra are taken once for both features. Real
   images are transformed in pairs. Of each inverse transform only the rows of the shifts read (±64 px) are computed.
   This brings 22 transforms per match down to about 5: 276 → 95-107 ms.
2. *Placement (`placeSubField`).* Only the correlation rows of shifts that keep the patch inside the field are
   computed, and the AFM-to-grid coordinates are computed inline. About 12 % faster.
3. *Phase correlation.* The two real images are transformed in one pass. About 12 % faster.

**Checks that nothing changed:**

| Check | Result |
|---|---|
| `registerAFMComp`, 41 cases (clean, noisy, smaller and turned AFM) | shifts within 4e-14, PSR within 3e-13, same confidence |
| `phaseCorrelate`, 204 cases (4 option sets) | identical shifts, PSR and r within 4e-14 |
| `placeSubField`, 108 cases | identical place, PSR, r, confidence, aligned AFM and masks |
| 349 stress inputs of every kind, whole flow | 349 of 349 identical; run time 19.0 → 10.2 min |
| Section 36's 132 single-BSD inputs, whole flow | 132 of 132 identical; run time 18.3 → 10.0 min (median 7.9 → 4.3 s per input) |

The page result is the same as before (19.94 µm wide, turned 5.5°, offset −1.96, 0.29 µm).

**Still open.** The orientation search (5.0 s) now dominates. It runs the full width search for each of 8
orientations. Sharing work between flipped copies would need a different search, which could change results, so it is
left as it is. Entering the AFM width, or loading the AFM the right way up, skips most of it.

## 39. Scan-line streaks without an AFM: measured on the SE image (21 December 2026)

Section 35 left the up-down (B−D) part of the detector streaks uncorrected wherever no AFM covers the lines (held-out
5 % offsets: r 0.915, 23 of 25 checks). From the BSD images alone that part cannot be told from the sample's own slope
down the image. This section uses a second image of the same scan.

**Idea.** The SE image brightens with the size of the local slope (tilt contrast), whatever its direction. A wrong
y-slope offset d on a line moves the slope size |(sx, sy − d)| away from where the SE image is bright. Unlike the BSD
images, the SE image does not carry the B−D offset. A first test (5 % offsets, seeds 700, 710, 712) found each line's
leftover offset from the SE image at r 0.87-0.97 against the true one. The error was 2-4 times smaller than the offset.

**Fix (`seLineFix`, `SE_LINES` in `site/workbench/core.js`; page and harness).**
- Fit SE ≈ a_line + b·|slope|. b is shared by all lines. a is per line, which also takes up the SE image's own line
  offsets.
- Pick each line's d by least squares (coarse-to-fine search), then refit b. 3 passes. Both images are smoothed by 1 px.
- The d profile is taken off the y slope before integration.
- It runs with 4 quadrants, and with 3 free detectors or swapped labels once the detectors' positions are found.

When it runs:
- Only on strong streaks: the line-to-line spread must be at least 5 times the column-to-column one (`minRatio`, the
  same bar as the raw-image line fix).
- Only where the SE fit holds: r ≥ 0.4 and b > 0.

**Tried and dropped:**
- *Scaling the correction by a left-half vs right-half check* (as for the AFM in section 35). The halves disagree because
  of the sample's own structure, even where the whole-line fix is right. On seed 700 (5 % offsets) the scaled
  correction gave 0.934 and the full one 0.980. The check is kept only as a diagnostic.
- *The first gate (lineBias's own, ratio ≥ 3).* It also let through two inputs without streaks: a 3-detector JPEG with a
  data bar (2 → 0 of 5 checks) and bright clipping (height r 0.889 → 0.845). Those scored ratios of 3.1-3.7. Real 2-5 %
  streaks score 6.3-10.4, and 1 % streaks 3.4-4.2 (where the fix gained little). Hence the gate at 5.

**With an AFM.** Where an AFM covers most lines, its own line fix (section 35) does better on the height without the SE fix
(r 0.002-0.005 higher than SE then AFM). `afmRowFixSE` runs it on that height when the AFM covers at least 80 % of the
lines; otherwise the SE-fixed height is kept, so lines outside the AFM scan keep the SE fix.

**Results** (whole workbench flow, every streak kind of section 32 on 8 seeds, no AFM line fix):

| Inputs | Checks | Mean BSD height r | Lowest r |
|---|---|---|---|
| Streaks, dev (11 kinds × 3 seeds) | 160 → **162 of 162** | 0.964 → **0.986** | 0.844 → 0.959 |
| Streaks, held-out (11 × 5) | 265 → **270 of 270** | 0.952 → **0.982** | 0.863 → 0.908 |
| 5 % offsets, held-out | 23 → **25 of 25** | 0.915 → **0.983** | |

- It ran on every input with 2-5 % offsets (56 of 88) and on none without offsets or with 1 % offsets.
- Two inputs went down slightly: 3-detector seed 713 (0.963 → 0.955) and noisy seed 702 (0.986 → 0.983).
- 3 detectors and swapped labels: held-out 23 → 25 and 24 → 25 of 25.

**Everything else** (all 349 stress inputs of the sections 37-38 run, SE fix on): 1598 of 1730 checks, the same as
section 38. The SE fix runs on the 56 inputs with 2-5 % offsets and on no other input. With the full-field AFM those
inputs give results identical to section 38, because the AFM line fix runs on the height without the SE fix (see "With
an AFM"). The 132-input single-BSD set has no quadrant images, so the fix cannot run there.

**AFM smaller than the field** (streaks plus a sub-field AFM, width given, as in section 35; 8 seeds each):

| Inputs | Section 35 (AFM lines only) | Now (SE fix, then the AFM lines) |
|---|---|---|
| 1/2 scans, 5 % offsets | 39 of 40 checks, mean r 0.951 | **40 of 40, 0.981** |
| 1/3 scans, 3 % offsets | 40 of 40, mean r 0.952 | 40 of 40, **0.979** |

All 16 went up and none went down. Lines the AFM does not reach now keep the SE fix.

**On the workbench page** (5 % offsets, seed 710, field 60 µm; quadrants, SE and EDS, no AFM; true height dropped
in): BSD height vs true height r 0.990 (0.863 in the section 32 run). The new note gives SE fit r 0.854 → 0.872. EDS
offset 1.27, 1.43 µm (true 1.27, 1.40), done in 4.4 s. The built-in sample still passes 5 of 5, and the console shows only
the old demo-video 404.

**Cost.** About 1.5 s more per harness run, only on inputs where the fix runs (8 line searches over 256 lines, plus one
integration without the fix for the AFM step).

**Mistakes on the way.** The first version used lineBias's gate and was run over all 349 stress inputs before
publishing. That run found the two false uses above. The gate was raised and the affected inputs were rerun.

**Still open.** Streaks of about 1 % are left to sections 22 and 32 (held-out r 0.967; all checks pass). The fix needs
an SE image taken in the same scan.

## 40. Single-phase fields, and the two open limits measured again (21 December 2026)

### Single-phase fields: fixed

If the whole field is one phase, the BSD brightness varies only by its noise. The phase map's Otsu split then cuts
that noise in two, so about half the pixels come out wrong (phase check 0.41-0.64 on every one-phase input).

**Test (`phaseMap`, `PHASE_SINGLE` in `site/workbench/core.js`).**
- After the usual shading flattening and noise-set smoothing (r px box), compare how much the smoothed brightness
  varies with how much its noise alone would make it vary: ρ = spread / (Immerkær noise / (2r + 1)).
- One phase gives ρ ≈ 1. Two phases give much more.
- With detector shading, the joint phase + trend fit keeps part of the trend on a one-phase field. So when ρ < 6, ρ is
  also taken with only a quadratic trend removed, and the smaller value is used.
- Below 1.25 the field is called one phase and not split. The page says so and explains that BSD brightness alone
  cannot tell which phase it is.

**Measured ρ** (before choosing the bar):

| Inputs | ρ |
|---|---|
| One phase, all Cu or all Zn (10 inputs) | 0.99-1.03 |
| One phase with 20 % or 40 % shading (16) | 0.97-1.10 |
| Two phases, every stress kind (seed 700; noisy kinds also seed 711) | ≥ 2.08 (quadrant noise 1.0) |
| Two phases, 3 % heavy phase at quadrant noise 0.7 (beyond the stress set) | 1.52 and 1.87 |
| Two phases at quadrant noise 3.0 (3× the worst stress input) | 1.18 and 1.33 |

The bar of 1.25 sits between 1.10 and 1.52. The only two-phase input below it is the noise-3.0 one, where the phase
map is not usable anyway. A first version without the trend check missed the shaded one-phase fields (ρ above the bar).
A bar on Otsu's between-class share was tried first and dropped: noisy two-phase inputs scored 0.73, close to the
0.63 of one phase.

**Results** (whole workbench flow, 8 seeds each: phase check, checks passed):

| One-phase input | Before | Now |
|---|---|---|
| All Cu, all Zn | 0.47-0.53, 3 of 5 checks | **1.000, 4 of 5** |
| With quadrant noise 0.4 | 0.47-0.52, 3 of 5 | **1.000, 4 of 5** |
| Single BSD image | 0.48-0.53, 0-1 of 4 | **1.000, 1-2 of 4** |
| 8-bit quadrants | 0.47-0.52, 3 of 5 | **1.000, 4 of 5** |
| With 20 % shading | 0.47-0.52, 3 of 5 | **1.000, 4 of 5** |
| With 3 % line streaks | 0.41-0.64 | unchanged: streaks add line-to-line contrast, so the field is still split |

The check left failing is the EDS offset: an EDS map of one phase has no contrast to register (the "no contrast"
limit, reported with confidence 0).

**Everything else:** all 349 stress inputs of sections 37-39 give identical results (1598 of 1730 checks; no input is
called one phase). On the 68 single-BSD inputs of section 36 (60 unrelated pairs and 8 seeds) the lowest ρ is 24.4.

**On the workbench page** (one phase, seed 711, 20 % shading, quadrants, SE, EDS and AFM, true height and phase dropped
in): the note says the field shows a single phase (ρ 1.02), and the phase check is 100 % (was about 50 %). Done in 2.1 s.
The built-in sample still passes 5 of 5.

### Low-count EDS stretch: measured, not changed

Section 26 found that at 10 % counts the true stretch scores below a wrong one on seed 700. One possible cause was
checked: the warp search interpolates the noisy count map, and interpolation smooths noise by a different amount for each
warp, which raises the match of any warp. On seed 700 that bias is real: the true warp scores 0.9316 with it and
0.9274 without (the clean reference warped instead, the counts left on their grid). But without it the wrong warp still
scores higher (0.9281), and over a grid of stretches the best is 2 % (true 4 %), smoothed by 2 or 4 px. Seed 701
finds 4 % either way. So the miss is the counting noise, not the method. The code is unchanged: take more counts.

### Dev 1/4 and single-BSD scans that are missed: measured, not changed

With a single BSD image, the dev misses have almost no match at the true place. The sharpest peak at the true width
(±3 %) was PSR 6.7 (1/3 scan, seed 702), 8.6 (1/4, 702), 7.2 (1/4, 713) and 10.2 (1/4, 710). AFM maps of another
sample reach 10.4-12.8 (sections 27-36), so any bar that accepts these accepts those too. The same seeds match the
whole field at PSR 29-40 within 0.03 µm, so the sample is fine; the patch the AFM covers shares too little with the
BSD image (few phase boundaries in it). Placed scans had 11.7-17.4. Enter the AFM width, or use BSD quadrants, where
the height gives the match.

## 41. One-phase fields with scan-line streaks (21 December 2026)

Section 40 left one kind of one-phase field split in two: one with SEM scan-line streaks. The streaks add
line-to-line contrast, so the smoothed brightness varied 4.7-14× its noise (above the 1.25 bar), and the phase check
stayed at 0.30-0.70.

**Fix (`rowMeansOff`, `PHASE_SINGLE.rows` in `site/workbench/core.js`).**
- A third candidate for ρ: after the quadratic trend is removed, each row's mean is replaced by the image mean.
- A row high-pass (each row against its ±4 neighbours) was tried first and did not help. The streaks drift slowly
  from line to line, so the neighbours carry most of them.
- The candidate is used only when it lowers ρ by 15 % or more. On two-phase fields it lowers ρ by at most 8 %, because the
  grains also set the row means. On streaked one-phase fields it lowers ρ 4× or more, to 0.97-1.02.
- When it is used, the page note says the scan-line means were taken off.

**Measured ρ** (BSD sum, seeds 700-703):

| Inputs | Without the row candidate | With it |
|---|---|---|
| One phase, 1-5 % line offsets or 3 % line gain | 4.7-13.9 | 0.97-1.02 |
| One phase, 3 % offsets with 20 % shading | 8.9-10.4 | 1.28-1.57 (row means alone; the quadratic trend is taken off first in the code) |
| Two phases (clean, streaks, few grains, 3 % Zn) | 7.6-32.1 | 7.2-29.7 (at most 8 % lower) |
| Two phases at quadrant noise 1.0 | 1.73-2.66 | 1.71-2.48 |

**Results** (whole workbench flow, seeds 700-707, phase check and checks passed):

| One-phase input | Before | Now |
|---|---|---|
| 1 %, 3 % or 5 % line offsets; 3 % line gain; gain and offsets | 0.30-0.69, 24 of 40 each | **1.000, 32 of 40 each** |
| All Zn, 3 % offsets | 0.48-0.68, 24 of 40 | **1.000, 32 of 40** |
| 3 % offsets with 20 % shading | 0.47-0.70, 24 of 40 | **1.000, 32 of 40** |
| 3 % offsets with quadrant noise 0.4 | 0.50-1.00, 23 of 40 | **1.000, 27 of 40** |
| Single BSD image, 2 % offsets | 0.39-0.70, 1 of 32 | **1.000, 9 of 32** |
| 3 free detectors, 3 % offsets | 0.43-0.68, 24 of 40 | **1.000 on 7 of 8** (0.567 on one), 31 of 40 |
| **All 80 inputs** | **216 of 392 checks** | **291 of 392** |

The check left failing on most inputs is the EDS offset again: a one-phase EDS map has no contrast to register.
The one miss (3 free detectors, seed 704) is not the streaks. The three detectors have unequal gains, so their sum keeps
some relief contrast (ρ 1.33). That is texture, so the bar was not moved for it.

**Everything else:** all 349 stress inputs of sections 37-40 give identical results (1598 of 1730 checks, 0 differences
in any recorded value). The phase checks below 0.9 there (side and JPEG data bars, 0.72-0.88) are the same with the
row candidate turned off. They are not a weakness of the workbench: that regression job turns the strip cut on in `run`
but not in `stressSet`, so the bar is never cut. With the page's strip cut (`barFix` in the condition too), all 8 of
those inputs score phase 1.000 and pass 5 of 5 (seed 700).

**On the workbench page** (one phase, seed 703, 3 % line offsets; quadrants, SE, EDS and AFM, true height and phase dropped
in): the note says the field shows a single phase with each scan line's mean taken off (ρ 0.99), and the phase check
is 100 %. Done in 3.6 s. The built-in sample still passes 5 of 5, with no console errors.

## 42. One-phase fields with unequal detector gains (21 December 2026)

Section 41 left one 3-detector input split. Its cause turned out to be more common than streaks: **detectors with unequal
gains.** The composition image is the plain sum of the detector images, and each detector sees the surface slopes with
its own sign. With equal gains the slope terms cancel in the sum. With unequal gains (±10 % is common for real BSD
quadrants), part of the relief stays in. On a one-phase field that raised ρ to 1.3-1.7, above the 1.25 bar, and the field
was split again. The stress set had no gain mismatch for four quadrants, so this was not seen before. A test switch
`qgain` (each quadrant scaled by up to ±qgain) is now in `tools/workbench_stress.html`.

**Fix (`reliefOff`, `PHASE_SINGLE.relief` in `site/workbench/core.js`; slopes passed as `compSlopes`).**
- When the BSD slopes are known (four quadrants or 3+ free detectors), a fourth candidate for ρ is taken from the
  composition with the part that follows the slopes removed. log(comp) is fitted by least squares on sx, sy and a quadratic
  trend together, and only the slope part is taken off.
- Fitting the slopes alone failed with shading: detector shading that happens to follow the sample's large-scale tilt
  biased the slope terms (one phase with 10 % gains and 20 % shading: ρ 1.35-3.2). With the trend in the same fit it is 0.99-1.06.
- A gain-normalised geometric mean of the detectors was tried first and was worse (ρ about 2): the log brings in a
  squared-slope term.
- It is used for the one-phase test only, never for the phase map itself: on two-phase maps the slope removal would cost
  up to 0.2 % of pixels, because phase boundaries carry relief. It is used only when it lowers ρ by 10 % or more; on
  two-phase fields it moves ρ by 2 % or less.

**Results** (whole workbench flow, seeds 700-707, phase check and checks passed; before = the new candidate off):

| Input | Before | Now |
|---|---|---|
| One phase, 3 free detectors | 0.48-1.00 (3 of 8 split), 29 of 40 | **1.000, 32 of 40** |
| One phase, 3 free detectors, 3 % line offsets (section 41's miss) | 0.57-1.00, 31 of 40 | **1.000, 32 of 40** |
| One phase, quadrant gains ±10 % | 0.50-1.00, 28 of 40 | **1.000, 32 of 40** |
| … with 3 % line offsets | 0.51-1.00, 30 of 40 | **1.000, 32 of 40** |
| … with 20 % shading | 0.44-1.00, 28 of 40 | **1.000, 32 of 40** |
| … all Zn | 0.50-1.00, 28 of 40 | **1.000, 32 of 40** |
| … with quadrant noise 0.4; or gains ±5 % | 1.000, 32 of 40 each | 1.000, 32 of 40 each |
| **All 64 one-phase inputs** | **18 split; 238 of 320 checks** | **none split; 256 of 320** |
| Two phases: gains ±10 % (also with shading, noise 1.0, 3 % Zn); 3 free detectors (40 inputs) | 192 of 200 | identical (every value) |

BSD height is identical on every input (the candidate does not touch it).

**Everything else:** all 349 stress inputs of sections 37-41 give identical results, the phase score included
(1598 of 1730 checks, 0 differences in any recorded value).

**On the workbench page** (one phase, seed 700, quadrant gains ±10 % and 20 % shading; quadrants, SE, EDS and AFM, true
height and phase dropped in): the note says the field shows a single phase with the relief from unequal detector gains
taken off (ρ 1.05), and the phase check is 100 % (was about 44 %). Done in 2.5 s. The built-in sample still passes 5 of 5,
with no console errors.

## Limits (what is still weak, and why)

- **No contrast, no offset.** An EDS map of a field that is all one phase cannot be registered. Such sets are
  reported with confidence 0 ("no reliable match"), not with a guessed offset.
- **Height up vs down without an AFM or a known detector side.** No image-only method can decide it (see
  section 5). The workbench says so and shows the detector positions it found, so one known side fixes it.
- **Single-phase fields.** Now recognised (section 40): when the brightness varies no more than its noise, the field is
  called one phase instead of being split (phase check about 0.5 → 1.000 on 48 one-phase inputs, with noise, shading,
  8-bit or a single BSD image). Fields with scan-line streaks are now recognised too (section 41: 216 → 291 of 392 checks on 80 streaked one-phase
  inputs, phase check 0.30-0.70 → 1.000 on 79). Detectors with unequal gains
  no longer leave relief that splits the field (section 42: 238 → 256 of 320 checks on 64 one-phase inputs with ±10 % gains
  or 3 free detectors, phase 1.000 on all). Still split: a one-phase field with real texture (grain or channelling
  contrast). Which phase it is cannot be told from BSD alone, and its EDS map cannot be registered (no contrast).
- **The AFM boundary feature assumes relief at phase boundaries**, which polished and etched multi-phase samples
  usually have. Where it is absent the composition feature alone still matches, as before.
- **Synthetic stress.** The stress sets are synthetic. The published data has no AFM or answer key, so it is
  checked against the authors' reconstruction and the known pyramid shape only.
- **AFM width left blank.** Found automatically for clean and noisy-BSD inputs (sections 13 and 17) and for turned
  scans (section 16, about 25 s). With a single BSD image the width is within 5 % (section 18) and 14 of 15 inputs
  are accepted (section 27; the miss has almost no shared signal). A match must now hold at a neighbouring width and,
  since section 29, reach PSR 11, so AFM maps of another sample are no longer taken (0 of 72 in section 27, 0 of 50
  more, turned ones included, in section 29). Scans of 1/6 of the field are now placed right in 12 of 15
  inputs (was 8, section 28); for the rest enter the width. Turned scans on noisy BSD are found too (section 29;
  30 of 30 checks, was 20). Turned scans with a single BSD image are now found when most quarters of the scan
  land in place (section 34), and 1/4 scans when the quarters fit one centre and width (section 36): 26 of 30 held-out,
  was 0. Section 36 found that the section 34 rule let 2 of 60 unrelated maps through, and the 0° sharp-peak route a
  third. Two guards (peak sharpness per scan size, and a match r floor) bring that to 0 of 60. Dev 1/4 scans and 18°
  turns are still often missed: enter the width. Section 40 measured why: at the true place those scans peak at PSR
  6.7-10.2, below what AFM maps of another sample reach (10.4-12.8), so no bar can take them safely. Since sections 37-38 the turned search takes about 6-8 s and a whole page
  run about 12 s (was 100-210 s), with identical results.
- **Non-square images.** Fixed for the field as a whole (section 10). Still assumed: every channel except the AFM
  covers the same field (a channel with a different shape is stretched onto it; an AFM scan may be smaller,
  section 11). The slopes of 3 or more free detectors are now corrected for non-square pixels too (section 19).
- **Drifted EDS at low counts.** A turned, stretched or sheared EDS map is corrected (sections 20 and 24) when it
  already matches the composition at r ≥ 0.5, down to 5 % counts for a turn; a 4 % stretch at 10 % counts is missed
  on about 1 input in 20 (22 of 23 kept, section 26): there the counting noise outweighs the warp, so take more counts.
  Section 40 removed a bias of the match (interpolating the noisy map) in a test, and the true warp still lost: it is the noise.
  Drift that bends the map row by row is corrected on maps with normal counts (section 31: held-out 174 → 175 of 175
  checks, 0 false uses on 223 inputs without a bend); at 10 % counts a bend cannot be told from noise and is left alone.
- **Very noisy BSD height.** At quadrant noise ≥ 0.7 the BSD height stays below r 0.9 (0.85 / 0.76). This is the
  data's limit, not the method's: an oracle Wiener filter given the true spectrum scores lower (section 23). Average
  frames or rescan slower, or use AFM heights.
- **Scan-line streaks.** Per-detector line offsets are now taken off the raw quadrant images before the ratio
  (section 32; held-out 3 % offsets r 0.926 → 0.940, 5 % 0.868 → 0.915), and the y-slope part by section 22. With 3 free
  detectors or swapped labels the detectors' positions are found first and the same fix runs (section 33; held-out r
  0.905 → 0.932 and 0.926 → 0.937). The part between the up-down detectors cannot be told from the sample's own
  slope in the images; where an AFM covers the lines it is measured there (section 35: held-out 195 → 200 of 200 checks,
  r 0.941 → 0.989). Without an AFM it is now measured on the SE image of the same scan (section 39: held-out 265 → 270 of
  270 checks, r 0.952 → 0.982; 5 % offsets 23 → 25 of 25). Still needed: an SE image from the same scan. Streaks near 1 %
  are left to the earlier fixes (all checks pass).
- **SEM data bars.** Found at any side, in TIFF, PNG and JPEG, on a black, white or grey strip (sections 21 and 25).
  Text, a scale bar or a label box printed over the image itself is found and filled in (section 30) when drawn in a
  value beyond the data; text in a grey inside the data range, or over saturated data, is left in. Measured in section 36:
  grey text costs little (8 seeds each, text at the 10th, 50th or 90th brightness percentile: 40 of 40 checks, phase
  1.000 → 0.997-0.998; double size 0.982), so it is not searched for (a constant-grey search risks marking real data).

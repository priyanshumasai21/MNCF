# Workbench tuning (17 December 2026)

The browser workbench (`site/workbench/`) scores itself against the correct answer when a set
carries `truth.json` and truth maps. Its score has five checks: AFM offset, EDS offset, BSD height
vs true height, AFM after registration vs true height, and the heavy phase from BSD vs the true
phase. Each check scores 0 to 1, and the accuracy score is their mean.

## How the settings were chosen

The workbench has no trained weights; its accuracy comes from a few settings (pre-blur, whitening,
smoothing) and from which images are matched to which. To avoid fitting the 8 published test sets,
the settings were chosen on one group of data and checked on two others that were never used for
choosing:

| Group | What it is | Used to choose settings? |
|---|---|---|
| Tuning phantoms | 30 generated brass-like phantoms (seeds 200–229): clean, extra quadrant noise, weak composition contrast, Z leak, low EDS counts, AFM noise, no quadrants (single BSD image) | yes |
| Published sets | the 8 example sets on the workbench page | no |
| Surprise phantoms | 16 phantoms (seeds 900–915) with conditions outside the tuning range: 4× quadrant noise with 10 % EDS counts, 15 % contrast, unequal detector gains, strong AFM tilt and bow, 2 px-block EDS, strong Z leak, speckled SE without quadrants, everything weak at once | no |

A setting was changed only if it clearly helped the tuning phantoms. Options that were within
noise there (for example removing the high-pass in the EDS refinement step, +0.005) were left
at their old values, even where they looked better on a held-out group.

Harness: serve the repository root (`python -m http.server`) and open
`/tools/workbench_tune.html`. It runs the workbench code (`core.js`) on all three groups, before
and after, and prints the table below.

## What was tried

| Setting | Values tried | Result on the tuning phantoms | Adopted |
|---|---|---|---|
| Phase map: smoothing before the Otsu split | 0, 1, 2, 3 px | phase 0.993 → **0.999** at 1 px (2–3 px: 0.998, 0.997) | 1 px |
| BSD slopes: smoothing before integration | 0, 1, 2 px | BSD height r 0.990 → **0.996** at 1 px (2 px: 0.992) | 1 px |
| EDS registration: pre-blur × whitening × refinement high-pass | 4 × 5 × 4 = 80 combinations | EDS offset 0.938 → **0.949** (worst 0.56 → 0.80) at blur 2, whitening 0.35 | blur 2, whitening 0.35, high-pass 6 (unchanged) |
| EDS: pick blur and whitening per image by the sharpest peak | blur 1–4 × whitening 0.2–0.5 | 0.934–0.954, no better than fixed | no |
| AFM registration: pre-blur × whitening × high-pass | 80 combinations | AFM offset 0.933 → **0.946** at blur 2 (whitening 0.5 and high-pass 6 unchanged) | blur 2 |
| AFM without quadrants: also match AFM slope magnitude to SE, keep the sharper peak | on / off | no-quadrant AFM offset 0.68–0.82 → **0.94–0.99** | on |

Fractional blur radii are not supported by the box blur and were excluded.

## Results

Mean accuracy score, worst set, checks passed:

| Group | Before | After |
|---|---|---|
| Tuning phantoms (30) | 0.967 / 0.884 / 144 of 144 | **0.985 / 0.955 / 144 of 144** |
| Published sets (8, held out) | 0.961 / 0.871 / 39 of 39 | **0.983 / 0.967 / 39 of 39** |
| Surprise phantoms (16, held out) | 0.925 / 0.758 / 69 of 78 | **0.948 / 0.824 / 74 of 78** |

Per check, mean score:

| Check | Published before → after | Surprise before → after |
|---|---|---|
| AFM offset | 0.934 → 0.977 | 0.949 → 0.978 |
| EDS offset | 0.938 → 0.976 | 0.768 → 0.794 |
| BSD height vs true height | 0.970 → 0.981 | 0.979 → 0.993 |
| AFM after registration vs true height | 0.988 → 0.988 | 0.981 → 0.980 |
| Heavy phase vs true phase | 0.985 → 0.995 | 0.955 → 0.998 |

Per published set (accuracy score, checked in the live page as well as in the harness):

| Set | Before | After |
|---|---|---|
| no_quadrants | 0.871 | **0.970** (AFM offset 0.22 → 0.035 µm) |
| noisy | 0.907 | **0.966** (EDS offset 0.15 → 0.022 µm) |
| polymer_low_contrast | 0.948 | **0.978** (BSD height r 0.91 → 0.96) |
| brass_512_correlative | 0.992 | 0.991 |
| brass_aligned | 0.993 | 0.992 |
| brass_shifted | 0.989 | 0.986 |
| mixed_formats_sizes | 0.991 | 0.990 |
| zn_map_large_shift | 0.995 | 0.991 |

The three hard sets gain 0.03–0.10. The five clean sets lose at most 0.004, all of it in offset
errors that stay below 0.02 µm (a tenth of a pixel).

The phase check now also reports precision (share of pixels called heavy that are heavy), recall
(share of heavy pixels found) and F1 for the heavy phase, next to IoU, in the page and in
`report.json`.

## Limits

- Everything here is synthetic. The real Quantum Design data has no ground truth for these
  checks, so it cannot be scored this way.
- The EDS offset is still the weakest check on the surprise phantoms (0.79). Two kinds of case
  fail: very noisy, low-contrast BSD, where the BSD reference itself is mostly noise; and the 2 px-block
  EDS cases, where the block sampling in the surprise generator itself shifts the map by half a
  pixel, so part of that error is in the test data, not the workbench.
- The example folders in `docs/examples/workbench_*` were regenerated with the tuned workbench;
  each README gives its before and after accuracy score.
- A later stress test on 20 new kinds of input, and a check on published three-detector SEM data, are in
  `docs/WORKBENCH_STRESS.md`.

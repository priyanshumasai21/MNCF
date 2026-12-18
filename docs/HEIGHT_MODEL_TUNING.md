# BSD height model tuning on the real FusionScope package

Data: official Challenge 1.22 package (Dropbox link in the challenge README), brass and
PS/LDPE polymer. Fields registered with the repository pipeline and exported with
`tools/extract_height_fields.py`; models tuned with `tools/tune_height_model.py`.

Every score is held-out: fit on one half of the AFM footprint and score on the other,
4 folds (left to right, right to left, top to bottom, bottom to top). r is the plane-levelled
Pearson correlation with AFM. Outlier scores are in nm on the held-out half: mean of the worst 5 %
of absolute errors, RMSE at phase boundaries (top 10 % |grad ln C|) and on steep slopes
(top 10 % AFM slope).

## Models

| Model | What it learns | Overfitting guard |
|---|---|---|
| current | repo detector-physics model: orientation, gain, ln C leak, plane (5 numbers) | fitted on the training half only |
| ridge | residual from multiscale hand features | ridge strength by CV; correction shrunk on a validation strip inside the training half |
| trees | residual, histogram gradient boosting | depth 2-4, min leaf 200-800, tree count on the validation strip, shrinkage |
| CNN | residual, small U-Net on patches | flips, dropout, weight decay, early stopping, shrinkage |
| ridge+CNN | average of the two shrunk corrections | as above |

## Clean results (mean over 4 folds)

| Field | Model | Train r | Held-out r | r per fold | Worst 5 % | Boundary | Steep |
|---|---|---|---|---|---|---|---|
| polymer broad | current | 0.713 | 0.700 | 0.54 / 0.83 / 0.81 / 0.62 | 78.9 | 35.7 | 36.5 |
| polymer broad | **ridge** | 0.740 | **0.712** | 0.56 / 0.83 / 0.82 / 0.64 | **77.1** | **33.8** | **34.3** |
| polymer broad | trees | 0.784 | 0.670 | 0.41 / 0.83 / 0.82 / 0.62 | 83.4 | 37.8 | 38.1 |
| polymer broad | CNN (2 runs) | 0.73-0.75 | 0.679-0.710 | fold 1: 0.54 or 0.41 | 80.6-81.8 | 36.2 | 37.5 |
| polymer broad | ridge+CNN | 0.748 | 0.698 | 0.49 / 0.83 / 0.82 / 0.65 | 78.4 | 34.7 | 35.7 |
| polymer fine | current | 0.386 | 0.366 | 0.53 / 0.03 / 0.32 / 0.60 | 40.4 | 24.4 | 24.6 |
| polymer fine | ridge | 0.433 | 0.326 | 0.31 / 0.03 / 0.36 / 0.60 | 39.0 | 23.1 | 23.6 |
| polymer fine | trees | 0.545 | 0.342 | 0.28 / 0.12 / 0.41 / 0.55 | 39.5 | 24.0 | 24.5 |
| polymer fine | CNN (2 runs) | 0.45-0.48 | 0.387-0.390 | 0.49 / 0.04-0.06 / 0.40-0.43 / 0.60 | 39.3-39.4 | 23.8 | 24.3 |
| polymer fine | ridge+CNN | 0.453 | 0.356 | 0.35 / 0.04 / 0.42 / 0.61 | 38.9 | 23.1 | 23.7 |
| brass | current | 0.653 | 0.643 | 0.67 / 0.75 / 0.43 / 0.73 | 70.8 | 37.5 | 47.9 |
| brass | ridge | 0.665 | 0.642 | 0.67 / 0.75 / 0.43 / 0.73 | 70.3 | 36.9 | 47.6 |
| brass | trees | 0.715 | 0.648 | 0.68 / 0.75 / 0.43 / 0.73 | 70.1 | 37.0 | 47.1 |
| brass | CNN | 0.69-0.71 | 0.619-0.642 | fold 3: 0.33 or 0.43 | 71.2-72.0 | 37.4 | 47.7 |
| brass | ridge+CNN | 0.692 | 0.645 | 0.66 / 0.75 / 0.44 / 0.73 | 70.9 | 37.0 | 47.7 |

## Stress tests (held-out r / worst 5 % in nm)

Noise is added to the held-out quadrants only (models trained on clean data). AFM shifts
misregister the AFM before fitting. Binning bins everything and refits. The CNN is skipped
when binning leaves too few training patches.

| Field | Condition | current | ridge | trees | CNN |
|---|---|---|---|---|---|
| brass | noise x2 | 0.643 / 70.7 | 0.637 / 70.2 | 0.649 / 70.0 | 0.646 / 71.6 |
| brass | noise x4 | 0.624 / 70.6 | 0.606 / 70.6 | 0.628 / 70.1 | 0.590 / 73.8 |
| brass | AFM shift 0.25 µm | 0.630 / 72.2 | 0.626 / 72.2 | 0.631 / 74.5 | 0.614 / 73.0 |
| brass | AFM shift 0.5 µm | 0.577 / 78.6 | 0.579 / 78.1 | 0.590 / 79.9 | 0.564 / 77.7 |
| brass | AFM shift 1.0 µm | 0.351 / 101.8 | 0.393 / 99.9 | 0.362 / 109.6 | 0.354 / 104.1 |
| brass | bin 2x | 0.643 / 70.5 | 0.612 / 73.0 | 0.638 / 69.7 | 0.584 / 73.1 |
| brass | bin 4x | 0.635 / 70.1 | 0.589 / 71.9 | 0.630 / 70.3 | skipped |
| polymer broad | noise x2 | 0.649 / 80.3 | **0.676 / 77.6** | 0.624 / 85.5 | 0.658 / 83.2 |
| polymer broad | noise x4 | 0.580 / 87.7 | **0.614 / 83.0** | 0.564 / 93.2 | 0.590 / 90.5 |
| polymer broad | AFM shift 0.25 µm | 0.654 / 78.3 | 0.662 / 80.2 | 0.636 / 80.0 | 0.665 / 78.1 |
| polymer broad | AFM shift 0.5 µm | 0.591 / 80.8 | 0.609 / 78.8 | 0.591 / 80.0 | 0.627 / 78.5 |
| polymer broad | AFM shift 1.0 µm | 0.434 / 90.9 | **0.510 / 82.6** | 0.476 / 90.7 | 0.444 / 91.4 |
| polymer broad | bin 2x | 0.712 / 82.3 | 0.717 / 81.0 | 0.660 / 88.0 | skipped |
| polymer broad | bin 4x | 0.718 / 84.2 | **0.734 / 79.3** | 0.673 / 87.4 | skipped |
| polymer fine | noise x2 | 0.345 / 40.6 | 0.311 / 39.2 | 0.327 / 39.9 | 0.338 / 38.9 |
| polymer fine | noise x4 | 0.301 / 41.2 | 0.271 / 40.2 | 0.263 / 42.3 | 0.331 / 39.2 |
| polymer fine | AFM shift 0.25 µm | 0.285 / 40.4 | 0.302 / 39.0 | 0.264 / 41.8 | 0.309 / 39.4 |
| polymer fine | AFM shift 0.5 µm | 0.111 / 42.0 | 0.161 / 41.6 | 0.134 / 43.7 | 0.105 / 42.1 |
| polymer fine | AFM shift 1.0 µm | 0.103 / 41.9 | 0.078 / 41.7 | 0.104 / 42.4 | 0.132 / 41.6 |
| polymer fine | bin 2x | 0.367 / 40.2 | 0.313 / 39.0 | 0.337 / 38.7 | skipped |
| polymer fine | bin 4x | 0.342 / 39.4 | 0.272 / 38.9 | 0.271 / 38.3 | skipped |

## Why the weak fields fail (diagnosis)

* Long wavelengths: on the fine field the model's height above about 60 px (2.4 µm) is
  anti-correlated with AFM (r -0.76 and -0.84 on two folds); agreement comes from 3-60 px.
* Quadrant orientation picked on one half flips on the other in 4 of 12 folds.
* Halves are not alike: on the failing fine fold even the model refitted on the test half
  itself reaches only r 0.04, so the left of the fine field has little SEM-AFM relationship.
* It is not AFM drift: a smooth (affine or quadratic) warp from local ln C / AFM shifts
  moves the AFM by 1-3 px and changes r by at most +0.02.

Also tried and rejected (held-out): a free scale-by-scale linear model (worst 5 % -20 % on
polymer broad, but one brass fold 0.43 -> 0.14), the same anchored to the physics
coefficients (one polymer broad fold 0.83 -> 0.11), and a Huber robust fit (worst 5 % -13 %
on polymer broad at equal r, but a fine fold fell to -0.53 and brass to 0.52).

## Verdict

* **Polymer broad: ridge correction.** Higher held-out r on all 4 clean folds and in 7 of 7
  stress conditions; lower worst-5 % error clean and in 6 of 7 stress conditions (e.g.
  noise x4: r 0.580 -> 0.614, worst 5 % 87.7 -> 83.0 nm; AFM shift 1 µm: r 0.434 -> 0.510).
* **Brass: keep the current model.** Nothing beats it by more than 0.01 r clean, and ridge
  and CNN lose 0.03-0.06 under binning.
* **Polymer fine: keep the current model.** The CNN lowers worst-5 % error slightly and is
  the most noise-robust there, but its r changes between training runs (seed-unstable) and
  ridge lowers r. The fine field is limited by the data (see diagnosis), not the model class.
* Trees and the CNN overfit or are unstable on this amount of data; they are not adopted.

## In the pipeline

`run_bsd_benchmark(stack, ridge_correction=True)` adds the ridge residual on top of the
default held-out height method (`physics_lnC`: per-phase quadrant response model + ln C
leak, the map stored as `z_bsd_best_nm`). `src/pipeline.py` switches it on for
`("ps_ldpe", "broad_area")` only (`RIDGE_CORRECTION_FIELDS`). Even there it is kept only
if, on 4 halves of the AFM footprint (`footprint_folds`), it beats the default map in both
mean held-out RMSE and r; otherwise the field keeps the default map and a note says why.
The final correction is fitted on all AFM pixels with the folds' median ridge penalty and
shrink, and is stored as `z_bsd_ridge_nm`; its metrics are `ridge` and `ridge_corrected`.

The tuning runs above used the earlier gain + ln C model as the base. The default method
has since improved, so the ridge was re-checked on top of it (real package, 4-fold
held-out, `run_bsd_benchmark(..., ridge_correction=True)`):

| Field | Pipeline setting | r default -> + ridge | RMSE default -> + ridge (nm) | Kept |
|---|---|---|---|---|
| polymer broad | on | 0.688 -> 0.696 | 29.17 -> 29.11 | yes |
| polymer fine | off (run for reference) | 0.315 -> 0.314 | 12.34 -> 12.07 | no (r lower) |
| brass | off (run for reference) | 0.718 -> 0.707 | 22.38 -> 22.23 | no (r lower) |

For reference, the earlier gain + ln C base on the same folds: polymer broad 0.699 / 30.55 nm,
fine 0.270 / 12.35 nm, brass 0.645 / 21.73 nm. The default method is better on brass
(+0.07 r) and fine (+0.05 r) and has lower RMSE on polymer broad. The stress tests were
not re-run on the new base.

## Height uncertainty (σ) on held-out halves

The external results report (repo at 31c8910) found the per-pixel σ of the BSD height too
narrow on the real polymer fields: the ±1σ band held 55 % of errors instead of 68 %, the
±2σ band 83 % instead of 95 %, ENCE 0.77, and σ did not rank the errors (Spearman 0.02).
On the broad field the error scale also changed between the two halves (9 nm vs 55 nm).

**What changed (`src/uncertainty.py`, `LocalErrorModel`, now the default with enough AFM):**

- σ = max(c · regional relief, exp(β·f)). The first term moves with the relief of the BSD
  height (std in a window of 1/8 of the field), so a half with 5× the relief gets 5× the σ.
  The second term is a heteroscedastic (Gaussian-NLL) fit on three features: composition
  edge strength, slope of the BSD height and distance to the nearest phase boundary, where
  the report found the worst fine-field errors.
- Both are fitted on cross-fitted errors only: the AFM pixels are cut in half along x and
  along y, the gain is fitted on one half and the error is taken on the other (4 splits).
  One split direction alone missed the relief change along the other axis (broad 68 %
  coverage 58 % instead of 65 %).
- The relief scale c is the RMS error / RMS relief per split, geometric mean over splits,
  so a flat region or one split with a wrong gain does not set the scale.
- Band multipliers k68 / k95 are split-conformal quantiles of |e|/σ, taken per split and
  then the largest (`K_MODE = "max"`). A test half far from the training half behaves like
  the worst split, not the average: pooled quantiles gave 65 % / 89 % (broad) and
  63 % / 93 % (fine), the mean over splits 66 % / 87 % and 64 % / 93 %.

**Held-out result** (`python tools/sigma_heldout.py <fields>`, AFM on one spatial half,
scored on the other, mean of 4 folds; prior = the earlier default):

| Field | Method | 68 % band | 95 % band | ENCE | Spearman | RMSE trusted / flagged (nm) |
|---|---|---|---|---|---|---|
| polymer broad | prior | 0.51 | 0.84 | 1.09 | 0.06 | 26.1 / 31.8 |
| polymer broad | **local** | **0.76** | **0.93** | **0.61** | **0.17** | **22.3 / 33.4** |
| polymer fine | prior | 0.67 | 0.95 | 0.45 | 0.06 | 10.7 / 13.4 |
| polymer fine | **local** | **0.71** | **0.96** | 0.47 | **0.32** | **6.9 / 14.7** |
| broad, AFM shifted 0.25 µm | prior / local | 0.56 / 0.91 | 0.87 / 0.99 | 0.94 / **0.43** | 0.08 / **0.20** | |
| fine, AFM shifted 0.25 µm | prior / local | 0.63 / **0.72** | 0.94 / **0.96** | 0.48 / **0.43** | 0.10 / **0.32** | |

"Trusted" is the third of pixels with the lowest σ. On the fine field those pixels now
have half the error of the rest (6.9 vs 14.7 nm); before, the split barely separated them
(10.7 vs 13.4 nm). The 68 % trusted half width is 7.5 nm on the fine field (realistic, per
the report: ±6 nm; before: ±3.6 nm, too narrow). With the AFM shifted the broad bands are
wider than needed (91 % in the 68 % band): the worst-split rule errs on the safe side.

**Shifted area: flag it, widen it, measure it.** One broad-field fold (AFM on the top
half, scored on the bottom) covered only 45 % at the 68 % band. Diagnosis
(`python -I` scratch scripts, same folds):

- The bottom half has 4× the BSD relief of the top (24 vs 6 nm) and 4× the error
  (37 vs 9 nm). The relief term already scales σ by that (mean σ 35 nm on the bottom), but
  inside the bottom σ ranks the errors poorly (Spearman 0.12), so the band multiplier fitted
  on the top (k68 0.83) is far below what the bottom needs (1.57).
- 90 % of the bottom error is smooth (longer than 20 px), and neither a plane nor a refitted
  gain removes it (36.7 → 36.3 nm): the bottom has height structure that BSD does not see.
  No σ fitted on the top half alone can cover it.

We tried four published remedies on all 8 polymer folds:

| Remedy | Source | Broad T→B 68 % / 95 % | Effect elsewhere |
|---|---|---|---|
| none (worst-split conformal) | normalized split conformal, Lei et al., JASA 2018 | 0.45 / 0.77 | |
| weighted conformal, classifier density ratio | Tibshirani, Barber, Candès & Ramdas, NeurIPS 2019; GeoConformal, arXiv 2412.08661 | 0.43 / 0.74 (17 % infinite bands) | narrower bands; 68 % band under 0.68 on 4 of 8 folds |
| + ensemble spread (epistemic + aleatoric) | Lakshminarayanan et al., NeurIPS 2017 | 0.49 / 0.81 | broad B→T band doubles (31 → 62 nm) |
| Gaussian floor on k | | 0.50 / 0.78 | fine bands 50–60 % wider |
| **applicability domain (adopted)** | OECD QSAR principle 3; Tropsha 2010 | **0.50 / 0.81, and the area is flagged** | no change on unshifted folds |

Weighted conformal fails here because it needs calibration errors that resemble the target;
the top half has none that look like the bottom. What the data does show, without any AFM
on the target, is that the target is out of range. `LocalErrorModel` now stores the 99th
percentile of the regional relief seen in its cross-fit calibration errors
(`relief_cal_nm`, `EXTRAP_QUANTILE`). Pixels beyond it are marked `extrapolated`. (σ was first widened there by
(relief / limit)^0.5; that over-covered the flagged pixels and was replaced, see the update
below.) `HeightUncertainty.extrapolated`,
`summary()["extrapolated_fraction"]` and `roi_height_uncertainty(...)["extrapolated_fraction"]`
carry the flag, and a note asks for an AFM frame when 5 % or more of the field is flagged.

| Fold | Flagged | RMSE flagged / inside (nm) | 68 % band before → after |
|---|---|---|---|
| broad T→B | 53 % | 41.1 / 30.9 | 0.45 → 0.50 |
| broad R→L | 31 % | 70.9 / 34.4 | 0.64 → 0.66 |
| fine B→T | 26 % | 15.0 / 9.2 | 0.94 → 0.94 |
| the other 5 folds | 0 % | | unchanged |

The flag fires only on folds where the test half has more relief than the training half,
and the flagged pixels carry the larger errors in all three. Means over 4 folds are now
0.76 / 0.93 (broad) and 0.71 / 0.96 (fine). The T→B band still covers half the points
where 68 % are expected: that area needs AFM, and the tool now says so instead of
reporting a confident σ. On synthetic phantoms the new map is as good or better on coverage
and ranking, except Nb3Sn ranking (Spearman 0.45 vs 0.6 for the prior map). The earlier map is still
available as `self_calibrate="prior"`.


### Update: spread σ around the flagged area instead of widening it

Scored on all 12 held-out halves of the three real fields (brass, polymer broad and fine)
with the interval score (Gneiting & Raftery 2007) at the 68 % and 95 % bands:

* the (relief / limit)^γ widening over-covered the flagged pixels (pixel-weighted 0.83 / 0.97
  at γ = 0.5, 0.71 / 0.94 at γ = 0); leave-one-field-out chose γ = 0 on every field
  (`EXTRAP_GAMMA = 0`);
* the under-covered pixels sit beside the flagged area. 84–89 % of the error variance on the
  failing folds is above 15 px (low-frequency integration error). Smoothing σ² of *all*
  pixels (L = 10–150 px) cost interval score on every field and was rejected. Spreading σ² of
  the *flagged* pixels only over the relief window (1/8 of the field) and taking the larger σ
  (`spread_from_extrapolated`) improved it:

| Field | interval score | worst fold 68 % / 95 % | ENCE |
|---|---|---|---|
| Brass | 316 → 286 | 0.55 / 0.76 → 0.71 / 0.90 | 0.66 → 0.50 |
| Polymer broad | 380 → 337 | 0.50 / 0.81 → 0.60 / 0.84 | 0.61 → 0.51 |
| Polymer fine | 134 → 133 | unchanged | 0.48 → 0.47 |

The neighbouring windows (100 and 150 px) give the same picture, so the result does not
hinge on the exact length. A length estimated from the training half's residual
correlation was tried too: on the two hardest folds the training half is flat (8–11 px),
so it misses exactly where it is needed. Synthetic phantoms: under 0.3 % change.


## Update: checked against an external held-out report (17 Dec 2026)

A team results report (Colab, repo at 31c8910, 4 held-out halves) found that no learned
model (U-Net, physics + network hybrid, tuned hybrid, 5-member ensemble) beats the physics
model beyond the fold spread, that AFM line cleaning changes nothing, and that a
brass-calibrated physics model gets the polymer relief the right way round with no
polymer AFM. Each idea was re-tested here on the current model:

| Idea from the report | Held-out result here | Shipped |
|---|---|---|
| Quadrant orientation transfers between fields of one detector | With no AFM the default orientation gave polymer r −0.48 (broad) / −0.26 (fine); the orientation learned on brass gives +0.48 / +0.26, the same as the polymer's own AFM choice | Yes: `orientation_prior` in the pipeline, `FUSIONSCOPE_QUADRANT_ORIENTATION` |
| σ from a learned error model with ln C features | Current σ already ranks fine-field errors better (Spearman 0.32 vs the report's 0.24) and covers 71 % / 96 % (report 64 % / 89 %). Adding ln C: fine interval score −0.2 % / −1.7 %, broad +0.0 % / +2.2 %, brass σ explodes outside its range; ln C + phase mixing: fine 95 % −7 %, broad +6 % / +9 % | No |
| Learned height models, AFM cleaning | Report: ties the physics model within the fold spread | No (nothing to gain) |


## Update: tuning the settings of the default height model (18 Dec 2026)

`physics_lnC` had five settings never tuned: AFM slope smoothing (σ 1.5 px), ln C
smoothing (1 px), the phase threshold (4 robust σ), the quadratic quadrant response, and
no long-wavelength cutoff. One at a time, mean held-out r over 4 halves
(brass / polymer broad / polymer fine; default 0.718 / 0.688 / 0.315):

| Setting | Best value per field | Verdict |
|---|---|---|
| AFM slope smoothing 0.75 / 1.5 / 3 px | 3 px: 0.751 / 0.721 / 0.308 | helps two fields, hurts fine: kept at 1.5 |
| ln C smoothing 0 / 1 / 2 / 4 px | flat around 1 px; 0 px loses 0.06-0.09 on polymer | kept at 1 |
| phase threshold 3 / 4 / 6 / one phase | one phase: brass +0.04, broad RMSE 29.2 -> 34.4 nm | kept at 4 |
| quadratic response off | brass +0.01, broad -0.04 | kept on |
| Tikhonov cutoff ∞ / 1 / 0.5 / 0.25 field widths | 0.5: 0.780 / 0.702 / 0.380, better on all three | adopted, chosen per field |

Choosing settings jointly per field from a validation strip inside the training half was
noisy (different picks per fold, broad RMSE 29.2 -> 32.5 nm): rejected. A fixed cutoff of 0.5
(picked leave-one-field-out for every field) cut synthetic brass from r 0.989 to 0.934,
where slopes are accurate and the long wavelengths are real: rejected. Adopted: each
calibration picks the cutoff by a 2-fold cross-check inside its own pixels (halves along x
and y, each way round), and keeps no cutoff unless one wins.

| Field | r before -> after | RMSE nm before -> after | Cutoff per fold |
|---|---|---|---|
| brass | 0.718 -> 0.760 | 22.4 -> 20.5 | 0.5, 0.5, none, 1 |
| polymer broad | 0.688 -> 0.692 | 29.2 -> 26.5 | 1, 0.5, none, 0.5 |
| polymer fine | 0.315 -> 0.373 | 12.34 -> 12.34 | 0.25, none, 0.5, none |
| synthetic brass (2 fields) | 0.989 / 0.992 unchanged | 0.53 / 0.50 unchanged | none |
| synthetic polymer | 0.984 -> 0.982 | 2.35 -> 2.47 | one split picks 1 |

Requiring the cutoff to win by 0.01 in r removes the fine-field gain, so no margin is used.
In the pipeline's own 2-fold check (`evaluate.py --data`): brass 0.749 -> 0.756, broad
0.784 -> 0.788 (RMSE 28.7 -> 27.3 nm), fine 0.253 -> 0.252; all 14 checks pass per sample.
The extra quadrant fits roughly double the real-data runtime (polymer 160 -> 350 s).


## Tried and rejected: σ on the default height (18 Dec 2026)

The σ tool calibrates error bars for its ensemble reference height, not for `physics_lnC`.
Held-out halves of the real fields (`SIGMA_HEIGHT` switch, 4 folds; interval score at
68 % / 95 %, coverage of the worst fold):

| Field | Height r ensemble -> physics | Interval score 68 % | 95 % | Worst fold 68 % / 95 % |
|---|---|---|---|---|
| brass | 0.630 -> 0.760 | 95.6 -> 80.5 | 190.5 -> 194.2 | 0.71 / 0.90 -> 0.58 / 0.76 |
| polymer broad | 0.701 -> 0.692 (RMSE 30.2 -> 26.5 nm) | 112.4 -> 97.4 | 224.1 -> 191.3 | 0.60 / 0.84 -> 0.58 / 0.83 |
| polymer fine | 0.229 -> 0.371 | 38.1 -> 38.0 | 94.7 -> 98.0 | 0.55 / 0.88 -> 0.51 / 0.86 |

Taking the relief scale from the worst cross-fit split instead of the geometric mean made
it worse everywhere (fine 95 % interval score 98 -> 223). On the synthetic phantoms (2 seeds,
96 and 192 px) the physics-height σ was unstable: RMSE / RMS σ 0.19-0.24 on one polymer
case (4-5× too wide) and 2.3-3.1 on one brass and one Nb3Sn case, against 0.42-1.62 for
the ensemble σ; the physics height itself was worse on two phantoms (brass 96 px seed 0:
RMSE 0.59 -> 1.83 nm). The per-phase quadrant model is fitted on cross-fit quarters of the
AFM area, where it is more data-hungry than the 3-number ensemble fit, so cross-fit errors
misstate its final error. The ensemble height stays the reference for σ; the gap is listed
in the README limitations.


## Robustness to other inputs: stacking the plain height (18 Dec 2026)

`tools/stress_inputs.py` renders brass, PS/LDPE and Nb3Sn phantom fields, changes one
thing about the input and scores the default height on held-out AFM halves (2 seeds each).
The weak cases were the ones where the quadrant model's AFM-slope fit is poor, while the
plain Frankot-Chellappa height (which needs only a gain) holds up. Candidates, chosen per
field by the inner cross-check that already picks the cutoff:

| Candidate | Synthetic mean Δr (46 cases) | better / worse | worst | Real r brass / broad / fine |
|---|---|---|---|---|
| before | - | - | - | 0.760 / 0.692 / 0.373 |
| + slope smoothing (σ 1 or 2 px) | +0.0008 | 14 / 11 | -0.037 | 0.760 / 0.701 / 0.373 |
| + plain FC + ln C as an alternative | mixed | - | -0.038 | 0.760 / 0.701 / 0.352 |
| + stack (physics + plain FC), no margin | +0.0051 | 22 / 5 | -0.019 | 0.760 / 0.692 / 0.343 |
| **+ stack, margin 0.01 (adopted)** | **+0.0044** | **14 / 0** | **-0.001** | **0.760 / 0.692 / 0.373** |
| + stack, margin 0.02 | +0.0035 | 12 / 0 | -0.001 | 0.760 / 0.692 / 0.373 |

Largest gains with the adopted rule: brass low relief (×0.3) 0.865 -> 0.895, brass 3×
composition leak 0.894 -> 0.929, brass weak topographic contrast 0.900 -> 0.927, polymer
AFM on 30 % of the field 0.957 -> 0.989 (RMSE / AFM rms 0.26 -> 0.15), brass AFM 2 px off
0.926 -> 0.941, Nb3Sn AFM 2 px off 0.889 -> 0.905. Still weakest: polymer BSD with 10× noise
(r 0.09, the plain height fails too) and brass with all detector artefacts together (0.89).
A detector-saturation case first scored r 0.19 on Nb3Sn; the cause was the phantom's steep
edges driving quadrant signals below zero into the saturation formula's pole. With signals
clipped at zero, as a detector gives, it scores 0.98.

## Tried and rejected: detector faults, very high noise, EDS as a height cue (18 Dec 2026)

The stress sweep's weakest cases after stacking were brass with all detector artefacts
(r 0.89) and polymer BSD with 10× noise (r 0.09). One artefact at a time (brass, 2 seeds):
gain 0.982, vignetting 0.956, channelling 0.923, charging 0.924, against 0.986 clean. On
clean brass the ln C leak term is what lifts r from 0.93 (plain slopes) to 0.99. Channelling
(grain yield) and charging (line offsets) are common to all four quadrants, so they cancel in
the slopes, but they swamp brass's small composition contrast in the BSD composition map the
leak term is built from, and the term stops helping (0.93). The slope part is unaffected.

| Tried | Result | Kept |
|---|---|---|
| Remove per-line offsets common to all quadrants (destripe) | brass charging 0.924 -> 0.926; Nb3Sn clean 0.978 -> 0.752 (its bands run along the lines) | no |
| Leak basis from EDS Zn / (Cu + Zn), real brass, 4 folds | r 0.760 -> 0.741-0.748 | no |
| ln(EDS total counts) as an extra height basis, real brass | always on: r 0.760 -> 0.767-0.774, RMSE 20.5 -> 18.9-19.3 nm, but one fold 0.51 -> 0.45; chosen per field by the inner check: r 0.744-0.765 (the check picked the fold where it hurts) | no |
| Stronger slope smoothing (4-12 px) for 10× BSD noise | best setting chosen in hindsight r 0.43 (polymer); the best setting jumps between 4 and 8 px and cutoff 0.5 and 0.25, so an inner check cannot pick it | no (superseded: smoothing the quadrants before the quadrant model, chosen per field, and a flat-field fix reach 0.75; see the next section) |

The EDS total-count term is physically plausible (the X-ray take-off angle and shadowing
depend on the local slope) and is the most promising lead, but only one real field has EDS on
the AFM area and the synthetic EDS carries no topography, so it cannot be validated yet.

## Noisy BSD: smoothing chosen per field, and a flat-field fix (18 Dec 2026)

The weakest stress case left was polymer BSD with 10× noise (r 0.09). Two causes, both fixed.

**1. A bug in the flat-field step.** `flat_field` fitted each quadrant's share `Q_i / ΣQ`. With
noise comparable to the signal, `ΣQ` comes close to zero at some pixels, the share explodes
(values to −3000), the fitted shading crosses zero and up to 44 % of pixels came out NaN. On
one seed the held-out r was 0.00. Pixels whose quadrant sum is below a quarter of the median
are now left out of the fit, and the quadrants are left uncorrected if the fitted shading is
not positive everywhere. The real package has no such pixels, so its correction is unchanged.
(Fitting `Q_i = shade · ΣQ` without dividing was tried first: it weights the bright phase,
lost the real broad polymer field its degree-2 correction and raised its held-out RMSE from
27.3 to 28.9 nm, so it was dropped.) The
flat-field choice also scores each degree at its best BSD smoothing (0, 1.5 or 3 px), so a
degree is not picked because the unsmoothed height is mostly noise.

**2. BSD smoothing chosen per field.** Per-pixel BSD noise is integrated into the height.
Smoothing the quadrants first helps noisy fields (polymer 10× noise, fixed 3 px: r 0.09 ->
0.77) but blurs sharp relief (Nb3Sn clean: 0.978 -> 0.841 at 3 px; real brass: 0.760 -> 0.743
at 2 px). So `physics_lnC` now tries 0, 1.5 and 3 px with the same inner cross-check that picks
the cutoff (halves of the calibration pixels only), and smooths only if that beats no smoothing
by `SMOOTH_MARGIN` = 0.01. The real fields are noisy per pixel (Immerkær noise estimate:
signal-to-noise ~0.8 brass, ~0 polymer), but integration already filters most of it, and the
check picks no smoothing on real brass and fine polymer in every fold.

Stress sweep (3 families × 16 input changes × 2 seeds, same seeds as before):

| | before | after |
|---|---|---|
| Polymer, 10× BSD noise | 0.092 (worst seed −0.004) | **0.746** (worst seed 0.713) |
| Polymer, 3× noise / weak topography / low relief | 0.931 / 0.939 / 0.920 | **0.960 / 0.967 / 0.947** |
| Brass, weak topography / strong leak / 3× noise | 0.927 / 0.929 / 0.950 | **0.937 / 0.937 / 0.954** |
| Mean of all 48 cases / worst case | 0.948 / 0.092 | **0.964 / 0.746** |
| Cases better / worse (> 0.005) | | 10 / 1 (Nb3Sn misregistered 2 px, 0.905 -> 0.899) |

Real package, 4 held-out halves (no flat field in this check): brass 0.760 / 20.48 nm
(unchanged), polymer broad 0.692 / 26.53 -> **0.699 / 26.08 nm**, fine 0.373 / 12.34 nm
(unchanged). Full pipeline (`evaluate.py`, 2-fold held out): brass r 0.756 / 23.16 nm
(unchanged), polymer broad 0.788 / 27.28 -> **0.797 / 27.34 nm**, fine 0.252 -> 0.253; all 14
checks pass on both samples; synthetic 55 of 55 checks pass. Cost: the inner check runs three
times, so `physics_lnC` takes about 2-3× longer.

## All listed limits, one pass (18 Dec 2026)

| Limit | What was done | Result |
|---|---|---|
| Leftover AFM-BSD offset | best in-sample shift of the default height within ±6 px | r gain 0.010 brass, 0.004 broad, 0.000 fine: not a limit, no step added |
| No AFM: height only relative | carry the plain calibration (orientation, FC gain, ln C coefficient) from the sample's best AFM field (`transfer_calibration`, `pipeline.height_prior`) | real polymer, each field from the other, scored on its own AFM: fine RMSE 13.34 (no height) -> **12.09 nm** (own AFM 11.83); broad 45.42 -> **32.77 nm** (31.53); 83-90 % of the own-AFM gain |
| σ too small on composition the AFM never saw | own conformal multiplier for pixels outside the calibration ln C range, measured inside the calibration cross-fit (Mondrian conformal) | 12 held-out folds: fine 95 % coverage on those pixels 0.58 -> **0.84**, interval score 94.7 -> **89.5**; worst-fold 95 % coverage brass 0.903 -> **0.934**, broad 0.841 -> 0.845, fine 0.882 -> 0.895; interval score +1.7 % brass, +0.4 % broad |
| Registration along a smooth band | checked: image across the band, metadata along it, σ along reported as unconstrained | a straight band carries no information along itself (aperture problem); kept as is |
| Low relief, fine polymer | checked | a model fitted on the scored half itself reaches r 0.04: data-limited |
| Live twins | not testable here | needs instrument access |

**Carrying the calibration.** The slope gain differs 4× between the polymer fields (-4.65
broad, -1.06 fine) but the ln C coefficient does not (-417 and -421 nm per unit ln C): on
polymer the height is mostly the phase step, which the composition term carries. The gain
alone gives r ~ 0. Brass has the opposite ln C sign (+137 nm), so the calibration is only
carried within one sample.

**Fixed factors rejected for σ.** One fixed multiplier for all novel-composition pixels,
chosen leave-one-field-out, picked 1 (no change) for every held-out field: brass and broad
already cover those pixels (0.98), and any widening there costs interval score (factor 3:
brass 190.5 -> 207.8, broad 224.2 -> 321.6) while it helps fine (94.7 -> 85.8). The per-field
conformal multiplier measures what each field needs instead.

**Between the calibrated phases (second pass).** Pixels inside the calibration ln C range
but in a sparse part of it (smoothed 64-bin density < 0.2 of uniform) form a second Mondrian
group (`GAP_CONFORMAL`, `composition_gap`). Pooling the four cross-fit splits gave brass
multipliers of 1.4-1.8 and widened 43 % of one held-out brass half that was already covered
(interval score 191.0 -> 224.2); each split's own multiplier varies 0.49-2.91 there. The
median over the splits keeps that fold at 1 and still finds the fine field's need (splits
1.53-2.13, median 1.75).

| Real field (4 held-out halves) | IS95 before -> after | worst-fold cov95 | between-phase cov95 (mean / worst) |
|---|---|---|---|
| brass | 193.73 -> 194.59 | 0.934 -> 0.940 | 0.957 -> 0.961 / 0.897 -> 0.897 |
| polymer broad | 225.04 -> 224.96 | 0.845 -> 0.846 | 0.958 -> 0.960 / 0.917 -> 0.921 |
| polymer fine | 89.54 -> 89.54 | 0.895 -> 0.895 | 0.863 -> **0.920** / 0.772 -> **0.817** |

Phantoms (IS68 + IS95, 4 folds, seeds 0/1): brass and PS/LDPE unchanged, Nb3Sn -0.3 % /
+2.1 %. The Nb3Sn third-phase inclusion that the AFM half misses stays under-covered (worst
fold 0.35 at 95 %): no AFM pixel measures it, so no calibration can learn its error.

## Residual AFM misalignment (19 Dec 2026)

`refine_afm_alignment` (`AFM_REFINE`): plain height (gain · FC + ln C, oriented) fitted on the
overlap; AFM warped rigidly (bilinear) to maximise its plane-levelled correlation with it on
the overlap eroded by 5 px; 5×5 integer-shift grid, then Nelder-Mead over (dy, dx, deg);
refit and repeat once. Kept when the gain is ≥ 0.003 and |shift| ≤ 0.9 · 3 px, |rot| ≤ 0.9 · 2°.

| Version | Result |
|---|---|
| unbounded search | real brass ran to 53 px / 14° (rejected by the final check only) |
| bounded, accept at the bounds | real brass stuck at 2.9 px / 2.0°: held-out r 0.756 -> **0.574**; PS/LDPE noise ×10 0.746 -> 0.727 |
| bounded, reject at the bounds (kept) | real brass / broad unchanged, fine 0.253 -> 0.262 (RMSE 12.73 -> 12.59 nm); stress 26 better, 0 worse |

Stress sweep (48 cases, seeds 0/1), held-out r: misreg 2 px Nb3Sn 0.900 -> 0.985, brass
0.947 -> 0.992, PS/LDPE 0.975 -> 0.987; rotation 1° Nb3Sn 0.961 -> 0.984, brass 0.967 ->
0.992, PS/LDPE 0.983 -> 0.992; AFM noise ×5 brass 0.951 -> 0.982; small 96 px brass 0.963 ->
0.986; low relief brass 0.901 -> 0.919. Against the true height (the warp cannot flatter
itself there): misreg Nb3Sn 0.987 -> 0.995, brass 0.991 -> 0.995, PS/LDPE 0.990 -> 0.994.
Full pipeline: all checks pass; brass 0.756 / 23.16 nm and broad 0.797 / 27.34 nm unchanged.

## Weakest stress cases after the alignment fix: tried and rejected (19 Dec 2026)

Weakest cases left (held-out r): PS/LDPE BSD noise ×10 0.746, brass all detector artefacts
0.903, brass low relief 0.919, brass noise ×10 0.929.

| Tried | Result | Kept |
|---|---|---|
| Plain FC (with / without ln C) as a candidate in the inner cross-check (margin 0.01) | artefacts brass 0.903 -> 0.901, noise ×10 brass -0.003, polymer +0.003, low relief brass +0.009; the rest within ±0.001 | no: mixed, within selection noise |
| BSD smoothing 5 px added to (0, 1.5, 3) | noise ×10 polymer 0.746 -> 0.752; 8 other cases unchanged | no: +0.006 on one case for one more full cross-check pass |

On artefacts brass every method is close (FC 0.917, linear 0.916, physics_lnC 0.903): the
loss comes from channelling and charging, which are common to all four quadrants and so
swamp the composition term (see the limitation in the README), not from the integrator.

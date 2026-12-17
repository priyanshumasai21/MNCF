# Placing the Nb3Sn 60 µm field in the 700 µm overview

The external results report (repo at 31c8910) could not place the 60 µm wire field in the
700 µm overview: NCC with rotation found a six-fold ambiguity near 20° mod 60°, and the
candidate positions disagreed by 150–190 µm. The package metadata explains why the saved
coordinates cannot settle it: the 60 µm field (session Wire10) and the overview (session
Wire11) are separate experiments, and it says not to register them "without additional
evidence". This method supplies that evidence from the images.

![placement](figures/wire_placement.png)

*Left: the placed field (red) on the overview. Middle: the overview there, rotated back by
19.5°. Right: the 60 µm SE field at the overview's pixel size.*

## Why matching was ambiguous

The filament pack is a hexagonal lattice of about 600 sub-elements, each about 17 µm
across. The 60 µm field holds about 3 × 3 of them. Matched at the sub-element scale (what
an overview at 0.7 µm/px shows most strongly), every lattice site and every 60° turn looks
alike. Our own coarse search reproduces the report: best NCC 0.645 against 0.614 for a
different site, at angles 20°, 76°, 136°, 318° (one family, 60° apart).

## What breaks it

Inside each sub-element the filaments are not arranged the same way, and the gaps and
cracks between sub-elements vary. The overview SE resolves single filaments (about 4 px).
`src/overview_placement.py`:

1. **Coarse:** band-pass at the sub-element scale, masked NCC (Padfield 2012, circular
   template mask) over all rotations and both mirror states. The six best angles per
   mirror state become candidates.
2. **Fine:** band-pass at the filament scale (σ 0.5–2 px), search the candidate angles
   ± 4° in 0.5° steps and pixel size ± 8 % (the two sessions need not share a calibration).
3. **Checks before the pose is accepted:**
   - z-score of the best site against the other distinct peaks ≥ 5;
   - NCC margin over the runner-up ≥ 0.05;
   - each quarter of the field, searched alone over the whole overview and every
     candidate angle, lands within 3 µm of where the full pose puts it (≥ 3 of 4).

   If any check fails the result is `"ambiguous"` with the candidate list, not a position.

## Result (`python tools/place_wire_field.py <.../Superconducting_Wire/AFM_SEM_EDS>`)

| | Value |
|---|---|
| Status | **placed** |
| Field centre in the overview | x 242.2 µm, y 319.9 µm from the top-left corner (px 346, 457) |
| Rotation | 19.5° (no mirror) |
| Pixel-size ratio (field / overview) | 1.02 |
| NCC best / runner-up | 0.465 / 0.383 (runner-up is another site, at 199.5°) |
| z against the other peaks | 8.9 (runner-up 2.8) |
| Quarters landing on the predicted point | **4 / 4** (errors 0.42, 0.42, 0.79, 0.85 µm) |
| Runtime | about 4 min on a laptop |

The same pose comes out with three different filament-scale filters (σ 2/0.5, 3/0.6,
4/0.8 px): 19.5–20°, within 1 px. With the overview crop rotated back by 19.5°, it matches
the field at NCC 0.46; at the runner-up site it scores 0.08.

The saved coordinates put the field centre 268.0 µm from the overview's left edge; the
image match gives 242.2 µm, 26 µm apart. In y the two sessions' origins are not
comparable at all, as the metadata warns.

**What does not help:** the overview EDS maps (Nb, Cu, Sn) at 0.7 µm/px show only the
sub-element lattice. At the 20 candidate poses they score 0.64–0.79 with the true pose not
ranked first, so they cannot confirm or refute the placement. The SE fingerprint is the
evidence.

## In the pipeline

- `python tools/place_wire_field.py <dir> --save` records a verified pose in
  `src/known_placements.json`, keyed by the SHA-256 of both SE files.
- The package loader (`src/fusionscope_package.py`) nests the 60 µm field under the
  overview only when a pose exists for exactly these files. The evidence reads "image
  placement (SE filament fingerprint, z 8.9, 4/4 quarters agree); saved coordinates are
  from another session". With no matching pose the overview stays a separate experiment,
  as before. Loading stays fast (0.24 s): the 4-minute search is not repeated.
- Registration (`align_sample`) starts from the pose and refines only the shift, on the
  footprint the pose gives. There is no wide search, which could jump to a look-alike
  lattice site, and no translation-only second route. The refinement moved 0.48 µm. The
  confidence comes from the placement checks: min(1, z/10) × quarters/4 = 0.89.
- The placed field keeps its own frame (`SampleAlignment.frame_links`), so everything inside
  it registers exactly as before: nested 20 µm AFM 0.99, 60 µm AFM 0.93, EDS 0.63. An
  earlier attempt moved the whole Wire10 subtree into the overview's rotated frame, and
  those registrations fell to 0–0.1.
- `build_stack` pulls layers across the link. The 60 µm stack carries the overview's SE /
  EDS (SE@overview_700um correlates with the 60 µm SE at 0.41 after band-pass, coverage
  100 %). The overview stack carries the 60 µm layers at their placed footprint (centre px
  457.1, 346.6; correlation with the overview SE 0.69).
- `evaluate.py --samples nb3sn` on the real package passes 14/14 checks. The report's
  hierarchy and registration table show the placement: rotation 19.5°, confidence 0.89.

## Tests

`tests/test_overview_placement.py` checks that `pull_matrix` inverts the pose point by
point (with and without mirror), and that the loader nests the field only for a cached pose
whose hashes match (and keeps its own frame after `align_sample`). It also builds a
synthetic wire: a hexagonal lattice of sub-elements made of filament dots.

- When each sub-element has its own filament arrangement, the field is placed within 1.5 px
  and 1°, and all quarters agree (z 19.6).
- When every sub-element is identical (a perfect lattice), the result must be
  `"ambiguous"`: z 2.2, margin 0.002, 1 of 4 quarters agreeing.

## Limits

- The method needs structure that is not periodic, here resolved filaments and irregular
  gaps. On a field that shows only the lattice, it reports ambiguous.
- It is a rigid pose (shift, rotation, mirror, scale). Distortion between the two sessions
  is not modelled; the quarter errors (under 1 µm) suggest it is small here.
- The pose is fixed once per pair of files. A changed file (different SHA-256) drops
  the link until the tool is re-run with `--save`.

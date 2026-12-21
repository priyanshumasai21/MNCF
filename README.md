# Find It, Measure It — AI-Guided Correlative Microscopy

Submission for **Challenge 1.22** (Quantum Design USA), *Machine Learning for Microscopy
Hackathon 3*, Dec 15–17 2026.

**Team MOBLANDS:** Roofa Hafeez, Priyanshu Bhatia, Arshitha Rajkumar, Samiya. **Demo video:** [captioned](docs/video/MOBLANDS_demo_captioned.mp4) · [without captions](docs/video/MOBLANDS_demo_clean.mp4) · [script](docs/VIDEO_SCRIPT.md)

**Website:** [https://priyanshumasai21.github.io/MNCF/](https://priyanshumasai21.github.io/MNCF/) · **Try it on your own data in the browser:** [Workbench](https://priyanshumasai21.github.io/MNCF/workbench/) (upload SE / BSD / EDS / AFM images, download registration, BSD height and a measurement plan; files stay in your browser) · **Test inputs:** seven ready-made sets on the workbench page, more with `python tools/make_test_inputs.py`, image prompts in [docs/TEST_INPUT_PROMPTS.md](docs/TEST_INPUT_PROMPTS.md) · **Example outputs:** workbench runs on [the 512 px brass set](docs/examples/workbench_brass_512/), [the standard shifted brass set](docs/examples/workbench_brass_shifted/), [the aligned brass control](docs/examples/workbench_brass_aligned/), [the low-contrast polymer set](docs/examples/workbench_polymer_low_contrast/), [the noisy set](docs/examples/workbench_noisy/), [the Zn-map large-shift set](docs/examples/workbench_zn_map_large_shift/), [the mixed formats and sizes set](docs/examples/workbench_mixed_formats_sizes/) and [the no-quadrants set](docs/examples/workbench_no_quadrants/) (report, region plan, figures and the full results bundle for each)

The aim is an evidence-based correlative workflow for SE, 4-quadrant BSD, EDS and
AFM/FIRE data. Across the Cu-Zn brass, PS/LDPE and Nb3Sn datasets it should:

1. **find** features worth measuring,
2. **decide** whether image contrast comes from *composition* (Z) or *surface shape*
   (BSD photometric stereo benchmarked against AFM), and
3. **recommend the next measurement**: where, with which modality, and why the slower
   measurement is (or is not) worth it.

> Status: **all three steps are implemented and tested** (214 tests), and the
> pipeline **runs on the official Quantum Design FusionScope package** (brass,
> PS/LDPE, Nb₃Sn wire; see [Results on the real data](#results-on-the-real-quantum-design-data)).
> The data itself is not redistributed here. Numbers with ground truth come from
> seeded synthetic phantoms (see [Results](#results-on-synthetic-ground-truth)).

---

## Repository layout

```
MNCF/
├── README.md
├── requirements.txt / environment.yml / pyproject.toml
├── inspect_dataset.py          # CLI: channels, units, bounds, hierarchy, missing channels
├── app.py                      # Streamlit + Plotly dashboard
├── evaluate.py                 # headless end-to-end run + checks + ground-truth benchmark
├── src/
│   ├── data_loader.py          # CorrelativeSample / Field / Channel / ScanRegion
│   ├── fusionscope_package.py  # reader for the official FusionScope hackathon package
│   ├── synthetic.py            # physically consistent phantoms (+ injected stage errors)
│   ├── registration.py         # metadata init → phase corr/NMI → affine → TPS; confidence
│   ├── bsd_geometry.py         # 4Q-BSD composition + Frankot-Chellappa/Poisson height vs AFM
│   ├── feature_planner.py      # ROI detection, uncertainty, information gain vs cost
│   ├── agent_copilot.py        # Claude + Valency MCP grounding, reports, offline mode
│   ├── pipeline.py             # load → align → resample → benchmark → plan (shared)
│   ├── closed_loop.py          # plan → acquire → re-plan against hidden ground truth
│   ├── learn_values.py         # fit action values from closed-loop runs (opt-in)
│   ├── twin_adapter.py         # DTMicroscope AFM + EDMORE SEM twins for the loop; routing
│   ├── twin_loop.py            # whole closed loop scored against the SPM twin's surface
│   └── viz.py                  # palette + static figures
├── tests/                      # loader, registration, BSD, planner, co-pilot, evaluate
├── models/                     # learned_action_values.json
├── data/                       # datasets go here (git-ignored) — see data/README.md
└── reports/                    # <sample>_report.md, <sample>_metrics.json, figures
```

## Quick start

```bash
conda env create -f environment.yml && conda activate mncf   # or: pip install -r requirements.txt
python inspect_dataset.py --demo            # synthetic data, no download needed
python inspect_dataset.py data/ -v --stats --json reports/inspection.json
pytest                                       # 214 tests
python evaluate.py --offline                 # data/ if present, else synthetic; exit 1 on failure
streamlit run app.py                         # dashboard
```

`inspect_dataset.py` exits with status 1 if any expected channel is missing, so it can
be used as a CI gate.

## Step 1 — Unified ingestion (`src/data_loader.py`)

```python
from src.data_loader import load_all_samples, element_map_from_si
samples = load_all_samples("data/")
wire = samples["nb3sn"]
print("\n".join(wire.hierarchy_lines()))
# overview_700um (700 µm, 9 ch)
#     └── correlated_60um (60 µm, 6 ch)  [absolute coordinates (contained)]
#         └── nested_afm_20um (20 µm, 2 ch)  [explicit metadata]
afm = wire.get("AFM_height", field_id="nested_afm_20um")
z_nm = afm.data_as("nm")            # units are kept as exported; convert on request
x_um, y_um = afm.coords_um()        # pixel-centre coordinates in the stage frame
```

### Data model

| Object | Holds |
|---|---|
| `CorrelativeSample` | sample type, fields, hierarchy, completeness report, warnings, unsupported files |
| `Field` | one field of view: channels, consensus `ScanRegion`, spread between channel regions, parent/children, role |
| `Channel` | lazily loaded array, `units` (exactly as exported), `pixel_size_um`, `region`, `energy_axis_keV`, element/X-ray line, preview path, provenance `notes` |
| `ScanRegion` | top-left `(x_um, y_um)`, size, rotation, `absolute` flag, frame, provenance |

### Canonical channel names

`SE` · `BSD_Q1..BSD_Q4` · `BSD_composition` · `BSD_height` · `BSD_sum` ·
`EDS_<El>` (e.g. `EDS_Cu`) · `EDS_SI` · `EDS_point_spectrum` · `AFM_height` ·
`AFM_phase` · `AFM_amplitude` · `contact_height|friction|deflection` ·
`FIRE_modulus|adhesion|stiffness|deformation|dissipation|height`

### Conventions

* **Space:** micrometres, in a shared stage/sample frame, with *y* pointing down the
  image rows. `ScanRegion` is the outer pixel-edge box.
  `absolute=False` means the metadata gave a size but no position. Such fields are
  placed by registration, not by guessing.
* **4Q-BSD:** Q1/Q3 and Q2/Q4 are the opposing pairs (A–C, B–D). Letters A–D map to
  1–4. The forward model is in `src/synthetic.py`.
* **EDS:** spectrum images are reoriented to `(ny, nx, nE)` and energies are in keV.
  `element_map_from_si` integrates the reference lines with background subtraction
  and reports overlapping lines (Ta Mα/Si Kα, Ta Lα/Cu Kα).

### What the loader understands

| Formats | TIFF (multi-page, ImageJ/JSON descriptions), PNG/JPG (as previews, or as flagged 8-bit data), NPY/NPZ, CSV/TXT (matrix, XYZ triplets, Gwyddion-style `# key: value` headers, 2-column spectra), EMSA/MSA, RPL+RAW, HDF5/EMD |
| Metadata | per-file sidecars, folder-level JSON (inherited down the tree), manifests listing files, inline arrays in JSON |
| Keys | any spelling or nesting of scan size, FOV, pixel size, bounds/extent, origin/offset, stage centre, rotation, units (e.g. `scan_size_um`, `{"value": 60, "unit": "µm"}`, `"60 x 60 µm"`, a sibling `"unit"` key) |
| Hierarchy | explicit `parent_field` (incl. parent-relative offsets) → geometric containment → size only (flagged as unverified) |

**Assumptions are recorded, never silent.** Examples: default units, pixel size taken
from TIFF tags, RGB converted to intensity, a 4-page BSD stack split by page order,
nesting inferred from size alone. Each is stored in `Channel.notes` or
`CorrelativeSample.warnings` and shown by the inspector.

### The official FusionScope package (`src/fusionscope_package.py`)

The generic loader misread the real package (overlap masks taken for heights,
energy axes for spectra, no calibration), so package folders are read by an explicit
file map instead; `load_all_samples` routes them automatically. It reads all three
sidecar layouts (`frame_info`, `source_frame_info`, `region_origin_*_um`), uses the
package's stated convention (`xStart/yStart` = first column/row), maps BSD NE/NW/SW/SE
to Q1–Q4, converts EDS energy axes from eV to keV, bins the 4000 px wire SE frame 4×,
and nests the 20 µm wire AFM in the 60 µm field. The 700 µm wire overview is kept
as a separate experiment, as its metadata asks; `tools/place_wire_field.py` then places the
60 µm field in it from the images (SE filament fingerprint, not the saved coordinates):
centre x 242.2, y 319.9 µm from the overview's corner, rotation 19.5°, z 8.9 against other
sites, all 4 quarters searched separately agree within 0.9 µm. Where the structure is a
perfect lattice it reports "ambiguous" instead. With `--save` the verified pose (keyed by the
files' SHA-256) is used by the loader: the 60 µm field is nested under the overview, keeps its
own frame for its own registrations, and stacks pull layers across the link in both
directions ([docs/WIRE_PLACEMENT.md](docs/WIRE_PLACEMENT.md)).
The package's derived products
(`*_feature_aligned_to_sem`, `*_on_sem_grid`, masks) are not used as inputs.

```bash
# unzip the three sample zips from the challenge Dropbox into data/real/
python inspect_dataset.py data/real --stats -v
python evaluate.py --data data/real --offline --out reports/real
```

## Step 2: Registration (`src/registration.py`)

Every channel is resampled onto one µm grid per field. The warp *pulls* true-frame
coordinates into a channel's metadata frame, so `correction_um` reads as "the stage
metadata was off by this much".

1. **Metadata initialisation** from `ScanRegion`. Parent-relative offsets are composed
   and fields without a position are located by template matching (`locate_in_parent`).
2. **Coarse translation** by phase correlation. It is partially whitened, finds a
   sub-pixel peak by upsampled-DFT refinement (Guizar-Sicairos et al. 2008; no
   pull towards whole pixels, unlike a 3-point parabola) and reports a
   peak-to-sidelobe ratio (PSR). Four representations are
   tried (intensity/gradient pairs), because SE and AFM height relate through slope
   rather than intensity.
3. **Affine refinement** maximises normalised mutual information (Powell, bounded). It is
   kept only if NMI improves.
4. **Local residuals:** 4×4 tile phase correlation gives a residual map. For SPM, an
   optional thin-plate-spline displacement field corrects scan drift.
5. **Gate and confidence:** a weak peak that implies a big jump is rejected and the
   metadata is kept. Confidence = 0.4·PSR + 0.3·NMI + 0.3·tile agreement, each in [0, 1].

Channels are grouped (SE, BSD, EDS, SPM). Group members that share a scan inherit their
leader's warp. EDS is registered against the BSD sum, because both carry composition
contrast and brass SE does not.

## Step 2: BSD geometry (`src/bsd_geometry.py`)

* Composition is `ΣQ / median`. Slopes are `(Q1−Q3)/ΣQ` and `(Q4−Q2)/ΣQ`.
* The quadrant-to-axis assignment is chosen as the best of 8 dihedral options against
  AFM slopes, so a mislabelled detector is detected and reported.
* **No AFM in the field:** the orientation cannot be chosen there, and the default one
  turns the real polymer height upside down (held-out r −0.48 broad, −0.26 fine). The
  orientation is a property of the detector, so the pipeline takes it from the sample's
  best AFM-matched field, or for package data from the FusionScope detector
  (`FUSIONSCOPE_QUADRANT_ORIENTATION = (False, −1, −1)`, the same signs on all three
  package fields with AFM). Polymer fields with their AFM removed then score +0.48 and
  +0.26.
* **Height in nm without AFM (18 Dec).** The plain calibration (orientation, gain on the
  Frankot-Chellappa height, ln C coefficient) of the sample's best AFM field is now carried
  to its fields without AFM (`transfer_calibration`, `pipeline.height_prior`). Real polymer,
  each field calibrated on the other and scored on its own AFM: fine RMSE **12.09 nm**
  (11.83 with its own AFM, 13.34 with no height), broad **32.77 nm** (31.53, 45.42), so
  83-90 % of what the field's own AFM gives. The ln C term carries it (-417 vs -421 nm per
  unit ln C on the two fields); the slope gain alone does not transfer. Only within one
  sample: brass has the opposite ln C sign (+137 nm).
* **Residual AFM misalignment (19 Dec).** Registration leaves sub-pixel to pixel offsets
  and small rotations between AFM and BSD, and they cost the height fit: AFM 2 px off gave
  held-out r 0.90 on Nb3Sn, 1° rotation 0.96. `refine_afm_alignment` fits the plain height
  (gain · Frankot-Chellappa + ln C) on the overlap, warps the AFM rigidly (shift ±3 px,
  rotation ±2°) to the best correlation, refits once, and keeps the warp only if the
  correlation gains ≥ 0.003 and the optimum is not at the bounds (an optimum at the bounds
  means the true match lies outside them: real brass would go 0.76 → 0.57). Stress sweep, 48
  cases: **26 better, none worse**, mean r 0.964 → 0.972; AFM 2 px off: Nb3Sn 0.90 → **0.98**,
  brass 0.95 → **0.99**, PS/LDPE 0.97 → 0.99; 1° rotation: 0.96-0.98 → 0.98-0.99. Scored
  against the true height too (not only the warped AFM): Nb3Sn 0.987 → 0.995. Real data:
  brass and broad unchanged (optimum at the bounds, rejected), fine polymer 1.2 px applied,
  held-out r 0.253 → **0.262**, RMSE 12.73 → 12.59 nm. Along a straight band (Nb3Sn) the
  shift there is not trusted, as above.
* Gain is calibrated in the *height* domain, `z_AFM ≈ g·z_unit`, with 2-fold left/right
  cross-validation. A slope-domain fit is biased low by quadrant noise.
* **Composition-leak correction.** A Z change adds `λ·∇ln C` to the normalised quadrant
  asymmetry, which integrates to `λ·ln C`. So the calibration also fits
  `z_AFM ≈ g·z_unit + c·ln C + plane`, with the plane fitted jointly. The term is kept
  only if it lowers the 2-fold cross-validated RMSE by more than 5 %. The corrected
  height is `z_bsd_corrected_nm`, and its metrics are `z_leak_corrected(_cv)`.
* **Learned residual (ridge), broad polymer fields only.** A ridge model of the residual
  `z_AFM − z_default` (the default held-out method, `physics_lnC`) on multiscale features
  (asymmetries, ln C, |∇ln C|, base height). Its penalty and a shrink factor in [0, 1] are
  chosen on a validation strip, and it is kept only if it beats the default map in mean
  held-out RMSE and r over 4 balanced halves of the AFM footprint (`footprint_folds`). Output:
  `z_bsd_ridge_nm`, metrics `ridge`. The pipeline enables it for `ps_ldpe/broad_area`
  (`RIDGE_CORRECTION_FIELDS`). Ridge, boosted trees, a small CNN and an ensemble were
  tuned on the real package; only ridge held up (see
  [docs/HEIGHT_MODEL_TUNING.md](docs/HEIGHT_MODEL_TUNING.md)).
* **Long-wavelength cutoff, chosen per field.** Integrating slopes turns a small slope
  bias into a long-wavelength drift. The default `physics_lnC` height now tries a
  Tikhonov cutoff of ∞, 1, 0.5 or 0.25 field widths and keeps one only if it predicts
  the other half better in a 2-fold cross-check inside the calibration pixels
  (`_choose_cutoff`). Real package, 4 held-out halves: r brass 0.718 → 0.760, polymer
  broad 0.688 → 0.692, polymer fine 0.315 → 0.373; RMSE 22.4 → 20.5, 29.2 → 26.5,
  12.34 → 12.34 nm. Synthetic phantoms with accurate slopes keep no cutoff (brass r 0.989
  unchanged). A fixed cutoff was rejected: it cut synthetic brass to 0.934.
* **Plain height stacked in when the physics slopes are poor.** The per-phase quadrant
  model is fitted to AFM slopes, so a small or noisy AFM area, AFM a few pixels off,
  weak topographic contrast or a strong composition leak degrade it. The same inner
  cross-check now also scores a stack of the physics height and the plain
  Frankot-Chellappa height (two gains + ln C + plane) and uses it only if it wins by
  `STACK_MARGIN` = 0.01 in r. Stress sweep on inputs the model was not tuned on
  (`tools/stress_inputs.py`: 3 families × 16 input changes × 2 seeds): 14 cases better,
  none worse; brass low relief r 0.865 → 0.895, brass 3× composition leak 0.894 → 0.929,
  brass weak contrast 0.900 → 0.927, polymer with AFM on 30 % of the field 0.957 → 0.989,
  Nb3Sn AFM 2 px off 0.889 → 0.905. The real package is unchanged (r 0.760 / 0.692 /
  0.373): there the margin is not met. Without the margin the stack cut the real fine
  field to 0.343, and smoothing the inverted slopes chosen the same way cost Nb3Sn 0.006,
  so neither is used.
* **Noisy BSD: quadrant smoothing chosen per field, and a flat-field fix.** The same
  inner cross-check now also tries smoothing the four BSD quadrants by 0, 1.5 or 3 px
  before the quadrant model, and smooths only if that wins by `SMOOTH_MARGIN` = 0.01
  (smoothing helps noisy fields but blurs sharp relief: Nb3Sn 0.978 → 0.841 at a fixed
  3 px). A bug was also fixed: the flat-field step divided by the quadrant sum, which
  nears zero when noise matches the signal, and left up to 44 % of pixels NaN; such pixels
  are now left out of the shading fit (the real package has none, so it is unchanged). Stress sweep: polymer with 10× BSD noise r 0.09 → **0.75**, worst of
  all 48 cases 0.09 → 0.75, mean 0.948 → 0.964, 10 cases better, 1 worse by 0.005 (Nb3Sn
  2 px off). Real package, 4 held-out halves: brass and fine polymer unchanged (no
  smoothing picked), broad polymer r 0.692 → 0.699, RMSE 26.5 → 26.1 nm.
* Integration uses Frankot-Chellappa (mirror-padded) and a DCT Poisson/Neumann solver
  (Simchony, Chellappa & Shao 1990; compared in Quéau, Durou & Aujol 2018).
* Metrics against AFM: plane-levelled RMSE, MAE, bias, RMSE/AFM rms, Pearson r, SSIM.
  The saved vendor BSD height reconstruction is benchmarked the same way.
* **Geometry vs composition:** `z_BSD − z_AFM` is regressed jointly on a plane and the
  composition map. The composition-locked part is the Z-bias. Each pixel is labelled
  *agree*, *Z-biased* or *AFM needed*.

## Step 3: Planner, co-pilot, evaluation, dashboard

**`feature_planner.py`.** It builds 0–1 feature maps: phase boundary, EDS gradient,
inclusion (multi-scale LoG), void/pit, topography, mechanical contrast, and BSD-vs-AFM
discrepancy. It scans windows at three scales and applies NMS within and across nested
fields. Each ROI gets an uncertainty vector:

* cross-modal disagreement,
* registration residual and confidence,
* EDS counting statistics on the native grid,
* BSD-vs-AFM discrepancy,
* unknown topography or mechanics.

Each acquisition (zoom BSD 1 min, point EDS 2, EDS map 15, AFM 20, FIRE 25) removes part
of that uncertainty. The recommended step maximises
`information gain − 0.012·minutes`. Two data-driven corrections keep the priors honest:
when a calibrated BSD height covers the ROI, the topography unknown shrinks by its
cross-validated error and the Z-bias risk, so AFM is not booked where BSD already
measures height; and EDS chemistry is split into ROI-wide precision (map) and
feature-peak precision (point spectrum), both scaled by how strongly EDS tracks the BSD
composition contrast (|r| = 0.84 on brass, 0.02 on PS/LDPE, where EDS cannot tell the
phases apart). Further rules:

* Zoom BSD is discounted where the Z-bias risk is high.
* AFM is discounted where AFM already exists.
* Material priors apply: EDS and BSD carry little contrast in PS/LDPE, and ΔZ = 1 in Cu-Zn.

ROI output (JSON):

```json
{"roi_id": "brass-01", "field_id": "SEM+EDS", "type": "inclusion / particle",
 "box_um": {"x": 1242.5, "y": -338.75, "width": 5.0, "height": 5.0},
 "channel_evidence": {"EDS": {"strength": 0.36, "share": 0.21}, "...": {}},
 "uncertainty": {"total": 0.76, "components": {"bsd_afm_discrepancy": 0.58, "eds_snr": 0.32}},
 "z_bias_risk": {"value": 0.57, "source": "BSD-vs-AFM class map"},
 "recommended_next_step": {"action_id": "point_eds", "modality": "Point EDS spectrum",
   "box_um": {"x": 1246.08, "y": -336.42, "width": 0.5, "height": 0.5},
   "estimated_cost_min": 2.0, "information_gain": 0.43,
   "justification": "BSD-vs-AFM discrepancy (strength 0.73); total uncertainty 0.77 …"}}
```

**`agent_copilot.py`.** It writes `reports/<sample>_report.md` and
`reports/<sample>_metrics.json`. Each records a UTC timestamp, the SHA-256 of all input
files, package versions, registration quality, the BSD benchmark, ranked ROIs with
literature, computed caveats and references. Apart from the timestamp the output is
byte-reproducible.

* **Literature:** a Valency MCP server via the official `mcp` SDK (streamable HTTP or
  stdio), with automatic fallback to a curated offline knowledge base. Curated entries
  are labelled *verify before citing*. Retrieval is per material system, so polymer
  physics is never cited for brass.
* **Reasoning:** Claude (`claude-opus-5-5`, effort `medium`) writes the interpretation
  from the computed facts and numbered references only. Server-side refusal fallbacks
  are enabled (`fallbacks="default"`). Citations are checked against the supplied list.
  Without credentials, or with `--offline`, a deterministic interpretation is used.

| Variable | Purpose |
|---|---|
| `VALENCY_MCP_URL` / `VALENCY_MCP_COMMAND` | Valency MCP endpoint (HTTP) or stdio command |
| `VALENCY_MCP_TOOL`, `VALENCY_API_KEY` | tool name (default: first `*search*` tool), bearer token |
| `MNCF_LLM_MODEL` | override the Claude model |
| `MNCF_OFFLINE=1` | force offline mode |

Claude credentials: `ant auth login   # or set ANTHROPIC_API_KEY`.

**`evaluate.py`.** It runs every sample, writes reports and figures (overlay with ROIs,
registration residual, BSD vs AFM) and verifies:

* JSON schema and µm boxes inside the registered field,
* confidence and uncertainty ranges, literature attached to each ROI.

On synthetic data it also checks recovery of the injected stage errors and BSD accuracy.
The summary goes to `reports/benchmark_summary.json` and the exit code is non-zero on
failure.

**`app.py`.** Sample switcher with four tabs:

* **Correlative Layer Explorer:** base layer plus up to 3 overlays with opacity
  sliders, µm axes, ROI boxes, residual map and registration table.
* **BSD vs AFM Benchmark:** metric cards, 2D maps (AFM, BSD, residual, class map),
  3D surfaces and an integrator comparison.
* **AI Measurement Planner:** clickable ROI markers, evidence and uncertainty bars,
  the next-measurement box, literature rationale and JSON download.
* **Report:** generate and download the report and metrics.

## Results on synthetic ground truth

From `python evaluate.py --offline` (seed 0). Stage metadata was made wrong on purpose
(`write_synthetic_dataset(..., inject_errors=True)`).

| Sample | Registration (injected → recovered, µm) | Error |
|---|---|---|
| Brass AFM field | (0.70, −1.10) → (0.68, −1.09) | 0.03 µm |
| Brass EDS (0.625 µm pixels) | (0.45, 0.30) → (0.41, 0.26) | 0.06 µm |
| PS/LDPE SPM | (0.60, −0.45) → (0.57, −0.45) | 0.03 µm |
| Nb3Sn nested 20 µm AFM | (0.50, −0.40) → (0.49, −0.42) | 0.02 µm |

| Field | BSD height vs AFM (Frankot-Chellappa) |
|---|---|
| Brass AFM (rms 3.95 nm) | RMSE 0.87 nm, r 0.976, SSIM 0.76 |
| Brass AFM, composition leak corrected (held-out half) | RMSE 0.46 nm, r 0.993 |
| PS/LDPE (rms 13.0 nm) | RMSE 2.45 nm, r 0.982, SSIM 0.63 |

Brass Z-bias: composition explains 41–48 % of the BSD-vs-AFM residual, and 8–20 % of
pixels are flagged Z-biased, as injected by the forward model's Z-leak term.

### Model upgrades, before vs after (`tools/benchmark_models.py`, seeds 0–2)

| Metric (mean over seeds) | Before | After |
|---|---|---|
| Brass AFM registration error | 0.022 µm | 0.017 µm |
| Brass EDS registration error | 0.061 µm | 0.053 µm |
| Nb3Sn nested AFM registration error | 0.036 µm | 0.025 µm |
| PS/LDPE SPM registration error | 0.027 µm | 0.026 µm |
| Brass BSD height vs AFM, cross-validated r | 0.974 | **0.995** |
| Brass BSD height vs AFM, cross-validated RMSE / AFM rms | 0.22 | **0.097** |
| PS/LDPE BSD height (no leak present, so no correction is applied) | r 0.981 | r 0.981 |

Browser workbench (`site/workbench/core.js`), phantom seeds 1–6, pixel errors:

| | Before | After |
|---|---|---|
| AFM offset error, mean / max | 0.096 / 0.133 px | 0.024–0.032 / 0.049 px |
| EDS offset error, mean / max | 0.54 / 1.37 px | 0.15 / 0.22 px |
| SE on the 512 px brass TIFF set | weak peak, wrong 7.7 px shift | PSR 157, 0.05 px |
| Confidence on unrelated image pairs | 0.02–0.06 | 0.01–0.03 |

A full workbench run on the 512 px brass set, with every output file, is in
[docs/examples/workbench_brass_512](docs/examples/workbench_brass_512/): AFM found at
(2.184, −1.309) µm against a true (2.18, −1.31), EDS at (−0.750, 0.553) against (−0.75, 0.56).
The same run on the low-contrast polymer set is in
[docs/examples/workbench_polymer_low_contrast](docs/examples/workbench_polymer_low_contrast/): AFM found at
(1.401, 0.910) µm against a true (1.4, 0.9), EDS at (0.404, −0.304) against (0.4, −0.3); BSD height
agrees with AFM at r 0.93 (0.99 on brass) because the relief is small.
On [the noisy set](docs/examples/workbench_noisy/) (five times the detector noise) AFM is found within
0.02 µm and EDS within 0.022 µm. EDS confidence stays near 1 (0.98) whatever the noise (even noise barely lowers the
peak-to-sidelobe ratio), so check EDS by eye on noisy data.
On [the Zn-map large-shift set](docs/examples/workbench_zn_map_large_shift/) a 6 µm AFM offset is found
within 0.006 µm, and the Zn map (bright on the heavy phase) registers without a "contrast inverted" note.
On [the mixed formats and sizes set](docs/examples/workbench_mixed_formats_sizes/) (8-bit PNG SE at 520 × 400,
16-bit TIFF BSD, CSV EDS, 300 px float TIFF AFM) every file loads and AFM is found within 0.002 µm.
On [the no-quadrants set](docs/examples/workbench_no_quadrants/) (one combined BSD image) there is no BSD height,
so AFM is matched to SE through the AFM slope magnitude and lands 0.035 µm off.
On [the standard shifted brass set](docs/examples/workbench_brass_shifted/) AFM and EDS both land within 0.02 µm
and BSD height matches AFM at r 0.99.
On [the aligned brass control](docs/examples/workbench_brass_aligned/) (no offsets added) no channel moves more than 0.012 µm,
so the workbench invents no shift.

**Tuned on 17 December 2026** ([docs/WORKBENCH_TUNING.md](docs/WORKBENCH_TUNING.md)). Settings were chosen on 30
generated phantoms only, then checked on the 8 published sets and on 16 "surprise" phantoms with conditions
outside the tuning range (4× noise, 15 % contrast, unequal detector gains, AFM bow, speckled SE). Mean accuracy
score against the truth:

| | Before | After |
|---|---|---|
| Published sets (held out) | 0.961, worst 0.871 | **0.983, worst 0.967** (39 of 39 checks) |
| Surprise phantoms (held out) | 0.925, 69 of 78 checks | **0.948, 74 of 78 checks** |

The no-quadrants set goes from 0.871 to 0.970 (AFM now 0.035 µm off instead of 0.22 µm), the noisy set from
0.907 to 0.966 (EDS 0.022 µm instead of 0.15 µm) and the polymer set from 0.948 to 0.978. The changes: a 2 px
pre-blur for EDS and AFM registration (milder whitening for EDS), 1 px smoothing of the BSD slopes before
integration and of the BSD image before the phase split, and, without quadrants, matching the AFM slope
magnitude to SE as well as the AFM height and keeping the sharper peak. The phase check now reports precision,
recall and F1. The example folders above were regenerated with the tuned workbench.
Reproduce with `tools/workbench_tune.html`.

**Stress-tested and checked on published data** ([docs/WORKBENCH_STRESS.md](docs/WORKBENCH_STRESS.md)).

*Final status (21 December 2026).* The workbench model is complete; development stopped after section 42 of
[docs/WORKBENCH_STRESS.md](docs/WORKBENCH_STRESS.md). Each of its 42 sections fixed or measured one weakness and reran every
earlier test. The final regression set (349 stress inputs from sections 37-42) passes 1598 of 1730 checks, and sections
39-42 each left it unchanged. The last three sections teach the phase map to recognise a field that is all one phase,
including with scan-line streaks and with unequal detector gains, instead of splitting its noise into two phases. The limits
that remain are limits of the data, not of the method, and are listed with measurements at the end of that file:
- very noisy BSD;
- EDS maps with very few counts;
- small AFM scans placed without their width;
- height up vs down without an AFM or a known detector side;
- no registration for an EDS map with no contrast.

*Published data.* On the published three-detector SEM images of [sem2surface](https://github.com/vyastreb/sem2surface)
(Neggers et al. 2021; BSD-3 licence), the workbench now gives a height map. Before, it needed four labelled
quadrants.
- Its map matches the authors' own reconstruction at r 0.99 (Vickers indent) and r 0.96 (rough surface P33).
- It fits the known Vickers pyramid at r 0.989, against 0.982 for the authors' map.
- The Vickers images ship as the sample set `sem2surface_vickers`.

*Stress test.* There are 20 new kinds of input, each run on separate seeds: one group to choose the fixes, one
only to report. Mean score on the held-out seeds:

| | Before | Round 1 | Round 2 |
|---|---|---|---|
| All 20 conditions | 0.870 | 0.973 | **0.988** (297/297 pass) |
| Wrong offsets (more than 1 px off), out of 120 | 13 | 3 (all flagged) | **0** |
| Confidently wrong offsets | 0 | 0 | **0** |

The inputs included 3 detectors, swapped quadrant labels, AFM line artefacts, spikes and missing pixels, hot
pixels, AFM rotation and scale, and BSD shading. The published sets and tuning phantoms score the same as
before (0.983, 0.985); the surprise phantoms, never used for tuning, rose from 0.948 to 0.967.

*Round 2: the three weak spots, with methods from the literature* (20 new held-out seeds each):

| Weak spot | Before | After | Method |
|---|---|---|---|
| EDS offset at 5 % of the counts | 0.51 px, 2 wrong | **0.23 px, 0 wrong** | masked normalised cross-correlation (Padfield 2012) |
| EDS offset, mostly Zn | 1.15 px, 1 wrong | **0.09 px, 0 wrong** | same |
| EDS offset, few Zn grains | 4 wrong | **0 wrong** with contrast (2 sets with no Zn at all are flagged "no reliable match") | same |
| AFM against one BSD image (no SE, no quadrants) | 5.6 px, 7 wrong | **0.073 px, 0 wrong** | matched filter on the phase image and its boundary map |
| Height up vs down, detectors at unknown positions | undecidable | **fixed** by an AFM, or by saying which side detector A is on | detector positions recovered from the data |

A CNN was also trained for the AFM case (CoMIR-style learned representations, Pielawski et al., NeurIPS 2020;
`tools/cnn/`). It works (0.127 px, 0 wrong on the same held-out seeds) but is less precise and slower than the
physics-based matched filter, so the workbench keeps the matched filter.

What changed in the workbench:

* A 1 px pre-blur plus |R|^0.5 partial whitening, tuned over seeds, and upsampled-DFT
  sub-pixel refinement.
* Confidence now comes from the PSR. On the phantom it is 19–55 for true pairs and 4–10
  for unrelated ones; the old peak ratio separated these poorly.
* SE is registered to the BSD slope magnitude |∇h|, not the BSD sum, because SE
  contrast is slope.
* A shift with no reliable peak is not applied.
* The AFM height fit is `g·BSD + c·ln C + plane`, with the same 2-fold cross-validated
  keep/drop rule. Cross-validated r and RMSE are reported next to the in-sample values.
* Very noisy BSD (18 Dec): the slope ratios `(A − C) / (A + C)` no longer explode where noise
  drives the sum towards zero (denominator floored at a quarter of its median), and when the
  slope signal-to-noise estimated from the image itself is below 1 the quadrants are blurred
  first. Test phantoms, BSD height r at quadrant noise 0.4 / 0.7 / 1.0: 0.66 / 0.02 / −0.13 →
  0.80 / 0.70 / 0.60; all earlier stress conditions unchanged. Details in
  `docs/WORKBENCH_STRESS.md` section 7.
* File loading (18 Dec): TIFFs are recognised by their content, not their extension, and
  LZW, Deflate, PackBits, predictor 2/3, tiled, planar and big-endian TIFFs (8/16/32-bit
  integer and float) now decode in the browser. Any file can be picked; vendor formats
  the browser cannot read (.h5, .dm4, .sxm, .ibw …) get a message pointing to the desktop
  pipeline. The page imports a versioned `core.js` so a cached old copy cannot break it.

Methods considered and not adopted (yet):

* Principal-image decomposition of the detector stack (Neggers et al. 2021,
  *Ultramicroscopy* 227:113200). The reported 10–35 nm RMS is above our 3–13 nm
  relief.
* Gradient-orientation correlation (Tzimiropoulos et al. 2010, *IEEE TPAMI*
  32:1899). This is a candidate for EDS on very low-count maps.
* Anscombe-domain EDS denoising (Mäkitalo & Foi 2011, *IEEE TIP* 20:99). The 1 px
  pre-blur already recovers most of the gain at ~40 counts/px.

BSD alone cannot quantify α/β brass phases: Δη/η ≈ 0.4 % (Reuter's η(Z) fit), which is
below detector gain and channelling contrast. Use it as an edge prior and leave the
phase assignment to EDS.

**Limitations:**

* The default phantoms have ideal detectors. `src.synthetic.add_detector_artefacts` adds quadrant gain, vignetting, channelling and charging for stress tests (`tools/detector_artefacts.py`, below).
* Registration of a field crossing only a smooth band, such as the Nb3Sn Ta barrier, is
  ill-conditioned along the band: the image has no information along it (the aperture
  problem), so no method can recover that component from the image. The pipeline keeps the
  image estimate across the band and the metadata along it, and reports σ along the band as
  unconstrained. Leftover AFM-BSD offset on the real fields is not a limit: shifting the
  height to its best in-sample offset gains r 0.010 brass, 0.004 broad, 0.000 fine.
* Information-gain weights and costs are hand-set priors by default, corrected by data-driven terms (BSD height error, EDS relevance). Learned action values (below) are opt-in; since the stop-early planner now ranks by gain per minute they help both planners.
* **Height σ on composition the AFM never saw (improved 18 Dec).** On the real held-out
  halves, pixels whose ln C lies outside the calibration range err 1.2-4.5× more than the
  rest, and on the fine polymer field the 95 % band covered only 58 % of them. They now get
  their own conformal multiplier (Mondrian conformal prediction, Vovk et al. 2005), measured
  inside the calibration pixels from the cross-fit half's pixels outside the other half's
  range: fine field 95 % coverage on those pixels 0.58 → **0.84**, interval score 94.7 →
  **89.5**; worst-fold 95 % coverage brass 0.90 → **0.93**, broad 0.84 → 0.85, fine 0.88 →
  0.90; the interval score costs 1.7 % on brass and 0.4 % on broad.
  **Between the calibrated phases (18 Dec, second pass).** Pixels whose ln C is inside the
  calibration range but rare in it (density < 0.2 of uniform) get a second Mondrian group;
  its multiplier is the *median* over the four cross-fit splits, so one split cannot set
  it alone (the pooled value widened 43 % of a brass half that was already covered). On
  the real held-out halves: fine-field 95 % coverage on those pixels 0.86 → **0.92**
  (worst fold 0.77 → 0.82), brass worst fold 0.934 → 0.940 (68 %: 0.760 → 0.774); interval
  score brass +0.4 %, broad and fine unchanged. On the six phantom sets it changes nothing
  on brass and PS/LDPE, Nb3Sn −0.3 % / +2.1 %. What remains is fundamental: a phase the AFM
  never touched at all. On the Nb3Sn phantoms, when the
  AFM half misses a small inclusion of a third phase, σ there stays under 1 nm while the
  error reaches 25 nm (worst fold: 13 % / 35 % coverage at the 68 / 95 % bands, ENCE 1.55;
  brass and PS/LDPE phantoms are fine). The inclusion's composition lies *between* the
  calibrated phases, so the relief and composition-range checks miss it. A composition
  density check (flag values rare in the AFM area, σ ≥ the AFM height spread) fixes the
  calibration (95 % band 0.35 → 0.94, ENCE 1.55 → 0.50) but worsens the interval score on
  4 of 6 field sets by 0.4–4 %, so it is not used. No AFM pixel measures that phase, so no
  calibration can learn its error; the planner's answer is AFM on each phase in the field.
* **σ describes the ensemble height, not the default height.** The σ tool
  (`src/uncertainty.py`) puts error bars on its own reference height (Frankot-Chellappa +
  gain + ln C), which on the real held-out halves is less accurate than the pipeline's
  default `physics_lnC` height (r brass 0.63 vs 0.76, polymer fine 0.23 vs 0.37). Putting σ
  on the default height was tested: interval score 12 % better at the 68 % level and 5 % at
  95 % pooled over the real fields, but worst brass fold 95 % coverage 0.90 → 0.76, and on
  the synthetic phantoms σ became 4-5× too wide on one polymer case and 2-3× too narrow on
  one brass and one Nb3Sn case. The physics model is fitted on cross-fit quarters of the
  AFM area, where it is more data-hungry than the ensemble, so its cross-fit errors do not
  match its final error. Not adopted.
* The composition-leak correction needs AFM overlap to calibrate. A field without AFM
  borrows it from an AFM field of the same sample (above); a sample with no AFM at all
  keeps a relative height.
* **Low relief limits BSD height on the fine polymer field** (r 0.25 on 13 nm relief).
  A model fitted on the scored half itself reaches only 0.04 there, so the data, not the
  model, sets this limit.
* **Channelling and charging blunt the leak correction.** Both are common to all four
  quadrants, so the slopes are unaffected, but they swamp brass's small composition contrast
  in the BSD composition map, and the ln C term stops helping (stress sweep, brass: r 0.99
  clean, 0.92 with either). Removing line offsets, and building the term from EDS instead,
  were tested and rejected (docs/HEIGHT_MODEL_TUNING.md).
* The curated references must be checked before citing.

## Results on the real Quantum Design data

`python evaluate.py --data data/real --offline`: all three samples pass their 14
output checks (1.5 min in total; add the Valency variables and drop `--offline` for live literature).

**Registration.** The saved scan coordinates are not pixel-accurate: the package
README says so, and the data confirms it.

| Sample / channel | Found offset from saved coordinates | How | Check |
|---|---|---|---|
| Brass AFM → SE | **(+10.4, −6.2) µm**, tile residual 0.05 µm | wide search, 3/8 pairings agree | AFM vs saved BSD height: r = −0.34 at the saved coordinates, +0.22 at the package's one-landmark anchor (8.4, −5.5), **+0.86** at ours |
| Polymer 15 kV SE → 7.5 kV SE/BSD frame | (+7.8, +4.0) µm | wide search, 4/8 agree | the 7.5 kV SE and BSD frames agree with each other |
| Wire 60 µm EDS → SE | (+1.5, +0.6) µm, residual 0.16 µm | wide search | |
| Polymer fine AFM → SE | (+3.1, −3.8) µm | phase correlation, cross-checked | repeat against BSD height agrees within 0.40 µm, 4.9 µm from the saved position: confidence 0.15 → **0.998** |
| Polymer broad AFM → SE | (+2.36, −0.80) µm | phase correlation, cross-checked, tie-break | BSD height disagrees by 0.66 µm; both same-scan FIRE maps (stiffness, adhesion) matched to SE side with our placement (2–0): confidence 0.40 → **0.91** (consensus of two independent routes, discounted by the dissenting reference's own confidence 0.09) |
| Brass AFM (cross-check) | BSD height gives (10.47, −6.22) µm | | agrees within 0.09 µm: confidence 0.88 → **>0.999** |

The wide search (`registration.wide_search`) puts both images on a grid covering both
footprints and runs masked normalised cross-correlation for four representation
pairings and both contrast signs. It accepts a shift only if at least two estimates
agree **and** the overlap correlation rises clearly over the saved placement (this
guard rejects a false 4-vote match on the synthetic polymer's repeating domains).
Every AFM placement is then registered a second time against the BSD height
(`registration._cross_check`). If they disagree, channels recorded in the same AFM scan
but with non-topographic contrast (FIRE stiffness/adhesion, AFM phase) are matched to
the SEM as tie-break votes. Without a majority for the main placement it stays
contested at 0.25.

**How much agreement is worth (`registration.consensus_confidence`).** Before this,
agreement only multiplied the two routes' own confidences, so two weak routes that
agree stayed weak (polymer fine: 0.15 with a 0.0 reference), and a majority vote got a
fixed 0.4. Now agreement is scored with an *a contrario* test (Desolneux, Moisan &
Morel, IJCV 2000). If both routes had failed, how likely is it that they would land
this close by chance? A failed route lands anywhere in the phase-correlation search
window (0.7 × 0.7 of the frame), so k routes within r of each other happen by chance
with probability n_tests · (π r² / area)^(k−1), and the confidence is one minus that.

We checked that null on the real packages (`tools/consensus_null.py`). 70 deliberately
wrong registrations (AFM, FIRE and BSD-height maps flipped or rotated, then placed
against SE) gave two results:
- 48 of 70 fell back to the saved stage position. So agreement within r of zero
  correction counts for nothing.
- Away from zero, 0 of 86 pairs of failures agreed within 1 µm, where the model
  predicts 0.3–1.3%.

In a tie-break the same-scan maps count as one route, since they share one scan, and
the result is discounted by the dissenting reference's own confidence.

**BSD height vs AFM** (plane-levelled, cross-validated gain):

| Field | r | RMSE / AFM rms |
|---|---|---|
| Brass (before → after the registration fix → with flat field) | 0.18 → 0.69 → **0.70** | 44 → 25 → **24.5 nm** / 34 nm |
| Polymer broad area | 0.52 | 39 nm / 45 nm |
| Polymer fine area | 0.26 → **0.35** (flat field) | 12.9 → **12.5 nm** / 13.3 nm |

Brass works; polymer is weak because the domains are nearly flat (13 nm rms).

**Real detectors (`tools/detector_artefacts.py`).** The default phantoms have ideal BSD
quadrants. `src.synthetic.add_detector_artefacts` adds four real-detector effects:
- quadrant gain imbalance (up to 8%);
- vignetting (each off-axis segment sees its own side of the field 10% brighter);
- channelling (grain contrast ±5%);
- charging (a 3% line-to-line drift plus a 5% ramp).

Gain imbalance and channelling cancel in the quadrant ratios, as expected. The other two broke the pipeline, and both are now fixed:

1. **Vignetting bent the BSD height into a bowl.** A brightness gradient that differs
   per quadrant reads as a slope that grows across the field. `bsd_geometry.flat_field`
   fits a low-order polynomial to each quadrant's share of the total and divides it out
   (retrospective flat-field correction: Tomaževič, Likar & Pernuš, IEEE TMI 2002;
   Peng et al., *Nat. Commun.* 2017). Over a small field a real slope trend and shading
   look the same, so the benchmark picks the degree (off, 1 or 2) by the same 2-fold
   spatial CV against AFM that decides the composition-leak term. A correction must beat
   "off" by 2%.
2. **Charging gave a confidently wrong AFM placement** (on one of the three phantoms; seed 0). The stripes broke the EDS
   registration (confidence 0.006). The AFM was then located inside those misplaced EDS
   maps with confidence 0.82, and that beat the correct direct route (0.64), putting it
   28 µm off. A placement located inside reference maps now inherits their own
   placement confidence (`registration._reference_trust`). The direct route wins, and
   the AFM lands within 0.03 µm of the truth, reported as contested (0.25).

BSD height vs AFM (Pearson r), mean of phantom seeds 0–2:

| Detector effects | Brass SEM+EDS | Brass AFM field | PS/LDPE |
|---|---|---|---|
| None (ideal) | 0.978 | 0.975 | 0.981 |
| Vignetting, before → after | 0.270 → **0.972** | 0.268 → 0.897 → **0.980** | 0.324 → 0.972 → **0.983** |
| Charging, before → after | seed 0 not scored (AFM misplaced) → **0.977** | 0.779 (seed 0: 0.391) → **0.975** | 0.980 → 0.980 |
| All four, before → after | 0.367 → **0.966** | 0.379 → 0.893 → **0.968** | 0.321 → 0.971 → **0.979** |

(Middle values: flat field only; last: with the AFM-referenced shading term of item 3,
whole-field r. Held-out values are in item 3.)

With ideal detectors the CV keeps the correction off, so the clean numbers are
unchanged. On the real package it picks degree 2 for all three fields:
- brass held-out RMSE 24.5 → 23.3 nm, r 0.726 → 0.749;
- polymer broad held-out RMSE 31.3 → 28.7 nm;
- polymer fine whole-field r 0.26 → 0.35.

3. **A bowl survived on the small brass AFM field** (r 0.90 instead of 0.98). Over a
   small field the flat field cannot tell vignetting from a real sample bowl. AFM
   measures the real bowl, so a quadratic fitted to `AFM − g·z_BSD`, jointly with the
   gain g, is the detector part (fitting g first would let the bowl bias it).
   `bsd_geometry.afm_bowl_correction` fits it on one half of the AFM overlap and scores
   it on the other (left/right and top/bottom, both ways round). It is kept only if it
   cuts the held-out RMSE by more than 5% on **both** splits and AFM covers at least half
   of the field, so the polynomial is never extrapolated untested.

   Held-out r on the brass AFM field (mean of seeds 0–2), before → with the correction:

   | Detector effects | Held-out r | Kept on |
   |---|---|---|
   | None (ideal) | 0.962 (not applied) | 0/3 |
   | Vignetting | 0.911 → **0.957** | 3/3 |
   | All four | 0.906 → **0.950** | 2/3 |

   Whole-field r there rises to **0.980** (vignetting) and **0.968** (all four); that
   number is partly in-sample, the held-out column is the fair one. On ideal-detector
   phantoms it is never kept (0 of 9 fields). On the real package it is rejected for all
   three fields: on brass the held-out RMSE would rise from 23.0 to 27.1 nm (left/right
   split), so the real outputs are unchanged. The keep/reject decision uses the same
   folds it reports, a small selection bias shared with the other CV-gated terms.

4. **The EDS maps themselves were misplaced** under charging and channelling (14–29 µm
   off, flagged at confidence 0.006). The EDS maps are registered against the BSD sum
   ("composition vs composition"), and two effects corrupt that image:
   - *Charging* adds a random offset to every scan line, so the gradient image the
     match uses is dominated by row edges. `registration.destripe` levels the rows by
     the median of differences between neighbouring lines (the standard "align rows"
     of SPM/SEM software). It runs only when `stripe_score` (row-to-row over
     column-to-column jitter) exceeds 3. The real registration images score 0.64–1.84,
     so it never triggers on them. The full line profile is removed: keeping its slow
     part left banding that the registration read as a 1-D band and lost the shift
     along it.
   - *Channelling* puts grain contrast into every quadrant alike, which no BSD
     combination can remove and the element maps do not have. When the BSD placement
     is weak (confidence < 0.3) the EDS group is registered against SE as well, and the
     more confident route is kept (`registration._eds_second_route`; agreement of the
     two is scored with the a contrario consensus test).

   EDS placement error (µm) against the injected (0.45, 0.30) µm, seeds 0 / 1 / 2,
   confidence in brackets:

   | BSD effects | Before | Now |
   |---|---|---|
   | None (ideal) | 0.06 / 0.07 / 0.03 | unchanged |
   | Charging | 29.2 (0.006) / 1.36 (0.26) / 0.45 (0.32) | **0.18 (0.83) / 0.09 (0.80) / 0.17 (0.68)** |
   | Channelling | 0.54 (0.10) / 15.5 (0.006) / 0.54 (0.10) | **0.16 (0.20) / 0.20 (0.29)** / 0.54 (0.10) |
   | All four | 20.9 / 22.6 / 14.2 (all 0.006) | **0.16 (0.20) / 0.20 (0.29)** / 0.54 (0.10) |

   With levelling switched off, the SE route alone handles charging too but less
   precisely (0.16–0.45 µm at confidence ≤ 0.32). All 9 real-package registrations are
   identical before and after.

What is left: under channelling the SE route is weak (confidence 0.1–0.3). On one seed
neither route clears the bar, so the metadata placement stands (0.54 µm off, the
injected error) and is flagged at confidence 0.10.

**Measured acquisition times** (`src/acquisition_costs.py`). The planner charges
measured minutes, read from the instrument metadata, in place of hand-set guesses
wherever the package records them:

| Action | Catalogue guess | Brass (measured) | Polymer (measured) | Source |
|---|---|---|---|---|
| Point EDS | 2 min | **0.42 min** | n/a | spectrum `realTime` 25 s |
| EDS map (90×90) | 15 min | **67.5 min** | **67.5 min** | cumulative `realTime` 4050 s / 500 ms dwell × 8100 px |
| AFM frame | 20 min | **16.7 min** | **20.8 min** (median of 8.3 and 33.3) | 500 lines / `afm_lineFrequency` |
| FIRE frame | 25 min | n/a | **33.3 min** | 500 lines at 0.25 Hz |
| BSD zoom | 1 min | **≤ 8.3 min** (bound) | **≤ 4.6–9.1 min** (bound) | completion-timestamp gaps (below); no dwell recorded |

Real timings change **10 of 24** recommendations. On brass, 7 ROIs move from an EDS
map to a point spectrum, because a 67.5-min map cannot pay for itself against a
25-s point measurement. On polymer, 3 ROIs move from FIRE to AFM. The wire
package records no timings, so it keeps the catalogue values. Each report lists the
times it used and where they came from.

**SEM frame times bounded from timestamps (`acquisition_costs.sem_frame_bounds`).** The
package records no SEM dwell, but every frame carries a `timeStamp` at completion. That
it marks completion is checked on the brass EDS cube: its stamp minus its `realTime`
(4050 s) equals the stamp of its first pixel. A frame cannot take longer than the gap
since the instrument's previous completed frame (channels of one scan, stamped up to
1 s apart, count as one frame). Divided by the frame's pixel samples, the gap bounds
the time per sample:

| Sample | Bounding gap | Time per sample | SEM frame bound (1000², as acquired) |
|---|---|---|---|
| Brass | 499 s after the AFM frame (32 averages) | ≤ 15.6 µs | ≤ 8.3 min |
| Polymer | 548 s between the 7.5 kV and 15 kV fine-area frames (16 averages) | ≤ 34.3 µs | ≤ 4.6 min (8 averages), ≤ 9.1 min (16) |

The planner keeps the 1-min catalogue value, which lies inside both bounds; a catalogue
value above the bound would be capped (`bounded_sem_minutes`, using the largest frame
the sample was acquired with). It is only an upper bound, so the plans were tested over
the whole range it allows: with a zoom costing 0.05 min, 1 min or the bound, **0 of 24**
real recommendations change (brass 12 point EDS; polymer 11 point EDS + 1 AFM). The
plans therefore do not depend on the unrecorded SEM time. Each report lists the bound
under `sem_frame_bounds`.

**Height model tuning on held-out halves.** Ridge, gradient-boosted trees, a small
CNN and a ridge+CNN ensemble were trained on the residual of the physics model and
scored on the other half of the AFM footprint (4 folds), clean and under noise ×2/×4,
AFM shifts of 0.25/0.5/1 µm and 2×/4× binning. Only ridge held up: trees overfit
(training r 0.78, held-out 0.67 on polymer broad) and the CNN changed between training
runs. On top of the current default height method (`physics_lnC`), 4-fold held-out:

| Field | Default r / RMSE (nm) | + ridge r / RMSE (nm) | Used |
|---|---|---|---|
| Polymer broad | 0.688 / 29.17 | **0.696 / 29.11** | default + ridge |
| Polymer fine | 0.315 / 12.34 | 0.314 / 12.07 | default |
| Brass | 0.718 / 22.38 | 0.707 / 22.23 | default |

Ridge is kept only where both r and RMSE improve. On the weakest fine-field fold even a
model fitted on that half itself reaches only r 0.04: the limit there is the data, not
the model. Full tables, including the stress tests (run against the earlier gain + ln C
model): [docs/HEIGHT_MODEL_TUNING.md](docs/HEIGHT_MODEL_TUNING.md).

**Height uncertainty (σ), held-out halves.** σ is now max(c · regional relief, edge /
slope / boundary-distance model), fitted on cross-fitted errors along x and y
(`LocalErrorModel`); band widths come from the worst cross-fit split. On the real polymer fields (`tools/sigma_heldout.py`):

| Field | ±1σ coverage (target 0.68) | ±2σ (0.95) | ENCE | Spearman σ vs error | RMSE trusted / flagged |
|---|---|---|---|---|---|
| Broad, before → after | 0.51 → **0.76** | 0.84 → **0.93** | 1.09 → **0.61** | 0.06 → **0.17** | 26 / 32 → **22 / 33 nm** |
| Fine, before → after | 0.67 → **0.71** | 0.95 → **0.96** | 0.45 → 0.47 | 0.06 → **0.32** | 11 / 13 → **7 / 15 nm** |

Where the field has more BSD relief than any AFM-calibrated area, σ is marked
`extrapolated` (an applicability-domain check, after weighted conformal prediction and
ensemble spread were tried and did not help). Two findings changed how σ is set there:

1. **The old extra widening was in the wrong place.** σ = c · relief already grows with the
   relief, and an extra (relief / limit)^0.5 factor over-covered the flagged pixels
   (68 % band 0.83, 95 % band 0.97). Leave-one-field-out on the interval score
   (Gneiting & Raftery, *JASA* 2007) picked no extra factor on all three fields.
2. **The misses were next to the flagged area, not in it.** 84–89 % of the error variance
   on the failing folds is low-frequency (> 15 px): the height is integrated from slopes,
   so an out-of-range high-relief area leaks its error into the low-relief pixels around
   it. σ² of the flagged pixels is now spread over the relief window (1/8 of the field,
   an existing scale, not tuned) and σ is the larger of the two
   (`spread_from_extrapolated`). Fields with nothing flagged are unchanged.

12 held-out halves on the real fields (`tools/sigma_heldout.py`):

| Field | 68 % / 95 % coverage, mean | worst fold | ENCE | interval score |
|---|---|---|---|---|
| Brass, before → after | 0.81 / 0.93 → **0.87 / 0.97** | 0.55 / 0.76 → **0.71 / 0.90** | 0.66 → **0.50** | −9.5 % |
| Polymer broad | 0.76 / 0.93 → **0.82 / 0.94** | 0.50 / 0.81 → **0.60 / 0.84** | 0.61 → **0.51** | −11 % |
| Polymer fine | 0.71 / 0.96 → 0.71 / 0.96 | unchanged | 0.48 → 0.47 | −0.6 % |

On the synthetic phantoms (3 families × 4 seeds × 4 folds) only 1–2 % of pixels are
flagged and every score moves by under 0.3 %. The hardest fold (polymer broad, AFM on the
top half) still covers only 60 % at the 68 % band: its training half shows 8–10 nm errors,
the other half 37 nm, so nothing in the AFM data predicts it. The report flags that area and
asks for one AFM frame there. Details: [docs/HEIGHT_MODEL_TUNING.md](docs/HEIGHT_MODEL_TUNING.md).

**Live literature.** With the Valency Direct API (below), the reports cite
PubMed/arXiv papers found by `semantic_search_papers`. Example: Neggers et al.,
*Principal image decomposition for multi-detector BSE topography reconstruction*,
Ultramicroscopy (2021), for BSD-vs-AFM. `tools/valency_check.py` also calls
`list_sources` (9 sources) to prove that authenticated tool calls work. Reports and figures are in `reports/real/`
(git-ignored, regenerate with the command above).

**How Valency MCP Bond helped (Best Use of Valency MCP).** Bond is the literature step
of the co-pilot, called from our own Python code through its Direct API
(`https://mcp.valency.io/`, bearer token; `src/agent_copilot.py`, `ValencyMCPProvider`).

* **Where it sits.** After the pipeline has ranked the regions of interest, each ROI
  gets one query built from its material system and measured evidence (for example
  BSD Z contrast in Cu-Zn brass, or BSD height against AFM). Bond's
  `semantic_search_papers` returns papers with PubMed/arXiv links, and those papers are
  the only ones Claude may cite for that ROI.
* **No invented references.** Claude writes the interpretation from the pipeline's JSON
  and the numbered Bond results only, and every citation is checked against that list.
  Before Bond, references came from a hand-curated list labelled *verify before citing*.
  With Bond they are retrieved and linkable per region.
* **The right physics for the right sample.** Retrieval is per material system, so a
  brass report never cites polymer charging papers, and the reverse.
* **Independent precedent for our method.** For the BSD-vs-AFM regions Bond returned
  Neggers et al., *Principal image decomposition for multi-detector backscatter electron
  topography reconstruction*, Ultramicroscopy (2021): published support for rebuilding
  surface height from multi-segment BSE detectors, which is the core of our height step.
* **Traceable.** Each report's metrics JSON records whether Bond or the offline fallback
  supplied the references. `tools/valency_check.py` proves the connection before a run
  (`list_sources`: 9 sources, plus one search). If Bond is unreachable, the report still
  builds offline and says so.

## Closed loop: plan → acquire → re-plan (`src/closed_loop.py`)

The planner recommends one measurement per ROI. `src/closed_loop.py` runs the loop:
1. send the top action to an instrument;
2. write the returned data into the aligned stack;
3. recompute the BSD benchmark, re-score every ROI and pick the next action;
4. stop when no action has positive net utility or the time budget is spent.

An action is never repeated on the same ROI.

The planner's uncertainty is its own estimate, so the loop is scored against a **hidden ground truth**. `PhantomInstrument` measures the phantom that produced the survey data. After every step we compare the current best estimates in the ROIs with the truth:
- **height:** AFM where measured, otherwise the BSD reconstruction;
- **Zn fraction over the ROI maps;**
- **Zn fraction at each ROI's feature peak.**

We compare the planner with fixed policies on 8 brass ROIs over a 90-minute budget, on six phantom seeds. Overall = mean of the time-averaged map and feature-peak errors, 1.0 at the start; lower is better. Seeds 4 and 5 were never used during development.

| Policy | s0 | s1 | s2 | s3 | s4 | s5 | Mean | Min used |
|---|---|---|---|---|---|---|---|---|
| **Planner, budget-aware** (best gain per minute) | **0.794** | **0.784** | **0.789** | **0.823** | 0.789 | **0.777** | **0.793** | 84 |
| Planner (stops when net utility ≤ 0) | 0.805 | 0.809 | 0.807 | 0.824 | **0.778** | 0.796 | 0.803 | 29 |
| Point EDS on every ROI | 0.805 | 0.810 | 0.807 | 0.828 | 0.798 | 0.797 | 0.807 | 16 |
| EDS map on every ROI | 0.899 | 0.927 | 0.883 | 0.940 | 0.890 | 0.900 | 0.906 | 90 |
| Random actions (mean of 5) | 0.917 | 0.898 | 0.920 | 0.909 | 0.920 | 0.905 | 0.911 | 82 |
| AFM on every ROI | 0.945 | 0.975 | 1.030 | 0.930 | 1.020 | 0.929 | 0.971 | 80 |

What this shows:
- The budget-aware planner beats point EDS on every ROI on all six phantoms; the stop-early planner ties it on two and beats it on four. The budget-aware planner starts with point EDS where chemistry at the feature is the main unknown, then spends the remaining time on zoom BSD and EDS maps where they still add information; it books no AFM, because the calibrated BSD height is already good to about 1 nm.
- The margins are small (0.005–0.026): point EDS everywhere is a strong baseline on brass. The planner's value is that it gets there without being told, and on PS/LDPE it does the same once the survey's undetected O is treated as unknown rather than absent (below).
- Earlier versions over-booked AFM, because they ignored the calibrated BSD height. Fixing that from the data, not by retuning the cost penalty, closed the gap (a larger penalty helped one phantom and hurt another).

Run it:

```
python -m src.closed_loop             # reports/closed_loop_brass.{json,png}
python -m src.closed_loop --seeds 0 1 2 3 4 5   # six phantoms, reports/closed_loop_brass_seeds.json (~3 min)
python -m src.closed_loop --family all          # brass, PS/LDPE and Nb3Sn: reports/closed_loop_<family>.{json,png}
```

**Other phantom families.** The loop also runs on the PS/LDPE blend and the Nb3Sn wire (`--family ps_ldpe|nb3sn|all`). Composition is scored as the fraction of one tracer element: O / (C + O) on the polymer (it marks the LDPE matrix), Sn / (Cu + Nb + Sn + Ta) on the wire (it separates bronze, Nb3Sn and unreacted Nb). The simulated EDS is calibrated to each survey's own count scale (`calibrate_eds`). The polymer survey spectrum image does not detect O at all (3% of the matrix); there the detector gain of C is used, so a long point spectrum can find O that the survey missed. Seed 0, 90 minutes, overall error (lower is better):

| Policy | Brass | PS/LDPE | Nb3Sn |
|---|---|---|---|
| Planner, budget-aware | **0.794** | **0.732** | 0.789 |
| Planner (stops when net utility ≤ 0) | 0.797 | 0.802 | **0.787** |
| Point EDS on every ROI | 0.804 | 0.802 | 0.796 |
| EDS map on every ROI | 0.896 | 0.865 | 0.936 |
| AFM on every ROI | 0.944 | 0.901 | 0.995 |
| Random actions (mean of 5) | 0.923 | 0.851 | 0.925 |

On all three families the budget-aware planner now beats every fixed policy.

**Polymer: two fixes that closed the gap to point EDS.** Earlier the planner lost to "point EDS on every ROI" on every polymer phantom (0.918 vs 0.808 on seeds 4–7). We found two causes.

1. **A simulator bug.** Zoomed BSD frames were rendered with brass's composition leak (2.5 µm), while the polymer survey BSD has none. So every zoom frame made the polymer height worse (2.35 → 3.61 nm over 8 frames on seed 2). Each family now carries its own leak (`Family.z_leak_um`; 0 for PS/LDPE), and a test checks that zoom BSD no longer degrades the polymer height.
2. **A reasoning error in the planner.** The planner treated a weak EDS–BSD correlation (|r| = 0.02) as proof that EDS cannot separate the phases. But the survey O map is below its detection limit: its net counts are under Currie's L_D = 2.71 + 4.65·√B (Currie, *Anal. Chem.* 1968; the same criterion as NIST's EDS detection limits, Newbury & Ritchie). A map that does not detect an element cannot show that the element fails to separate the phases. Its correlation is attenuated by counting noise (Spearman's correction for attenuation), so it is not evidence against EDS. A point spectrum collects about 400× the counts, so its detection limit is about 20× lower.

    `feature_planner.eds_below_detection` now applies this test. When a mapped element is below L_D, EDS relevance is "unknown" (1.0) rather than "weak", and the hand-set 0.3 point-EDS discount for PS/LDPE is removed. Brass and Nb3Sn maps detect every element, so their plans are unchanged.

Result on eight polymer phantoms, 90 min, overall error (`python -m src.closed_loop --family ps_ldpe --seeds 0 1 2 3 4 5 6 7`):

| Policy | s0 | s1 | s2 | s3 | s4 | s5 | s6 | s7 | Mean |
|---|---|---|---|---|---|---|---|---|---|
| **Planner, budget-aware** | **0.732** | **0.807** | **0.661** | **0.691** | **0.670** | **0.760** | **0.793** | 0.686 | **0.725** |
| Planner (stops when net utility ≤ 0) | 0.802 | 0.811 | 0.769 | 0.797 | 0.769 | 0.827 | 0.794 | 0.777 | 0.793 |
| Point EDS on every ROI | 0.802 | 0.817 | 0.771 | 0.790 | 0.770 | 0.826 | 0.819 | 0.770 | 0.796 |
| EDS map on every ROI | 0.865 | 0.865 | 0.880 | 0.855 | 0.870 | 0.868 | 0.853 | 0.872 | 0.866 |
| Random actions (mean of 5) | 0.851 | 0.869 | 0.853 | 0.870 | 0.868 | 0.881 | 0.896 | 0.859 | 0.868 |
| AFM on every ROI | 0.901 | 0.977 | 0.887 | 0.920 | 0.965 | 0.964 | 0.922 | 0.916 | 0.932 |

The budget-aware planner beats point EDS on all eight phantoms (s7 by 0.016). It books point spectra first, then zoom BSD, then AFM. The polymer phantoms were not used to choose either fix: the detection-limit rule comes from the counting statistics, not from a fit. The stop-early planner ties point EDS (0.793 vs 0.796), because after the point spectra nothing else clears its cost penalty.

**Learned action values (`src/learn_values.py`).** The planner's expected gains come from hand-set priors. `python -m src.learn_values` runs the closed loop on training phantoms (seeds 0–3: random, fixed and planner policies, 445 steps), records each action's expected gain and the realised drop in error against the hidden truth, and fits one multiplier per action (least squares, shrunk towards 1 for few records). The fit is in `models/learned_action_values.json`:

| Action | Steps | Learned multiplier | Meaning |
|---|---|---|---|
| AFM | 81 | 3.91 | the priors undervalue AFM about 4× per unit of expected gain |
| EDS map | 113 | 0.97 | about right |
| Point EDS | 145 | 0.83 | slightly overvalued |
| Zoom BSD | 106 | 0.25 (floor) | no measurable effect on the error |

Tested on four phantoms not used in the fit (seeds 4–7), overall error (lower is better):

| Policy | s4 | s5 | s6 | s7 | Mean |
|---|---|---|---|---|---|
| **Budget-aware planner, learned values** | **0.734** | **0.774** | **0.724** | **0.748** | **0.745** |
| Budget-aware planner, hand-set values | 0.789 | 0.777 | 0.789 | 0.784 | 0.785 |
| Point EDS on every ROI | 0.798 | 0.797 | 0.789 | 0.806 | 0.798 |
| Stop-early planner, hand-set values | 0.778 | 0.796 | 0.805 | 0.805 | 0.796 |
| Stop-early planner, learned values | 0.898 | 0.920 | 0.897 | 0.902 | 0.904 |

The learned values help the budget-aware planner on all four (it ranks by gain per minute, so it still does the 2-minute point spectra first, then adds AFM where it pays). They hurt the stop-early planner: its fixed cost penalty per minute was tuned to the hand-set gains, so with AFM worth ~4× more it books 20-minute AFM scans first. The learned values are therefore **opt-in** (`learn_values.load_action_scales(...)`); the defaults, reports and tests use the hand-set priors. Expected and realised gains correlate only weakly step by step (r = 0.30), and all of this is on one synthetic brass phantom family.

**Learned across families.** `python -m src.learn_values --families brass ps_ldpe nb3sn --leave-one-family-out` fits one set of values on seeds 0–3 of all three families (1225 steps) and tests on held-out seeds 4–7 of each (`reports/learned_action_values_families.json`). Scales: AFM 2.94, EDS map 1.00, point EDS 0.68, zoom BSD 0.25 (the realised gain of a zoom BSD frame is about zero on average). Budget-aware planner, overall error on held-out phantoms:

| Tested on | Hand-set values | Learned on all three | Learned without this family |
|---|---|---|---|
| Brass, seeds 4–7 | 0.791 | **0.755** (better on 4/4) | 0.768 (better on 2/4, within 0.005 on 2) |
| PS/LDPE, seeds 4–7 (before the polymer fixes) | 0.918 | 0.852 (better on 4/4) | **0.843** (better on 4/4) |
| Nb3Sn, seeds 4–7 | 0.763 | 0.764 (tie: within 0.006) | 0.763 (tie) |

So the values transfer to a material the fit never saw: they help brass and the polymer and leave the wire unchanged. These learned values were fitted before the two polymer fixes above. Since the fixes, the hand-set planner (0.727 on polymer seeds 4–7) beats both the learned planner and point EDS (0.796). As on brass, the stop-early planner gets worse with learned values (0.819 → 0.881 over all twelve), so the values stay opt-in.

Re-tuning the stop-early planner's penalty for the learned values does not fix this. The best penalty on the training phantoms (0.06 per minute) scores 0.799 there, against 0.811 for hand-set values, but **0.871 vs 0.796 on the held-out phantoms**. The optimum is a knife edge (0.045 gives 0.874, 0.07 stops after 21 min), so the stop-early planner keeps hand-set values (table in `src/learn_values.py`).

**Fix: rank by gain per minute, stop on net utility.** The failure was in how the stop-early planner chose, not in its penalty. It took the action with the largest net utility (gain − 0.012/min × minutes), so once learned values made AFM worth ~4× more it booked a 20-minute AFM scan first. It now uses cost-benefit greedy selection, the standard rule for budgeted sensor selection (Krause & Guestrin, UAI 2005; Leskovec et al., KDD 2007): among the actions worth their time (net utility > 0) it takes the best gain per minute, and it stops when none is left. Held-out phantoms (seeds 4–7), overall error, lower is better (minutes used in brackets):

| Family | Stop-early, learned, before | **Stop-early, learned, now** | Stop-early, hand-set, before | Stop-early, hand-set, now |
|---|---|---|---|---|
| Brass | 0.889 (80) | **0.745** (78) | 0.794 (22) | 0.790 (84) |
| PS/LDPE | 0.840 (80) | **0.681** (76) | 0.792 (16) | 0.727 (84) |
| Nb3Sn | 0.979 (80) | **0.767** (76) | 0.763 (68) | 0.764 (76) |

With learned values it is better on 12 of 12 phantoms and now equals the budget-aware planner. With hand-set values it is equal or better, but it stops later: cheap point spectra no longer lower the bar for AFM, so it keeps going while actions still pay (16–22 → 84 min on brass and polymer). The learned values stay opt-in only because they were fitted on synthetic phantoms; nothing about the planners blocks them any more. Test: `tests/test_closed_loop.py::test_stop_early_planner_takes_best_gain_per_minute_with_learned_values`.

**Digital twins (`src/twin_adapter.py`).** An instrument only needs `acquire(action_id, X_um, Y_um) -> {layer: values}`. `DTMicroscopeAFM` serves the planner's AFM action from the University of Tennessee SPM twin ([DTMicroscope](https://github.com/pycroscopy/DTMicroscope)), through its Pyro5 server or its Python class, with optional tip/PID artefacts. It maps our stage µm onto the twin's field, scans the height channel and resamples it; points outside the twin's field are left unwritten. `RoutedInstrument` sends AFM to the twin and everything else to the phantom. It is tested against stand-ins with the twin's interface, and it has been run against the live twin server (DTMicroscope 0.0.1, `run_server_afm`, `dset_spm1.h5`): `python -m src.twin_adapter --pyro PYRO:microscope.server@localhost:9092 ...` reads the 5 × 5 µm field and ends with `OK: the closed loop can use this twin as its AFM.` (steps in `docs/MANUAL_STEPS.md`).

**Whole loop scored against the twin (`src/twin_loop.py`).** The twin's artefact-free height scan (256 × 256 px, 5 µm, 105 nm range) becomes the hidden truth. A brass composition is laid on it (the twin has no chemistry), and the brass survey (SE, 4-quadrant BSD with the composition leak, EDS maps, a partial AFM survey) is rendered on that surface at the brass layout scaled to 5 µm. The pipeline registers it and plans 8 ROIs. Then every AFM action is a live twin scan with its feedback-lag artefact on (`real_PID`, 1.08 nm RMSE against the clean surface); the other actions measure the same surface. With the twin server running: `python -m src.twin_loop --data-path dset_spm1.h5`. Result (90 min, overall error, lower is better; 15 live twin scans):

| Policy | Overall | Height RMSE at the end (nm) |
|---|---|---|
| Planner (stops when net utility ≤ 0) | **0.621** | 0.48 |
| AFM on every ROI | 0.652 | 0.48 |
| Planner, budget-aware | 0.658 | 0.48 |
| Point EDS on every ROI | 0.778 | 4.48 |
| EDS map on every ROI | 0.849 | 4.48 |
| Random actions (mean of 5) | 0.599 | 0.48 |

On this surface relief is large (105 nm) and one AFM scan covers the whole 5 µm field, so whichever policy books AFM early wins most of the height error back; random actions do so by chance. The planner books AFM itself, where on brass it books none, and it beats every fixed policy.

The INL Virtual SEM Simulator still has no public API we could find (checked 16 Dec 2026), so it has no adapter; the EDMORE SEM twin covers the SEM side.

## Hackathon submission

| Deliverable | Where |
|---|---|
| Code | this repository |
| 1–2 page summary | Google Doc "MOBLANDS – Find It, Measure It – Summary", in the team's Google Drive; text in `docs/SUMMARY.md` |
| ~2 min video | `docs/video/MOBLANDS_demo_captioned.mp4`, captions in `docs/video/captions.srt`, script in `docs/VIDEO_SCRIPT.md` |
| Checklist | `docs/SUBMISSION.md` |

### Running the co-pilot with live Valency MCP literature
1. Valency MCP Bond's Direct API: `export VALENCY_MCP_URL=https://mcp.valency.io/` and `VALENCY_API_KEY=<token>`, the token from Valency Hub → Settings → Access tokens (sent as `Authorization: Bearer <token>`). The co-pilot calls `semantic_search_papers` and reads the argument name from the tool's schema. A local server can be set with `VALENCY_MCP_COMMAND` instead.
2. Check the connection: `python tools/valency_check.py`. It calls `list_sources` (this proves that authenticated calls work), lists the tools, runs one search and prints the references. Exit code 0 means the connection is live.
3. Run online: `python evaluate.py` (without `--offline`). Each report's metrics JSON records whether Valency or the offline fallback supplied the references.

## Roadmap

- [x] **Step 1:** layout, `data_loader.py`, `inspect_dataset.py`, `synthetic.py`, tests
- [x] **Step 2:** `registration.py`, `bsd_geometry.py`, tests on phantoms with known ground truth
- [x] **Step 3:** `feature_planner.py`, `agent_copilot.py`, `pipeline.py`, `evaluate.py`, `app.py`
- [x] **Closed loop:** `closed_loop.py` runs plan → acquire → re-plan against hidden ground truth
- [x] **Digital twin:** `twin_adapter.py` serves the AFM action from the UTK SPM twin (DTMicroscope)
- [x] **Live SPM twin:** the adapter runs against the live DTMicroscope server, and `twin_loop.py` scores a whole loop against the twin's artefact-free surface, with AFM served by live twin scans (feedback-lag artefact)
- [x] **SEM twin:** `EdmoreSEM` drives the EDMORE GeminiSEM twin (SmartSEM-style API) for SE + ESB zooms; tested on a fake API, run it against the app with `python -m src.twin_adapter --edmore 127.0.0.1:8300`
- [ ] INL Virtual SEM adapter: still no public API (checked 16 Dec 2026); needs it from the INL team
- [x] **Learned action values:** `learn_values.py` fits them from closed-loop runs; better on 4 of 4 held-out phantoms for the budget-aware planner
- [x] **Stop-early planner with learned values (fixed):** re-tuning its penalty did not transfer (0.871 vs 0.796); ranking by gain per minute among the actions worth their time (cost-benefit greedy) does, on all three families
- [x] **Three phantom families:** the closed loop runs on brass, PS/LDPE and Nb3Sn; values learned on all three beat hand-set values on 9 of 12 held-out phantoms (within 0.006 on the other 3), and help on a family left out of the fit
- [x] **Real data:** package reader + wide-search registration; all three samples pass
- [x] **Real-data follow-ups:** AFM cross-check against BSD height (polymer fine 0.17 → 0.54; broad flagged contested); planner charges acquisition times measured from the metadata; live Valency literature in the reports
- [x] Polymer broad-area AFM: the height references disagree by 0.66 µm. Same-scan FIRE maps break the tie 2–0 for the placement used

## Reproducibility

Phantoms are seeded and every step is deterministic. With `--offline` (or no
credentials) there are no network calls. Each report records the input hash,
package versions and a UTC timestamp. `reports/benchmark_summary.json` collects every
check.

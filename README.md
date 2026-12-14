# Find It, Measure It — AI-Guided Correlative Microscopy

Submission for **Challenge 1.22** (Quantum Design USA), *Machine Learning for Microscopy
Hackathon 3*, Dec 15–17 2026.

The aim is an evidence-based correlative workflow for SE, 4-quadrant BSD, EDS and
AFM/FIRE data. Across the Cu-Zn brass, PS/LDPE and Nb3Sn datasets it should:

1. **find** features worth measuring,
2. **decide** whether image contrast comes from *composition* (Z) or *surface shape*
   (BSD photometric stereo benchmarked against AFM), and
3. **recommend the next measurement**: where, with which modality, and why the slower
   measurement is (or is not) worth it.

> Status: **Step 1 done** (repository layout, unified loader, dataset inspector,
> synthetic phantoms and tests). Steps 2–3 are planned, see the [roadmap](#roadmap).

---

## Repository layout

```
MNCF/
├── README.md
├── requirements.txt / environment.yml / pyproject.toml
├── inspect_dataset.py          # CLI: channels, units, bounds, hierarchy, missing channels
├── app.py                      # [Step 3] Streamlit + Plotly judge dashboard
├── evaluate.py                 # [Step 3] headless end-to-end benchmark on all 3 samples
├── src/
│   ├── data_loader.py          # [Step 1] CorrelativeSample / Field / Channel / ScanRegion
│   ├── synthetic.py            # [Step 1] physically consistent multi-modal phantoms
│   ├── registration.py         # [Step 2] metadata init → NMI/phase-corr → affine → TPS
│   ├── bsd_geometry.py         # [Step 2] 4Q-BSD composition + Frankot-Chellappa height vs AFM
│   ├── feature_planner.py      # [Step 3] ROI detection, info-gain/cost ranking, next step
│   └── agent_copilot.py        # [Step 3] LLM + Valency MCP grounding, reports, offline mode
├── tests/
│   ├── conftest.py             # builds synthetic datasets once per session
│   └── test_data_loader.py
├── data/                       # datasets go here (git-ignored) — see data/README.md
└── reports/                    # <sample>_report.md, <sample>_metrics.json, figures
```

## Quick start

```bash
conda env create -f environment.yml && conda activate mncf   # or: pip install -r requirements.txt
python inspect_dataset.py --demo            # synthetic data, no download needed
python inspect_dataset.py data/ -v --stats --json reports/inspection.json
pytest                                       # 61 tests, ~2 s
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

### Before using the real datasets

The loader's naming rules were validated on synthetic exports in several vendor
styles. Run `python inspect_dataset.py data/ -v` on the real Quantum Design files,
check the result against their JSON sidecars, and add any new spelling to the
`_CTX` patterns or key lists in `data_loader.py`. The test table in
`tests/test_data_loader.py::test_classify` makes that a one-line change.

## Roadmap

- [x] **Step 1:** layout, `data_loader.py`, `inspect_dataset.py`, `synthetic.py`, tests
- [ ] **Step 2:** `registration.py` (confidence and residual maps) and `bsd_geometry.py`
      (Frankot-Chellappa/Poisson height, RMSE/r/SSIM vs AFM, geometry-vs-composition
      residual). Unit tests on the synthetic phantoms, which have known ground truth.
- [ ] **Step 3:** `feature_planner.py`, `agent_copilot.py` (Valency MCP plus offline
      fallback), `evaluate.py`, `app.py`

## Reproducibility

The phantoms are seeded, the loader is deterministic and there are no network calls
in Steps 1–2. Reports (Step 3) will record the inputs, versions and timestamps.

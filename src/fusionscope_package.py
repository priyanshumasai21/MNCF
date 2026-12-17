"""Reader for the official FusionScope hackathon data package (Challenge 1.22).

The package (``FusionScope_Hackathon_<Sample>_Dataset_<date>/data/<Sample>/...``)
ships TIFF/NumPy exports with one JSON sidecar per file. Three sidecar layouts
occur, and all three are read here:

* brass:    ``frame_info.{xStart,xEnd,yStart,yEnd}`` (µm, stage frame)
* polymer:  ``source_frame_info.{xStart,...}`` plus ``source_region_info``
* wire:     ``region_origin_{x,y}_um`` + ``scan_{width,height}_um``

The package documents its convention in the overlap-mask sidecars: "xStart/yStart
map to first column/row; xEnd/yEnd map to last column/row", i.e. y increases down
the rows, which is the convention of :class:`~src.data_loader.ScanRegion`.

The generic, heuristic loader in :mod:`src.data_loader` misreads this layout
(overlap masks taken for heights, energy axes for spectra, no calibration), so
:func:`src.data_loader.load_all_samples` hands package folders to this module,
which maps every file by name. Files that are derived products of the package
authors (``*_feature_aligned_to_sem``, ``*_on_sem_grid``, overlap masks) are not
used as pipeline inputs; the AFM-to-SEM landmark transform is read separately by
:func:`package_registration_reference` so the pipeline's own registration can be
compared with it.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Callable

import numpy as np

from .data_loader import (SAMPLE_SPECS, Channel, CorrelativeSample, Field, Modality,
                          ScanRegion, _read_tiff, canonical_unit)

__all__ = ["is_package_sample", "discover_package_samples", "load_package_sample",
           "package_registration_reference"]

_SAMPLE_DIRS = {"Brass": "brass", "Polymer": "ps_ldpe", "Superconducting_Wire": "nb3sn"}


# -----------------------------------------------------------------------------
# discovery
# -----------------------------------------------------------------------------
def _sample_dir(p: Path) -> tuple[str, Path] | None:
    """(sample_type, data/<Sample> dir) if ``p`` is a package root or sample dir."""
    p = Path(p)
    if p.name in _SAMPLE_DIRS and p.parent.name == "data":
        return _SAMPLE_DIRS[p.name], p
    data = p / "data"
    if data.is_dir():
        for name, st in _SAMPLE_DIRS.items():
            if (data / name).is_dir():
                return st, data / name
    return None


def is_package_sample(p: str | Path) -> bool:
    return Path(p).is_dir() and _sample_dir(Path(p)) is not None


def discover_package_samples(data_root: str | Path) -> dict[str, Path]:
    """{sample_type: data/<Sample> dir} for every package below ``data_root``."""
    root = Path(data_root).expanduser().resolve()
    hit = _sample_dir(root)
    if hit:
        return {hit[0]: hit[1]}
    found: dict[str, Path] = {}
    for d in sorted(x for x in root.iterdir() if x.is_dir() and not x.name.startswith(".")):
        hit = _sample_dir(d)
        if hit and hit[0] not in found:
            found[hit[0]] = hit[1]
    return found


# -----------------------------------------------------------------------------
# sidecar parsing
# -----------------------------------------------------------------------------
def _json(p: Path) -> dict:
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return {}


def _shape(meta: dict) -> tuple[int, int] | None:
    s = meta.get("shape_yx") or meta.get("shape_yx_pixels") or meta.get("shape")
    return (int(s[0]), int(s[1])) if isinstance(s, list) and len(s) >= 2 else None


def region_from_sidecar(meta: dict, shape: tuple[int, int] | None = None,
                        frame: str = "stage") -> ScanRegion | None:
    """Physical bounds (pixel edges, µm) from any of the three sidecar layouts."""
    shape = shape or _shape(meta)
    fi = meta.get("frame_info") or meta.get("source_frame_info") or {}
    rot = float(fi.get("rotation") or meta.get("region_rotation_angle") or 0.0)
    if all(isinstance(fi.get(k), (int, float)) for k in ("xStart", "xEnd", "yStart", "yEnd")):
        x0, x1, y0, y1 = (float(fi[k]) for k in ("xStart", "xEnd", "yStart", "yEnd"))
        # xStart/xEnd are the first/last pixel centres -> extend by half a pixel.
        ny, nx = shape if shape else (2, 2)
        dx = (x1 - x0) / max(nx - 1, 1)
        dy = (y1 - y0) / max(ny - 1, 1)
        return ScanRegion(x0 - dx / 2, y0 - dy / 2, dx * nx, dy * ny, rotation_deg=rot,
                          absolute=True, frame=frame, source="fusionscope_sidecar")
    if "region_origin_x_um" in meta and "scan_width_um" in meta:
        return ScanRegion(float(meta["region_origin_x_um"]), float(meta["region_origin_y_um"]),
                          float(meta["scan_width_um"]),
                          float(meta.get("scan_height_um", meta["scan_width_um"])),
                          rotation_deg=rot, absolute=True, frame=frame,
                          source="fusionscope_sidecar")
    return None


def _units(meta: dict) -> str | None:
    u = meta.get("signal_units", meta.get("units"))
    if not u or not isinstance(u, str) or "not encoded" in u or u.startswith("Instrument"):
        return "a.u."
    if u.startswith("a.u."):
        return "a.u."
    if u.startswith("%"):
        return "%"
    return canonical_unit(u) or u


# -----------------------------------------------------------------------------
# channel construction
# -----------------------------------------------------------------------------
def _image_loader(path: Path, bin_by: int = 1) -> Callable[[], np.ndarray]:
    def load() -> np.ndarray:
        a = np.load(path) if path.suffix == ".npy" else _read_tiff(path)
        a = np.asarray(a, dtype=np.float32)
        if a.ndim == 3 and a.shape[-1] in (3, 4):
            a = a[..., :3].mean(-1)
        if bin_by > 1:
            ny, nx = (a.shape[0] // bin_by) * bin_by, (a.shape[1] // bin_by) * bin_by
            a = a[:ny, :nx].reshape(ny // bin_by, bin_by, nx // bin_by, bin_by).mean((1, 3))
        return a
    return load


def _image(name: str, mod: Modality, path: Path, frame: str, *, element: str | None = None,
           quadrant: int | None = None, bin_by: int = 1, region_meta: dict | None = None,
           note: str | None = None) -> Channel | None:
    if not path.is_file():
        return None
    meta = _json(path.with_suffix(".json"))
    shape = _shape(meta)
    reg = region_from_sidecar(region_meta or meta, shape, frame)
    if shape and bin_by > 1:
        shape = (shape[0] // bin_by, shape[1] // bin_by)
    px = (reg.width_um / shape[1], reg.height_um / shape[0]) if (reg and shape) else None
    ch = Channel(name=name, modality=mod, kind="image", source=path, units=_units(meta),
                 metadata=meta, shape=shape, dtype="float32", region=reg, pixel_size_um=px,
                 element=element, quadrant=quadrant, _loader=_image_loader(path, bin_by))
    if bin_by > 1:
        ch.notes.append(f"binned {bin_by}x{bin_by} on load (source {shape[0] * bin_by} px)")
    if note:
        ch.notes.append(note)
    if reg is None:
        ch.notes.append("no scan coordinates in sidecar")
    return ch


def _spectrum_image(path: Path, energy_path: Path, meta_path: Path, region_meta: dict,
                    frame: str) -> Channel | None:
    if not (path.is_file() and energy_path.is_file()):
        return None
    e_kev = np.load(energy_path).astype(float) / 1000.0
    arr = np.load(path, mmap_mode="r")
    shape = tuple(arr.shape)
    reg = region_from_sidecar(region_meta, shape[:2], frame)
    px = (reg.width_um / shape[1], reg.height_um / shape[0]) if reg else None
    return Channel(name="EDS_SI", modality=Modality.EDS, kind="spectrum_image", source=path,
                   units="counts", metadata=_json(meta_path), shape=shape,
                   dtype=str(arr.dtype), region=reg, pixel_size_um=px, energy_axis_keV=e_kev,
                   _loader=lambda: np.asarray(np.load(path), dtype=np.float32))


def _spectrum(name: str, path: Path, energy_path: Path) -> Channel | None:
    if not (path.is_file() and energy_path.is_file()):
        return None
    e = np.load(energy_path).astype(float) / 1000.0
    return Channel(name=name, modality=Modality.EDS, kind="spectrum", source=path,
                   units="counts", metadata=_json(path.with_suffix(".json")),
                   shape=(int(e.size),), dtype="float64", energy_axis_keV=e,
                   _loader=lambda: np.asarray(np.load(path), dtype=float))


def _field(fid: str, role: str, chans: list[Channel | None], region_from: str) -> Field:
    f = Field(field_id=fid, role=role)
    for c in chans:
        if c is not None:
            c.field_id = fid
            f.channels[c.name] = c
    lead = f.channels.get(region_from)
    f.region = lead.region if lead is not None else next(
        (c.region for c in f.channels.values() if c.region is not None), None)
    return f


def _quads(d: Path, fmt: str, frame: str) -> list[Channel | None]:
    # Cyclic order NE, NW, SW, SE: Q1/Q3 and Q2/Q4 are opposite pairs, which is all
    # bsd_geometry assumes (it tries all 8 dihedral assignments against AFM).
    return [_image(f"BSD_Q{i}", Modality.BSD, d / fmt.format(q), frame, quadrant=i)
            for i, q in enumerate(("ne", "nw", "sw", "se"), start=1)]


# -----------------------------------------------------------------------------
# per-sample layouts
# -----------------------------------------------------------------------------
def _brass(root: Path) -> list[Field]:
    s, e, fr = root / "SEM_BSD_AFM", root / "EDS", "stage:brass"
    q = [_image(f"BSD_Q{i}", Modality.BSD, s / f"bsd_{n}.tif", fr, quadrant=i)
         for i, n in enumerate(("NE", "NW", "SW", "SE"), start=1)]
    cube_meta = _json(e / "eds_spectral_cube_metadata.json")
    eds_map_meta = _json(e / "eds_Cu_element_map.json")
    main = _field("correlated", "correlated", [
        _image("SE", Modality.SE, s / "sem_secondary_electron.tif", fr),
        *q,
        _image("BSD_composition", Modality.BSD, s / "composition_processed.tif", fr),
        _image("BSD_height", Modality.BSD, s / "height_shape_from_shading_processed.tif", fr,
               note="saved FusionScope shape-from-shading reconstruction"),
        _image("AFM_height", Modality.AFM, s / "afm_height_retrace_processed.tif", fr),
        _image("EDS_Cu", Modality.EDS, e / "eds_Cu_element_map.tif", fr, element="Cu"),
        _image("EDS_Zn", Modality.EDS, e / "eds_Zn_element_map.tif", fr, element="Zn"),
        _spectrum_image(e / "eds_spectral_cube_counts.npy", e / "eds_spectral_energy_eV.npy",
                        e / "eds_spectral_cube_metadata.json",
                        cube_meta if region_from_sidecar(cube_meta, (90, 90)) else eds_map_meta,
                        fr),
        _spectrum("EDS_point_spectrum", e / "eds_point_spectrum_counts.npy",
                  e / "eds_point_spectrum_energy_eV.npy"),
    ], "SE")
    out = [main]
    sv = root / "optional_survey" / "Survey" / "sem_secondary_electron_survey.tif"
    if sv.is_file():
        out.append(_field("survey", "survey",
                          [_image("SE", Modality.SE, sv, "stage:brass")], "SE"))
    return out


def _polymer(root: Path) -> list[Field]:
    fr = "stage:polymer"
    b = root / "broad_area" / "SEM_BSD_AFM"
    broad = _field("broad_area", "correlated", [
        _image("SE", Modality.SE, b / "sem_se_broad.tif", fr),
        *_quads(b, "bsd_{}_broad.tif", fr),
        _image("BSD_composition", Modality.BSD, b / "bsd_composition_broad.tif", fr),
        _image("BSD_height", Modality.BSD, b / "bsd_height_broad.tif", fr,
               note="saved FusionScope BSD height reconstruction"),
        _image("AFM_height", Modality.AFM, b / "afm_topography_retrace.tif", fr),
        _image("FIRE_adhesion", Modality.FIRE, b / "fire_adhesion_retrace.tif", fr,
               note="exploratory: deflection sensitivity uncalibrated"),
        _image("FIRE_stiffness", Modality.FIRE, b / "fire_stiffness_retrace.tif", fr,
               note="exploratory: deflection sensitivity uncalibrated"),
    ], "SE")
    f, e = root / "fine_area" / "SEM_BSD_AFM", root / "fine_area" / "EDS"
    maps = sorted(e.glob("element_map_Z*_*.tif"))
    map_meta = _json(maps[0].with_suffix(".json")) if maps else {}
    fine = _field("fine_area", "correlated", [
        # 7.5 kV SE shares its frame with the BSD channels; the 15 kV frame is a
        # separate acquisition (~9 µm away in the package's own coordinates).
        _image("SE", Modality.SE, f / "sem_se_7p5kV.tif", fr),
        _image("SE_15kV", Modality.SE, f / "sem_se_15kV.tif", fr),
        *_quads(f, "bsd_{}.tif", fr),
        _image("BSD_composition", Modality.BSD, f / "bsd_composition.tif", fr),
        _image("BSD_height", Modality.BSD, f / "bsd_height_shape_from_shading.tif", fr,
               note="saved FusionScope shape-from-shading reconstruction"),
        _image("AFM_height", Modality.AFM, f / "afm_topography_retrace_processed.tif", fr),
        _image("FIRE_height", Modality.FIRE, f / "fire_topography_retrace_processed.tif", fr),
        _image("FIRE_adhesion", Modality.FIRE, f / "fire_adhesion_retrace.tif", fr,
               note="exploratory: deflection sensitivity uncalibrated"),
        _image("FIRE_stiffness", Modality.FIRE, f / "fire_stiffness_retrace.tif", fr,
               note="exploratory: deflection sensitivity uncalibrated"),
        *[_image(f"EDS_{p.stem.split('_')[-1]}", Modality.EDS, p, fr,
                 element=p.stem.split("_")[-1],
                 note="auto-identified element; polymer EDS contrast is weak/noisy")
          for p in maps],
        _spectrum_image(e / "eds_spectral_cube_counts.npy", e / "eds_spectral_energy_eV.npy",
                        e / "eds_spectral_cube_counts.json", map_meta, fr),
    ], "SE")
    return [broad, fine]


def _wire(root: Path) -> list[Field]:
    d = root / "AFM_SEM_EDS"
    fr60, fr700 = "stage:wire10", "stage:wire11"   # two separate experiments
    over = _field("overview_700um", "overview_700um", [
        _image("SE", Modality.SE, d / "se_700um_1000px.tif", fr700),
        *[_image(f"EDS_{el}", Modality.EDS, d / f"eds_{el}_700um_1000px.tif", fr700, element=el)
          for el in ("C", "N", "O", "Al", "Si", "Cu", "Nb", "Sn")],
    ], "SE")
    f60 = _field("correlated_60um", "correlated_60um", [
        _image("SE", Modality.SE, d / "se_60um_4000px.tif", fr60, bin_by=4),
        _image("AFM_height", Modality.AFM, d / "afm_topography_retrace_60um_500px.tif", fr60),
        *[_image(f"EDS_{el}", Modality.EDS, d / f"eds_{el}_60um_1000px.tif", fr60, element=el)
          for el in ("Cu", "Nb", "Sn", "Ta")],
    ], "SE")
    f20 = _field("nested_afm_20um", "nested_afm_20um", [
        _image("AFM_height", Modality.AFM, d / "afm_topography_retrace_20um_500px.tif", fr60),
        _image("AFM_phase", Modality.AFM, d / "afm_phase_retrace_20um_500px.tif", fr60),
    ], "AFM_height")
    if f60.region and f20.region and f60.region.contains(f20.region):
        f20.parent_id = f60.field_id
        f20.nesting_evidence = "saved scan coordinates of the same experiment (Wire10)"
        f60.children.append(f20.field_id)
    _nest_by_image_placement(over, f60, d / "se_700um_1000px.tif", d / "se_60um_4000px.tif")
    return [over, f60, f20]


def _nest_by_image_placement(over: Field, fld: Field, ov_path: Path, fld_path: Path) -> None:
    """Nest ``fld`` in ``over`` when a verified image placement exists for these files.

    The two come from separate sessions, so saved coordinates cannot relate them (the
    package metadata says so). A pose found by :func:`src.overview_placement.place_field`
    and checked there (z-score, margin, quarters) is cached with the SHA-256 of both SE
    files (``src/known_placements.json``, written by ``tools/place_wire_field.py --save``).
    Without a matching entry the overview stays a separate experiment.
    """
    from .overview_placement import cached_pose, pull_matrix

    if over.region is None or fld.region is None or not (ov_path.exists() and fld_path.exists()):
        return
    e = cached_pose(ov_path, fld_path)
    if e is None:
        return
    M = pull_matrix(e["pose"], (over.region.x_um, over.region.y_um), e["overview_pixel_um"],
                    fld.region.center_um)
    ck = e["checks"]
    fld.parent_id = over.field_id
    fld.nesting_evidence = (f"image placement (SE filament fingerprint, z {ck['z']:.1f}, "
                            f"{ck['quarters_agree']}/4 quarters agree); saved coordinates "
                            "are from another session")
    fld.placement = {"pull_M": M.tolist(), **e["pose"], **ck, "method": e["method"]}
    over.children.append(fld.field_id)


_LAYOUTS = {"brass": _brass, "ps_ldpe": _polymer, "nb3sn": _wire}


def load_package_sample(path: str | Path) -> CorrelativeSample:
    hit = _sample_dir(Path(path).expanduser().resolve())
    if hit is None:
        raise ValueError(f"{path} is not a FusionScope hackathon package sample")
    st, sdir = hit
    spec = SAMPLE_SPECS[st]
    pkg_root = sdir.parent.parent
    s = CorrelativeSample(sample_id=f"fusionscope_{st}", sample_type=st,
                          display_name=spec["display_name"], root=pkg_root,
                          metadata={"package": pkg_root.name, "reader": __name__})
    for f in _LAYOUTS[st](sdir):
        if not f.channels:
            s.warnings.append(f"{f.field_id}: no channels found")
            continue
        s.fields[f.field_id] = f
    for f in s.fields.values():
        for c in f.channels.values():
            if c.region is None and c.kind != "spectrum":
                s.warnings.append(f"{f.field_id}/{c.name}: no scan coordinates")
    return s


# -----------------------------------------------------------------------------
# the package authors' own registration, for comparison
# -----------------------------------------------------------------------------
def package_registration_reference(sample: CorrelativeSample) -> dict | None:
    """AFM→SEM landmark anchor shipped with the brass package, in stage µm.

    Returns the AFM-frame offset (dx, dy) in µm that the authors' feature-anchored
    similarity transform applies on top of the saved scan coordinates, or None.
    """
    if sample.sample_type != "brass":
        return None
    p = Path(sample.root) / "data" / "Brass" / "metadata" / "cross_modal_registration.json"
    m = _json(p).get("afm_to_sem")
    f = sample.fields.get("correlated")
    if not m or f is None or "AFM_height" not in f.channels or "SE" not in f.channels:
        return None
    se, afm = f.channels["SE"], f.channels["AFM_height"]
    sx, sy = se.pixel_size_um
    ax, ay = afm.pixel_size_um
    (au, av), (su, sv) = m["anchor_afm_xy_pixels"], m["anchor_sem_xy_pixels"]
    # stage position of the landmark according to each image's saved coordinates
    afm_xy = (afm.region.x_um + (au + 0.5) * ax, afm.region.y_um + (av + 0.5) * ay)
    sem_xy = (se.region.x_um + (su + 0.5) * sx, se.region.y_um + (sv + 0.5) * sy)
    return {"source": str(p), "landmark_sem_um": sem_xy, "landmark_afm_nominal_um": afm_xy,
            "afm_shift_um": (sem_xy[0] - afm_xy[0], sem_xy[1] - afm_xy[1]),
            "note": "single-landmark anchor by the package authors; not a full-field "
                    "validation"}

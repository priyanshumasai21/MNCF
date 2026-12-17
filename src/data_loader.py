"""Unified ingestion and metadata parsing for correlative SEM / BSD / EDS / AFM data.

This module turns a directory of open-format exports (TIFF / PNG / NPY / NPZ / CSV /
EMSA / RPL+RAW / HDF5) plus JSON metadata sidecars into a :class:`CorrelativeSample`:

    CorrelativeSample
      └── Field  (one acquisition field of view, e.g. "60 µm correlated field")
            ├── region: ScanRegion (physical bounds in µm, stage/sample frame)
            ├── parent_id / children  (e.g. 700 µm overview -> 60 µm -> 20 µm AFM)
            └── channels: {canonical name -> Channel}
                  Channel: lazily loaded array + units + pixel size + energy axis + provenance

Design principles
-----------------
* **Never silently invent physics.** Every assumption (default unit, inferred
  pixel size, size-only nesting, RGB->gray conversion ...) is written to
  ``Channel.notes`` / ``CorrelativeSample.warnings`` so it can be shown to the user.
* **Preserve units exactly.** Data units are kept as exported (e.g. AFM height in
  ``m`` or ``nm``); :meth:`Channel.data_as` converts length units on request.
  All spatial coordinates are expressed in micrometres (µm).
* **Tolerant of naming conventions.** Channel identity is inferred from the file
  stem, JSON metadata strings and (as a fallback) the directory names, using
  canonical names such as ``SE``, ``BSD_Q1``..``BSD_Q4``, ``BSD_composition``,
  ``BSD_height``, ``EDS_Cu``, ``EDS_SI``, ``EDS_point_spectrum``, ``AFM_height``,
  ``AFM_phase``, ``contact_height``, ``FIRE_modulus``.
* **Lazy.** Arrays are memory-mapped or read on first access to ``Channel.data``.

Coordinate convention
---------------------
``ScanRegion(x_um, y_um, width_um, height_um)`` gives the top-left corner of the
image (row 0, column 0 edge) in a shared sample/stage frame with x to the right
and y pointing *down the image rows*. ``Channel.pixel_to_um`` maps pixel centres.
If a region has no absolute position in the metadata, ``absolute=False`` and the
origin is (0, 0): such fields cannot be placed relative to each other from
metadata alone and must be registered from image content.

4-quadrant BSD convention
-------------------------
Quadrants are named ``BSD_Q1..BSD_Q4`` (letters A-D map to 1-4). Q1/Q3 and
Q2/Q4 are treated as the two opposing pairs, i.e. (Q_A - Q_C) and (Q_B - Q_D).
"""

from __future__ import annotations

import fnmatch
import json
import logging
import math
import re
from collections import defaultdict
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

import numpy as np

try:  # optional, but strongly recommended for scientific TIFFs (float32, multi-page)
    import tifffile
except ImportError:  # pragma: no cover - exercised only without tifffile
    tifffile = None

try:
    from PIL import Image
except ImportError:  # pragma: no cover
    Image = None

try:
    import h5py
except ImportError:  # pragma: no cover
    h5py = None

log = logging.getLogger(__name__)

__all__ = [
    "Modality",
    "ScanRegion",
    "Channel",
    "Field",
    "FieldSpec",
    "CorrelativeSample",
    "SAMPLE_SPECS",
    "XRAY_LINES_KEV",
    "load_sample",
    "load_all_samples",
    "discover_samples",
    "canonical_unit",
    "length_factor_um",
    "convert_length",
    "parse_quantity",
    "parse_length_um",
    "element_map_from_si",
]

# =============================================================================
# Units
# =============================================================================

_MICRO_SIGNS = ("µ", "μ")  # MICRO SIGN, GREEK SMALL LETTER MU

_UNIT_ALIASES = {
    # length
    "um": "µm", "micron": "µm", "microns": "µm", "micrometer": "µm", "micrometers": "µm",
    "micrometre": "µm", "micrometres": "µm",
    "nm": "nm", "nanometer": "nm", "nanometers": "nm", "nanometre": "nm",
    "mm": "mm", "millimeter": "mm", "millimeters": "mm", "cm": "cm",
    "m": "m", "meter": "m", "meters": "m", "metre": "m", "metres": "m",
    "pm": "pm", "å": "Å", "angstrom": "Å", "angstroms": "Å", "ang": "Å",
    # energy
    "kev": "keV", "ev": "eV",
    # counts / intensity
    "cts": "counts", "count": "counts", "counts": "counts", "cps": "counts/s",
    "a.u.": "a.u.", "au": "a.u.", "a.u": "a.u.", "arb": "a.u.", "arb.": "a.u.",
    "arb. units": "a.u.", "arbitrary": "a.u.", "arbitrary units": "a.u.",
    "dn": "DN", "gray": "a.u.", "grey": "a.u.", "intensity": "a.u.",
    # angles
    "deg": "deg", "degree": "deg", "degrees": "deg", "°": "deg", "rad": "rad",
    # electrical
    "v": "V", "mv": "mV", "uv": "µV", "na": "nA", "pa": "Pa",
    # mechanics
    "kpa": "kPa", "mpa": "MPa", "gpa": "GPa", "nn": "nN", "pn": "pN", "un": "µN",
    "n/m": "N/m", "hz": "Hz", "khz": "kHz",
    # composition
    "wt%": "wt%", "at%": "at%", "%": "%",
}

_LENGTH_FACTORS_UM = {"pm": 1e-6, "Å": 1e-4, "nm": 1e-3, "µm": 1.0, "mm": 1e3, "cm": 1e4, "m": 1e6}
_ENERGY_FACTORS_KEV = {"eV": 1e-3, "keV": 1.0}


def canonical_unit(unit: Any) -> str | None:
    """Return a canonical spelling of a unit string (``'um'``/``'μm'`` -> ``'µm'``).

    Unknown units are returned stripped but otherwise untouched so that no
    information is lost.
    """
    if unit is None:
        return None
    s = str(unit).strip()
    if not s:
        return None
    t = s
    for m in _MICRO_SIGNS:
        t = t.replace(m, "u")
    low = t.lower().strip()
    if low in _UNIT_ALIASES:
        return _UNIT_ALIASES[low]
    low2 = low.rstrip(".")
    if low2 in _UNIT_ALIASES:
        return _UNIT_ALIASES[low2]
    return s


def length_factor_um(unit: Any) -> float | None:
    """Multiplicative factor converting ``unit`` to micrometres, or None if not a length."""
    cu = canonical_unit(unit)
    return _LENGTH_FACTORS_UM.get(cu) if cu else None


def is_length_unit(unit: Any) -> bool:
    return length_factor_um(unit) is not None


def convert_length(value: Any, from_unit: Any, to_unit: Any) -> Any:
    """Convert a scalar/array between length units. Raises ValueError for non-lengths."""
    f_from, f_to = length_factor_um(from_unit), length_factor_um(to_unit)
    if f_from is None or f_to is None:
        raise ValueError(f"cannot convert {from_unit!r} -> {to_unit!r}: not both length units")
    return value * (f_from / f_to)


_NUM_UNIT_RE = re.compile(
    r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*([^\d\s,;].*?)?\s*$"
)
_PAIR_RE = re.compile(
    r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*([a-zA-Zµμ]+)?\s*[x×X*,]\s*"
    r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*([a-zA-Zµμ]+)?\s*$"
)


def parse_quantity(value: Any, default_unit: str | None = None) -> tuple[float, str | None] | None:
    """Parse ``60``, ``"60 µm"``, ``{"value": 60, "unit": "um"}`` or ``[60, "um"]``.

    Returns ``(magnitude, canonical_unit_or_default)`` or None if not a scalar quantity.
    """
    if isinstance(value, bool) or value is None:
        return None
    if isinstance(value, (int, float, np.integer, np.floating)):
        v = float(value)
        return (v, canonical_unit(default_unit)) if math.isfinite(v) else None
    if isinstance(value, str):
        m = _NUM_UNIT_RE.match(value)
        if not m:
            return None
        unit = m.group(2) or default_unit
        return float(m.group(1)), canonical_unit(unit)
    if isinstance(value, Mapping):
        num = None
        for k in ("value", "val", "magnitude", "v", "size", "length"):
            if k in value:
                num = value[k]
                break
        unit = None
        for k in ("unit", "units", "u"):
            if k in value:
                unit = value[k]
                break
        if num is None:
            return None
        q = parse_quantity(num, unit or default_unit)
        return q
    if isinstance(value, (list, tuple)) and len(value) == 2 and isinstance(value[1], str):
        return parse_quantity(value[0], value[1])
    return None


def parse_length_um(value: Any, default_unit: str | None = None) -> float | None:
    """Parse a scalar length and return it in µm (None if no length unit is known)."""
    q = parse_quantity(value, default_unit)
    if q is None:
        return None
    f = length_factor_um(q[1])
    return None if f is None else q[0] * f


def parse_length_pair_um(value: Any, default_unit: str | None = None) -> tuple[float, float] | None:
    """Parse ``[60, 45]``, ``"60 x 45 µm"``, ``{"x": 60, "y": 45, "unit": "um"}`` into µm."""
    if isinstance(value, str):
        m = _PAIR_RE.match(value)
        if not m:
            return None
        u2 = m.group(4) or m.group(2) or default_unit
        u1 = m.group(2) or u2
        a, b = parse_length_um(float(m.group(1)), u1), parse_length_um(float(m.group(3)), u2)
        return (a, b) if a is not None and b is not None else None
    if isinstance(value, Mapping):
        unit = value.get("unit", value.get("units", default_unit))
        xs = [value[k] for k in ("x", "width", "w", "X") if k in value]
        ys = [value[k] for k in ("y", "height", "h", "Y") if k in value]
        if xs and ys:
            a, b = parse_length_um(xs[0], unit), parse_length_um(ys[0], unit)
            return (a, b) if a is not None and b is not None else None
        return None
    if isinstance(value, (list, tuple)) and len(value) in (2, 3):
        unit = default_unit
        nums = list(value)
        if len(nums) == 3 and isinstance(nums[2], str):
            unit = nums[2]
            nums = nums[:2]
        if len(nums) == 2 and not any(isinstance(n, str) and _NUM_UNIT_RE.match(n) is None for n in nums):
            a, b = parse_length_um(nums[0], unit), parse_length_um(nums[1], unit)
            return (a, b) if a is not None and b is not None else None
    return None


# =============================================================================
# Metadata access helpers
# =============================================================================

_UNIT_SUFFIXES = {
    "um": "µm", "micron": "µm", "microns": "µm", "nm": "nm", "mm": "mm", "m": "m", "pm": "pm",
    "ev": "eV", "kev": "keV", "deg": "deg", "px": "px", "pix": "px", "pixels": "px",
}


def _norm_key(k: Any) -> str:
    return re.sub(r"[^a-z0-9]", "", str(k).lower())


def deep_merge(base: Mapping, override: Mapping) -> dict:
    """Recursive dict merge; ``override`` wins on conflicts."""
    out = dict(base)
    for k, v in override.items():
        if k in out and isinstance(out[k], Mapping) and isinstance(v, Mapping):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = v
    return out


class MetaView:
    """Case/format-insensitive search over nested JSON metadata.

    ``find("scansize", "fov")`` matches keys such as ``scan_size``, ``ScanSize``,
    ``scan_size_um`` (unit suffix returned) at any nesting depth; shallower
    matches and earlier candidates win.
    """

    def __init__(self, meta: Mapping | None):
        self.meta = dict(meta or {})
        self._flat: list[tuple[tuple[str, ...], str, Any]] = []
        self._parents: dict[tuple[str, ...], Mapping] = {}
        self._walk(self.meta, ())

    def sibling_unit(self, path: tuple[str, ...]) -> str | None:
        """Unit declared next to a value, e.g. ``{"x": 150, "y": -80, "unit": "um"}``."""
        parent = self._parents.get(tuple(path[:-1]))
        if not parent:
            return None
        for k, v in parent.items():
            if _norm_key(k) in ("unit", "units", "lengthunit") and isinstance(v, str):
                return v
        return None

    def _walk(self, obj: Any, path: tuple[str, ...]) -> None:
        if isinstance(obj, Mapping):
            self._parents[path] = obj
            for k, v in obj.items():
                p = path + (_norm_key(k),)
                self._flat.append((p, str(k), v))
                if isinstance(v, Mapping):
                    self._walk(v, p)
                elif isinstance(v, list) and v and all(isinstance(x, Mapping) for x in v):
                    for i, x in enumerate(v):
                        self._walk(x, p + (str(i),))

    def find(
        self,
        *candidates: str,
        parent_hint: Sequence[str] | None = None,
        types: tuple[type, ...] | None = None,
        exclude_parent: Sequence[str] = (),
    ) -> tuple[Any, str | None, tuple[str, ...]] | None:
        """Return ``(value, unit_from_key_suffix, path)`` for the best match."""
        cands = [_norm_key(c) for c in candidates]
        best = None
        for ci, c in enumerate(cands):
            for path, _raw, val in self._flat:
                key = path[-1]
                suffix_unit = None
                if key == c:
                    pass
                elif key.startswith(c) and key[len(c):] in _UNIT_SUFFIXES:
                    suffix_unit = _UNIT_SUFFIXES[key[len(c):]]
                else:
                    continue
                parents = "/".join(path[:-1])
                if parent_hint is not None and not any(h in parents for h in parent_hint):
                    continue
                if any(e in parents for e in exclude_parent):
                    continue
                if types is not None and not isinstance(val, types):
                    continue
                score = (ci, len(path))
                if best is None or score < best[0]:
                    best = (score, (val, suffix_unit, path))
            if best is not None:
                return best[1]
        return None

    def find_str(self, *candidates: str, **kw) -> str | None:
        r = self.find(*candidates, types=(str,), **kw)
        return r[0].strip() if r and r[0].strip() else None

    def find_number(self, *candidates: str, default_unit: str | None = None, **kw):
        """Return ``(magnitude, unit)`` for the best numeric-ish match."""
        cands = list(candidates)
        for c in cands:
            r = self.find(c, **kw)
            if r is None:
                continue
            val, suf, _ = r
            q = parse_quantity(val, suf or default_unit)
            if q is not None:
                return q
        return None

    def strings(self, *candidates: str) -> list[str]:
        cands = {_norm_key(c) for c in candidates}
        return [v for p, _r, v in self._flat if p[-1] in cands and isinstance(v, str)]


# =============================================================================
# Core data model
# =============================================================================


class Modality(str, Enum):
    SE = "SE"
    BSD = "BSD"
    EDS = "EDS"
    AFM = "AFM"
    CONTACT = "CONTACT"
    FIRE = "FIRE"
    UNKNOWN = "UNKNOWN"


# Typical relative acquisition cost of each modality; consumed by the feature planner.
MODALITY_TIER = {
    Modality.SE: "survey", Modality.BSD: "survey", Modality.EDS: "slow",
    Modality.AFM: "slow", Modality.CONTACT: "slow", Modality.FIRE: "slow",
    Modality.UNKNOWN: "unknown",
}


@dataclass(frozen=True)
class ScanRegion:
    """Physical bounds of a scan in µm (top-left corner + size, y down the rows)."""

    x_um: float
    y_um: float
    width_um: float
    height_um: float
    rotation_deg: float = 0.0
    absolute: bool = True
    frame: str = "stage"
    source: str = "metadata"

    @property
    def x_max_um(self) -> float:
        return self.x_um + self.width_um

    @property
    def y_max_um(self) -> float:
        return self.y_um + self.height_um

    @property
    def center_um(self) -> tuple[float, float]:
        return (self.x_um + self.width_um / 2, self.y_um + self.height_um / 2)

    @property
    def area_um2(self) -> float:
        return self.width_um * self.height_um

    @property
    def bounds(self) -> tuple[float, float, float, float]:
        """(x_min, y_min, x_max, y_max) in µm."""
        return (self.x_um, self.y_um, self.x_max_um, self.y_max_um)

    def contains(self, other: "ScanRegion", tol: float = 0.05) -> bool:
        """True if ``other`` lies inside self (tolerance as a fraction of other's size)."""
        tx, ty = tol * other.width_um, tol * other.height_um
        return (
            other.x_um >= self.x_um - tx
            and other.y_um >= self.y_um - ty
            and other.x_max_um <= self.x_max_um + tx
            and other.y_max_um <= self.y_max_um + ty
        )

    def intersection(self, other: "ScanRegion") -> "ScanRegion | None":
        x0, y0 = max(self.x_um, other.x_um), max(self.y_um, other.y_um)
        x1, y1 = min(self.x_max_um, other.x_max_um), min(self.y_max_um, other.y_max_um)
        if x1 <= x0 or y1 <= y0:
            return None
        return ScanRegion(x0, y0, x1 - x0, y1 - y0, absolute=self.absolute and other.absolute,
                          frame=self.frame, source="intersection")

    def translated(self, dx: float, dy: float, frame: str | None = None, source: str | None = None):
        return ScanRegion(self.x_um + dx, self.y_um + dy, self.width_um, self.height_um,
                          self.rotation_deg, True, frame or self.frame, source or self.source)

    def to_dict(self) -> dict:
        return {
            "x_um": self.x_um, "y_um": self.y_um, "width_um": self.width_um,
            "height_um": self.height_um, "x_max_um": self.x_max_um, "y_max_um": self.y_max_um,
            "rotation_deg": self.rotation_deg, "absolute": self.absolute,
            "frame": self.frame, "source": self.source,
        }


@dataclass
class Channel:
    """One measured (or saved/reconstructed) signal with its physical calibration."""

    name: str
    modality: Modality
    kind: str  # "image" | "spectrum" | "spectrum_image" | "profile"
    source: Path
    units: str | None = None
    metadata: dict = field(default_factory=dict, repr=False)
    shape: tuple[int, ...] | None = None
    dtype: str | None = None
    region: ScanRegion | None = None
    pixel_size_um: tuple[float, float] | None = None  # (dx, dy)
    energy_axis_keV: np.ndarray | None = field(default=None, repr=False)
    element: str | None = None
    xray_line: str | None = None
    quadrant: int | None = None
    is_preview: bool = False
    preview_path: Path | None = None
    field_id: str | None = None
    member: str | None = None  # npz key / h5 dataset / page index
    notes: list[str] = field(default_factory=list)
    _loader: Callable[[], np.ndarray] | None = field(default=None, repr=False, compare=False)
    _data: np.ndarray | None = field(default=None, repr=False, compare=False)

    # ---- data access -------------------------------------------------------
    @property
    def data(self) -> np.ndarray:
        if self._data is None:
            if self._loader is None:
                raise RuntimeError(f"channel {self.name!r} has no data loader")
            arr = self._loader()
            self._data = arr
            self.shape = tuple(arr.shape)
            self.dtype = str(arr.dtype)
        return self._data

    @property
    def is_loaded(self) -> bool:
        return self._data is not None

    def unload(self) -> None:
        if self._loader is not None:
            self._data = None

    def data_as(self, unit: str) -> np.ndarray:
        """Data converted to another *length* unit (e.g. AFM height ``m`` -> ``nm``)."""
        if canonical_unit(unit) == canonical_unit(self.units):
            return np.asarray(self.data, dtype=float)
        if self.units is None:
            raise ValueError(f"{self.name}: data units unknown; cannot convert to {unit}")
        return convert_length(np.asarray(self.data, dtype=float), self.units, unit)

    # ---- geometry ----------------------------------------------------------
    @property
    def image_shape(self) -> tuple[int, int] | None:
        """(ny, nx) spatial shape for images and spectrum images."""
        if self.shape is None or self.kind == "spectrum":
            return None
        if self.kind in ("image", "spectrum_image") and len(self.shape) >= 2:
            return int(self.shape[0]), int(self.shape[1])
        return None

    @property
    def extent_um(self) -> tuple[float, float, float, float] | None:
        """(left, right, bottom, top) for ``imshow(origin='upper')``/Plotly axes."""
        if self.region is None:
            return None
        r = self.region
        return (r.x_um, r.x_max_um, r.y_max_um, r.y_um)

    def coords_um(self) -> tuple[np.ndarray, np.ndarray]:
        """1-D pixel-centre coordinates ``(x, y)`` in µm."""
        if self.region is None or self.image_shape is None:
            raise ValueError(f"{self.name}: no physical calibration")
        ny, nx = self.image_shape
        dx, dy = self.region.width_um / nx, self.region.height_um / ny
        return (self.region.x_um + (np.arange(nx) + 0.5) * dx,
                self.region.y_um + (np.arange(ny) + 0.5) * dy)

    def pixel_to_um(self, row: Any, col: Any) -> tuple[Any, Any]:
        if self.region is None or self.image_shape is None:
            raise ValueError(f"{self.name}: no physical calibration")
        ny, nx = self.image_shape
        return (self.region.x_um + (np.asarray(col) + 0.5) * self.region.width_um / nx,
                self.region.y_um + (np.asarray(row) + 0.5) * self.region.height_um / ny)

    def um_to_pixel(self, x_um: Any, y_um: Any) -> tuple[Any, Any]:
        """Return fractional ``(row, col)`` for physical coordinates."""
        if self.region is None or self.image_shape is None:
            raise ValueError(f"{self.name}: no physical calibration")
        ny, nx = self.image_shape
        return ((np.asarray(y_um) - self.region.y_um) * ny / self.region.height_um - 0.5,
                (np.asarray(x_um) - self.region.x_um) * nx / self.region.width_um - 0.5)

    def describe(self, stats: bool = False) -> dict:
        d = {
            "name": self.name, "modality": self.modality.value, "kind": self.kind,
            "field_id": self.field_id, "shape": list(self.shape) if self.shape else None,
            "dtype": self.dtype, "units": self.units,
            "pixel_size_um": list(self.pixel_size_um) if self.pixel_size_um else None,
            "region": self.region.to_dict() if self.region else None,
            "element": self.element, "xray_line": self.xray_line, "quadrant": self.quadrant,
            "is_preview": self.is_preview,
            "preview_path": str(self.preview_path) if self.preview_path else None,
            "source": str(self.source), "member": self.member, "notes": list(self.notes),
        }
        if self.energy_axis_keV is not None and len(self.energy_axis_keV):
            e = self.energy_axis_keV
            d["energy_keV"] = {"min": float(e[0]), "max": float(e[-1]), "n": int(len(e)),
                               "dispersion_eV": float((e[-1] - e[0]) / max(len(e) - 1, 1) * 1e3)}
        if stats:
            a = np.asarray(self.data, dtype=float)
            fin = np.isfinite(a)
            d["stats"] = {
                "min": float(np.nanmin(a)) if fin.any() else None,
                "max": float(np.nanmax(a)) if fin.any() else None,
                "mean": float(np.nanmean(a)) if fin.any() else None,
                "std": float(np.nanstd(a)) if fin.any() else None,
                "nonfinite_fraction": float(1 - fin.mean()),
            }
        return d


@dataclass
class Field:
    """A field of view: a set of channels sharing (approximately) one scan region."""

    field_id: str
    channels: dict[str, Channel] = field(default_factory=dict)
    region: ScanRegion | None = None
    region_spread_um: float | None = None  # max disagreement between channel regions
    parent_id: str | None = None
    children: list[str] = field(default_factory=list)
    nesting_evidence: str | None = None
    role: str | None = None
    # image-based placement in the parent when saved coordinates cannot relate the two
    # (src.overview_placement): {"pull_M": 3x3 parent-frame µm -> own metadata µm, ...}
    placement: dict | None = None

    @property
    def size_um(self) -> float | None:
        return max(self.region.width_um, self.region.height_um) if self.region else None

    def modalities(self) -> set[Modality]:
        return {c.modality for c in self.channels.values()}

    def describe(self) -> dict:
        return {
            "field_id": self.field_id, "role": self.role,
            "region": self.region.to_dict() if self.region else None,
            "region_spread_um": self.region_spread_um, "parent_id": self.parent_id,
            "children": list(self.children), "nesting_evidence": self.nesting_evidence,
            "placement": None if self.placement is None else
            {k: v for k, v in self.placement.items() if k != "pull_M"},
            "channels": sorted(self.channels),
        }


@dataclass(frozen=True)
class FieldSpec:
    """Expected content of one field role for a known sample system."""

    role: str
    nominal_size_um: float | None
    expected: tuple[str, ...]
    optional: tuple[str, ...] = ()
    description: str = ""


SAMPLE_SPECS: dict[str, dict[str, Any]] = {
    "brass": {
        "display_name": "Cu-Zn Brass (two-phase)",
        "keywords": ("brass", "cuzn", "cu_zn", "cu-zn", "alpha_beta"),
        "fields": (
            FieldSpec(
                "correlated", None,
                expected=("SE", "BSD_Q1", "BSD_Q2", "BSD_Q3", "BSD_Q4", "AFM_height",
                          "EDS_Cu", "EDS_Zn"),
                optional=("BSD_composition", "BSD_height", "EDS_point_spectrum*", "EDS_SI",
                          "AFM_phase"),
                description="SE + 4Q-BSD (+ saved composition/height reconstructions), AFM, "
                            "Cu/Zn EDS maps, point spectrum and spectrum image",
            ),
        ),
    },
    "ps_ldpe": {
        "display_name": "PS/LDPE phase-separated polymer",
        "keywords": ("ps_ldpe", "psldpe", "ps-ldpe", "ldpe", "polymer", "polystyrene",
                     "polyethylene", "blend"),
        "fields": (
            FieldSpec(
                "correlated", None,
                expected=("SE", "AFM_height", "BSD_Q1", "BSD_Q2", "BSD_Q3", "BSD_Q4",
                          "FIRE_*", "EDS_SI"),
                # the official package stores the contact-mode output as FIRE topography
                optional=("contact_*", "AFM_phase", "BSD_composition", "BSD_height", "EDS_C",
                          "EDS_O"),
                description="SEM, AFM topography, contact-mode and FIRE maps, 4Q-BSD, EDS SI",
            ),
        ),
    },
    "nb3sn": {
        "display_name": "Nb3Sn superconducting wire",
        "keywords": ("nb3sn", "superconduct", "wire", "nb_3_sn"),
        "fields": (
            FieldSpec(
                "overview_700um", 700.0,
                expected=("SE", "EDS_C", "EDS_N", "EDS_O", "EDS_Al", "EDS_Si", "EDS_Cu",
                          "EDS_Nb", "EDS_Sn"),
                optional=("EDS_SI", "BSD*"),
                description="700 µm SE/EDS overview",
            ),
            FieldSpec(
                "correlated_60um", 60.0,
                expected=("SE", "AFM_height", "EDS_Cu", "EDS_Nb", "EDS_Sn", "EDS_Ta"),
                optional=("AFM_phase", "EDS_SI", "BSD*"),
                description="60 µm correlated SE/AFM/EDS field",
            ),
            FieldSpec(
                "nested_afm_20um", 20.0,
                expected=("AFM_height", "AFM_phase"),
                optional=("AFM_amplitude", "AFM_error"),
                description="nested 20 µm AFM topography/phase field",
            ),
        ),
    },
}


@dataclass
class CorrelativeSample:
    """All fields and channels of one sample, with hierarchy and provenance."""

    sample_id: str
    sample_type: str
    display_name: str
    root: Path
    fields: dict[str, Field] = field(default_factory=dict)
    metadata: dict = field(default_factory=dict, repr=False)
    warnings: list[str] = field(default_factory=list)
    unsupported_files: list[Path] = field(default_factory=list)

    # ---- channel access ----------------------------------------------------
    def channels(self, modality: Modality | str | None = None, pattern: str | None = None,
                 field_id: str | None = None) -> list[Channel]:
        mod = Modality(modality) if isinstance(modality, str) else modality
        out = []
        for f in self.fields.values():
            if field_id is not None and f.field_id != field_id:
                continue
            for c in f.channels.values():
                if mod is not None and c.modality != mod:
                    continue
                if pattern is not None and not fnmatch.fnmatchcase(c.name, pattern):
                    continue
                out.append(c)
        return out

    def get(self, name: str, field_id: str | None = None) -> Channel:
        """Return a channel by canonical name; ambiguous names require ``field_id``."""
        hits = [c for c in self.channels(field_id=field_id) if c.name == name]
        if len(hits) == 1:
            return hits[0]
        if not hits:
            names = sorted({c.name for c in self.channels()})
            raise KeyError(f"{self.sample_id}: no channel {name!r}"
                           f"{' in field ' + field_id if field_id else ''}; available: {names}")
        raise KeyError(f"{self.sample_id}: {name!r} exists in several fields "
                       f"{[c.field_id for c in hits]}; pass field_id")

    def has(self, name: str, field_id: str | None = None) -> bool:
        return any(c.name == name for c in self.channels(field_id=field_id))

    # ---- hierarchy ---------------------------------------------------------
    @property
    def root_fields(self) -> list[Field]:
        return sorted((f for f in self.fields.values() if f.parent_id is None),
                      key=lambda f: -(f.size_um or 0))

    def hierarchy(self) -> list[dict]:
        def node(f: Field) -> dict:
            return {"field_id": f.field_id, "role": f.role, "size_um": f.size_um,
                    "nesting_evidence": f.nesting_evidence,
                    "children": [node(self.fields[c]) for c in f.children]}
        return [node(f) for f in self.root_fields]

    def hierarchy_lines(self) -> list[str]:
        lines: list[str] = []

        def walk(f: Field, depth: int) -> None:
            size = f"{f.size_um:.4g} µm" if f.size_um else "size unknown"
            ev = f"  [{f.nesting_evidence}]" if f.parent_id else ""
            role = f" <{f.role}>" if f.role else ""
            lines.append(f"{'    ' * depth}{'└── ' if depth else ''}{f.field_id}{role} ({size}, "
                         f"{len(f.channels)} ch){ev}")
            for c in sorted(f.children, key=lambda cid: -(self.fields[cid].size_um or 0)):
                walk(self.fields[c], depth + 1)

        for f in self.root_fields:
            walk(f, 0)
        return lines

    # ---- completeness ------------------------------------------------------
    def check_completeness(self) -> dict[str, dict]:
        """Compare loaded channels to :data:`SAMPLE_SPECS` for this sample type."""
        spec = SAMPLE_SPECS.get(self.sample_type)
        if spec is None:
            return {}
        report: dict[str, dict] = {}
        for fs in spec["fields"]:
            fields = [f for f in self.fields.values() if f.role == fs.role]
            names = sorted({n for f in fields for n in f.channels})
            has_si = any(n == "EDS_SI" for n in names)

            def present(pat: str) -> bool:
                return any(fnmatch.fnmatchcase(n, pat) for n in names)

            missing_exp = [p for p in fs.expected if not present(p)]
            derivable = [p for p in missing_exp
                         if has_si and p.startswith("EDS_") and p[4:] in XRAY_LINES_KEV]
            report[fs.role] = {
                "description": fs.description,
                "fields": [f.field_id for f in fields],
                "present": names,
                "missing_expected": missing_exp,
                "derivable_from_EDS_SI": derivable,
                "missing_optional": [p for p in fs.optional if not present(p)],
            }
        unassigned = [f.field_id for f in self.fields.values() if f.role is None]
        if unassigned:
            report["_unassigned_fields"] = {"fields": unassigned}
        return report

    def summary(self, stats: bool = False) -> dict:
        return {
            "sample_id": self.sample_id, "sample_type": self.sample_type,
            "display_name": self.display_name, "root": str(self.root),
            "n_fields": len(self.fields), "n_channels": len(self.channels()),
            "hierarchy": self.hierarchy(),
            "fields": {fid: f.describe() for fid, f in self.fields.items()},
            "channels": [c.describe(stats=stats) for c in self.channels()],
            "completeness": self.check_completeness(),
            "warnings": list(self.warnings),
            "unsupported_files": [str(p) for p in self.unsupported_files],
        }


# =============================================================================
# X-ray reference lines (keV) used for element maps from spectrum images
# =============================================================================

#: Principal X-ray emission energies (keV). Note the overlaps that matter here:
#: Ta Mα (1.710) vs Si Kα (1.740); Ta Lα (8.146) vs Cu Kα (8.048); Cu Lα/Zn Lα.
XRAY_LINES_KEV: dict[str, dict[str, float]] = {
    "C": {"Ka": 0.277}, "N": {"Ka": 0.392}, "O": {"Ka": 0.525},
    "Al": {"Ka": 1.487}, "Si": {"Ka": 1.740},
    "Cu": {"Ka": 8.048, "Kb": 8.905, "La": 0.930},
    "Zn": {"Ka": 8.639, "Kb": 9.572, "La": 1.012},
    "Nb": {"Ka": 16.615, "La": 2.166, "Lb": 2.257},
    "Sn": {"Ka": 25.271, "La": 3.444, "Lb": 3.663},
    "Ta": {"Ma": 1.710, "La": 8.146, "Lb": 9.343},
}

_DEFAULT_LINE = {"C": "Ka", "N": "Ka", "O": "Ka", "Al": "Ka", "Si": "Ka", "Cu": "Ka",
                 "Zn": "Ka", "Nb": "La", "Sn": "La", "Ta": "Ma"}


def element_map_from_si(si: Channel, element: str, line: str | None = None,
                        window_keV: float | None = None,
                        background: bool = True) -> tuple[np.ndarray, dict]:
    """Integrate an EDS spectrum image over an energy window around an X-ray line.

    Background is estimated from two side windows of equal width (linear model).
    Returns ``(map, info)``; ``info`` records the window and known line overlaps.
    """
    if si.kind != "spectrum_image" or si.energy_axis_keV is None:
        raise ValueError("element_map_from_si needs a spectrum image with an energy axis")
    line = line or _DEFAULT_LINE.get(element)
    if element not in XRAY_LINES_KEV or line not in XRAY_LINES_KEV[element]:
        raise KeyError(f"no reference line {element} {line}")
    e0 = XRAY_LINES_KEV[element][line]
    e = si.energy_axis_keV
    disp = float(np.median(np.diff(e))) if len(e) > 1 else 0.01
    # SDD FWHM ~ sqrt(2.5^2*E + ...) approximation: ~70 eV at 0.3 keV, ~130 eV at 5.9 keV
    fwhm = 1e-3 * math.sqrt(56.0**2 + 2.45 * 3.8 * e0 * 1e3) if window_keV is None else window_keV
    half = max(fwhm, 2 * disp) if window_keV is None else window_keV / 2
    cube = si.data
    sel = (e >= e0 - half) & (e <= e0 + half)
    if not sel.any():
        raise ValueError(f"{element} {line} ({e0} keV) outside energy axis")
    peak = np.asarray(cube[..., sel], dtype=float).sum(axis=-1)
    bg = np.zeros_like(peak)
    if background:
        w = sel.sum()
        lo = (e >= e0 - half - w * disp) & (e < e0 - half)
        hi = (e > e0 + half) & (e <= e0 + half + w * disp)
        if lo.any() and hi.any():
            bl = np.asarray(cube[..., lo], dtype=float).mean(axis=-1)
            bh = np.asarray(cube[..., hi], dtype=float).mean(axis=-1)
            bg = 0.5 * (bl + bh) * w
    overlaps = [f"{el} {ln} ({ev:.3f} keV)" for el, lines in XRAY_LINES_KEV.items()
                for ln, ev in lines.items() if el != element and abs(ev - e0) <= 2 * half]
    info = {"element": element, "line": line, "line_keV": e0, "window_keV": [e0 - half, e0 + half],
            "background_subtracted": bool(background and bg.any()), "overlaps": overlaps}
    return np.clip(peak - bg, 0, None), info


# =============================================================================
# File readers
# =============================================================================

DATA_EXTS = {".npy", ".npz", ".tif", ".tiff", ".csv", ".txt", ".dat", ".asc", ".xyz",
             ".msa", ".emsa", ".rpl", ".h5", ".hdf5", ".hdf", ".emd"}
IMAGE_EXTS = {".png", ".jpg", ".jpeg", ".bmp", ".gif", ".webp"}
META_EXTS = {".json"}
IGNORED_EXTS = {".raw", ".md", ".pdf", ".py", ".ipynb", ".log", ".gitkeep", ".zip", ".db",
                ".ds_store"}
_PREVIEW_RE = re.compile(r"(?:^|[_\-. ])(preview|thumb|thumbnail|quicklook|quick_look|overlay)(?:$|[_\-. ])",
                         re.I)


@dataclass
class _RawItem:
    """One array candidate inside a file (before classification)."""

    path: Path
    member: str | None
    loader: Callable[[], np.ndarray]
    shape: tuple[int, ...] | None
    dtype: str | None
    meta: dict = field(default_factory=dict)  # file-embedded metadata
    energy_axis: np.ndarray | None = None  # raw (unknown units) from 2-col text
    is_image_file: bool = False
    notes: list[str] = field(default_factory=list)


def _read_tiff(path: Path) -> np.ndarray:
    if tifffile is not None:
        return np.asarray(tifffile.imread(str(path)))
    if Image is None:
        raise ImportError("install tifffile or pillow to read TIFF")
    return _read_pil(path, all_frames=True)


def _probe_tiff(path: Path) -> tuple[tuple[int, ...] | None, str | None, dict]:
    meta: dict = {}
    if tifffile is None:
        return None, None, meta
    try:
        with tifffile.TiffFile(str(path)) as tf:
            s = tf.series[0]
            page = tf.pages[0]
            tags = page.tags
            if "ImageDescription" in tags:
                desc = tags["ImageDescription"].value
                if isinstance(desc, str) and desc.strip().startswith("{"):
                    try:
                        meta = json.loads(desc)
                    except json.JSONDecodeError:
                        pass
            if "XResolution" in tags and "ResolutionUnit" in tags:
                num, den = tags["XResolution"].value
                unit = int(tags["ResolutionUnit"].value)
                # resolution unit 3 = cm; ImageJ often stores 'unit' in description
                if num and den and unit == 3 and num / den > 1.0:
                    meta.setdefault("_tiff_pixel_size_um", 1e4 * den / num)
            if tf.imagej_metadata:
                ij = tf.imagej_metadata
                if "unit" in ij and "XResolution" in tags:
                    num, den = tags["XResolution"].value
                    if num:
                        meta.setdefault("_tiff_pixel_size", {"value": den / num, "unit": ij["unit"]})
            return tuple(int(x) for x in s.shape), str(s.dtype), meta
    except Exception as exc:  # pragma: no cover - corrupt files
        log.debug("tiff probe failed for %s: %s", path, exc)
        return None, None, meta


def _read_pil(path: Path, all_frames: bool = False) -> np.ndarray:
    if Image is None:
        raise ImportError("install pillow to read images")
    with Image.open(str(path)) as im:
        n = getattr(im, "n_frames", 1)
        if all_frames and n > 1:
            frames = []
            for i in range(n):
                im.seek(i)
                frames.append(np.asarray(im))
            return np.stack(frames)
        if im.mode in ("P", "PA"):
            im = im.convert("RGBA" if "A" in im.mode else "RGB")
        return np.asarray(im)


def _probe_pil(path: Path) -> tuple[tuple[int, ...] | None, str | None]:
    if Image is None:
        return None, None
    try:
        with Image.open(str(path)) as im:
            w, h = im.size
            bands = len(im.getbands()) if im.mode not in ("P",) else 3
            return ((h, w) if bands == 1 else (h, w, bands)), None
    except Exception:  # pragma: no cover
        return None, None


_TEXT_KV_RE = re.compile(r"^\s*[#%;]*\s*([A-Za-z][^:=]{0,60}?)\s*[:=]\s*(.+?)\s*$")


def _read_text_table(path: Path) -> tuple[np.ndarray, dict, np.ndarray | None, list[str]]:
    """Parse CSV/TXT exports: matrix, XYZ triplets, or (energy, counts) spectrum.

    ``# key: value`` header lines (e.g. Gwyddion ASCII) are returned as metadata.
    """
    header: dict[str, str] = {}
    rows: list[list[float]] = []
    notes: list[str] = []
    delim: str | None = None
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s[0] in "#%;":
                m = _TEXT_KV_RE.match(s)
                if m:
                    header[m.group(1).strip()] = m.group(2).strip()
                continue
            if delim is None:
                delim = "," if "," in s else ("\t" if "\t" in s else (";" if ";" in s else None))
            parts = [p for p in (s.split(delim) if delim else s.split()) if p.strip() != ""]
            try:
                rows.append([float(p) for p in parts])
            except ValueError:
                m = _TEXT_KV_RE.match(s)
                if m and not rows:
                    header[m.group(1).strip()] = m.group(2).strip()
                elif not rows:
                    header.setdefault("_column_names", s)
                continue
    if not rows:
        raise ValueError(f"{path.name}: no numeric data")
    widths = {len(r) for r in rows}
    if len(widths) != 1:
        w = max(set(len(r) for r in rows), key=[len(r) for r in rows].count)
        rows = [r for r in rows if len(r) == w]
        notes.append(f"dropped ragged rows (kept width {w})")
    arr = np.asarray(rows, dtype=float)
    energy = None
    n, w = arr.shape
    if w == 1:
        arr = arr[:, 0]
    elif w == 2 and n >= 16 and np.all(np.diff(arr[:, 0]) > 0):
        energy, arr = arr[:, 0], arr[:, 1]
    elif w == 3 and n >= 16:
        ux, uy = np.unique(arr[:, 0]), np.unique(arr[:, 1])
        if len(ux) * len(uy) == n:
            grid = np.full((len(uy), len(ux)), np.nan)
            ix = np.searchsorted(ux, arr[:, 0])
            iy = np.searchsorted(uy, arr[:, 1])
            grid[iy, ix] = arr[:, 2]
            header.setdefault("_xyz_x_range", [float(ux[0]), float(ux[-1])])
            header.setdefault("_xyz_y_range", [float(uy[0]), float(uy[-1])])
            if len(ux) > 1:
                header.setdefault("_xyz_pixel_size_x", float(ux[1] - ux[0]))
                header.setdefault("_xyz_pixel_size_y", float(uy[1] - uy[0]))
            notes.append("XYZ triplets regridded to image (coordinate units from metadata)")
            arr = grid
    return arr, header, energy, notes


def _read_emsa(path: Path) -> tuple[np.ndarray, dict, np.ndarray | None]:
    """Minimal EMSA/MSA (ISO 22029) single-spectrum reader."""
    meta: dict[str, str] = {}
    vals: list[float] = []
    xs: list[float] = []
    in_data = False
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                key, _, val = s[1:].partition(":")
                key = key.strip().upper()
                if key == "SPECTRUM":
                    in_data = True
                    continue
                if key == "ENDOFDATA":
                    break
                meta[key] = val.strip()
                continue
            if in_data:
                parts = [p for p in re.split(r"[,\s;]+", s) if p]
                nums = [float(p) for p in parts]
                if meta.get("DATATYPE", "Y").upper() == "XY" and len(nums) >= 2:
                    xs.extend(nums[0::2])
                    vals.extend(nums[1::2])
                else:
                    vals.extend(nums)
    out_meta: dict[str, Any] = {k.lower(): v for k, v in meta.items()}
    try:
        off, disp = float(meta.get("OFFSET", "nan")), float(meta.get("XPERCHAN", "nan"))
    except ValueError:
        off, disp = float("nan"), float("nan")
    xunit = meta.get("XUNITS", "eV")
    energy = None
    if xs:
        energy = np.asarray(xs, dtype=float)
    elif math.isfinite(off) and math.isfinite(disp):
        energy = off + disp * np.arange(len(vals))
    if energy is not None:
        f = _ENERGY_FACTORS_KEV.get(canonical_unit(xunit) or "eV", 1e-3)
        out_meta["_energy_axis_keV"] = (energy * f).tolist()
    if meta.get("YUNITS"):
        out_meta["unit"] = meta["YUNITS"]
    out_meta["_format"] = "EMSA"
    return np.asarray(vals, dtype=float), out_meta, None


def _parse_rpl(path: Path) -> dict:
    hdr: dict[str, str] = {}
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith(";"):
                continue
            parts = re.split(r"\s+|\t", s, maxsplit=1)
            if len(parts) == 2:
                hdr[parts[0].lower()] = parts[1].strip()
    return hdr


def _rpl_reader(path: Path) -> tuple[Callable[[], np.ndarray], tuple[int, ...], str, dict]:
    """Lispix RPL header + RAW binary (common EDS spectrum-image export)."""
    hdr = _parse_rpl(path)
    raw = path.with_suffix(".raw")
    if not raw.exists():
        cands = [p for p in path.parent.iterdir() if p.stem == path.stem and p.suffix.lower() == ".raw"]
        if not cands:
            raise FileNotFoundError(f"{path.name}: matching .raw not found")
        raw = cands[0]
    w, h, d = int(hdr["width"]), int(hdr["height"]), int(hdr.get("depth", 1))
    nbytes = int(hdr.get("data-length", 2))
    dtype_kind = hdr.get("data-type", "unsigned").lower()
    kind = {"unsigned": "u", "signed": "i", "float": "f"}.get(dtype_kind, "u")
    order = ">" if hdr.get("byte-order", "little-endian").lower().startswith("big") else "<"
    dt = np.dtype(f"{order}{kind}{nbytes}")
    record = hdr.get("record-by", "vector").lower()
    offset = int(hdr.get("offset", 0))

    def load() -> np.ndarray:
        mm = np.memmap(raw, dtype=dt, mode="r", offset=offset)
        if record == "image":
            return np.moveaxis(mm.reshape(d, h, w), 0, -1)
        return mm.reshape(h, w, d)

    meta: dict[str, Any] = {"_format": "RPL", "_rpl_header": dict(hdr)}
    if "ev-per-chan" in hdr:
        meta["dispersion_eV"] = float(hdr["ev-per-chan"])
    if "depth-scale" in hdr:
        meta.setdefault("dispersion", {"value": float(hdr["depth-scale"]),
                                       "unit": hdr.get("depth-units", "eV")})
    if "depth-origin" in hdr:
        meta["energy_offset"] = {"value": float(hdr["depth-origin"]),
                                 "unit": hdr.get("depth-units", "eV")}
    if "width-scale" in hdr:
        meta["pixel_size"] = {"value": float(hdr["width-scale"]), "unit": hdr.get("width-units", "um")}
    return load, (h, w, d), dt.name, meta


def _h5_items(path: Path) -> list[_RawItem]:
    if h5py is None:
        raise ImportError("install h5py to read HDF5")
    items: list[_RawItem] = []
    with h5py.File(str(path), "r") as f:
        def visit(name: str, obj: Any) -> None:
            if isinstance(obj, h5py.Dataset) and obj.ndim >= 1 and obj.size >= 16 \
                    and obj.dtype.kind in "uif":
                attrs: dict[str, Any] = {}
                parts = name.split("/")
                for i in range(1, len(parts)):
                    grp = f["/".join(parts[:i])]
                    attrs.update({k: _h5_attr(v) for k, v in grp.attrs.items()})
                attrs.update({k: _h5_attr(v) for k, v in obj.attrs.items()})
                items.append(_RawItem(
                    path=path, member=name,
                    loader=(lambda n=name: _h5_load(path, n)),
                    shape=tuple(int(s) for s in obj.shape), dtype=str(obj.dtype), meta=attrs))
        f.visititems(visit)
    return items


def _h5_attr(v: Any) -> Any:
    if isinstance(v, bytes):
        return v.decode("utf-8", "replace")
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, np.generic):
        return v.item()
    return v


def _h5_load(path: Path, name: str) -> np.ndarray:
    with h5py.File(str(path), "r") as f:
        return np.asarray(f[name])


def _json_inline_array(meta: Mapping) -> tuple[np.ndarray, str] | None:
    """Detect numeric arrays embedded directly in JSON (e.g. a point spectrum)."""
    mv = MetaView(meta)
    for key in ("counts", "spectrum", "intensity", "data", "values", "y"):
        r = mv.find(key, types=(list,))
        if r is None:
            continue
        val = r[0]
        try:
            arr = np.asarray(val, dtype=float)
        except (TypeError, ValueError):
            continue
        if arr.ndim >= 1 and arr.size >= 16:
            return arr, key
    return None


def _file_items(path: Path) -> list[_RawItem]:
    """Open a data file lazily and return its array candidates."""
    ext = path.suffix.lower()
    if ext == ".npy":
        mm = np.load(str(path), mmap_mode="r")
        return [_RawItem(path, None, lambda: np.asarray(np.load(str(path), mmap_mode="r")),
                         tuple(mm.shape), str(mm.dtype))]
    if ext == ".npz":
        items = []
        with np.load(str(path)) as z:
            keys = list(z.files)
            arrays = {k: z[k] for k in keys}
        for k, a in arrays.items():
            if a.dtype.kind not in "uifb" or a.size < 2:
                continue
            items.append(_RawItem(path, k if len(arrays) > 1 else None,
                                  (lambda a=a: np.asarray(a)), tuple(a.shape), str(a.dtype)))
        return items
    if ext in (".tif", ".tiff"):
        shape, dtype, meta = _probe_tiff(path)
        return [_RawItem(path, None, lambda: _read_tiff(path), shape, dtype, meta)]
    if ext in IMAGE_EXTS:
        shape, dtype = _probe_pil(path)
        return [_RawItem(path, None, lambda: _read_pil(path), shape, dtype or "uint8",
                         is_image_file=True)]
    if ext in (".csv", ".txt", ".dat", ".asc", ".xyz"):
        arr, header, energy, notes = _read_text_table(path)
        return [_RawItem(path, None, (lambda a=arr: a), tuple(arr.shape), str(arr.dtype),
                         {"_text_header": header} if header else {}, energy, notes=notes)]
    if ext in (".msa", ".emsa"):
        arr, meta, _ = _read_emsa(path)
        return [_RawItem(path, None, (lambda a=arr: a), tuple(arr.shape), str(arr.dtype), meta)]
    if ext == ".rpl":
        loader, shape, dtype, meta = _rpl_reader(path)
        return [_RawItem(path, None, loader, shape, dtype, meta)]
    if ext in (".h5", ".hdf5", ".hdf", ".emd"):
        return _h5_items(path)
    raise ValueError(f"unsupported file type {ext}")


# =============================================================================
# Channel classification
# =============================================================================

ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As "
    "Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu "
    "Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U"
).split()
_ELEMENT_SET = set(ELEMENTS)
_ELEMENT_LOWER = {e.lower(): e for e in ELEMENTS if len(e) == 2}
# lower-case 2-letter tokens that are far more often ordinary words / line labels
_LOWER_ELEMENT_BLACKLIST = {"in", "as", "at", "no", "be", "he", "se", "la", "pa", "re", "ho",
                            "am", "ba", "co", "pm", "si"}

_SAMPLE_NAME_RE = re.compile(r"nb_?3_?sn|cu[-_ ]?zn|ps[-_ /]?ldpe", re.I)
_LINE_RE = re.compile(r"^(K|L|M)(a|b|α|β|alpha|beta)?[12]?$", re.I)

_CTX = {
    "fire": re.compile(r"_fire_"),
    "contact": re.compile(r"_(contact|contact_mode|cm|lfm|friction|lateral|ffm|torsion)_"),
    "eds": re.compile(r"_(eds|edx|edax|xeds|xray|x_ray|sdd|hypermap|spectrum|spectra|spectral|"
                      r"spectrum_image|si_cube|msa|emsa)_"),
    "bsd": re.compile(r"_(bsd|bse|bsed|backscatter\w*|back_scatter\w*|cbs|quadrant\w*|4q|"
                      r"four_quadrant)_"),
    "se": re.compile(r"_(se|sed|se2|seii|etd|sei|everhart\w*|inlens|in_lens|secondary|tld|ise|"
                     r"sem)_"),
    "afm": re.compile(r"_(afm|spm|topo|topography|height|zsensor|z_sensor|phase|amplitude|amp|"
                      r"deflection|error|z)_"),
}


def _norm_text(s: str) -> str:
    s = re.sub(r"([a-z])([A-Z])", r"\1_\2", s)
    s = re.sub(r"[^a-z0-9]+", "_", s.lower())
    return f"_{s.strip('_')}_"


def _tokens(s: str) -> list[str]:
    s = _SAMPLE_NAME_RE.sub("_", s)
    out: list[str] = []
    for t in re.split(r"[^A-Za-z0-9α-ωΑ-Ω]+", s):
        if not t:
            continue
        # split camelCase / letter-digit boundaries but keep element-like capitalisation
        # upper-case runs stay whole ("EDS", "SE", "SI") so they are not read as S, Si...
        out.extend(p for p in re.findall(r"[A-Z]{2,}(?![a-z])|[A-Z][a-z]*|[a-z]+|[0-9]+|[α-ωΑ-Ω]+",
                                         t) if p)
    return out


def _detect_element(texts: Sequence[str], meta_element: str | None,
                    ndim: int | None) -> tuple[str | None, str | None]:
    """Return (element symbol, X-ray line) from metadata or filename tokens."""
    line = None
    if meta_element:
        m = re.match(r"^\s*([A-Z][a-z]?)(?:[\s_\-]*([KLM][a-zα-β]*\d?))?", meta_element.strip())
        if m and m.group(1) in _ELEMENT_SET:
            return m.group(1), (m.group(2) or None)
    for text in texts:
        toks = _tokens(text)
        cands: list[tuple[int, str]] = []
        for i, t in enumerate(toks):
            if t in _ELEMENT_SET:
                cands.append((i, t))
            elif (t.lower() in _ELEMENT_LOWER and t.islower()
                  and t.lower() not in _LOWER_ELEMENT_BLACKLIST):
                cands.append((i, _ELEMENT_LOWER[t.lower()]))
            elif t == "si" and ndim == 2:
                cands.append((i, "Si"))
        if len(cands) > 1:  # drop bare line letters (K/L/M) when a real element exists
            non_line = [c for c in cands if c[1] not in ("K", "L", "M")]
            cands = non_line or cands
        if cands:
            i, el = cands[0]
            if i + 1 < len(toks) and _LINE_RE.match(toks[i + 1]):
                line = toks[i + 1]
                if i + 2 < len(toks) and toks[i + 2].isdigit() and len(toks[i + 2]) == 1:
                    line += toks[i + 2]
            if line:
                line = line[0].upper() + line[1:].lower().replace("α", "a").replace("β", "b") \
                    .replace("alpha", "a").replace("beta", "b")
            return el, line
    return None, None


@dataclass
class _Classification:
    name: str
    modality: Modality
    kind: str
    element: str | None = None
    xray_line: str | None = None
    quadrant: int | None = None
    confidence: str = "filename"


def _classify(stem: str, meta: MetaView, rel_dirs: str, shape: tuple[int, ...] | None
              ) -> _Classification:
    meta_strings = " ".join(
        meta.strings("modality", "technique", "detector", "signal", "channel", "channelname",
                     "signalname", "mode", "imagetype", "datatype", "name", "type",
                     "acquisitionmode", "measurement")
    )
    meta_element = meta.find_str("element", "elementsymbol", "edselement")
    primary = _norm_text(_SAMPLE_NAME_RE.sub("_", f"{stem} {meta_strings}"))
    fallback = _norm_text(_SAMPLE_NAME_RE.sub("_", rel_dirs))
    ndim = len(shape) if shape else None

    def ctx_of(text: str) -> str | None:
        for key in ("fire", "contact", "eds", "bsd", "se", "afm"):
            if _CTX[key].search(text):
                return key
        return None

    ctx = "eds" if meta_element else ctx_of(primary)
    conf = "metadata" if (meta_element or meta_strings) else "filename"
    text = primary
    if ctx is None:
        ctx = ctx_of(fallback)
        text = primary + fallback[1:]
        conf = "directory"
    if ctx is None:
        # last resort: dimensionality
        if ndim == 3 and shape and max(shape) >= 256 and shape.count(max(shape)) == 1:
            ctx, conf = "eds", "shape"
        elif ndim == 1:
            ctx, conf = "eds", "shape"
    has = lambda pat: re.search(pat, text) is not None  # noqa: E731

    if ctx == "fire":
        for pat, sub in ((r"_(modulus|young\w*|elastic\w*|dmt\w*|e_mod)_", "modulus"),
                         (r"_adhesion\w*_", "adhesion"), (r"_stiffness_", "stiffness"),
                         (r"_(deformation|indentation)_", "deformation"),
                         (r"_(dissipation|energy)_", "dissipation"),
                         (r"_(height|topo|topography|z)_", "height"), (r"_phase_", "phase")):
            if has(pat):
                return _Classification(f"FIRE_{sub}", Modality.FIRE, "image", confidence=conf)
        return _Classification("FIRE_signal", Modality.FIRE, "image", confidence=conf)

    if ctx == "contact":
        for pat, sub in ((r"_(height|topo|topography|z|zsensor)_", "height"),
                         (r"_(friction|lateral|lfm|ffm|torsion)_", "friction"),
                         (r"_(deflection|error)_", "deflection")):
            if has(pat):
                return _Classification(f"contact_{sub}", Modality.CONTACT, "image", confidence=conf)
        return _Classification("contact_signal", Modality.CONTACT, "image", confidence=conf)

    if ctx == "eds":
        el, line = _detect_element([stem, rel_dirs], meta_element, ndim)
        if ndim == 1 or (ndim is None and has(r"_(point|spot|spectrum|msa|emsa)_")
                         and not has(r"_(map|si|cube|hypermap)_")):
            return _Classification("EDS_point_spectrum", Modality.EDS, "spectrum",
                                   el, line, confidence=conf)
        if ndim == 3 or (ndim is None and has(r"_(si|cube|hypermap|spectrum_image|datacube)_")):
            if ndim == 3 and shape and min(shape) <= 4 and el is not None:
                pass  # RGB-coloured element map, handled as image below
            else:
                return _Classification("EDS_SI", Modality.EDS, "spectrum_image", confidence=conf)
        if el:
            return _Classification(f"EDS_{el}", Modality.EDS, "image", el, line, confidence=conf)
        if has(r"_(sum|total|all|electron|mix|mixed|composite)_"):
            return _Classification("EDS_total", Modality.EDS, "image", confidence=conf)
        return _Classification("EDS_map", Modality.EDS, "image", confidence=conf)

    if ctx == "bsd":
        m = re.search(r"_(?:q|quad|quadrant|seg|segment|sector|ch|channel|det|detector)_?([1-4a-d])_",
                      text) or re.search(r"_(?:bsd|bse|bsed|cbs)_?q?([1-4])_", text) \
            or re.search(r"_(?:bsd|bse|bsed|cbs)_([a-d])_", text)
        if m:
            q = m.group(1)
            qn = int(q) if q.isdigit() else "abcd".index(q) + 1
            return _Classification(f"BSD_Q{qn}", Modality.BSD, "image", quadrant=qn, confidence=conf)
        if has(r"_(comp|compo|composition\w*|material|z_?contrast|atomic|zc)_"):
            return _Classification("BSD_composition", Modality.BSD, "image", confidence=conf)
        if has(r"_(topo|topography|height|shape|3d|surface|relief|reconstruct\w*|recon)_"):
            return _Classification("BSD_height", Modality.BSD, "image", confidence=conf)
        if has(r"_(slope|gradient|grad)_?(x|y)?_"):
            m2 = re.search(r"_(?:slope|gradient|grad)_?(x|y)_", text)
            return _Classification(f"BSD_slope_{m2.group(1) if m2 else 'x'}", Modality.BSD,
                                   "image", confidence=conf)
        if has(r"_(sum|total|all)_"):
            return _Classification("BSD_sum", Modality.BSD, "image", confidence=conf)
        return _Classification("BSD", Modality.BSD, "image", confidence=conf)

    if ctx == "se":
        return _Classification("SE", Modality.SE, "image", confidence=conf)

    if ctx == "afm":
        suffix = "_retrace" if has(r"_(retrace|bwd|backward)_") else ""
        for pat, sub in ((r"_phase_", "phase"), (r"_(amplitude|amp|mag)_", "amplitude"),
                         (r"_(deflection|error)_", "error"),
                         (r"_(height|topo|topography|zsensor|z_sensor|z)_", "height")):
            if has(pat):
                return _Classification(f"AFM_{sub}{suffix}", Modality.AFM, "image", confidence=conf)
        return _Classification(f"AFM_height{suffix}", Modality.AFM, "image", confidence="weak")

    safe = re.sub(r"[^A-Za-z0-9]+", "_", stem).strip("_") or "channel"
    return _Classification(f"unknown_{safe}", Modality.UNKNOWN, "image" if ndim == 2 else "array",
                           confidence="none")


# =============================================================================
# Calibration from metadata
# =============================================================================

_LEN_UNIT_KEYS = ("lengthunit", "xyunit", "xyunits", "spatialunit", "spatialunits", "distanceunit",
                  "scanunit", "scanunits", "sizeunit", "unitxy", "lateralunit", "xyscaleunit",
                  "pixelunit", "pixelsizeunit", "fovunit")
_WIDTH_KEYS = ("scansizex", "scanwidth", "fieldofviewx", "fovx", "fovwidth", "hfw",
               "horizontalfieldwidth", "physicalwidth", "realwidth", "imagewidthum",
               "scanrangex", "xrange", "rangex", "xsize", "sizex", "lengthx", "xlength", "width")
_HEIGHT_KEYS = ("scansizey", "scanheight", "fieldofviewy", "fovy", "fovheight",
                "verticalfieldwidth", "physicalheight", "realheight", "scanrangey", "yrange",
                "rangey", "ysize", "sizey", "lengthy", "ylength", "height")
_SQUARE_KEYS = ("scansize", "fieldofview", "fov", "scanrange", "scanarea", "imagesize",
                "size", "fieldsize")
_PIX_X_KEYS = ("pixelsizex", "pixelspacingx", "pixelwidth", "stepsizex", "xstep", "stepx",
               "xscale", "scalex", "calibrationx", "dx", "xresolutionum")
_PIX_KEYS = ("pixelsize", "pixelspacing", "pixelscale", "stepsize", "step", "calibration",
             "scale", "resolution")
_PIX_Y_KEYS = ("pixelsizey", "pixelspacingy", "pixelheight", "stepsizey", "ystep", "stepy",
               "yscale", "scaley", "calibrationy", "dy")
_BOUNDS_KEYS = ("bounds", "bbox", "boundingbox", "scanbounds", "scanregion", "extent",
                "region", "roi", "coordinates", "scanarea")
_ORIGIN_X = ("xoffset", "offsetx", "xorigin", "originx", "x0", "xmin", "xstart", "startx", "left")
_ORIGIN_Y = ("yoffset", "offsety", "yorigin", "originy", "y0", "ymin", "ystart", "starty", "top")
_CENTER_X = ("xcenter", "centerx", "centrex", "xcentre", "scancenterx", "stagex",
             "stagepositionx", "positionx", "xposition", "xpos", "posx")
_CENTER_Y = ("ycenter", "centery", "centrey", "ycentre", "scancentery", "stagey",
             "stagepositiony", "positiony", "yposition", "ypos", "posy")


def _len_or_pixels(mv: MetaView, keys: Sequence[str], default_unit: str | None, npix: int | None,
                   notes: list[str]) -> float | None:
    """Find a physical length; bare numbers equal to the pixel count are ignored."""
    for k in keys:
        r = mv.find(k, exclude_parent=("pixel", "spectrum", "energy"))
        if r is None:
            continue
        val, suf, path = r
        if suf == "px":
            continue
        q = parse_quantity(val, suf or mv.sibling_unit(path))
        if q is None:
            continue
        mag, unit = q
        if unit is None:
            if npix is not None and abs(mag - npix) < 0.5:
                continue  # it is a pixel count
            if default_unit is None:
                notes.append(f"'{'/'.join(path)}'={mag} has no unit; assumed µm")
                unit = "µm"
            else:
                unit = default_unit
        f = length_factor_um(unit)
        if f is None or mag <= 0:
            continue
        return mag * f
    return None


def _bounds_from(mv: MetaView, default_unit: str | None) -> tuple[float, float, float, float] | None:
    """Explicit bounds as (xmin, ymin, w, h) in µm."""
    for k in _BOUNDS_KEYS:
        r = mv.find(k)
        if r is None:
            continue
        val, suf, _ = r
        unit = suf or default_unit
        if isinstance(val, Mapping):
            sub = MetaView(val)
            u = sub.find_str("unit", "units") or unit
            g = lambda *ks: sub.find_number(*ks, default_unit=u)  # noqa: E731
            x0, y0 = g("xmin", "x0", "left", "x"), g("ymin", "y0", "top", "y")
            x1, y1 = g("xmax", "x1", "right"), g("ymax", "y1", "bottom")
            w, h = g("width", "w"), g("height", "h")
            conv = lambda q: None if q is None or length_factor_um(q[1] or u) is None \
                else q[0] * length_factor_um(q[1] or u)  # noqa: E731
            X0, Y0, X1, Y1, W, H = map(conv, (x0, y0, x1, y1, w, h))
            if X0 is not None and Y0 is not None:
                if X1 is not None and Y1 is not None and X1 > X0 and Y1 > Y0:
                    return X0, Y0, X1 - X0, Y1 - Y0
                if W and H:
                    return X0, Y0, W, H
        elif isinstance(val, (list, tuple)) and len(val) == 4:
            try:
                nums = [float(v) for v in val]
            except (TypeError, ValueError):
                continue
            f = length_factor_um(unit) if unit else None
            if f is None:
                f = 1.0
            nums = [n * f for n in nums]
            a, b, c, d = nums
            if _norm_key(k) == "extent" and b > a and d != c:  # matplotlib order
                return a, min(c, d), b - a, abs(d - c)
            if c > a and d > b:  # [xmin, ymin, xmax, ymax]
                return a, b, c - a, d - b
            if c > 0 and d > 0:  # [x, y, w, h]
                return a, b, c, d
    return None


def _calibrate(mv: MetaView, raw: _RawItem, cls: _Classification
               ) -> tuple[ScanRegion | None, tuple[float, float] | None, list[str]]:
    notes: list[str] = []
    shape = raw.shape
    if cls.kind in ("spectrum",) or not shape or len(shape) < 2:
        return None, None, notes
    ny, nx = int(shape[0]), int(shape[1])
    default_unit = None
    for k in _LEN_UNIT_KEYS:
        u = mv.find_str(k)
        if u and is_length_unit(u):
            default_unit = canonical_unit(u)
            break
    if default_unit is None:  # a generic 'unit' that is a length on an SEM/EDS image is xy-unit
        u = mv.find_str("unit", "units")
        if u and is_length_unit(u) and cls.modality in (Modality.SE, Modality.BSD, Modality.EDS):
            default_unit = canonical_unit(u)

    bounds = _bounds_from(mv, default_unit)
    w = h = None
    if bounds:
        w, h = bounds[2], bounds[3]
    # full-field size as a pair
    if w is None:
        for k in _SQUARE_KEYS + ("scansizexy", "fovxy"):
            r = mv.find(k, exclude_parent=("pixel",))
            if r is not None:
                pair = parse_length_pair_um(r[0], r[1] or mv.sibling_unit(r[2]) or default_unit)
                if pair:
                    w, h = pair
                    break
    if w is None:
        w = _len_or_pixels(mv, _WIDTH_KEYS, default_unit, nx, notes)
        h = _len_or_pixels(mv, _HEIGHT_KEYS, default_unit, ny, notes)
        if w is None and h is None:
            s = _len_or_pixels(mv, _SQUARE_KEYS, default_unit, None, notes)
            if s is not None:
                w = s
                h = s * ny / nx
                if ny != nx:
                    notes.append("single scan size given; assumed square pixels for height")
    # pixel size
    px = py = None
    for keys, which in ((_PIX_X_KEYS, "x"), (_PIX_Y_KEYS, "y")):
        for k in keys:
            r = mv.find(k)
            if r is None:
                continue
            q = parse_quantity(r[0], r[1] or mv.sibling_unit(r[2]) or default_unit)
            if q and q[1] and length_factor_um(q[1]) and q[0] > 0:
                v = q[0] * length_factor_um(q[1])
                if which == "x":
                    px = v
                else:
                    py = v
                break
    if px is None:
        for k in _PIX_KEYS + ("umperpixel", "nmperpixel", "micronsperpixel"):
            r = mv.find(k)
            if r is None:
                continue
            val, suf = r[0], r[1]
            if _norm_key(k) == "umperpixel":
                suf = "µm"
            elif _norm_key(k) == "nmperpixel":
                suf = "nm"
            elif _norm_key(k) == "micronsperpixel":
                suf = "µm"
            unit = suf or mv.sibling_unit(r[2]) or default_unit
            pair = parse_length_pair_um(val, unit)
            if pair:
                px, py = pair
                break
            q = parse_quantity(val, unit)
            if q and q[1] and length_factor_um(q[1]) and q[0] > 0:
                px = q[0] * length_factor_um(q[1])
                break
    if px is None and "_tiff_pixel_size" in raw.meta:
        px = parse_length_um(raw.meta["_tiff_pixel_size"])
        if px:
            notes.append("pixel size from ImageJ TIFF tags")
    if px is None and "_tiff_pixel_size_um" in raw.meta and w is None:
        px = float(raw.meta["_tiff_pixel_size_um"])
        notes.append("pixel size from TIFF resolution tags (verify)")
    xyz_hdr = raw.meta.get("_text_header", {})
    if px is None and "_xyz_pixel_size_x" in xyz_hdr:
        f = length_factor_um(default_unit) or 1.0
        px, py = xyz_hdr["_xyz_pixel_size_x"] * f, xyz_hdr["_xyz_pixel_size_y"] * f
        notes.append("pixel size from XYZ grid spacing")
    if py is None and px is not None:
        py = px

    if w is None and px is not None:
        w, h = px * nx, (py or px) * ny
        notes.append("scan size derived from pixel size x pixel count")
    elif w is not None and h is None:
        h = w * ny / nx
    if w is not None and px is not None:
        if abs(px * nx - w) / w > 0.05 and abs(px * (nx - 1) - w) / w > 0.05:
            notes.append(f"pixel size ({px:.4g} µm) x nx ({nx}) disagrees with scan width "
                         f"({w:.4g} µm); using scan width")
    if w is None:
        return None, None, notes + ["no physical scan size in metadata"]

    pix = (w / nx, h / ny)
    rot = mv.find_number("scanrotation", "rotation", "scanangle", "rotationangle")
    rot_deg = float(rot[0]) if rot else 0.0
    frame = mv.find_str("coordinateframe", "frame", "referenceframe") or "stage"

    if bounds:
        return ScanRegion(bounds[0], bounds[1], w, h, rot_deg, True, frame, "bounds"), pix, notes

    def length_of(keys: Sequence[str], **kw) -> float | None:
        for k in keys:
            r = mv.find(k, **kw)
            if r is None:
                continue
            q = parse_quantity(r[0], r[1] or mv.sibling_unit(r[2]) or default_unit)
            if q is None:
                continue
            unit = q[1]
            if unit is None:
                unit = "µm"
                notes.append(f"position '{'/'.join(r[2])}' has no unit; assumed µm")
            f = length_factor_um(unit)
            if f is not None:
                return q[0] * f
        return None

    ox, oy = length_of(_ORIGIN_X), length_of(_ORIGIN_Y)
    if ox is not None and oy is not None:
        return ScanRegion(ox, oy, w, h, rot_deg, True, frame, "origin"), pix, notes
    cx, cy = length_of(_CENTER_X), length_of(_CENTER_Y)
    if cx is None or cy is None:
        hints = ("center", "centre", "position", "stage", "offset", "origin", "location")
        cx = length_of(("x",), parent_hint=hints)
        cy = length_of(("y",), parent_hint=hints)
        if cx is not None and cy is not None:
            r = mv.find("x", parent_hint=hints)
            parent = "/".join(r[2][:-1]) if r else ""
            if any(h in parent for h in ("offset", "origin")):
                return ScanRegion(cx, cy, w, h, rot_deg, True, frame, "origin"), pix, notes
    if cx is not None and cy is not None:
        return ScanRegion(cx - w / 2, cy - h / 2, w, h, rot_deg, True, frame, "center"), pix, notes
    return ScanRegion(0.0, 0.0, w, h, rot_deg, False, "local", "size_only"), pix, notes


def _data_units(mv: MetaView, raw: _RawItem, cls: _Classification) -> tuple[str | None, list[str]]:
    notes: list[str] = []
    for k in ("zunit", "zunits", "dataunit", "dataunits", "valueunit", "valueunits", "signalunit",
              "intensityunit", "yunits", "yunit", "heightunit", "unit", "units", "valueunits"):
        u = mv.find_str(k)
        if not u:
            continue
        cu = canonical_unit(u)
        if is_length_unit(cu) and cls.modality in (Modality.SE, Modality.BSD, Modality.EDS) \
                and cls.name != "BSD_height":
            continue  # that is the lateral unit, not the data unit
        return cu, notes
    hdr = raw.meta.get("_text_header", {})
    for k, v in hdr.items():
        if _norm_key(k) in ("valueunits", "zunits", "unit", "units"):
            return canonical_unit(v), notes
    if raw.is_image_file:
        notes.append("display image (8-bit) without units; values are a.u., not counts/heights")
        return "a.u.", notes
    if cls.modality in (Modality.SE, Modality.BSD) and cls.name != "BSD_height":
        notes.append("data units not given; assumed detector a.u.")
        return "a.u.", notes
    if cls.modality == Modality.EDS:
        notes.append("data units not given; assumed counts")
        return "counts", notes
    if cls.name.endswith("phase"):
        notes.append("phase units not given; assumed deg (verify)")
        return "deg", notes
    notes.append("data units not given in metadata")
    return None, notes


def _energy_axis(mv: MetaView, raw: _RawItem, n: int) -> tuple[np.ndarray | None, list[str]]:
    notes: list[str] = []
    if "_energy_axis_keV" in raw.meta:
        return np.asarray(raw.meta["_energy_axis_keV"], dtype=float), notes
    r = mv.find("energyaxis", "energies", "energy", "energyscale", types=(list,))
    if r is not None and len(r[0]) == n:
        e = np.asarray(r[0], dtype=float)
        u = r[1] or mv.find_str("energyunit", "energyunits", "xunits") or \
            ("keV" if e.max() < 100 else "eV")
        return e * _ENERGY_FACTORS_KEV.get(canonical_unit(u) or "keV", 1.0), notes
    if raw.energy_axis is not None and len(raw.energy_axis) == n:
        e = raw.energy_axis
        u = mv.find_str("energyunit", "energyunits", "xunits")
        if u is None:
            u = "keV" if e.max() < 100 else "eV"
            notes.append(f"energy column units not given; inferred {u}")
        return e * _ENERGY_FACTORS_KEV.get(canonical_unit(u) or "keV", 1.0), notes
    eu = mv.find_str("energyunit", "energyunits", "xunits")
    disp = mv.find_number("dispersion", "energyperchannel", "evperchannel", "kevperchannel",
                          "channelwidth", "xperchan", "energystep", "energybin", "binwidth",
                          "gain", default_unit=eu)
    off = mv.find_number("energyoffset", "offsetenergy", "zerooffset", "energyzero",
                         "startenergy", "energystart", "energymin", "eoffset", "zero", "offset",
                         default_unit=eu, exclude_parent=("position", "stage", "scan"))
    if disp is None:
        emax = mv.find_number("energyrange", "maxenergy", "energymax", "emax", default_unit=eu)
        if emax is not None and n > 1:
            disp = (emax[0] / n, emax[1])
            notes.append("dispersion derived from energy range / channel count")
    if disp is None:
        notes.append("no energy calibration; energy axis is channel index")
        return None, notes
    d_mag, d_unit = disp
    if d_unit not in ("eV", "keV"):
        d_unit = "eV" if d_mag > 0.5 else "keV"
        notes.append(f"dispersion unit inferred as {d_unit}/channel")
    o_mag, o_unit = (off if off is not None else (0.0, d_unit))
    if o_unit not in ("eV", "keV"):
        o_unit = d_unit
    e = o_mag * _ENERGY_FACTORS_KEV[o_unit] + d_mag * _ENERGY_FACTORS_KEV[d_unit] * np.arange(n)
    return e, notes


def _orient_si(shape: tuple[int, ...], mv: MetaView) -> tuple[int, list[str]]:
    """Return the axis index holding energy channels for a 3-D cube."""
    notes: list[str] = []
    nch = mv.find_number("nchannels", "numchannels", "energychannels", "channels", "depth",
                         "nenergy")
    if nch is not None and int(nch[0]) in shape and shape.count(int(nch[0])) == 1:
        return shape.index(int(nch[0])), notes
    order = mv.find_str("axisorder", "dimensionorder", "axes", "recordby")
    if order:
        o = order.lower()
        if o in ("vector", "yxe", "yx e", "y,x,e", "hwc"):
            return 2, notes
        if o in ("image", "eyx", "e,y,x", "chw"):
            return 0, notes
    typical = [i for i, s in enumerate(shape) if s in (256, 512, 1024, 2048, 4096)]
    if len(typical) == 1 and shape.count(shape[typical[0]]) == 1:
        return typical[0], notes
    ax = int(np.argmax(shape))
    if shape.count(shape[ax]) > 1:
        ax = 2
        notes.append("spectrum-image energy axis ambiguous; assumed last axis")
    return ax, notes


def _value_transform(mv: MetaView) -> tuple[float, float] | None:
    scale = mv.find_number("zscale", "datascale", "valuescale", "scalefactor", "slope",
                           "intensityscale")
    off = mv.find_number("zoffset", "dataoffset", "valueoffset", "intercept")
    if scale is None and off is None:
        return None
    return (scale[0] if scale else 1.0, off[0] if off else 0.0)


# =============================================================================
# Sample loading
# =============================================================================


def _load_json(path: Path) -> dict | None:
    try:
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        return obj if isinstance(obj, dict) else {"_list": obj}
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        log.warning("could not parse %s: %s", path, exc)
        return None


_SIDECAR_SUFFIXES = ("", "_metadata", "_meta", "-metadata", "-meta", ".metadata", ".meta", "_info")


def _sidecar_for(path: Path, json_by_path: Mapping[Path, dict]) -> Path | None:
    stem = path.stem
    cands = [path.parent / f"{stem}{s}.json" for s in _SIDECAR_SUFFIXES]
    cands.append(path.parent / f"{path.name}.json")
    base = _PREVIEW_RE.sub("", stem)
    if base != stem:
        cands += [path.parent / f"{base}{s}.json" for s in _SIDECAR_SUFFIXES]
    lower = {p.name.lower(): p for p in json_by_path if p.parent == path.parent}
    for c in cands:
        if c in json_by_path:
            return c
        hit = lower.get(c.name.lower())
        if hit is not None:
            return hit
    return None


def _manifest_entries(meta: Mapping) -> dict[str, dict]:
    """Map filename (lower-case) -> entry for JSON files that list several channels."""
    out: dict[str, dict] = {}
    for key in ("channels", "files", "images", "maps", "signals", "layers", "datasets"):
        val = meta.get(key)
        entries: list[tuple[str | None, Any]] = []
        if isinstance(val, list):
            entries = [(None, e) for e in val]
        elif isinstance(val, Mapping):
            entries = list(val.items())
        for k, e in entries:
            if not isinstance(e, Mapping):
                continue
            fn = None
            for fk in ("file", "filename", "path", "file_name", "data_file", "datafile", "src"):
                if isinstance(e.get(fk), str):
                    fn = e[fk]
                    break
            if fn is None and isinstance(k, str) and "." in k:
                fn = k
            if fn:
                entry = dict(e)
                if isinstance(k, str) and "name" not in entry and "channel" not in entry:
                    entry["channel"] = k
                out[Path(fn).name.lower()] = entry
    return out


def detect_sample_type(root: Path, metas: Iterable[Mapping] = ()) -> str:
    texts = [_norm_text(root.name)]
    for m in metas:
        mv = MetaView(m)
        texts += [_norm_text(s) for s in mv.strings("sample", "samplename", "material",
                                                    "specimen", "sampletype", "materialsystem")]
    blob = " ".join(texts)
    scores = {}
    for st, spec in SAMPLE_SPECS.items():
        scores[st] = sum(1 for kw in spec["keywords"] if _norm_text(kw).strip("_") in blob)
    best = max(scores, key=scores.get)
    return best if scores[best] > 0 else "unknown"


def _fmt_size(w: float) -> str:
    return f"{int(round(w))}" if w >= 100 else f"{w:.3g}"


def _cluster_by_size(sizes: list[float | None], ratio: float = 1.3) -> list[int]:
    """Cluster scan widths: widths within ``ratio`` of a cluster's seed join it."""
    labels = [-1] * len(sizes)
    seeds: list[float] = []
    order = sorted(range(len(sizes)), key=lambda i: -(sizes[i] or 0))
    for i in order:
        s = sizes[i]
        if s is None:
            continue
        for ci, seed in enumerate(seeds):
            if max(s, seed) / min(s, seed) <= ratio:
                labels[i] = ci
                break
        else:
            seeds.append(s)
            labels[i] = len(seeds) - 1
    return labels


_MODALITY_PRIORITY = {Modality.SE: 0, Modality.AFM: 1, Modality.BSD: 2, Modality.CONTACT: 3,
                      Modality.FIRE: 4, Modality.EDS: 5, Modality.UNKNOWN: 9}


def _field_region(channels: Sequence[Channel]) -> tuple[ScanRegion | None, float | None]:
    regs = [c for c in channels if c.region is not None and not c.is_preview]
    regs = regs or [c for c in channels if c.region is not None]
    if not regs:
        return None, None
    regs.sort(key=lambda c: (not c.region.absolute, _MODALITY_PRIORITY[c.modality]))
    ref = regs[0].region
    spread = 0.0
    for c in regs[1:]:
        r = c.region
        if r.absolute == ref.absolute:
            spread = max(spread, *(abs(a - b) for a, b in zip(r.bounds, ref.bounds)))
    return ref, spread


def _assign_roles(sample: CorrelativeSample) -> None:
    spec = SAMPLE_SPECS.get(sample.sample_type)
    if spec is None:
        return
    fspecs: Sequence[FieldSpec] = spec["fields"]
    for f in sample.fields.values():
        best, best_score = None, float("inf")
        for fs in fspecs:
            if fs.nominal_size_um is None:
                score = 0.0
            elif f.size_um is None:
                # content-based fallback: fraction of expected channels present
                pats = fs.expected
                hit = sum(any(fnmatch.fnmatchcase(n, p) for n in f.channels) for p in pats)
                score = 10.0 - hit / max(len(pats), 1)
            else:
                score = abs(math.log(f.size_um / fs.nominal_size_um))
                if score > math.log(2.5):
                    continue
            if score < best_score:
                best, best_score = fs, score
        f.role = best.role if best else None


def _infer_hierarchy(sample: CorrelativeSample) -> None:
    fields = sample.fields
    # 1) explicit parent references in metadata
    for f in fields.values():
        for c in f.channels.values():
            mv = MetaView(c.metadata)
            p = mv.find_str("parentfield", "parentfieldid", "parentid", "parent", "parentscan",
                            "nestedin", "insidefield")
            if p:
                target = next((g for g in fields if g == p or _norm_key(g) == _norm_key(p)), None)
                if target and target != f.field_id:
                    f.parent_id, f.nesting_evidence = target, "explicit metadata"
                    break
                sample.warnings.append(f"{f.field_id}: parent '{p}' named in metadata not found")
    # Translate parent-relative regions
    for f in fields.values():
        if f.parent_id and f.region is not None:
            pr = fields[f.parent_id].region
            if pr is not None and (f.region.frame.lower() in ("parent", "relative", "local")
                                   and not f.region.absolute or f.region.frame.lower() == "parent"):
                dx, dy = pr.x_um, pr.y_um
                f.region = f.region.translated(dx, dy, frame=pr.frame, source="parent_relative")
                for c in f.channels.values():
                    if c.region is not None:
                        c.region = c.region.translated(dx, dy, frame=pr.frame,
                                                       source="parent_relative")
    # 2) geometric containment in a shared absolute frame
    for f in fields.values():
        if f.parent_id or f.region is None or not f.region.absolute:
            continue
        best = None
        for g in fields.values():
            if g is f or g.region is None or not g.region.absolute:
                continue
            if g.region.frame != f.region.frame:
                continue
            if g.region.area_um2 >= 1.5 * f.region.area_um2 and g.region.contains(f.region):
                if best is None or g.region.area_um2 < best.region.area_um2:
                    best = g
        if best is not None:
            f.parent_id, f.nesting_evidence = best.field_id, "absolute coordinates (contained)"
    # 3) size-only chain (no absolute coordinates): unverified, must be registered
    sized = sorted((f for f in fields.values() if f.region is not None and f.parent_id is None),
                   key=lambda f: -f.region.area_um2)
    for i, f in enumerate(sized):
        if f.region.absolute:
            continue
        for g in reversed(sized[:i]):
            if g.region.area_um2 >= 1.5 * f.region.area_um2:
                f.parent_id = g.field_id
                f.nesting_evidence = "scan size only (position unknown; register by content)"
                sample.warnings.append(f"{f.field_id}: nested in {g.field_id} by size only; "
                                       "absolute position must come from registration")
                break
    # guard against cycles
    for f in fields.values():
        seen, cur = {f.field_id}, f.parent_id
        while cur:
            if cur in seen:
                sample.warnings.append(f"hierarchy cycle at {f.field_id}; parent link removed")
                f.parent_id, f.nesting_evidence = None, None
                break
            seen.add(cur)
            cur = fields[cur].parent_id
    for f in fields.values():
        f.children = []
    for f in fields.values():
        if f.parent_id:
            fields[f.parent_id].children.append(f.field_id)


def _postprocess(arr: np.ndarray, *, rgb_mode: str | None, page: int | None,
                 energy_axis: int | None, transform: tuple[float, float] | None) -> np.ndarray:
    a = np.asarray(arr)
    if page is not None:
        a = a[page]
    if rgb_mode and a.ndim == 3 and a.shape[-1] in (3, 4):
        rgb = a[..., :3].astype(np.float32)
        a = rgb.max(axis=-1) if rgb_mode == "max" else rgb @ np.array([0.2126, 0.7152, 0.0722],
                                                                     dtype=np.float32)
    if energy_axis is not None and a.ndim == 3 and energy_axis != 2:
        a = np.moveaxis(a, energy_axis, -1)
    if a.ndim > 1:
        a = np.squeeze(a) if 1 in a.shape[:-1] else a
    if transform is not None:
        a = a.astype(np.float64) * transform[0] + transform[1]
    return a


def load_sample(root: str | Path, sample_type: str | None = None,
                sample_id: str | None = None) -> CorrelativeSample:
    """Load every supported file below ``root`` into a :class:`CorrelativeSample`."""
    root = Path(root).expanduser().resolve()
    if not root.is_dir():
        raise NotADirectoryError(root)
    files = sorted(p for p in root.rglob("*") if p.is_file()
                   and not any(part.startswith(".") or part == "__MACOSX"
                               for part in p.relative_to(root).parts))
    json_by_path = {p: m for p in files if p.suffix.lower() in META_EXTS
                    for m in [_load_json(p)] if m is not None}
    warnings_: list[str] = []
    unsupported: list[Path] = []

    data_files = [p for p in files if p.suffix.lower() in DATA_EXTS | IMAGE_EXTS]
    used_sidecars: set[Path] = set()
    sidecar_of: dict[Path, Path | None] = {}
    for p in data_files:
        sc = _sidecar_for(p, json_by_path)
        sidecar_of[p] = sc
        if sc:
            used_sidecars.add(sc)
    # directory-level metadata and manifests
    dir_meta: dict[Path, dict] = defaultdict(dict)
    manifest: dict[Path, dict[str, dict]] = defaultdict(dict)
    standalone_json: list[Path] = []
    for jp, meta in json_by_path.items():
        if jp in used_sidecars:
            continue
        entries = _manifest_entries(meta)
        if entries:
            manifest[jp.parent].update(entries)
            dir_meta[jp.parent] = deep_merge(dir_meta[jp.parent],
                                              {k: v for k, v in meta.items()
                                               if k not in ("channels", "files", "images", "maps",
                                                            "signals", "layers", "datasets")})
        elif _json_inline_array(meta) is not None:
            standalone_json.append(jp)
        else:
            dir_meta[jp.parent] = deep_merge(dir_meta[jp.parent], meta)

    def inherited_meta(path: Path) -> dict:
        chain = [root] + [root / Path(*path.parent.relative_to(root).parts[:i + 1])
                          for i in range(len(path.parent.relative_to(root).parts))]
        out: dict = {}
        for d in chain:
            if d in dir_meta:
                out = deep_merge(out, dir_meta[d])
        return out

    stype = sample_type or detect_sample_type(root, list(json_by_path.values()))
    spec = SAMPLE_SPECS.get(stype, {})
    sample = CorrelativeSample(
        sample_id=sample_id or re.sub(r"[^A-Za-z0-9]+", "_", root.name).strip("_").lower(),
        sample_type=stype, display_name=spec.get("display_name", root.name), root=root,
        metadata=dir_meta.get(root, {}), warnings=warnings_, unsupported_files=unsupported,
    )
    if stype == "unknown":
        warnings_.append("sample type not recognised from folder name or metadata; "
                         "completeness checks disabled (pass sample_type=...)")

    # ---- build channels ------------------------------------------------------
    pending: list[tuple[Channel, str | None, str]] = []  # channel, explicit field id, rel dir
    previews: list[tuple[Path, _RawItem]] = []
    for p in files:
        ext = p.suffix.lower()
        if p in json_by_path or ext in IGNORED_EXTS or p.name.lower() in (".ds_store", "thumbs.db"):
            continue
        if ext not in DATA_EXTS | IMAGE_EXTS:
            unsupported.append(p)
            continue
        if ext == ".raw" or (ext in (".txt",) and p.with_suffix(".rpl").exists()):
            continue
        try:
            items = _file_items(p)
        except Exception as exc:
            warnings_.append(f"{p.relative_to(root)}: could not read ({exc})")
            unsupported.append(p)
            continue
        is_preview_name = bool(_PREVIEW_RE.search(p.stem))
        for raw in items:
            if raw.is_image_file and (is_preview_name or _has_raw_twin(p, data_files)):
                previews.append((p, raw))
                continue
            pending.extend(_build_channels(p, raw, root, inherited_meta(p),
                                           manifest.get(p.parent, {}).get(p.name.lower(), {}),
                                           json_by_path.get(sidecar_of.get(p)) or {}, warnings_))
    for jp in standalone_json:
        meta = json_by_path[jp]
        arr, key = _json_inline_array(meta)
        raw = _RawItem(jp, key, (lambda a=arr: a), tuple(arr.shape), str(arr.dtype))
        pending.extend(_build_channels(jp, raw, root, inherited_meta(jp), {}, meta, warnings_))

    # ---- group into fields -----------------------------------------------------
    groups: dict[str, list[tuple[Channel, str]]] = defaultdict(list)
    for ch, fid, rel in pending:
        groups[fid or rel].append((ch, rel))
    used_ids: set[str] = set()
    for key, members in groups.items():
        sizes = [max(c.region.width_um, c.region.height_um) if c.region else None
                 for c, _ in members]
        labels = _cluster_by_size(sizes)
        n_clusters = max(labels) + 1 if any(l >= 0 for l in labels) else 0
        if n_clusters == 0:
            labels = [0] * len(members)
            n_clusters = 1
        else:  # unsized channels (spectra) join the cluster with the most channels
            biggest = max(range(n_clusters), key=labels.count)
            labels = [l if l >= 0 else biggest for l in labels]
        base = key if key not in (".", "") else "field"
        base = re.sub(r"[^A-Za-z0-9]+", "_", base).strip("_") or "field"
        for ci in range(n_clusters):
            members_ci = [c for (c, _), l in zip(members, labels) if l == ci]
            if not members_ci:
                continue
            sz = [max(c.region.width_um, c.region.height_um) for c in members_ci if c.region]
            fid = base
            if n_clusters > 1 or (base == "field" and sz):
                fid = f"{base}_{_fmt_size(float(np.median(sz)))}um" if sz else f"{base}_{ci}"
            while fid in used_ids:
                fid += "_b"
            used_ids.add(fid)
            fld = Field(field_id=fid)
            for c in members_ci:
                nm, k = c.name, 2
                while nm in fld.channels:
                    nm, k = f"{c.name}_{k}", k + 1
                if nm != c.name:
                    c.notes.append(f"renamed from {c.name} (duplicate in field)")
                    c.name = nm
                c.field_id = fid
                fld.channels[nm] = c
            fld.region, fld.region_spread_um = _field_region(list(fld.channels.values()))
            sample.fields[fid] = fld

    # ---- previews --------------------------------------------------------------
    for p, raw in previews:
        base = _PREVIEW_RE.sub("", p.stem).lower()
        target = next((c for c in sample.channels()
                       if c.source.stem.lower() == base and c.source.parent == p.parent), None)
        if target is not None:
            target.preview_path = p
        else:  # a preview with no raw twin: load it as data, flagged
            for ch, fid, rel in _build_channels(p, raw, root, inherited_meta(p), {},
                                                json_by_path.get(sidecar_of.get(p)) or {},
                                                warnings_, force_preview=True):
                key = fid or rel
                fld = next((f for f in sample.fields.values()
                            if f.field_id == key or f.field_id.startswith(
                                re.sub(r"[^A-Za-z0-9]+", "_", key).strip("_") or "field")), None)
                if fld is None:
                    fid2 = re.sub(r"[^A-Za-z0-9]+", "_", key).strip("_") or "previews"
                    fld = sample.fields.setdefault(fid2, Field(field_id=fid2))
                ch.field_id = fld.field_id
                nm = ch.name
                while nm in fld.channels:
                    nm += "_preview"
                ch.name = nm
                fld.channels[nm] = ch
                fld.region, fld.region_spread_um = _field_region(list(fld.channels.values()))

    _merge_coincident_fields(sample)
    _infer_hierarchy(sample)
    _assign_roles(sample)
    for f in sample.fields.values():
        if f.region_spread_um and f.size_um and f.region_spread_um > 0.05 * f.size_um:
            warnings_.append(f"{f.field_id}: channel scan regions disagree by up to "
                             f"{f.region_spread_um:.3g} µm (registration needed)")
        unk = [c.name for c in f.channels.values() if c.modality == Modality.UNKNOWN]
        if unk:
            warnings_.append(f"{f.field_id}: unclassified channels {unk}")
    return sample


def _iou(a: ScanRegion, b: ScanRegion) -> float:
    inter = a.intersection(b)
    if inter is None:
        return 0.0
    return inter.area_um2 / (a.area_um2 + b.area_um2 - inter.area_um2)


def _merge_coincident_fields(sample: CorrelativeSample, iou_min: float = 0.85) -> None:
    """Merge fields from different folders that image the same area (e.g. SEM/ and EDS/)."""
    changed = True
    while changed:
        changed = False
        ids = list(sample.fields)
        for i, a_id in enumerate(ids):
            for b_id in ids[i + 1:]:
                a, b = sample.fields[a_id], sample.fields[b_id]
                if a.region is None or b.region is None or not (a.region.absolute and
                                                                b.region.absolute):
                    continue
                if a.region.frame != b.region.frame or _iou(a.region, b.region) < iou_min:
                    continue
                if set(a.channels) & set(b.channels):
                    continue  # repeated acquisition of the same channel: keep separate
                rank = lambda f: min(_MODALITY_PRIORITY[c.modality]  # noqa: E731
                                     for c in f.channels.values())
                first, second = (a, b) if rank(a) <= rank(b) else (b, a)
                merged_id = f"{first.field_id}+{second.field_id}"
                m = Field(field_id=merged_id, channels={**a.channels, **b.channels})
                for c in m.channels.values():
                    c.field_id = merged_id
                m.region, m.region_spread_um = _field_region(list(m.channels.values()))
                del sample.fields[a_id], sample.fields[b_id]
                sample.fields[merged_id] = m
                changed = True
                break
            if changed:
                break


def _has_raw_twin(p: Path, data_files: Sequence[Path]) -> bool:
    base = _PREVIEW_RE.sub("", p.stem).lower()
    return any(q != p and q.parent == p.parent and q.stem.lower() == base
               and q.suffix.lower() in DATA_EXTS for q in data_files)


def _build_channels(path: Path, raw: _RawItem, root: Path, dir_meta: dict, manifest_entry: dict,
                    sidecar: dict, warnings_: list[str], force_preview: bool = False
                    ) -> list[tuple[Channel, str | None, str]]:
    meta = deep_merge(deep_merge(deep_merge(dir_meta, raw.meta), manifest_entry), sidecar)
    mv = MetaView(meta)
    rel_dir = str(path.parent.relative_to(root)) if path.parent != root else "."
    stem = path.stem if raw.member is None else f"{path.stem}_{raw.member}"
    stem_for_cls = stem
    # metadata in a sidecar/manifest names *this* channel; directory-level names do not
    own = MetaView(deep_merge(manifest_entry, sidecar)) if (manifest_entry or sidecar) else MetaView({})
    shape = raw.shape
    rgb_mode = None
    if raw.is_image_file or force_preview:
        if shape and len(shape) == 3 and shape[-1] in (3, 4):
            shape = shape[:2]
            rgb_mode = "pending"
    cls = _classify(stem_for_cls, own, rel_dir if rel_dir != "." else "", shape)
    notes = list(raw.notes)
    if rgb_mode:
        rgb_mode = "max" if cls.modality == Modality.EDS else "luma"
        notes.append(f"8-bit RGB image converted to intensity ({rgb_mode}); "
                     "quantised, not raw detector data")
    if cls.confidence in ("directory", "shape", "weak", "none"):
        notes.append(f"channel identity inferred from {cls.confidence}")

    out: list[tuple[Channel, str | None, str]] = []
    explicit_fid = own.find_str("fieldid", "field", "fieldname", "fieldofviewid", "site",
                                "areaname", "roiname", "fovid") \
        or MetaView(dir_meta).find_str("fieldid", "field", "fieldname", "fieldofviewid")

    pages: list[tuple[int | None, _Classification]] = [(None, cls)]
    si_axis = None
    if shape and len(shape) == 3 and rgb_mode is None:
        if cls.modality == Modality.EDS and cls.kind == "spectrum_image":
            si_axis, n2 = _orient_si(shape, mv)
            notes += n2
            if si_axis != 2:
                shape = tuple(s for i, s in enumerate(shape) if i != si_axis) + (shape[si_axis],)
        elif cls.modality == Modality.BSD and 4 in (shape[0], shape[-1]) and min(shape) == 4:
            if shape[0] == 4:
                pages = [(i, _Classification(f"BSD_Q{i + 1}", Modality.BSD, "image",
                                             quadrant=i + 1, confidence="stack order"))
                         for i in range(4)]
                notes.append("4-page BSD stack split into Q1..Q4 by page order (verify)")
                shape = shape[1:]
            else:
                warnings_.append(f"{path.name}: BSD stack with quadrants on last axis; "
                                 "transpose before export")
        elif shape[0] <= 8 and shape[0] < min(shape[1:]):
            pages = [(i, _Classification(f"{cls.name}_p{i}", cls.modality, "image",
                                         cls.element, cls.xray_line, confidence=cls.confidence))
                     for i in range(shape[0])]
            notes.append(f"{shape[0]}-page stack split into pages")
            shape = shape[1:]

    transform = _value_transform(own)
    for page, pcls in pages:
        ch_notes = list(notes)
        region, pix, cal_notes = _calibrate(mv, _RawItem(raw.path, raw.member, raw.loader, shape,
                                                         raw.dtype, raw.meta), pcls)
        ch_notes += cal_notes
        units, u_notes = _data_units(own if (manifest_entry or sidecar) else mv, raw, pcls)
        ch_notes += u_notes
        if transform is not None:
            ch_notes.append(f"value transform applied: x*{transform[0]:g}+{transform[1]:g}")
        energy = None
        if pcls.kind in ("spectrum", "spectrum_image") and shape:
            energy, e_notes = _energy_axis(mv, raw, int(shape[-1]))
            ch_notes += e_notes
        loader = (lambda raw=raw, page=page, rgb=rgb_mode, ax=si_axis, tr=transform:
                  _postprocess(raw.loader(), rgb_mode=rgb, page=page, energy_axis=ax, transform=tr))
        ch = Channel(
            name=pcls.name, modality=pcls.modality, kind=pcls.kind, source=path, units=units,
            metadata=meta, shape=tuple(shape) if shape else None,
            dtype="float32" if rgb_mode else ("float64" if transform else raw.dtype),
            region=region, pixel_size_um=pix, energy_axis_keV=energy, element=pcls.element,
            xray_line=pcls.xray_line, quadrant=pcls.quadrant,
            is_preview=force_preview or (raw.is_image_file and bool(_PREVIEW_RE.search(path.stem))),
            member=(raw.member if page is None else f"page{page}"), notes=ch_notes, _loader=loader,
        )
        if raw.is_image_file and not ch.is_preview:
            ch.notes.append("loaded from 8-bit display image format; dynamic range may be clipped")
        out.append((ch, explicit_fid, rel_dir))
    return out


# =============================================================================
# Multi-sample discovery
# =============================================================================


def discover_samples(data_root: str | Path) -> dict[str, Path]:
    """Find sample directories below ``data_root`` (by name/metadata keywords).

    If ``data_root`` itself is a recognisable sample, it is returned alone.
    """
    data_root = Path(data_root).expanduser().resolve()
    if not data_root.is_dir():
        raise NotADirectoryError(data_root)
    own = detect_sample_type(data_root, [])
    if own != "unknown":
        return {own: data_root}
    found: dict[str, Path] = {}
    for d in sorted(p for p in data_root.iterdir() if p.is_dir() and not p.name.startswith(".")):
        metas = [m for j in list(d.glob("*.json"))[:20] for m in [_load_json(j)] if m]
        st = detect_sample_type(d, metas)
        if st != "unknown" and st not in found:
            found[st] = d
    return found


def load_all_samples(data_root: str | Path) -> dict[str, CorrelativeSample]:
    """Load every recognised sample directory below ``data_root``.

    Folders of the official FusionScope hackathon package are read by
    :mod:`src.fusionscope_package` (explicit file map); everything else by the
    generic heuristic loader.
    """
    from .fusionscope_package import discover_package_samples, load_package_sample
    out = {st: load_package_sample(p) for st, p in discover_package_samples(data_root).items()}
    for st, p in discover_samples(data_root).items():
        if st not in out:
            out[st] = load_sample(p, sample_type=st)
    return out

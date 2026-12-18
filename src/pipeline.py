"""End-to-end pipeline shared by ``evaluate.py`` and ``app.py``.

load → align_sample → build_stack (per field) → run_bsd_benchmark → plan_sample
"""

from __future__ import annotations

import hashlib
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .bsd_geometry import (FUSIONSCOPE_QUADRANT_ORIENTATION, BSDBenchmark, _afm_layer,
                           run_bsd_benchmark)
from .data_loader import CorrelativeSample
from .feature_planner import plan_sample
from .registration import AlignedStack, SampleAlignment, align_sample, build_stack

__all__ = ["SampleResult", "run_sample", "input_hash", "jsonable"]


@dataclass
class SampleResult:
    sample: CorrelativeSample
    alignment: SampleAlignment
    stacks: dict[str, AlignedStack]
    benchmarks: dict[str, BSDBenchmark]
    plan: dict
    timings_s: dict[str, float] = field(default_factory=dict)
    errors: list[str] = field(default_factory=list)

    @property
    def sample_type(self) -> str:
        return self.sample.sample_type

    def plan_json(self) -> dict:
        """The plan without private numpy payloads (``_feature_maps``)."""
        per = {fid: {k: v for k, v in p.items() if not k.startswith("_")}
               for fid, p in self.plan.get("per_field", {}).items()}
        return jsonable({"rois": self.plan.get("rois", []), "per_field": per})

    def feature_maps(self, field_id: str):
        return self.plan.get("per_field", {}).get(field_id, {}).get("_feature_maps")


def jsonable(o):
    """Recursively convert numpy scalars/arrays, Paths and enums to JSON types."""
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items() if not str(k).startswith("_")}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return None if o.size > 64 else jsonable(o.tolist())
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        v = float(o)
        return None if not np.isfinite(v) else v
    if isinstance(o, float):
        return None if not np.isfinite(o) else o
    if isinstance(o, Path):
        return str(o)
    if hasattr(o, "value") and type(o).__module__.startswith("src"):
        return o.value
    return o


def input_hash(sample: CorrelativeSample) -> str:
    """SHA-256 over the content of every source file (names relative to the root)."""
    h = hashlib.sha256()
    root = Path(sample.root)
    paths = sorted({Path(c.source) for c in sample.channels() if c.source})
    for p in paths:
        try:
            rel = p.relative_to(root)
        except ValueError:
            rel = p.name
        h.update(str(rel).encode())
        if p.is_file():
            with open(p, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
    return h.hexdigest()


# Fields where the learned ridge residual correction is switched on. Tuned on the real
# FusionScope package with held-out halves (docs/HEIGHT_MODEL_TUNING.md): it improves the
# broad PS/LDPE field clean and under noise, AFM shift and binning, but not brass or the
# fine polymer field. run_bsd_benchmark still keeps it only if its own CV says it helps.
RIDGE_CORRECTION_FIELDS = {("ps_ldpe", "broad_area")}


def orientation_prior(sample: CorrelativeSample, bms: dict) -> dict | None:
    """Quadrant orientation for a field without AFM.

    The best AFM-matched orientation among this sample's other fields (highest slope
    correlation), else the FusionScope detector's own (:data:`FUSIONSCOPE_QUADRANT_
    ORIENTATION`) for package data, else None (the default orientation).
    """
    best = None
    for fid, bm in bms.items():
        q = bm.metrics.get("quadrant_orientation") or {}
        r = q.get("slope_correlation")
        if r is not None and r > 0 and (best is None or r > best[0]):
            best = (r, fid, (q["swap_xy"], q["sign_x"], q["sign_y"]))
    if best is not None:
        return {"orientation": best[2],
                "source": f"field {best[1]} of this sample (AFM slope r {best[0]:.2f})"}
    if str(sample.metadata.get("reader", "")).endswith("fusionscope_package"):
        return {"orientation": FUSIONSCOPE_QUADRANT_ORIENTATION,
                "source": "the FusionScope detector (learned on the package fields with AFM)"}
    return None


def height_prior(bms: dict) -> dict | None:
    """Height calibration for a field without AFM: that of this sample's AFM field whose
    default height scored best on held-out AFM pixels (None if no field has AFM)."""
    best = None
    for fid, bm in bms.items():
        cal = bm.metrics.get("transfer_calibration")
        r = (bm.metrics.get("held_out_default") or {}).get("pearson_r")
        if cal is not None and r is not None and r > 0 and (best is None or r > best[0]):
            best = (r, fid, cal)
    if best is None:
        return None
    return {"calibration": best[2],
            "source": f"field {best[1]} of this sample (held-out r {best[0]:.2f})"}


def use_ridge_correction(sample_type: str, field_id: str) -> bool:
    return (sample_type, field_id) in RIDGE_CORRECTION_FIELDS


def run_sample(sample: CorrelativeSample, *, tps_spm: bool = True,
               max_rois_per_field: int = 6, max_total: int = 12) -> SampleResult:
    t = {}
    errors: list[str] = []
    t0 = time.perf_counter()
    al = align_sample(sample, tps_spm=tps_spm)
    t["registration"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    stacks: dict[str, AlignedStack] = {}
    for fid, f in sample.fields.items():
        if f.region is None:
            errors.append(f"{fid}: no physical region; skipped")
            continue
        try:
            stacks[fid] = build_stack(al, fid)
        except Exception as e:  # keep going: one bad field must not sink the sample
            errors.append(f"{fid}: build_stack failed: {e}")
    t["resampling"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    bms = {}
    # fields with AFM first: their quadrant orientation is the prior for fields without
    order = sorted(stacks, key=lambda k: _afm_layer(stacks[k]) is None)
    for fid in order:
        st = stacks[fid]
        prior = hprior = None
        if _afm_layer(st) is None:
            prior = orientation_prior(sample, bms)
            hprior = height_prior(bms)
        try:
            bms[fid] = run_bsd_benchmark(st, ridge_correction=use_ridge_correction(
                sample.sample_type, fid), orientation_prior=prior, height_prior=hprior)
        except Exception as e:
            errors.append(f"{fid}: BSD benchmark failed: {e}")
    bms = {k: bms[k] for k in stacks if k in bms}
    t["bsd_benchmark"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    from .acquisition_costs import (bounded_sem_minutes, cost_table, measured_costs,
                                    sem_frame_bounds)
    from .feature_planner import ACQUISITIONS
    measured = measured_costs(sample)
    costs = cost_table(measured)
    sem_b = sem_frame_bounds(sample)
    zoom_min, zoom_src = bounded_sem_minutes(ACQUISITIONS["zoom_bsd"].cost_min, sem_b)
    if zoom_src.startswith("capped"):
        costs["zoom_bsd"] = zoom_min
    plan = plan_sample(stacks, bms, sample.sample_type, max_rois_per_field=max_rois_per_field,
                       max_total=max_total, costs=costs)
    plan["measured_costs"] = measured
    if sem_b is not None:
        plan["sem_frame_bounds"] = {**sem_b, "zoom_bsd_minutes": zoom_min,
                                    "zoom_bsd_source": zoom_src}
    t["planning"] = time.perf_counter() - t0
    return SampleResult(sample, al, stacks, bms, plan,
                        {k: round(v, 3) for k, v in t.items()}, errors)

"""Acquisition times measured from a sample's own instrument metadata.

The planner's catalogue (`feature_planner.ACQUISITIONS`) holds hand-set minutes. When a
sample carries the instrument's timing records, these replace the guesses:

* AFM / FIRE frame: ``afm_actualNumLines / afm_lineFrequency`` (one trace+retrace line
  per period), median over the sample's AFM (or FIRE) channels;
* EDS map: the cube's cumulative ``realTime``; failing that, per-pixel ``realTime`` or
  ``dwellTime`` (µs) times the pixel count;
* point EDS: the spectrum's ``realTime``.

SEM zoom times are not recorded in the package (pixel averages only, no dwell), so the
catalogue value stays. Every value is a time for the frame as it was acquired: the
planner charges it per recommended step.
"""
from __future__ import annotations

from statistics import median
from typing import Any, Iterator

from .data_loader import CorrelativeSample, Modality


def _walk(d: Any, key: str) -> Iterator[Any]:
    """Every value stored under ``key`` anywhere in a nested dict/list."""
    if isinstance(d, dict):
        for k, v in d.items():
            if k == key:
                yield v
            yield from _walk(v, key)
    elif isinstance(d, list):
        for v in d:
            yield from _walk(v, key)


def _first_number(d: Any, key: str) -> float | None:
    for v in _walk(d, key):
        while isinstance(v, list) and v:
            v = v[0]
        try:
            f = float(v)
        except (TypeError, ValueError):
            continue
        if f > 0:
            return f
    return None


def afm_frame_minutes(meta: dict) -> float | None:
    lines = _first_number(meta, "afm_actualNumLines") or _first_number(meta, "actual_num_lines")
    freq = _first_number(meta, "afm_lineFrequency")
    if not (lines and freq):
        return None
    return lines / freq / 60.0


def eds_map_minutes(meta: dict, n_pixels: int | None) -> float | None:
    cum = meta.get("cumulative_spectrum_metadata") if isinstance(meta, dict) else None
    if isinstance(cum, dict) and _first_number(cum, "realTime"):
        return _first_number(cum, "realTime") / 60.0
    if not n_pixels:
        return None
    per_px = meta.get("per_pixel_metadata") if isinstance(meta, dict) else None
    rt = _first_number(per_px, "realTime") if per_px is not None else None
    if rt:
        return rt * n_pixels / 60.0
    dwell_us = (_first_number(meta, "dwell_time_us") or _first_number(meta, "dwellTime")
                or _first_number(meta, "dwell_time"))
    return dwell_us * 1e-6 * n_pixels / 60.0 if dwell_us else None


def point_eds_minutes(meta: dict) -> float | None:
    per = meta.get("per_spectrum_metadata") if isinstance(meta, dict) else None
    rt = _first_number(per, "realTime") if per is not None else None
    return rt / 60.0 if rt else None


def measured_costs(sample: CorrelativeSample) -> dict[str, dict]:
    """``{action_id: {"minutes", "source", "n"}}`` for every action the metadata times."""
    found: dict[str, list[tuple[float, str]]] = {}
    for f in sample.fields.values():
        for c in f.channels.values():
            meta = c.metadata or {}
            where = f"{f.field_id}/{c.name}"
            if c.modality in (Modality.AFM, Modality.FIRE) and c.kind == "image":
                m = afm_frame_minutes(meta)
                if m:
                    aid = "fire" if c.modality is Modality.FIRE else "afm"
                    found.setdefault(aid, []).append((m, where))
            elif c.modality is Modality.EDS and c.kind == "spectrum_image":
                n = int(c.shape[0] * c.shape[1]) if c.shape and len(c.shape) >= 2 else None
                m = eds_map_minutes(meta, n)
                if m:
                    found.setdefault("eds_map", []).append((m, where))
            elif c.modality is Modality.EDS and c.kind == "spectrum":
                m = point_eds_minutes(meta)
                if m:
                    found.setdefault("point_eds", []).append((m, where))
    out = {}
    for aid, vals in found.items():
        mins = [v for v, _ in vals]
        out[aid] = {"minutes": round(float(median(mins)), 3), "n": len(vals),
                    "source": sorted({w for _, w in vals})}
    return out


def cost_table(costs: dict[str, dict]) -> dict[str, float]:
    """The ``{action_id: minutes}`` mapping the planner takes."""
    return {aid: v["minutes"] for aid, v in costs.items()}

"""Acquisition times measured from a sample's own instrument metadata.

The planner's catalogue (`feature_planner.ACQUISITIONS`) holds hand-set minutes. When a
sample carries the instrument's timing records, these replace the guesses:

* AFM / FIRE frame: ``afm_actualNumLines / afm_lineFrequency`` (one trace+retrace line
  per period), median over the sample's AFM (or FIRE) channels;
* EDS map: the cube's cumulative ``realTime``; failing that, per-pixel ``realTime`` or
  ``dwellTime`` (µs) times the pixel count;
* point EDS: the spectrum's ``realTime``.

SEM frame times are not recorded (pixel averages only, no dwell), but every frame carries
a ``timeStamp`` at completion (checked: the EDS cube's stamp minus its ``realTime`` is its
first pixel's stamp). A frame cannot take longer than the gap since the instrument's
previous completed frame, so :func:`sem_frame_bounds` turns those gaps into an upper
bound on the time per pixel sample, and from it a bound on each SEM frame. The planner
keeps the catalogue SEM time unless it exceeds that bound. Every value is a time for the frame as it was acquired: the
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


#: completion stamps closer than this (s) belong to one scan's channels
SAME_FRAME_S = 5.0


def _stamp(meta: dict) -> float | None:
    """A frame's completion time (s), or None if it has none or a per-pixel array."""
    for v in _walk(meta, "timeStamp"):
        if isinstance(v, (list, dict)):
            return None
        try:
            return float(v)
        except (TypeError, ValueError):
            continue
    return None


def sem_frame_bounds(sample: CorrelativeSample) -> dict | None:
    """Upper bounds on SEM frame times from completion timestamps.

    Every frame of the sample (any modality) gives a completion time. An SEM frame
    completed at ``T`` cannot have taken longer than ``T - T_prev``, the gap since the
    previous completed frame. Divided by its pixel samples (lines x samples per line x
    pixel averages) that bounds the time per sample; the tightest bound over all SEM
    frames then bounds every SEM frame of the sample, as acquired.
    """
    events, sem = set(), {}
    for f in sample.fields.values():
        for c in f.channels.values():
            meta = c.metadata or {}
            t = _stamp(meta)
            if t is None:
                continue
            events.add(t)
            if c.modality in (Modality.SE, Modality.BSD) and c.kind == "image":
                lines = _first_number(meta, "num_lines") or _first_number(meta, "actual_num_lines")
                spl = _first_number(meta, "samplesPerLine")
                avg = _first_number(meta, "pixelAverages") or 1.0
                if lines and spl:
                    sem.setdefault((f.field_id, t), (lines * spl * avg, c.name, lines, spl, avg))
    if not sem:
        return None
    # channels of one scan are stamped up to a second or two apart: merge stamps closer
    # than SAME_FRAME_S into one completion event
    ev = []
    for e in sorted(events):
        if ev and e - ev[-1][-1] <= SAME_FRAME_S:
            ev[-1].append(e)
        else:
            ev.append([e])
    starts = [g[0] for g in ev]
    sem = {(fid, t): v for (fid, t), v in sem.items()}
    merged = {}
    for (fid, t), v in sem.items():
        g = max(i for i, s0 in enumerate(starts) if s0 <= t)
        merged.setdefault((fid, g), v)
    sem = {(fid, ev[g][0]): v for (fid, g), v in merged.items()}
    ev = [(g[0], g[-1]) for g in ev]
    frames = []
    for (fid, t), (n, name, lines, spl, avg) in sorted(sem.items(), key=lambda kv: kv[0][1]):
        prev = [end for start, end in ev if start < t]
        if not prev:
            continue
        gap = t - prev[-1]
        frames.append({"field": fid, "channel": name, "pixels": f"{int(lines)}x{int(spl)}",
                       "pixel_averages": int(avg), "gap_s": round(gap, 1),
                       "us_per_sample_max": round(gap / n * 1e6, 3)})
    if not frames:
        return None
    tau = min(fr["us_per_sample_max"] for fr in frames)
    for (fid, t), (n, name, lines, spl, avg) in sem.items():
        for fr in frames:
            if fr["field"] == fid and fr["channel"] == name:
                fr["frame_minutes_max"] = round(tau * 1e-6 * n / 60.0, 2)
    seen, per_frame = set(), []
    for (fid, t), (n, name, lines, spl, avg) in sorted(sem.items(), key=lambda kv: kv[0][1]):
        if (fid, t) in seen:
            continue
        seen.add((fid, t))
        per_frame.append({"field": fid, "pixels": f"{int(lines)}x{int(spl)}",
                          "pixel_averages": int(avg),
                          "frame_minutes_max": round(tau * 1e-6 * n / 60.0, 2)})
    return {"us_per_sample_max": tau, "bounding_gaps": frames, "frames": per_frame,
            "method": "completion-timestamp gaps (a frame ends no earlier than it starts "
                      "after the previous frame ends)"}


def bounded_sem_minutes(catalogue_min: float, bounds: dict | None) -> tuple[float, str]:
    """The SEM zoom time the planner uses: the catalogue value, capped by the measured
    bound on the sample's largest SEM frame (pixels x averages). The cap assumes a zoom
    frame is no larger than the largest frame the sample was actually acquired with."""
    if not bounds or not bounds.get("frames"):
        return catalogue_min, "catalogue"
    cap = max(fr["frame_minutes_max"] for fr in bounds["frames"])
    if catalogue_min > cap:
        return cap, "capped by timestamp bound"
    return catalogue_min, f"catalogue (within the timestamp bound of {cap:g} min)"


def cost_table(costs: dict[str, dict]) -> dict[str, float]:
    """The ``{action_id: minutes}`` mapping the planner takes."""
    return {aid: v["minutes"] for aid, v in costs.items()}

"""Closed-loop acquisition: plan -> acquire -> ingest -> re-plan.

The planner in :mod:`src.feature_planner` recommends one measurement per ROI and
stops. This module runs the loop: the top-priority action is sent to an
:class:`Instrument`, the returned data are written into the aligned stack, the
BSD benchmark is recomputed, every ROI is re-scored, and the next action is
chosen. It stops when no action has positive net utility or the time budget is
used up.

The planner's ROI uncertainty is the model's own view, so it cannot show on
its own that the loop is right. :class:`PhantomInstrument` therefore keeps a
hidden ground truth: the phantom that generated the survey data. After every
step we score the current best estimates inside the ROIs against it:

* height: AFM where measured, otherwise the BSD reconstruction; RMSE in nm
  after removing each ROI's mean height (only shape is observable);
* composition: Zn fraction from EDS counts, Zn/(Cu+Zn); mean absolute error.

Instrument adapters
-------------------
An instrument implements ``acquire(action_id, X_um, Y_um) -> {layer: array}``:
it measures at the given stage coordinates (µm, pixel centres of the ROI on the
field grid) and returns the stack layers it updates. A hackathon digital twin
(for example the INL Virtual SEM Simulator or the UTK SPM twin) plugs in as a
class that requests a scan of the bounding box through the twin's API and
resamples the result onto ``X_um, Y_um``. :mod:`src.twin_adapter` does this for
the UTK SPM twin (DTMicroscope); :class:`PhantomInstrument` is the reference
implementation and the hidden ground truth.

Phantom families
----------------
:data:`FAMILIES` lists the three phantom families the loop can run on: brass
(Zn fraction), the PS/LDPE polymer blend (O fraction, which marks the LDPE matrix)
and the Nb3Sn wire (Sn fraction among Cu, Nb, Sn and Ta, which separates bronze,
Nb3Sn and unreacted Nb). The composition error is the mean absolute error of that
tracer fraction. For the polymer and the wire, the instrument's EDS counts are
calibrated to the survey maps (:func:`calibrate_eds`), so a re-measured region has
the same count scale as the rest of the field. Brass keeps its original settings.

Run ``python -m src.closed_loop`` to compare the planner with fixed policies
on the brass phantom and write ``reports/closed_loop_brass.{json,png}``;
``--seeds 0 1 2 3 4 5`` repeats it on held-out phantoms and writes
``reports/closed_loop_brass_seeds.json``; ``--family ps_ldpe`` (or ``nb3sn``, or
``all``) runs the other families and writes ``reports/closed_loop_<family>*``.
"""
from __future__ import annotations

import argparse
import copy
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol

import numpy as np

from .bsd_geometry import run_bsd_benchmark
from .feature_planner import (ACQUISITIONS, COST_PENALTY_PER_MIN, FEATURE_NAMES, _action_box,
                              _score_roi, compute_feature_maps, plan_field)
from .registration import AlignedStack
from .synthetic import (QUADRANT_DIRS, Window, brass_phantom, nb3sn_phantom, ps_ldpe_phantom,
                        render_bsd_quadrants)

__all__ = ["Instrument", "PhantomInstrument", "LoopStep", "LoopResult", "run_loop",
           "compare_policies", "setup_seed", "setup_family", "FAMILIES", "Family", "LoopSetup",
           "calibrate_eds"]

_NAME_TO_KEY = {v: k for k, v in FEATURE_NAMES.items()}
#: below this expected gain an action is not worth taking even in booked time
MIN_GAIN = 0.05
_TO_NM = {None: 1.0, "nm": 1.0, "m": 1e9, "um": 1e3, "µm": 1e3, "pm": 1e-3}


@dataclass(frozen=True)
class Family:
    """A phantom family the closed loop can run on."""

    key: str                     # sample_type, also the synthetic writer key
    folder: str                  # sample folder written by src.synthetic
    field: str                   # field the ROIs are planned on
    phantom: object              # seed -> Phantom
    tracer: str                  # element whose fraction is scored
    tracer_of: tuple[str, ...]   # ... as a fraction of these elements
    calibrate: bool = True       # calibrate instrument EDS counts to the survey maps
    #: composition leak of the family's survey BSD (src.synthetic): zoomed BSD frames must
    #: carry the same detector physics as the survey they are merged into
    z_leak_um: float = 2.5


FAMILIES: dict[str, Family] = {
    "brass": Family("brass", "brass_CuZn", "SEM+EDS", brass_phantom, "Zn", ("Cu", "Zn"),
                    calibrate=False),
    "ps_ldpe": Family("ps_ldpe", "PS_LDPE_polymer", "field_30um", ps_ldpe_phantom, "O",
                      ("C", "O"), z_leak_um=0.0),
    "nb3sn": Family("nb3sn", "Nb3Sn_wire", "correlated_60um", nb3sn_phantom, "Sn",
                    ("Cu", "Nb", "Sn", "Ta")),
}


class Instrument(Protocol):
    name: str

    def acquire(self, action_id: str, X_um: np.ndarray, Y_um: np.ndarray) -> dict[str, np.ndarray]:
        """Measure at stage coordinates; return {stack layer name: values (same shape)}."""
        ...


@dataclass
class PhantomInstrument:
    """Simulated SEM/EDS/AFM that measures a phantom: the hidden ground truth.

    Noise levels follow the survey data written by :mod:`src.synthetic`; the
    slower acquisitions get more signal: an EDS map dwells 8× longer than the
    survey map, a point spectrum 400×, a zoomed BSD frame has 4× less noise.
    """

    phantom: object
    seed: int = 0
    z_leak_um: float = 2.5  # same composition leak as the survey BSD
    afm_noise_nm: float = 0.3
    eds_counts: float = 60.0
    #: per element (gain, offset) in survey counts: counts = gain * fraction + offset.
    #: None keeps the brass survey model (``eds_counts`` * fraction + 1, all elements).
    eds_cal: dict[str, tuple[float, float]] | None = None
    name: str = "phantom"
    _rng: np.random.Generator = field(init=False, repr=False)

    def __post_init__(self):
        self._rng = np.random.default_rng(self.seed + 1000)

    def truth(self, X_um: np.ndarray, Y_um: np.ndarray) -> dict[str, np.ndarray]:
        out = self.phantom.props(X_um, Y_um)
        el = self.phantom.elements
        from .synthetic import _MEAN_Z
        comp = np.stack([out.get(f"c_{e}", np.zeros_like(X_um)) for e in el], -1)
        out["mean_Z"] = comp @ np.array([_MEAN_Z[e] for e in el], float)
        return out

    def acquire(self, action_id: str, X_um: np.ndarray, Y_um: np.ndarray) -> dict[str, np.ndarray]:
        r = self.truth(X_um, Y_um)
        rng = self._rng
        if action_id in ("afm", "fire"):
            return {"AFM_height": r["height_nm"] + self.afm_noise_nm * rng.standard_normal(X_um.shape)}
        if action_id in ("eds_map", "point_eds"):
            # Maps are returned in survey units (counts per survey dwell), so a longer
            # dwell lowers the noise without changing the scale; the collected counts
            # go to "_eds_counts", which sets the planner's counting precision.
            dwell = 8.0 if action_id == "eds_map" else 400.0
            if self.eds_cal is None:
                counts = {e: rng.poisson(dwell * (self.eds_counts * r[f"c_{e}"] + 1.0)
                                         ).astype(float) for e in self.phantom.elements}
            else:
                counts = {e: rng.poisson(dwell * np.clip(g * r[f"c_{e}"] + b, 0, None)
                                         ).astype(float) for e, (g, b) in self.eds_cal.items()}
            out = {f"EDS_{e}": c / dwell for e, c in counts.items()}
            out["_eds_counts"] = sum(counts.values())
            return out
        if action_id == "zoom_bsd":
            ny, nx = X_um.shape
            dx = float(X_um[0, 1] - X_um[0, 0]) if nx > 1 else 0.1
            dy = float(Y_um[1, 0] - Y_um[0, 0]) if ny > 1 else 0.1
            win = Window(float(X_um[0, 0] - dx / 2), float(Y_um[0, 0] - dy / 2), nx * dx, ny * dy,
                         nx, ny)
            q = render_bsd_quadrants(r, win, rng, noise=0.001, z_leak_um=self.z_leak_um)
            return {f"BSD_Q{i}": q[i] for i in QUADRANT_DIRS}
        raise ValueError(f"{self.name} cannot perform {action_id}")


@dataclass
class LoopStep:
    step: int
    roi_id: str
    action_id: str
    minutes: float
    cum_minutes: float
    model_uncertainty: float
    height_rmse_nm: float
    zn_mae: float
    zn_peak_err: float
    truth_error: float
    truth_error_peak: float


@dataclass
class LoopResult:
    policy: str
    steps: list[LoopStep]
    stop_reason: str

    def to_dict(self) -> dict:
        return {"policy": self.policy, "stop_reason": self.stop_reason,
                "steps": [s.__dict__ for s in self.steps]}


# -----------------------------------------------------------------------------
# helpers
# -----------------------------------------------------------------------------

def _cand_from_roi(stack: AlignedStack, roi: dict):
    g = stack.grid
    b = roi["box_um"]
    x = int(round((b["x"] - g.x0) / g.dx))
    y = int(round((b["y"] - g.y0) / g.dy))
    s = int(round(b["width"] / g.dx))
    strength = {_NAME_TO_KEY[k]: v for k, v in roi["feature_strength"].items()}
    return roi["interest"], (y, x, s), strength


def _box_slices(stack: AlignedStack, box: dict) -> tuple[slice, slice]:
    g = stack.grid
    x0 = max(int(math.floor((box["x"] - g.x0) / g.dx)), 0)
    y0 = max(int(math.floor((box["y"] - g.y0) / g.dy)), 0)
    x1 = min(int(math.ceil((box["x"] + box["width"] - g.x0) / g.dx)), g.nx)
    y1 = min(int(math.ceil((box["y"] + box["height"] - g.y0) / g.dy)), g.ny)
    return slice(y0, max(y1, y0 + 1)), slice(x0, max(x1, x0 + 1))


def _coords(stack: AlignedStack, sl) -> tuple[np.ndarray, np.ndarray]:
    g = stack.grid
    xs = g.x0 + (np.arange(sl[1].start, sl[1].stop) + 0.5) * g.dx
    ys = g.y0 + (np.arange(sl[0].start, sl[0].stop) + 0.5) * g.dy
    return np.meshgrid(xs, ys)


def _prepare(stack: AlignedStack) -> None:
    """Make ``EDS_total`` the collected-counts layer at the EDS map resolution.

    The planner reads counting precision from ``EDS_total`` when it is fine enough,
    otherwise from the sum of the element maps. Starting from that sum keeps the
    first plan identical, and lets longer dwells raise the counts without
    rescaling the element maps that the feature maps are built from.
    """
    eds = [n for n in stack.layers if n.startswith("EDS_") and n != "EDS_total" and "@" not in n
           and stack.units.get(n) == "counts"]
    if not eds:
        return
    px = min(stack.layer_pixel_um.get(n, stack.grid.dx) for n in eds)
    stack.layers["EDS_total"] = sum(np.nan_to_num(stack.layers[n]) for n in eds)
    stack.layer_pixel_um["EDS_total"] = px
    stack.units["EDS_total"] = "counts"
    if "EDS_total" not in stack.confidence:
        stack.confidence["EDS_total"] = stack.confidence.get(eds[0], 1.0)


def _ingest(stack: AlignedStack, sl, data: dict[str, np.ndarray]) -> None:
    for name, vals in data.items():
        if name == "_eds_counts":
            if "EDS_total" in stack.layers:
                stack.layers["EDS_total"][sl] = vals
            continue
        if name == "AFM_height":
            vals = vals / _TO_NM.get(stack.units.get("AFM_height"), 1.0)
        if name not in stack.layers:
            continue  # this field has no such layer to update
        vals = np.asarray(vals, dtype=float)
        ok = np.isfinite(vals)  # NaN = not measured (e.g. outside a twin's scan field)
        if ok.all():
            stack.layers[name][sl] = vals
        else:
            stack.layers[name][sl] = np.where(ok, vals, stack.layers[name][sl])


class _Scorer:
    """Re-scores a fixed ROI set and the truth error on the current stack."""

    def __init__(self, stack: AlignedStack, rois: list[dict], inst: PhantomInstrument,
                 sample_has: set[str], sample_type: str):
        self.rois, self.has, self.type = rois, sample_has, sample_type
        fam = FAMILIES.get(sample_type, FAMILIES["brass"])
        self.tr, self.tr_of, self.cal = fam.tracer, fam.tracer_of, inst.eds_cal
        self.tr_of = tuple(e for e in self.tr_of if f"EDS_{e}" in stack.layers)
        self.cands = [_cand_from_roi(stack, r) for r in rois]
        self.sl = [_box_slices(stack, r["box_um"]) for r in rois]
        self.truth = []
        for sl in self.sl:
            X, Y = _coords(stack, sl)
            t = inst.truth(X, Y)
            self.truth.append((t["height_nm"], self._true_frac(t)))
        # feature peak: the 0.5 µm spot a point spectrum would target
        self.peak = []
        for r in rois:
            px, py = r["peak_um"]
            psl = _box_slices(stack, {"x": px - 0.25, "y": py - 0.25, "width": 0.5, "height": 0.5})
            X, Y = _coords(stack, psl)
            f = self._true_frac(inst.truth(X, Y))
            self.peak.append((psl, float(np.nanmean(f)) if f is not None and np.isfinite(f).any()
                              else float("nan")))
        self.ref = None

    def _true_frac(self, t: dict):
        """True tracer fraction (NaN where none of the reference elements is present)."""
        if f"c_{self.tr}" not in t or self.tr not in self.tr_of:
            return None
        den = sum(t[f"c_{e}"] for e in self.tr_of)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(den > 0, t[f"c_{self.tr}"] / np.where(den > 0, den, 1), np.nan)

    def _amounts(self, stack: AlignedStack, sl) -> dict[str, np.ndarray]:
        """EDS amounts per element: raw counts (brass) or calibrated fractions."""
        out = {}
        for e in self.tr_of:
            v = stack.layers[f"EDS_{e}"][sl]
            if self.cal is not None and e in self.cal:
                g, b = self.cal[e]
                v = np.clip((v - b) / g, 0, None)
            out[e] = v
        return out

    def score(self, stack: AlignedStack):
        bm = run_bsd_benchmark(stack)
        fm = compute_feature_maps(stack, bm)
        scored = [_score_roi(stack, fm, bm, c, self.has, self.type) for c in self.cands]
        w = np.array([r["interest"] for r in self.rois])
        u = np.array([s["uncertainty"]["total"] for s in scored])
        model_u = float((w * u).sum() / w.sum())
        afm = stack.layers.get("AFM_height")
        afm_nm = None if afm is None else afm * _TO_NM.get(stack.units.get("AFM_height"), 1.0)
        h_err, z_err = [], []
        for sl, (h_true, zn_true) in zip(self.sl, self.truth):
            est = bm.z_bsd_nm[sl] if bm.z_bsd_nm is not None else np.full(h_true.shape, np.nan)
            if afm_nm is not None:
                a = afm_nm[sl]
                est = np.where(np.isfinite(a), a, est)
            m = np.isfinite(est)
            if m.sum() > 3:
                d = (est[m] - est[m].mean()) - (h_true[m] - h_true[m].mean())
                h_err.append(float(np.sqrt(np.mean(d ** 2))))
            if zn_true is not None:
                a = self._amounts(stack, sl)
                den = sum(a.values())
                with np.errstate(invalid="ignore", divide="ignore"):
                    f = a[self.tr] / np.where(den > 0, den, np.nan)
                m = np.isfinite(f) & np.isfinite(zn_true)
                if m.any():
                    z_err.append(float(np.mean(np.abs(f[m] - zn_true[m]))))
        zp_err = []
        if self.tr in self.tr_of:
            for psl, zt in self.peak:
                a = self._amounts(stack, psl)
                tot = sum(float(np.nansum(v)) for v in a.values())
                if tot > 0 and np.isfinite(zt):
                    zp_err.append(abs(float(np.nansum(a[self.tr])) / tot - zt))
        h = float(np.mean(h_err)) if h_err else float("nan")
        z = float(np.mean(z_err)) if z_err else float("nan")
        zp = float(np.mean(zp_err)) if zp_err else float("nan")
        if self.ref is None:
            self.ref = (h, z, zp)
        def rel(v, r):
            return v / r if np.isfinite(v) and r > 0 else 1.0
        te = 0.5 * (rel(h, self.ref[0]) + rel(z, self.ref[1]))
        tp = 0.5 * (rel(h, self.ref[0]) + rel(zp, self.ref[2]))
        return scored, model_u, h, z, zp, te, tp


def run_loop(stack: AlignedStack, rois: list[dict], inst: PhantomInstrument, *, policy: str,
             budget_min: float = 120.0, sample_has: set[str] | None = None,
             sample_type: str = "unknown", seed: int = 0, max_steps: int = 40,
             cost_penalty_per_min: float | None = None,
             trace: list[dict] | None = None) -> LoopResult:
    """Run one acquisition policy on a copy of ``stack``.

    Policies: ``planner`` (top net utility, re-planned after every step; stops when no
    action is worth its instrument time), ``planner_budget`` (the time is booked: best
    expected gain per minute until the budget or the gains run out),
    ``afm_all`` / ``eds_map_all`` / ``point_eds_all`` (one fixed action per ROI in rank
    order) and ``random`` (random feasible action on a random ROI).

    If ``trace`` is a list, one record per step is appended to it: the action, the
    planner's expected information gain for it at decision time, and the realised drop
    in the overall truth error. :mod:`src.learn_values` fits action values from these.
    """
    from . import feature_planner as _fp
    saved = _fp.COST_PENALTY_PER_MIN
    if cost_penalty_per_min is not None:
        _fp.COST_PENALTY_PER_MIN = cost_penalty_per_min
    try:
        return _run_loop(stack, rois, inst, policy, budget_min, sample_has, sample_type, seed,
                         max_steps, trace)
    finally:
        _fp.COST_PENALTY_PER_MIN = saved


def _run_loop(stack, rois, inst, policy, budget_min, sample_has, sample_type, seed, max_steps,
              trace=None):
    st = copy.deepcopy(stack)
    _prepare(st)
    sc = _Scorer(st, rois, inst, sample_has or set(), sample_type)
    rng = np.random.default_rng(seed)
    scored, mu, h, z, zp, te, tp = sc.score(st)
    steps = [LoopStep(0, "-", "survey", 0.0, 0.0, round(mu, 4), round(h, 4), round(z, 4),
                      round(zp, 4), round(te, 4), round(tp, 4))]
    cum, reason, queue, done = 0.0, "budget used", list(range(len(rois))), set()
    for k in range(1, max_steps + 1):
        if policy == "planner":
            # cost-benefit greedy (Krause & Guestrin 2005; Leskovec et al. 2007): among the
            # actions worth their time (net utility > 0) take the best gain per minute, and
            # stop when none is. Ranking by net utility instead books the largest, slowest
            # action first, which fails once the gains are rescaled (learned values).
            # Never repeat an action on the same ROI: its data are already in the stack.
            cand = [(v["value_per_min"], j, v["action_id"]) for j, s_ in enumerate(scored)
                    if s_["recommended_next_step"]["action_id"] != "survey_sufficient"
                    for v in s_.get("action_values", [])
                    if v["net_utility"] > 0 and (j, v["action_id"]) not in done]
            if not cand:
                reason = "no action with positive net utility"
                break
            _, i, aid = max(cand)
            box = _action_box(ACQUISITIONS[aid], tuple(scored[i]["peak_um"]),
                              scored[i]["box_um"], st)
        elif policy == "planner_budget":
            # booked session: the time is already paid for, so keep taking the action with
            # the best expected gain per minute that still fits, until gains run out
            left = budget_min - cum
            cand = [(v["value_per_min"], j, v["action_id"]) for j, sc_ in enumerate(scored)
                    for v in sc_.get("action_values", [])
                    if v["information_gain"] >= MIN_GAIN and (j, v["action_id"]) not in done
                    and ACQUISITIONS[v["action_id"]].cost_min <= left]
            if not cand:
                reason = "no affordable action with a meaningful gain"
                break
            _, i, aid = max(cand)
            box = _action_box(ACQUISITIONS[aid], tuple(scored[i]["peak_um"]),
                              scored[i]["box_um"], st)
        elif policy.endswith("_all"):
            if not queue:
                reason = "every ROI measured"
                break
            aid = policy[: -len("_all")]
            i = queue.pop(0)
            box = _action_box(ACQUISITIONS[aid], tuple(scored[i]["peak_um"]),
                              scored[i]["box_um"], st)
        elif policy == "random":
            i = int(rng.integers(len(rois)))
            feas = [a for a in ("zoom_bsd", "point_eds", "eds_map", "afm")]
            aid = feas[int(rng.integers(len(feas)))]
            box = _action_box(ACQUISITIONS[aid], tuple(scored[i]["peak_um"]),
                              scored[i]["box_um"], st)
        else:
            raise ValueError(policy)
        cost = ACQUISITIONS[aid].cost_min
        if cum + cost > budget_min:
            reason = "budget used"
            break
        pred = next((v["information_gain"] for v in scored[i].get("action_values", [])
                     if v["action_id"] == aid), None)
        before = 0.5 * (te + tp)
        sl = _box_slices(st, box)
        X, Y = _coords(st, sl)
        _ingest(st, sl, inst.acquire(aid, X, Y))
        cum += cost
        done.add((i, aid))
        scored, mu, h, z, zp, te, tp = sc.score(st)
        if trace is not None:
            trace.append({"policy": policy, "step": k, "roi": i, "action_id": aid,
                          "minutes": cost, "predicted_gain": pred,
                          "realised_drop": before - 0.5 * (te + tp)})
        steps.append(LoopStep(k, rois[i].get("roi_id", f"roi{i}"), aid, cost, cum, round(mu, 4),
                              round(h, 4), round(z, 4), round(zp, 4), round(te, 4), round(tp, 4)))
    return LoopResult(policy, steps, reason)


def _area_under(steps: list[LoopStep], key: str, budget: float) -> float:
    """Mean of ``key`` over [0, budget] minutes (step function)."""
    t = [s.cum_minutes for s in steps] + [budget]
    v = [getattr(s, key) for s in steps]
    return float(sum(v[i] * (min(t[i + 1], budget) - t[i]) for i in range(len(v))
                     if t[i] < budget) / budget)


def compare_policies(stack: AlignedStack, rois: list[dict], inst_factory, *, budget_min: float,
                     sample_has: set[str], sample_type: str, random_seeds: int = 5,
                     penalties: tuple[float, ...] = ()) -> dict:
    out = {}
    for pol in ("planner", "planner_budget"):
        out[pol] = run_loop(stack, rois, inst_factory(), policy=pol, budget_min=budget_min,
                            sample_has=sample_has, sample_type=sample_type)
    for pen in penalties:
        out[f"planner@{pen:g}"] = run_loop(stack, rois, inst_factory(), policy="planner",
                                           budget_min=budget_min, sample_has=sample_has,
                                           sample_type=sample_type, cost_penalty_per_min=pen)
    for pol in ("afm_all", "eds_map_all", "point_eds_all"):
        out[pol] = run_loop(stack, rois, inst_factory(), policy=pol, budget_min=budget_min,
                            sample_has=sample_has, sample_type=sample_type)
    out["random"] = [run_loop(stack, rois, inst_factory(), policy="random", budget_min=budget_min,
                              sample_has=sample_has, sample_type=sample_type, seed=s)
                     for s in range(random_seeds)]
    return out


def summarize(res: dict, budget: float) -> dict:
    rows = {}
    for pol, r in res.items():
        runs = r if isinstance(r, list) else [r]
        rows[pol] = {
            "mean_truth_error_over_budget": round(float(np.mean(
                [_area_under(x.steps, "truth_error", budget) for x in runs])), 4),
            "mean_truth_error_peak_over_budget": round(float(np.mean(
                [_area_under(x.steps, "truth_error_peak", budget) for x in runs])), 4),
            "final_truth_error_peak": round(float(np.mean([x.steps[-1].truth_error_peak
                                                           for x in runs])), 4),
            "final_zn_peak_err": round(float(np.mean([x.steps[-1].zn_peak_err for x in runs])), 4),
            "mean_truth_error_overall": round(float(np.mean(
                [0.5 * (_area_under(x.steps, "truth_error", budget)
                        + _area_under(x.steps, "truth_error_peak", budget)) for x in runs])), 4),
            "mean_model_uncertainty_over_budget": round(float(np.mean(
                [_area_under(x.steps, "model_uncertainty", budget) for x in runs])), 4),
            "final_truth_error": round(float(np.mean([x.steps[-1].truth_error for x in runs])), 4),
            "final_height_rmse_nm": round(float(np.mean([x.steps[-1].height_rmse_nm
                                                         for x in runs])), 4),
            "final_zn_mae": round(float(np.mean([x.steps[-1].zn_mae for x in runs])), 4),
            "minutes_used": round(float(np.mean([x.steps[-1].cum_minutes for x in runs])), 1),
            "actions": len(runs[0].steps) - 1 if len(runs) == 1 else None,
        }
    return rows


def plot(res: dict, budget: float, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .viz import CAT, TEXT as INK
    MUTED = "#5f6b7a"
    order = [("planner_budget", "Planner, booked 90 min (re-plans each step)", CAT[0]),
             ("planner", "Planner, stops when not worth the time", CAT[4]),
             ("point_eds_all", "Point EDS on every ROI", CAT[1]),
             ("eds_map_all", "EDS map on every ROI", CAT[2]),
             ("afm_all", "AFM on every ROI", CAT[3])]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.0), dpi=150)
    def val(s, key):
        if key == "overall":
            return 0.5 * (s.truth_error + s.truth_error_peak)
        return getattr(s, key)
    for ax, key, title in ((axes[0], "overall",
                            "Error vs hidden ground truth: ROI maps + feature peaks (start = 1)"),
                           (axes[1], "model_uncertainty", "Planner's own ROI uncertainty")):
        for r in res["random"]:
            t = [s.cum_minutes for s in r.steps] + [budget]
            v = [val(s, key) for s in r.steps]
            ax.step(t, v + [v[-1]], where="post", color="#b5bcc8", lw=1, alpha=0.8)
        for pol, label, c in order:
            r = res[pol]
            t = [s.cum_minutes for s in r.steps] + [budget]
            v = [val(s, key) for s in r.steps]
            # the stop-early planner often tracks point EDS: dash it and draw it on top
            dashed = pol == "planner"
            ax.step(t, v + [v[-1]], where="post", color=c, lw=2, label=label,
                    ls=(0, (4, 2)) if dashed else "-", zorder=4 if dashed else 3)
        ax.set_xlim(0, budget)
        ax.set_xlabel("instrument time (min)", color=INK)
        ax.set_title(title, color=INK, fontsize=11, loc="left")
        ax.grid(alpha=0.25)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].plot([], [], color="#b5bcc8", lw=1, label="Random actions (5 runs)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=9,
               labelcolor=MUTED)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(path)
    plt.close(fig)


def calibrate_eds(stack: AlignedStack, phantom) -> dict[str, tuple[float, float]]:
    """Fit survey EDS counts = gain * true fraction + offset for each counts layer.

    The survey maps of the polymer and the wire come from a spectrum image or from
    maps with their own dwell, so their count scale is not the brass one. Fitting it
    on the survey field (true fractions from the phantom at the pixel centres) gives
    the instrument the same scale, so new data blend into the stack.
    """
    g = stack.grid
    X, Y = np.meshgrid(g.x0 + (np.arange(g.nx) + 0.5) * g.dx, g.y0 + (np.arange(g.ny) + 0.5) * g.dy)
    truth = phantom.props(X, Y)
    out, blind = {}, []
    for e in phantom.elements:
        name = f"EDS_{e}"
        if name not in stack.layers or stack.units.get(name) != "counts" or f"c_{e}" not in truth:
            continue
        v, c = np.asarray(stack.layers[name], float), np.asarray(truth[f"c_{e}"], float)
        m = np.isfinite(v) & np.isfinite(c)
        if m.sum() < 10 or not np.any(v[m] > 0) or not np.any(c[m] > 0):
            blind.append(e)  # the survey does not see this element at all
            continue
        if np.ptp(c[m]) > 1e-6:
            gain, off = np.polyfit(c[m], v[m], 1)
        else:  # constant fraction: only the ratio is known
            gain, off = float(v[m] @ c[m] / (c[m] @ c[m])), 0.0
        if gain > 0:
            out[e] = (float(gain), float(max(off, 0.0)))
        else:
            blind.append(e)
    # An element below the survey's detection limit (O in the polymer blend) keeps the
    # detector's sensitivity: the median gain of the elements the survey does see.
    if out:
        g = float(np.median([v[0] for v in out.values()]))
        for e in blind:
            out[e] = (g, 0.0)
    return out


@dataclass
class LoopSetup:
    """One phantom of one family, planned and ready for the loop."""

    family: Family
    stack: AlignedStack
    rois: list[dict]
    has: set[str]
    seed: int
    eds_cal: dict[str, tuple[float, float]] | None

    def instrument(self) -> PhantomInstrument:
        return PhantomInstrument(self.family.phantom(self.seed), self.seed, eds_cal=self.eds_cal,
                                 z_leak_um=self.family.z_leak_um)


def setup_family(data: Path, family: str, seed: int | None, n_rois: int = 8) -> LoopSetup:
    """Phantom ``seed`` of ``family``: writes it under ``data`` (or ``data/seed<N>``) if
    missing, runs the pipeline and plans ``n_rois`` ROIs on the family's field."""
    from .data_loader import load_sample
    from .pipeline import run_sample
    from .synthetic import write_synthetic_dataset
    fam = FAMILIES[family]
    root = data
    if not (root / fam.folder).is_dir():
        write_synthetic_dataset(root, (fam.key,), 0, inject_errors=True)
    gt = json.loads((root / "ground_truth.json").read_text())
    if seed is not None and seed != int(gt.get("seed", 0)):
        root = root / f"seed{seed}"
        if not (root / fam.folder).is_dir():
            write_synthetic_dataset(root, (fam.key,), seed, inject_errors=True)
        gt = json.loads((root / "ground_truth.json").read_text())
    ps = int(gt.get("seed", 0))
    res = run_sample(load_sample(root / fam.folder))
    stack = res.stacks[fam.field]
    has = {m.value for st in res.stacks.values() for m in st.modality.values()}
    rois = plan_field(stack, res.benchmarks.get(fam.field), max_rois=n_rois, sample_has=has,
                      sample_type=fam.key)["rois"]
    for i, r in enumerate(rois, 1):
        r["roi_id"] = f"{fam.key}-{i:02d}"
    cal = calibrate_eds(stack, fam.phantom(ps)) if fam.calibrate else None
    return LoopSetup(fam, stack, rois, has, ps, cal)


def setup_seed(data: Path, seed: int | None, n_rois: int = 8):
    """Brass phantom ``seed``: (stack, ROIs, modalities present, phantom seed).

    Kept for the brass-only callers; :func:`setup_family` handles every family.
    """
    su = setup_family(data, "brass", seed, n_rois)
    return su.stack, su.rois, su.has, su.seed


def run_seed(data: Path, seed: int | None, *, budget: float, n_rois: int, out: Path,
             penalties: tuple[float, ...] = (), verbose: bool = True,
             family: str = "brass") -> dict:
    """Closed-loop comparison on one phantom; writes JSON + PNG, returns the summary."""
    su = setup_family(data, family, seed, n_rois)
    stack, rois, has, ps, fid = su.stack, su.rois, su.has, su.seed, su.family.field
    cmp_ = compare_policies(stack, rois, su.instrument, budget_min=budget, sample_has=has,
                            sample_type=family, penalties=penalties)
    summ = summarize(cmp_, budget)
    out.mkdir(parents=True, exist_ok=True)
    payload = {"sample": f"{family} (synthetic phantom)", "phantom_seed": ps, "field": fid,
               "budget_min": budget, "n_rois": len(rois),
               "composition_tracer": f"{su.family.tracer} / ({' + '.join(su.family.tracer_of)})",
               "eds_calibration": su.eds_cal,
               "instrument": "PhantomInstrument (hidden ground truth)",
               "cost_penalty_per_min": COST_PENALTY_PER_MIN, "summary": summ,
               "runs": {k: ([x.to_dict() for x in v] if isinstance(v, list) else v.to_dict())
                        for k, v in cmp_.items()}}
    tag = "" if ps == 0 else f"_seed{ps}"
    (out / f"closed_loop_{family}{tag}.json").write_text(json.dumps(payload, indent=1))
    plot(cmp_, budget, out / f"closed_loop_{family}{tag}.png")
    if verbose:
        w = max(len(k) for k in summ)
        print(f"{family} phantom seed {ps}; overall = mean of the time-averaged map and peak"
              " errors")
        print(f"{'policy':{w}s}  overall  map avg/end      peak avg/end     height nm  comp  "
              " comp pk  min")
        for k, v in summ.items():
            print(f"{k:{w}s}  {v['mean_truth_error_overall']:7.3f}"
                  f"  {v['mean_truth_error_over_budget']:7.3f} {v['final_truth_error']:7.3f}"
                  f"  {v['mean_truth_error_peak_over_budget']:7.3f} {v['final_truth_error_peak']:7.3f}"
                  f"  {v['final_height_rmse_nm']:9.3f}  {v['final_zn_mae']:6.4f}"
                  f"  {v['final_zn_peak_err']:7.4f}  {v['minutes_used']:5.1f}")
        for pol in ("planner", "planner_budget"):
            print(f"{pol} steps:", [(s.roi_id, s.action_id) for s in cmp_[pol].steps[1:]],
                  "| stop:", cmp_[pol].stop_reason)
    return summ


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="data/synthetic")
    ap.add_argument("--budget", type=float, default=90.0, help="instrument minutes")
    ap.add_argument("--rois", type=int, default=8)
    ap.add_argument("--out", default="reports")
    ap.add_argument("--seeds", type=int, nargs="+", default=[0],
                    help="phantom seeds; seeds other than the dataset's are written to "
                         "<data>/seed<N> as held-out phantoms")
    ap.add_argument("--penalties", type=float, nargs="*", default=[],
                    help="extra planner runs with these cost penalties per minute")
    ap.add_argument("--family", default="brass", choices=[*FAMILIES, "all"],
                    help="phantom family (default brass)")
    a = ap.parse_args()
    for fam in (FAMILIES if a.family == "all" else [a.family]):
        _main_family(a, fam)


def _main_family(a, family: str) -> None:
    out = Path(a.out)
    per = {s: run_seed(Path(a.data), s, budget=a.budget, n_rois=a.rois, out=out,
                       penalties=tuple(a.penalties), verbose=len(a.seeds) == 1, family=family)
           for s in a.seeds}
    if len(per) < 2:
        return
    pols = list(next(iter(per.values())))
    table = {p: [per[s][p]["mean_truth_error_overall"] for s in per] for p in pols}
    mins = {p: float(np.mean([per[s][p]["minutes_used"] for s in per])) for p in pols}
    agg = {"seeds": list(per), "budget_min": a.budget,
           "metric": "mean of the time-averaged ROI-map and feature-peak errors (start = 1)",
           "per_seed": table, "mean": {p: round(float(np.mean(v)), 4) for p, v in table.items()},
           "mean_minutes_used": {p: round(v, 1) for p, v in mins.items()},
           "planner_budget_beats_point_eds_all": [
               bool(b < p) for b, p in zip(table["planner_budget"], table["point_eds_all"])]}
    agg["family"] = family
    (out / f"closed_loop_{family}_seeds.json").write_text(json.dumps(agg, indent=1))
    print(f"{family}: overall error by phantom seed ({a.budget:g} min booked; lower is better)")
    print(f"{'policy':16s}" + "".join(f"  s{s:<4d}" for s in per) + "   mean   min used")
    for p in pols:
        print(f"{p:16s}" + "".join(f"  {v:.3f}" for v in table[p])
              + f"  {np.mean(table[p]):.3f}  {mins[p]:6.1f}")


if __name__ == "__main__":
    main()

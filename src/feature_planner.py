"""Evidence-based ROI detection, uncertainty and next-measurement policy.

For every aligned field the planner

1. builds normalised **feature maps** (0..1) from the channels present:
   phase boundaries (composition gradients), EDS gradients, inclusions/particles
   and voids/pits (multi-scale blobs), topographic features, mechanical contrast,
   and the BSD-vs-AFM discrepancy from :mod:`src.bsd_geometry`;
2. scans multi-scale windows and keeps non-overlapping ROIs with the highest
   *interest* (noisy-OR of feature strengths);
3. estimates per-ROI **epistemic uncertainty** from cross-modal disagreement,
   registration residual, EDS signal-to-noise, BSD-vs-AFM disagreement and
   missing modalities (topography / mechanics not yet measured there);
4. scores candidate measurements by **expected information gain / acquisition
   cost** and recommends the best one with an exact box in µm, or states that
   survey data is sufficient.

All scores are deterministic and documented here, so a recommendation can be
traced back to the numbers that produced it.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace as dc_replace

import numpy as np
from scipy import ndimage

from .bsd_geometry import BSDBenchmark, decompose
from .data_loader import Modality
from .registration import AlignedStack

__all__ = ["Acquisition", "ACQUISITIONS", "FeatureMaps", "compute_feature_maps", "plan_field",
           "plan_sample"]


# =============================================================================
# Measurement catalogue (cost in minutes of instrument time, typical values)
# =============================================================================

@dataclass(frozen=True)
class Acquisition:
    action_id: str
    modality: str
    cost_min: float
    tier: str  # "survey" | "targeted" | "slow"
    resolves: dict  # uncertainty component -> fraction removed
    min_box_um: float = 0.0
    max_box_um: float = 1e9
    box_scale: float = 1.0
    why: str = ""


ACQUISITIONS: dict[str, Acquisition] = {
    "zoom_bsd": Acquisition(
        "zoom_bsd", "Zoomed 4-quadrant BSD (higher magnification, longer dwell)", 1.0, "survey",
        {"registration": 0.5, "cross_modal_disagreement": 0.3, "topography_unknown": 0.35,
         "bsd_afm_discrepancy": 0.15}, 2.0, 60.0, 1.0,
        "seconds of beam time; separates Z from slope contrast at higher resolution"),
    "point_eds": Acquisition(
        "point_eds", "Point EDS spectrum", 2.0, "targeted",
        {"eds_peak": 0.9, "eds_snr": 0.1, "cross_modal_disagreement": 0.5}, 0.5, 0.5, 0.0,
        "full spectrum with good counting statistics identifies the phase/inclusion chemistry"),
    "eds_map": Acquisition(
        "eds_map", "High-dwell EDS map", 15.0, "slow",
        {"eds_snr": 0.75, "eds_peak": 0.6, "cross_modal_disagreement": 0.7, "registration": 0.2},
        2.0, 30.0, 1.0,
        "spatially resolved chemistry across a boundary or gradient"),
    "afm": Acquisition(
        "afm", "20 µm high-res AFM topography/phase", 20.0, "slow",
        {"topography_unknown": 0.9, "bsd_afm_discrepancy": 0.9, "cross_modal_disagreement": 0.4,
         "mechanical_unknown": 0.3, "registration": 0.3}, 5.0, 20.0, 1.5,
        "true height where BSD-derived height is biased or unavailable"),
    "fire": Acquisition(
        "fire", "AFM FIRE nanomechanical map (modulus/adhesion)", 25.0, "slow",
        {"mechanical_unknown": 0.9, "topography_unknown": 0.6, "cross_modal_disagreement": 0.5},
        2.0, 20.0, 1.5, "nanomechanical contrast identifies phases that are chemically similar"),
}

UNCERTAINTY_WEIGHTS = {"cross_modal_disagreement": 1.0, "registration": 0.8, "eds_snr": 0.8,
                       "eds_peak": 0.8,
                       "bsd_afm_discrepancy": 1.0, "topography_unknown": 0.6,
                       "mechanical_unknown": 0.5}
FEATURE_NAMES = {"phase_boundary": "phase boundary", "eds_gradient": "EDS gradient",
                 "inclusion": "inclusion / particle", "void": "void / pit",
                 "topography": "topographic feature", "mechanical": "mechanical contrast",
                 "bsd_afm_discrepancy": "BSD-vs-AFM discrepancy"}
SURVEY_SUFFICIENT_BELOW = 0.2  # total uncertainty
#: Net utility = information gain - COST_PENALTY_PER_MIN * minutes. With 0.012/min a
#: 20-min AFM scan must remove ~0.23 more (weighted) uncertainty than a free BSD zoom.
COST_PENALTY_PER_MIN = 0.012
#: Per-action multipliers on the expected information gain, learned from closed-loop
#: runs by :mod:`src.learn_values` (empty = hand-set priors only). Set it with
#: ``learn_values.load_action_scales(path)``.
LEARNED_ACTION_SCALE: dict[str, float] = {}
#: Material priors: the fraction of its nominal information gain that each action can
#: deliver on a given system (1 if not listed), with the reason quoted in justifications.
SYSTEM_PRIORS = {
    # No point-EDS discount: a point spectrum collects ~400x the survey counts, so its
    # detection limit is ~20x lower (Currie 1968) and it can see minor O from oxidation
    # that the survey map misses. Whether EDS separates the phases is left to the data
    # (see _eds_relevance). Dropping the 0.3 discount closed the planner's gap to point
    # EDS on every ROI on held-out polymer phantoms (0.886 -> 0.727 vs 0.796; better on 8 of 8 seeds).
    "ps_ldpe": ({"eds_map": 0.3, "zoom_bsd": 0.6},
                "PS and LDPE are both hydrocarbons: an EDS map sees almost only C, BSD Z-contrast "
                "is weak and the beam damages the blend, so nanomechanics (FIRE/AFM) carries the "
                "phase contrast; only a long point spectrum reaches minor O"),
    "brass": ({"zoom_bsd": 0.8},
              "Cu (Z=29) and Zn (Z=30) differ by one in Z, so BSD composition contrast is weak "
              "and can be confused with channelling"),
}


# =============================================================================
# Feature maps
# =============================================================================

def _fill(a: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=float)
    m = ~np.isfinite(a)
    if not m.any():
        return a
    if m.all():
        return np.zeros_like(a)
    idx = ndimage.distance_transform_edt(m, return_distances=False, return_indices=True)
    return a[tuple(idx)]


def _unit(a: np.ndarray, valid: np.ndarray | None = None) -> np.ndarray:
    """Scale to 0..1 by the 99th percentile (robust)."""
    v = a[np.isfinite(a) & (valid if valid is not None else True)]
    if v.size == 0:
        return np.zeros_like(a)
    hi = np.percentile(v, 99)
    lo = np.percentile(v, 1)
    return np.clip((a - lo) / (hi - lo + 1e-12), 0, 1)


def _zs(a):
    a = _fill(a)
    return (a - a.mean()) / (a.std() + 1e-12)


@dataclass
class FeatureMaps:
    maps: dict[str, np.ndarray]            # feature name -> 0..1
    evidence: dict[str, np.ndarray]        # channel group -> 0..1 strength
    composition: np.ndarray | None
    composition_source: str | None
    eds_counts: np.ndarray | None
    disagreement: np.ndarray | None
    valid: np.ndarray
    notes: list[str] = field(default_factory=list)


def _composition(stack: AlignedStack) -> tuple[np.ndarray | None, str | None]:
    q = [f"BSD_Q{i}" for i in range(1, 5)]
    if stack.has(*q):
        return decompose(*(stack.layers[n] for n in q)).composition, "BSD ΣQ"
    if "BSD_composition" in stack.layers:
        return stack.layers["BSD_composition"], "BSD_composition"
    pc = _eds_pc1(stack)
    if pc is not None:
        return pc, "EDS PC1"
    return None, None


def _eds_maps(stack: AlignedStack) -> list[str]:
    """EDS element maps usable at this field's scale (coarse context maps excluded).

    A map counts if it resolves the field with at least ~30 native pixels across.
    """
    lim = max(4 * stack.grid.dx, stack.grid.dx * stack.grid.nx / 30)
    return [n for n in stack.by_modality(Modality.EDS)
            if "@" not in n and n not in ("EDS_total", "EDS_map") and stack.coverage(n) > 0.5
            and stack.layer_pixel_um.get(n, 0.0) <= lim]


def _eds_pc1(stack: AlignedStack) -> np.ndarray | None:
    names = _eds_maps(stack)
    if len(names) < 2:
        return stack.layers[names[0]] if names else None
    X = np.stack([_zs(ndimage.gaussian_filter(_fill(stack.layers[n]), 1.0)) for n in names], -1)
    shp = X.shape[:2]
    X = X.reshape(-1, len(names))
    _, _, vt = np.linalg.svd(X - X.mean(0), full_matrices=False)
    return (X @ vt[0]).reshape(shp)


def _otsu_labels(a: np.ndarray, valid: np.ndarray) -> np.ndarray:
    from skimage.filters import threshold_otsu
    v = a[valid]
    if v.size < 16 or np.ptp(v) == 0:
        return np.zeros(a.shape, bool)
    return a > threshold_otsu(v)


def compute_feature_maps(stack: AlignedStack, bm: BSDBenchmark | None = None) -> FeatureMaps:
    L = stack.layers
    px = stack.grid.dx
    valid = np.zeros(stack.grid.shape, bool)
    for n in L:
        if "@" not in n:
            valid |= np.isfinite(L[n])
    sig = 1.0
    maps, evidence, notes = {}, {}, []

    comp, comp_src = _composition(stack)
    if comp is not None:
        c = ndimage.gaussian_filter(_fill(comp), 1.5)
        maps["phase_boundary"] = _unit(ndimage.gaussian_gradient_magnitude(_zs(c), sig), valid)
    eds = _eds_maps(stack)
    if eds:
        g = sum(ndimage.gaussian_gradient_magnitude(_zs(ndimage.gaussian_filter(_fill(L[n]), 1.0)),
                                                    sig) for n in eds)
        maps["eds_gradient"] = _unit(g, valid)
        evidence["EDS"] = maps["eds_gradient"]
    eds_counts = None
    if "EDS_total" in L and stack.layer_pixel_um.get("EDS_total", 0.0) <= 4 * stack.grid.dx:
        eds_counts = L["EDS_total"]
    elif eds and all(stack.units.get(n) == "counts" for n in eds):
        eds_counts = sum(np.nan_to_num(L[n]) for n in eds)
    # blobs: inclusions (bright/dark in composition) and voids (dark in SE + low height)
    base = comp if comp is not None else L.get("SE")
    if base is not None:
        b = _zs(base)
        blob = np.zeros_like(b)
        for s_um in (0.5, 1.0, 2.0, 4.0):
            s = s_um / px
            if 1.0 <= s <= min(b.shape) / 8:
                blob = np.maximum(blob, np.abs(s ** 2 * ndimage.gaussian_laplace(b, s)))
        maps["inclusion"] = _unit(blob, valid)
    if "SE" in L:
        se = _zs(L["SE"])
        # local dark blobs (positive scale-normalised LoG), not large dark areas
        dark = np.zeros_like(se)
        for s_um in (0.5, 1.0, 2.0, 4.0):
            s = s_um / px
            if 1.0 <= s <= min(se.shape) / 8:
                dark = np.maximum(dark, np.clip(s ** 2 * ndimage.gaussian_laplace(se, s), 0, None))
        h_name = next((n for n in ("AFM_height", "contact_height") if n in L), None)
        if h_name is not None:  # a void is also a local depression in height
            h = _zs(L[h_name])
            pit = np.clip(ndimage.gaussian_laplace(h, 2.0), 0, None)
            dark = np.sqrt(dark * _unit(pit, valid) + 1e-12)
        maps["void"] = _unit(dark, valid)
        evidence["SE"] = _unit(ndimage.gaussian_gradient_magnitude(se, sig), valid)
    h_name = next((n for n in ("AFM_height", "contact_height", "FIRE_height") if n in L), None)
    if h_name is not None:
        h = _fill(L[h_name])
        maps["topography"] = _unit(ndimage.gaussian_gradient_magnitude(_zs(h), sig), valid)
        evidence["AFM"] = maps["topography"]
        if "AFM_phase" in L:
            evidence["AFM"] = np.maximum(evidence["AFM"], _unit(
                ndimage.gaussian_gradient_magnitude(_zs(L["AFM_phase"]), sig), valid))
    mech = [n for n in L if n.startswith(("FIRE_", "contact_")) and "@" not in n
            and not n.endswith("height")]
    if mech:
        m = sum(ndimage.gaussian_gradient_magnitude(_zs(L[n]), sig) for n in mech)
        maps["mechanical"] = _unit(m, valid)
        evidence["FIRE/contact"] = maps["mechanical"]
    q = [f"BSD_Q{i}" for i in range(1, 5)]
    if stack.has(*q):
        dec = decompose(*(L[n] for n in q))
        evidence["BSD-composition"] = maps.get("phase_boundary", np.zeros_like(valid, float))
        evidence["BSD-topography"] = _unit(np.hypot(_fill(dec.a_x), _fill(dec.a_y)), valid)
    elif "BSD_composition" in L:
        evidence["BSD-composition"] = maps.get("phase_boundary", np.zeros_like(valid, float))
    if bm is not None and bm.residual:
        raw = bm.residual["residual_nm"]
        r = np.abs(_fill(raw))
        tau = bm.residual["threshold_nm"]
        d = np.clip(ndimage.gaussian_filter(r, 1.5) / (3 * tau), 0, 1)
        maps["bsd_afm_discrepancy"] = np.where(np.isfinite(raw), d, 0.0)  # only where AFM exists

    # cross-modal disagreement: composition-derived vs topography/mechanics-derived phase labels
    # Pairs of channels that should segment the *same* phases: BSD vs EDS composition,
    # and composition vs a mechanical/phase channel. (AFM height is not a phase
    # indicator: polishing relief may legitimately vary within one phase.)
    disagreement = None
    pairs = []
    pc1 = _eds_pc1(stack)
    if comp is not None and comp_src != "EDS PC1" and pc1 is not None:
        pairs.append((comp, pc1, f"{comp_src} vs EDS PC1"))
    other = next((n for n in ("FIRE_modulus", "AFM_phase", "contact_friction") if n in L), None)
    if comp is not None and other is not None:
        pairs.append((comp, L[other], f"{comp_src} vs {other}"))
    for a_map, b_map, label in pairs:
        both = valid & np.isfinite(a_map) & np.isfinite(b_map)
        if both.mean() < 0.2:
            continue
        a = _otsu_labels(ndimage.gaussian_filter(_fill(a_map), 1.5), both)
        bb = _otsu_labels(ndimage.gaussian_filter(_fill(b_map), 1.5), both)
        if np.mean(a[both] == bb[both]) < 0.5:
            bb = ~bb
        d = ndimage.uniform_filter((a != bb).astype(float), 5)
        d[~both] = np.nan
        disagreement = d if disagreement is None else np.fmax(disagreement, d)
        notes.append(f"cross-modal disagreement: {label} phase labels "
                     f"({np.nanmean(d):.0%} of field disagrees)")
    return FeatureMaps(maps, evidence, comp, comp_src, eds_counts, disagreement, valid, notes)


# =============================================================================
# ROI search and scoring
# =============================================================================

def _windows(shape: tuple[int, int], sizes_px: list[int]):
    ny, nx = shape
    for s in sizes_px:
        step = max(s // 2, 1)
        for y in range(0, max(ny - s, 0) + 1, step):
            for x in range(0, max(nx - s, 0) + 1, step):
                yield y, x, s


def _iou(a, b) -> float:
    ay, ax, asz = a
    by, bx, bsz = b
    iy = max(0, min(ay + asz, by + bsz) - max(ay, by))
    ix = max(0, min(ax + asz, bx + bsz) - max(ax, bx))
    inter = iy * ix
    return inter / (asz * asz + bsz * bsz - inter)


def _noisy_or(vals) -> float:
    p = 1.0
    for v in vals:
        p *= 1 - float(np.clip(v, 0, 1))
    return 1 - p


def catalogue(costs: dict[str, float] | None = None) -> dict[str, Acquisition]:
    """ACQUISITIONS with measured minutes (e.g. from instrument metadata) swapped in."""
    if not costs:
        return ACQUISITIONS
    return {k: (dc_replace(a, cost_min=float(costs[k])) if costs.get(k) else a)
            for k, a in ACQUISITIONS.items()}


def plan_field(stack: AlignedStack, bm: BSDBenchmark | None = None, *, max_rois: int = 6,
               sample_has: set[str] | None = None, sample_type: str = "unknown",
               costs: dict[str, float] | None = None) -> dict:
    """Detect, score and plan ROIs for one aligned field. Returns a JSON-able dict.

    ``costs`` maps action ids to measured minutes; actions it omits keep the catalogue's.
    """
    fm = compute_feature_maps(stack, bm)
    g = stack.grid
    ny, nx = g.shape
    if not fm.maps:
        return {"field_id": stack.field_id, "rois": [], "notes": ["no usable feature maps"]}
    side = min(ny, nx)
    sizes = sorted({max(int(side / d), 8) for d in (8, 5, 3)})
    # integral images for fast window means
    integ = {k: _integral(np.nan_to_num(v)) for k, v in fm.maps.items()}
    vint = _integral(fm.valid.astype(float))
    cands = []
    for y, x, s in _windows((ny, nx), sizes):
        cover = _wmean(vint, y, x, s)
        if cover < 0.9:
            continue
        # mean of the strongest quarter inside the window (robust to small features)
        feats = {k: _wmean(integ[k], y, x, s) for k in fm.maps}
        peak = {k: float(np.percentile(fm.maps[k][y:y + s, x:x + s], 90)) for k in fm.maps}
        strength = {k: 0.5 * feats[k] + 0.5 * peak[k] for k in fm.maps}
        interest = _noisy_or(0.6 * v for v in strength.values())
        cands.append((interest, (y, x, s), strength))
    cands.sort(key=lambda c: -c[0])
    chosen = []
    for c in cands:
        if all(_iou(c[1], d[1]) < 0.15 and _cdist(c[1], d[1]) > 1.5 * max(c[1][2], d[1][2])
               for d in chosen):
            chosen.append(c)
        if len(chosen) >= max_rois * 2:
            break
    rois = [_score_roi(stack, fm, bm, c, sample_has or set(), sample_type, costs=costs)
            for c in chosen]
    rois.sort(key=lambda r: (-r["priority"], -r["interest"]))
    rois = rois[:max_rois]
    return {"field_id": stack.field_id, "grid": g.to_dict(), "composition_source":
            fm.composition_source, "feature_maps": sorted(fm.maps), "notes": fm.notes,
            "rois": rois, "_feature_maps": fm}


def _cdist(a, b) -> float:
    return math.hypot(a[0] + a[2] / 2 - b[0] - b[2] / 2, a[1] + a[2] / 2 - b[1] - b[2] / 2)


def _integral(a: np.ndarray) -> np.ndarray:
    return np.pad(a, ((1, 0), (1, 0))).cumsum(0).cumsum(1)


def _wmean(I: np.ndarray, y: int, x: int, s: int) -> float:
    tot = I[y + s, x + s] - I[y, x + s] - I[y + s, x] + I[y, x]
    return float(tot / (s * s))


def _box_um(stack: AlignedStack, y, x, s) -> dict:
    g = stack.grid
    return {"x": g.x0 + x * g.dx, "y": g.y0 + y * g.dy, "width": s * g.dx, "height": s * g.dy}


def _z_bias_risk(bm: BSDBenchmark | None, sl, strength: dict) -> tuple[float, str]:
    """How likely BSD-derived height is corrupted by composition in this window.

    Measured from the BSD-vs-AFM class map where AFM exists, otherwise proxied by
    composition-edge strength (Z leaks into the quadrant asymmetry at Z steps).
    """
    if bm is not None and bm.residual and np.isfinite(bm.residual["residual_nm"][sl]).mean() > 0.5:
        cls = bm.residual["class_map"][sl]
        return float(np.mean((cls == 1) | (cls == 2))), "BSD-vs-AFM class map"
    if "phase_boundary" in strength:
        return float(np.clip(0.8 * strength["phase_boundary"], 0, 1)), "composition-edge proxy"
    return 0.0, "none"


def _bsd_height_rel_error(bm: BSDBenchmark | None, sl) -> float | None:
    """Cross-validated BSD height error relative to AFM relief, if BSD height covers ``sl``."""
    if bm is None or bm.z_bsd_nm is None:
        return None
    cv = bm.metrics.get("cross_validated") or {}
    rel = cv.get("rmse_rel")
    if rel is None or not np.isfinite(rel) or np.isfinite(bm.z_bsd_nm[sl]).mean() < 0.5:
        return None
    return float(np.clip(rel, 0.05, 1.0))


def _score_roi(stack: AlignedStack, fm: FeatureMaps, bm: BSDBenchmark | None, cand,
               sample_has: set[str], sample_type: str,
               costs: dict[str, float] | None = None) -> dict:
    interest, (y, x, s), strength = cand
    g = stack.grid
    sl = (slice(y, y + s), slice(x, x + s))
    box = _box_um(stack, y, x, s)
    # feature peak location
    combo = sum(fm.maps[k][sl] * strength[k] for k in fm.maps)
    iy, ix = np.unravel_index(int(np.argmax(combo)), combo.shape)
    peak_um = (g.x0 + (x + ix + 0.5) * g.dx, g.y0 + (y + iy + 0.5) * g.dy)
    roi_type = max(strength, key=strength.get)

    # ---- channel evidence ----------------------------------------------------
    ev = {k: float(np.nanmean(v[sl])) for k, v in fm.evidence.items()}
    tot = sum(ev.values()) or 1.0
    channel_evidence = {k: {"strength": round(v, 4), "share": round(v / tot, 4)}
                        for k, v in sorted(ev.items(), key=lambda kv: -kv[1])}

    # ---- uncertainty ---------------------------------------------------------
    comps, unotes = {}, []
    if fm.disagreement is not None and np.isfinite(fm.disagreement[sl]).any():
        comps["cross_modal_disagreement"] = float(np.nanmean(fm.disagreement[sl]))
    res = stack.residual_um[sl]
    res_um = float(np.nanmedian(res)) if np.isfinite(res).any() else 0.0
    conf = [stack.confidence[n] for n in stack.layers if "@" not in n
            and np.isfinite(stack.layers[n][sl]).mean() > 0.5]
    min_conf = min(conf) if conf else 1.0
    mean_conf = float(np.mean(conf)) if conf else 1.0
    comps["registration"] = float(np.clip(0.5 * res_um / (0.25 * box["width"])
                                          + 0.5 * (1 - mean_conf), 0, 1))
    # Two chemistry questions with different answers: how composition varies across the
    # ROI (map precision, from the typical pixel) and what the feature itself is made of
    # (precision in the 0.5 µm spot at the feature peak, where a point spectrum goes).
    if fm.eds_counts is not None:
        ec = fm.eds_counts[sl]
        fin = np.isfinite(ec)
        med_counts = float(np.nanmedian(ec)) if fin.any() else 0.0
        # counts on the *native* EDS grid inside the ROI (stack may be upsampled)
        n_native = _native_pixels(stack, box)
        n_roi = max(med_counts, 0.0) * n_native
        # relative counting precision 1/sqrt(N): 5 % -> fully uncertain, 1 % -> 0.2
        comps["eds_snr"] = _precision_u(n_roi)
        spot = {"x": peak_um[0] - 0.25, "y": peak_um[1] - 0.25, "width": 0.5, "height": 0.5}
        ps = _spot_slices(stack, spot)
        sc = fm.eds_counts[ps]
        n_spot = (max(float(np.nanmean(sc)), 0.0) * _native_pixels(stack, spot)
                  if np.isfinite(sc).any() else 0.0)
        comps["eds_peak"] = _precision_u(n_spot)
        rel = _eds_relevance(bm, stack)
        if rel < 1.0:
            # EDS that does not follow the composition contrast cannot settle it
            comps["eds_snr"] = max(comps["eds_snr"] * rel, 0.05)
            comps["eds_peak"] = max(comps["eds_peak"] * rel, 0.05)
        if rel < 0.5:
            unotes.append(f"EDS follows the BSD composition contrast weakly here (|r| = {rel:.2f}), "
                          "so more EDS counts add little")
        unotes.append(f"EDS ~{med_counts:.1f} counts/pixel, ~{n_roi:.3g} counts in ROI "
                      f"(precision ≈ {100 / math.sqrt(n_roi) if n_roi > 0 else 100:.2g} %), "
                      f"~{n_spot:.3g} counts at the feature peak")
    elif _eds_maps(stack):
        comps["eds_snr"] = comps["eds_peak"] = 0.6
        unotes.append("EDS maps are display images or lack counts: SNR not quantifiable")
    else:
        comps["eds_snr"] = comps["eds_peak"] = 1.0
        unotes.append("no EDS in this field")
    if bm is not None and bm.residual:
        r = np.abs(bm.residual["residual_nm"][sl])
        if np.isfinite(r).mean() > 0.5:
            comps["bsd_afm_discrepancy"] = float(np.clip(
                np.nanmean(r) / (3 * bm.residual["threshold_nm"]), 0, 1))
            cls = bm.residual["class_map"][sl]
            zb, an = float((cls == 1).mean()), float((cls == 2).mean())
            unotes.append(f"BSD-vs-AFM: {zb:.0%} Z-biased, {an:.0%} AFM-needed pixels")
    afm_cov = max([float(np.isfinite(stack.layers[n][sl]).mean()) for n in stack.layers
                   if n.split("@")[0] in ("AFM_height", "contact_height", "FIRE_height")]
                  or [0.0])
    zb_risk, zb_src = _z_bias_risk(bm, sl, strength)
    topo = float(np.clip(1.0 - afm_cov, 0, 1)) if afm_cov < 0.9 else 0.05
    bsd_rel = _bsd_height_rel_error(bm, sl)
    if bsd_rel is not None and afm_cov < 0.9:
        # A calibrated BSD height already covers the ROI: height is unknown only to the
        # extent that BSD's cross-validated error and the local Z-bias leave it unknown.
        u_bsd = 1.0 - (1.0 - bsd_rel) * (1.0 - zb_risk)
        topo = max(topo * u_bsd, 0.05)
        unotes.append(f"BSD height covers the ROI (cross-validated error {bsd_rel:.0%} of AFM "
                      f"relief, Z-bias risk {zb_risk:.2f}): height uncertainty {topo:.2f}")
    comps["topography_unknown"] = topo
    if sample_type == "ps_ldpe" or "FIRE" in sample_has:
        fire_cov = max([float(np.isfinite(stack.layers[n][sl]).mean()) for n in stack.layers
                        if n.startswith("FIRE_")] or [0.0])
        comps["mechanical_unknown"] = float(np.clip(1 - fire_cov, 0.05, 1))
    total = 1 - float(np.prod([1 - UNCERTAINTY_WEIGHTS[k] * v for k, v in comps.items()]))

    # ---- next-measurement policy --------------------------------------------
    # Z-bias risk: how likely BSD-derived height is corrupted by composition here.
    # Measured from the BSD-vs-AFM class map where AFM exists, otherwise proxied by
    # composition-edge strength (Z leaks into the quadrant asymmetry at Z steps).
    prior, prior_why = SYSTEM_PRIORS.get(sample_type, ({}, ""))
    if prior:
        unotes.append(f"Material prior: {prior_why}")
    options = []
    for a in catalogue(costs).values():
        if a.action_id == "fire" and not ("mechanical_unknown" in comps):
            continue
        if a.action_id == "zoom_bsd" and not (any(n.startswith("BSD") for n in stack.layers)
                                              or "BSD" in sample_has):
            continue
        resolves = dict(a.resolves)
        if a.action_id == "zoom_bsd":  # more BSD cannot remove a composition-induced bias
            for k in ("topography_unknown", "bsd_afm_discrepancy"):
                resolves[k] = resolves.get(k, 0.0) * (1 - zb_risk)
        elif a.action_id in ("afm", "fire"):  # re-scanning measured AFM adds little height info
            for k in ("topography_unknown", "bsd_afm_discrepancy"):
                resolves[k] = resolves.get(k, 0.0) * (1 - 0.8 * afm_cov)
        elif a.action_id in ("point_eds", "eds_map"):
            # where AFM exists, a Z-biased discrepancy is settled by confirming composition
            resolves["bsd_afm_discrepancy"] = 0.8 * zb_risk * afm_cov
        ig = interest * sum(resolves.get(k, 0.0) * UNCERTAINTY_WEIGHTS[k] * v
                            for k, v in comps.items())
        ig *= prior.get(a.action_id, 1.0)
        ig *= LEARNED_ACTION_SCALE.get(a.action_id, 1.0)
        options.append((ig - COST_PENALTY_PER_MIN * a.cost_min, ig, a))
    options.sort(key=lambda o: -o[0])
    if total < SURVEY_SUFFICIENT_BELOW or not options or options[0][1] < 0.05:
        step = {"action_id": "survey_sufficient", "modality": "None — survey data sufficient",
                "box_um": box, "estimated_cost_min": 0.0, "information_gain": 0.0,
                "value_per_min": 0.0, "tier": "survey",
                "justification": _justify_sufficient(comps, total, channel_evidence)}
        priority = 0.0
    else:
        utility, ig, a = options[0]
        value = ig / (a.cost_min + 1.0)
        nbox = _action_box(a, peak_um, box, stack)
        step = {"action_id": a.action_id, "modality": a.modality, "box_um": nbox,
                "estimated_cost_min": round(a.cost_min, 2),
                "cost_source": "measured" if costs and costs.get(a.action_id) else "catalogue",
                "information_gain": round(ig, 4),
                "value_per_min": round(value, 5), "net_utility": round(utility, 5),
                "tier": a.tier,
                "justification": _justify(a, comps, strength, roi_type, bm, unotes, total,
                                          zb_risk, zb_src),
                "alternatives": [{"action_id": o[2].action_id, "modality": o[2].modality,
                                  "information_gain": round(o[1], 4),
                                  "value_per_min": round(o[1] / (o[2].cost_min + 1.0), 5),
                                  "net_utility": round(o[0], 5)} for o in options[1:3]]}
        priority = max(utility, 0.0)
    return {
        "field_id": stack.field_id, "type": FEATURE_NAMES[roi_type], "box_um": _round(box),
        "center_um": [round(box["x"] + box["width"] / 2, 4), round(box["y"] + box["height"] / 2, 4)],
        "peak_um": [round(peak_um[0], 4), round(peak_um[1], 4)],
        "interest": round(interest, 4),
        "feature_strength": {FEATURE_NAMES[k]: round(v, 4) for k, v in
                             sorted(strength.items(), key=lambda kv: -kv[1])},
        "channel_evidence": channel_evidence,
        "uncertainty": {"total": round(total, 4),
                        "components": {k: round(v, 4) for k, v in comps.items()},
                        "registration_residual_um": round(res_um, 4),
                        "min_layer_confidence": round(min_conf, 4),
                        "mean_layer_confidence": round(mean_conf, 4), "notes": unotes},
        "recommended_next_step": {**step, "box_um": _round(step["box_um"])},
        "z_bias_risk": {"value": round(zb_risk, 4), "source": zb_src},
        # every feasible action with its expected gain: lets a fixed-budget session keep
        # going after the open-ended recommendation stops paying for itself
        "action_values": [{"action_id": o[2].action_id, "information_gain": round(o[1], 4),
                           "value_per_min": round(o[1] / (o[2].cost_min + 1.0), 5),
                           "net_utility": round(o[0], 5)} for o in options],
        "priority": round(priority, 6),
    }


def eds_below_detection(stack: AlignedStack) -> list[str]:
    """EDS element maps (counts) whose net counts over the field are under Currie's
    detection limit L_D = 2.71 + 4.65·sqrt(B) (Currie, Anal. Chem. 1968), with the
    background B taken as the 5th percentile of the map. Sampled at the native EDS pitch."""
    nat = getattr(stack, "native_pixel_um", {}).get("EDS") or stack.grid.dx
    k = max(1, int(round(nat / stack.grid.dx)))
    out = []
    for n, v in stack.layers.items():
        if not n.startswith("EDS_") or n == "EDS_total" or "@" in n or stack.units.get(n) != "counts":
            continue
        s = np.asarray(v, float)[::k, ::k]
        s = s[np.isfinite(s)]
        if s.size == 0:
            continue
        b = max(float(np.percentile(s, 5)), 0.0)
        net = max(float(s.mean()) - b, 0.0) * s.size
        if net < 2.71 + 4.65 * math.sqrt(b * s.size):
            out.append(n)
    return out


def _eds_relevance(bm: BSDBenchmark | None, stack: AlignedStack | None = None) -> float:
    """How well EDS separates this field's phases: max |r| of element maps vs BSD composition.

    1.0 (assume informative) when it cannot be measured: without 4-quadrant BSD, or when
    an element map is below its detection limit. A map that does not detect an element
    cannot show that the element does not separate the phases, and a weak correlation of
    a noise-limited map is attenuated by its noise (Spearman 1904), not evidence against EDS.
    """
    if bm is None:
        return 1.0
    if stack is not None and eds_below_detection(stack):
        return 1.0
    r = {k: v for k, v in (bm.metrics.get("composition_vs_eds_pearson") or {}).items()
         if k != "EDS_total" and v is not None and np.isfinite(v)}
    return float(np.clip(max(abs(v) for v in r.values()), 0.0, 1.0)) if r else 1.0


def _precision_u(n_counts: float) -> float:
    """Counting uncertainty in [0, 1]: 20/sqrt(N), i.e. 5 % precision -> 1, 1 % -> 0.2."""
    return float(np.clip(20.0 / math.sqrt(n_counts), 0, 1)) if n_counts > 0 else 1.0


def _spot_slices(stack: AlignedStack, box: dict) -> tuple[slice, slice]:
    g = stack.grid
    x0 = int(np.clip(math.floor((box["x"] - g.x0) / g.dx), 0, g.nx - 1))
    y0 = int(np.clip(math.floor((box["y"] - g.y0) / g.dy), 0, g.ny - 1))
    x1 = int(np.clip(math.ceil((box["x"] + box["width"] - g.x0) / g.dx), x0 + 1, g.nx))
    y1 = int(np.clip(math.ceil((box["y"] + box["height"] - g.y0) / g.dy), y0 + 1, g.ny))
    return slice(y0, y1), slice(x0, x1)


def _native_pixels(stack: AlignedStack, box: dict) -> float:
    """Approximate number of native EDS pixels inside a box."""
    px = stack.native_pixel_um.get("EDS") if hasattr(stack, "native_pixel_um") else None
    px = px or stack.grid.dx
    return max(box["width"] * box["height"] / (px * px), 1.0)


def _round(b: dict) -> dict:
    """Round a box to 0.1 nm *inwards*, so rounding never pushes it past the field edge."""
    out = {k: round(float(v), 4) for k, v in b.items()}
    for o, w in (("x", "width"), ("y", "height")):
        if o in b and w in b:
            lo = math.ceil(float(b[o]) * 1e4 - 1e-6) / 1e4
            hi = math.floor((float(b[o]) + float(b[w])) * 1e4 + 1e-6) / 1e4
            out[o], out[w] = lo, round(max(hi - lo, 0.0), 4)
    return out


def _action_box(a: Acquisition, peak: tuple[float, float], roi: dict, stack: AlignedStack) -> dict:
    if a.box_scale == 0.0:  # point measurement
        w = h = max(a.min_box_um, 2 * stack.grid.dx)
        return {"x": peak[0] - w / 2, "y": peak[1] - h / 2, "width": w, "height": h}
    w = float(np.clip(roi["width"] * a.box_scale, a.min_box_um, a.max_box_um))
    h = float(np.clip(roi["height"] * a.box_scale, a.min_box_um, a.max_box_um))
    cx, cy = roi["x"] + roi["width"] / 2, roi["y"] + roi["height"] / 2
    reg = stack.grid.region
    x0 = float(np.clip(cx - w / 2, reg.x_um, max(reg.x_max_um - w, reg.x_um)))
    y0 = float(np.clip(cy - h / 2, reg.y_um, max(reg.y_max_um - h, reg.y_um)))
    return {"x": x0, "y": y0, "width": w, "height": h}


def _justify(a: Acquisition, comps: dict, strength: dict, roi_type: str,
             bm: BSDBenchmark | None, unotes: list[str], total: float,
             zb_risk: float = 0.0, zb_src: str = "none") -> str:
    top = sorted(comps.items(), key=lambda kv: -UNCERTAINTY_WEIGHTS[kv[0]] * kv[1])[:2]
    drivers = ", ".join(f"{k.replace('_', ' ')} = {v:.2f}" for k, v in top)
    label = FEATURE_NAMES[roi_type]
    parts = [f"{label[0].upper() + label[1:]} (strength {strength[roi_type]:.2f}); "
             f"total uncertainty {total:.2f}, driven by {drivers}."]
    if a.tier == "slow":
        parts.append(f"The slower {a.modality} (~{a.cost_min:g} min) is justified because "
                     f"{a.why}; faster survey channels cannot remove the dominant uncertainty.")
    else:
        parts.append(f"{a.modality} (~{a.cost_min:g} min) is the cheapest step that addresses it: "
                     f"{a.why}.")
    if a.action_id == "afm" and comps.get("bsd_afm_discrepancy", 0) > 0.3:
        parts.append("BSD-derived height disagrees with AFM here, so BSD photometric stereo "
                     "alone is not trustworthy.")
    if a.action_id == "afm" and comps.get("topography_unknown", 0) > 0.5:
        parts.append("No AFM covers this ROI yet.")
    if a.action_id == "afm" and zb_risk > 0.3:
        parts.append(f"Z-bias risk {zb_risk:.2f} ({zb_src}): composition changes here would leak "
                     "into a BSD height reconstruction, so zoomed BSD cannot replace AFM.")
    if a.action_id == "zoom_bsd" and zb_risk <= 0.3:
        parts.append(f"Z-bias risk is low ({zb_risk:.2f}, {zb_src}), so BSD photometric height "
                     "is expected to be trustworthy at higher magnification.")
    parts += [n + "." for n in unotes[:2]]
    return " ".join(parts)


def _justify_sufficient(comps: dict, total: float, ev: dict) -> str:
    top = ", ".join(list(ev)[:3]) or "survey channels"
    return (f"Total uncertainty {total:.2f} < {SURVEY_SUFFICIENT_BELOW}: {top} agree and "
            "registration is reliable, so a slower measurement would add little information.")


def plan_sample(stacks: dict[str, AlignedStack], benchmarks: dict[str, BSDBenchmark],
                sample_type: str, max_rois_per_field: int = 6, max_total: int = 12,
                costs: dict[str, float] | None = None) -> dict:
    """Plan every field and return a globally ranked ROI list.

    ``costs``: measured minutes per action id (see ``acquisition_costs``), used in place of
    the catalogue's hand-set times wherever given.
    """
    has = set()
    for st in stacks.values():
        for n, m in st.modality.items():
            has.add(m.value)
    per_field, all_rois = {}, []
    for fid, st in stacks.items():
        p = plan_field(st, benchmarks.get(fid), max_rois=max_rois_per_field, sample_has=has,
                       sample_type=sample_type, costs=costs)
        per_field[fid] = p
        all_rois += p["rois"]
    all_rois.sort(key=lambda r: (-r["priority"], -r["interest"]))
    kept: list[dict] = []
    for r in all_rois:  # physical NMS across nested fields
        if all(_phys_overlap(r["box_um"], k["box_um"]) < 0.3 for k in kept):
            kept.append(r)
    all_rois = kept
    for i, r in enumerate(all_rois, 1):
        r["rank"] = i
        r["roi_id"] = f"{sample_type}-{i:02d}"
    used = {k: round(a.cost_min, 3) for k, a in catalogue(costs).items()}
    return {"rois": all_rois[:max_total], "per_field": per_field,
            "acquisition_costs_min": used,
            "cost_source": {k: ("measured" if costs and costs.get(k) else "catalogue")
                            for k in used}}


def _phys_overlap(a: dict, b: dict) -> float:
    """Intersection over the smaller box (catches a small ROI nested in a big one)."""
    ix = max(0.0, min(a["x"] + a["width"], b["x"] + b["width"]) - max(a["x"], b["x"]))
    iy = max(0.0, min(a["y"] + a["height"], b["y"] + b["height"]) - max(a["y"], b["y"]))
    return ix * iy / min(a["width"] * a["height"], b["width"] * b["height"])

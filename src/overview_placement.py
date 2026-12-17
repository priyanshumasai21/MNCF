"""Place a small field inside a large overview when saved coordinates cannot be trusted.

Why this is needed
------------------
In the Nb3Sn wire package the 60 µm SE/AFM/EDS field (session Wire10) and the 700 µm
overview (session Wire11) come from different sessions, so their saved stage
coordinates do not relate. A cross-section of a multifilament wire is a near-perfect
hexagonal lattice of sub-elements: matching at the sub-element scale finds the right
lattice orientation only modulo 60° and scores many lattice sites almost the same.

Method
------
1. **Coarse (lattice) search.** Both images are band-passed at the sub-element scale and
   the field is searched over all rotations (both mirror states) by masked NCC
   (Padfield 2012, circular template mask so every rotation has the same support). The
   best few angles give the candidate orientations (for a hexagonal lattice: one family
   of six, 60° apart, per mirror state).
2. **Fine (fingerprint) search.** Both images are band-passed at the scale of single
   filaments (a few overview pixels). The irregular arrangement of filaments and of the
   gaps between sub-elements is not periodic, so it identifies the site. The field is
   searched at the candidate angles ± a few degrees and over a small range of scale.
3. **Checks.** The placement is accepted only if (a) the best site stands out from the
   other distinct peaks (z-score), (b) it beats the runner-up by a margin, and (c) each
   quarter of the field, searched on its own over the whole overview and every
   candidate angle, lands where the full-field pose predicts. Otherwise the result is
   ``"ambiguous"`` with the candidate list, not a guess.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import fft, ndimage

__all__ = ["PlacementResult", "place_field", "bandpass", "masked_ncc"]


def bandpass(a: np.ndarray, hp: float, lp: float) -> np.ndarray:
    a = np.asarray(a, float)
    a = np.where(np.isfinite(a), a, np.nanmedian(a))
    return ndimage.gaussian_filter(a, lp) - ndimage.gaussian_filter(a, hp)


def _resample(a: np.ndarray, px_in: float, px_out: float) -> np.ndarray:
    f = px_out / px_in
    if f > 1:
        a = ndimage.gaussian_filter(np.asarray(a, float), f / 2.5)
    return ndimage.zoom(a, 1 / f, order=1)


def masked_ncc(F: np.ndarray, T: np.ndarray, M: np.ndarray, spectra=None) -> np.ndarray:
    """Masked NCC of template ``T`` (support ``M``) at every offset fully inside ``F``.

    Returns a map indexed by the template's top-left corner. ``spectra`` may carry the
    precomputed (FFT(F), FFT(F²)) for the padded size ``F.shape + T.shape``.
    """
    H, W = F.shape
    h, w = T.shape
    s = (H + h, W + w)
    r = lambda a: fft.rfft2(a, s, workers=-1)  # noqa: E731
    ir = lambda a: fft.irfft2(a, s, workers=-1)  # noqa: E731
    fF, fF2 = spectra if spectra is not None else (r(F), r(F * F))
    n = M.sum()
    Tm = np.where(M, T - T[M].mean(), 0.0)
    fT, fM = r(Tm[::-1, ::-1]), r(M[::-1, ::-1].astype(float))
    num, sF, sF2 = ir(fF * fT), ir(fF * fM), ir(fF2 * fM)
    var = np.clip(sF2 - sF ** 2 / n, 1e-12, None)
    return (num / np.sqrt(var * np.sum(Tm ** 2) + 1e-300))[h - 1:H, w - 1:W]


def _rotated(T: np.ndarray, ang: float, mirror: bool):
    n = T.shape[0]
    if mirror:
        T = T[:, ::-1]
    yy, xx = np.mgrid[:n, :n] - (n - 1) / 2
    M = yy ** 2 + xx ** 2 <= ((n - 1) / 2) ** 2
    return ndimage.rotate(T, ang, reshape=False, order=1, mode="nearest"), M


def _pose_point(u, v, cy, cx, ang, mirror, n):
    """Overview (y, x) of template pixel (u, v) for a template centred at (cy, cx)."""
    c = (n - 1) / 2
    dy, dx = u - c, v - c
    if mirror:
        dx = -dx
    a = np.deg2rad(ang)
    return cy + np.cos(a) * dy - np.sin(a) * dx, cx + np.sin(a) * dy + np.cos(a) * dx


def _peaks(C, h, k=3, min_sep=11, floor=0.05):
    mx = ndimage.maximum_filter(C, min_sep)
    pk = np.argwhere((C == mx) & (C > floor))
    v = C[pk[:, 0], pk[:, 1]]
    o = np.argsort(v)[::-1][:k]
    return [(float(v[i]), pk[i][0] + (h - 1) / 2, pk[i][1] + (h - 1) / 2) for i in o]


def _distinct(hits, min_px):
    out = []
    for h in sorted(hits, key=lambda r: -r["score"]):
        if all(np.hypot(h["y"] - o["y"], h["x"] - o["x"]) > min_px for o in out):
            out.append(h)
    return out


@dataclass
class PlacementResult:
    status: str                       # "placed" | "ambiguous"
    y_px: float | None = None         # field centre in the overview (overview pixel rows)
    x_px: float | None = None
    y_um: float | None = None         # same, µm from the overview's top-left corner
    x_um: float | None = None
    angle_deg: float | None = None    # field rotated counter-clockwise by this, then placed
    mirror: bool = False
    scale: float | None = None        # field µm / overview µm (pixel-size correction)
    score: float | None = None
    runner_up: float | None = None
    z: float | None = None
    quarters: list = field(default_factory=list)
    candidates: list = field(default_factory=list)
    notes: list = field(default_factory=list)

    def summary(self) -> dict:
        d = {k: getattr(self, k) for k in ("status", "y_px", "x_px", "y_um", "x_um",
                                            "angle_deg", "mirror", "scale", "score",
                                            "runner_up", "z")}
        d["quarters_agree"] = sum(q["agrees"] for q in self.quarters)
        d["notes"] = self.notes
        return d


def place_field(overview: np.ndarray, ov_px_um: tuple[float, float], fld: np.ndarray,
                fld_px_um: float, *, lattice_band=(8.0, 0.8), fine_band=(2.0, 0.5),
                coarse_step: float = 2.0, n_angles: int = 6, fine_span: float = 4.0,
                fine_step: float = 0.5, scales=tuple(np.round(np.arange(0.99, 1.081, 0.015), 3)),
                z_min: float = 5.0, margin_min: float = 0.05, quarter_tol_um: float = 3.0,
                min_quarters: int = 3, search_box=None) -> PlacementResult:
    """Find where ``fld`` (square, ``fld_px_um`` µm/px) sits in ``overview``.

    ``ov_px_um`` is the overview pixel size (dy, dx) in µm; the overview is resampled to
    square pixels of dx. ``search_box`` = (y0, y1, x0, x1) in resampled overview pixels
    limits the search (e.g. to the sample); default is the whole overview.
    """
    dy, dx = ov_px_um
    ov = ndimage.zoom(np.asarray(overview, float), (dy / dx, 1), order=1) if abs(dy - dx) > 1e-9 * dx \
        else np.asarray(overview, float)
    y0, y1, x0, x1 = search_box or (0, ov.shape[0], 0, ov.shape[1])
    notes = []

    def field_template(sc, band):
        T = bandpass(_resample(fld, fld_px_um, dx / sc), *band)
        n = min(T.shape)
        return T[:n, :n]

    # ---- 1. coarse orientation ------------------------------------------------------
    F = bandpass(ov, *lattice_band)[y0:y1, x0:x1]
    T = field_template(1.0, lattice_band)
    n = T.shape[0]
    s = (F.shape[0] + n, F.shape[1] + n)
    spec = (fft.rfft2(F, s, workers=-1), fft.rfft2(F * F, s, workers=-1))
    by_angle = []
    for mi in (False, True):
        for a in np.arange(0, 360, coarse_step):
            Tr, M = _rotated(T, a, mi)
            by_angle.append((float(masked_ncc(F, Tr, M, spec).max()), mi, float(a)))
    by_angle.sort(key=lambda r: -r[0])
    cand_angles = []
    for sc_, mi, a in by_angle:
        if sum(1 for c in cand_angles if c[0] == mi) >= n_angles:
            continue
        if all(c[0] != mi or abs((a - c[1] + 180) % 360 - 180) > 2 * fine_span for c in cand_angles):
            cand_angles.append((mi, a))
    notes.append("coarse angles: " + ", ".join(f"{'m' if m else ''}{a:.0f}" for m, a in cand_angles))

    # ---- 2. fine fingerprint search -------------------------------------------------
    F = bandpass(ov, *fine_band)[y0:y1, x0:x1]
    hits = []
    best_T = {}
    for sc in scales:
        T = field_template(sc, fine_band)
        n = T.shape[0]
        best_T[sc] = T
        s = (F.shape[0] + n, F.shape[1] + n)
        spec = (fft.rfft2(F, s, workers=-1), fft.rfft2(F * F, s, workers=-1))
        for mi, a0 in cand_angles:
            for d in np.arange(-fine_span, fine_span + 1e-9, fine_step):
                a = (a0 + d) % 360
                Tr, M = _rotated(T, a, mi)
                for v, py, px in _peaks(masked_ncc(F, Tr, M, spec), n):
                    hits.append({"score": v, "y": py + y0, "x": px + x0, "angle": float(a),
                                 "mirror": bool(mi), "scale": float(sc)})
    d = _distinct(hits, 10.0 / dx)
    best = d[0]
    rest = np.array([h["score"] for h in d[1:50]])
    z = float((best["score"] - rest.mean()) / (rest.std() + 1e-12)) if rest.size > 3 else None
    runner = float(rest[0]) if rest.size else None

    # ---- 3. quarter check -----------------------------------------------------------
    T = best_T[best["scale"]]
    n = T.shape[0]
    q = n // 2
    quarters = []
    s = (F.shape[0] + q, F.shape[1] + q)
    spec = (fft.rfft2(F, s, workers=-1), fft.rfft2(F * F, s, workers=-1))
    for name, (r0, c0) in {"TL": (0, 0), "TR": (0, q), "BL": (q, 0), "BR": (q, q)}.items():
        sub = T[r0:r0 + q, c0:c0 + q]
        qh = []
        for mi, a0 in cand_angles:
            for dd in np.arange(-fine_span, fine_span + 1e-9, 2 * fine_step):
                a = (a0 + dd) % 360
                Tr, M = _rotated(sub, a, mi)
                for v, py, px in _peaks(masked_ncc(F, Tr, M, spec), q, k=2):
                    qh.append({"score": v, "y": py + y0, "x": px + x0})
        top = max(qh, key=lambda h: h["score"])
        py, px = _pose_point(r0 + (q - 1) / 2, c0 + (q - 1) / 2, best["y"], best["x"],
                             best["angle"], best["mirror"], n)
        err = float(np.hypot(top["y"] - py, top["x"] - px) * dx)
        quarters.append({"quarter": name, "error_um": round(err, 2), "score": round(top["score"], 3),
                         "agrees": bool(err <= quarter_tol_um)})

    agree = sum(q_["agrees"] for q_ in quarters)
    ok = (z is not None and z >= z_min and runner is not None
          and best["score"] - runner >= margin_min and agree >= min_quarters)
    if not ok:
        notes.append(f"not placed: z {z if z is None else round(z, 1)} (need {z_min}), margin "
                     f"{None if runner is None else round(best['score'] - runner, 3)} (need "
                     f"{margin_min}), quarters agreeing {agree}/4 (need {min_quarters})")
    res = PlacementResult(
        "placed" if ok else "ambiguous", best["y"], best["x"], best["y"] * dx, best["x"] * dx,
        best["angle"], best["mirror"], best["scale"], best["score"], runner, z, quarters,
        [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in h.items()} for h in d[:10]],
        notes)
    if not ok:
        res.y_px = res.x_px = res.y_um = res.x_um = None
    return res

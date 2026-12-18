"""4-quadrant BSD: composition vs. topography, benchmarked against AFM.

Decomposition (quadrant convention from :mod:`src.data_loader`: Q1/Q3 and Q2/Q4
are opposing pairs)::

    composition  C  = (Q1 + Q2 + Q3 + Q4) / median(ΣQ)          (Z contrast)
    asymmetry    a_x = (Q1 - Q3) / ΣQ,   a_y = (Q4 - Q2) / ΣQ      (dimensionless)
    slopes       ∂z/∂x = g · a_x,        ∂z/∂y = g · a_y

The gain ``g`` (= 2/k for the linear detector model) is not known a priori. With
AFM available it is fitted by least squares on AFM slopes using **2-fold spatial
cross-validation** (fit on one half, score on the other), so the reported RMSE is
not optimistic. The quadrant-to-axis assignment is also checked: all 8 dihedral
assignments are tried, because quadrant numbering differs between instruments.

Slopes are integrated with Frankot-Chellappa (Fourier projection onto integrable
surfaces, mirror-padded) or a DCT Poisson solver. Heights are compared with AFM
after plane levelling: RMSE (nm), Pearson r, SSIM.

**Geometry-vs-composition residual.** ``r = z_BSD - z_AFM``. A change in Z leaks
into the quadrant asymmetry and integrates into a *false height step that follows
composition*. We regress r on the composition map; the explained part is the
**Z-bias**, the rest is topography that BSD cannot reproduce. Each pixel is
labelled agree / Z-biased / AFM-needed.

**Held-out method comparison** (:func:`heldout_benchmark`, :data:`HEIGHT_METHODS`):
Frankot-Chellappa, DCT Poisson, Tikhonov-regularised FC, a learned linear model
(``g·z_FC + c·ln C + plane``) and a per-phase quadrant response model (each quadrant's
normalised signal as a quadratic function of the surface slope, fitted per composition
phase, inverted per pixel for slopes), with and without the ``ln C`` term. All are
calibrated on one spatial half of the AFM overlap and scored on the other (left/right
and top/bottom splits, swapped and averaged). The default, :data:`DEFAULT_METHOD`, is the
per-phase response model with the ``ln C`` term: on the real brass and PS/LDPE fields
it was the most accurate method on held-out pixels.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np
from scipy import fft as sfft
from scipy import ndimage

from .data_loader import Modality
from .registration import AlignedStack

__all__ = ["BSDDecomposition", "decompose", "flat_field", "frankot_chellappa", "poisson_integrate",
           "plane_level", "height_metrics", "calibrate_gain", "best_orientation",
           "geometry_composition_residual", "BSDBenchmark", "leak_basis",
           "calibrate_gain_leak", "ridge_features", "fit_ridge_residual", "footprint_folds",
           "run_bsd_benchmark",
           "frankot_chellappa_tikhonov", "row_level", "spatial_folds", "heldout_metrics",
           "composition_phases", "QuadrantModel", "fit_quadrant_model",
           "invert_quadrant_model", "HEIGHT_METHODS", "DEFAULT_METHOD", "heldout_benchmark",
           "CLASS_LABELS", "afm_bowl_correction"]

CLASS_LABELS = {0: "agree", 1: "Z-biased (composition leaks into BSD height)",
                2: "AFM needed (topography BSD cannot reproduce)", -1: "no data"}


@dataclass
class BSDDecomposition:
    composition: np.ndarray
    a_x: np.ndarray
    a_y: np.ndarray
    total: np.ndarray


#: shading degrees :func:`run_bsd_benchmark` chooses from by 2-fold spatial CV against AFM
#: (None: no correction). Over a small field a real slope trend and detector shading
#: look the same, so the correction is kept only where held-out AFM pixels say it helps.
FLAT_FIELD_DEGREES: tuple = (None, 1, 2)


def _poly_design(shape, degree: int) -> np.ndarray:
    ny, nx = shape
    y, x = np.mgrid[-1:1:ny * 1j, -1:1:nx * 1j]
    cols = [np.ones_like(x)]
    for d in range(1, degree + 1):
        cols += [x ** (d - i) * y ** i for i in range(d + 1)]
    return np.stack(cols, -1)


def flat_field(qs, degree: int | None = 1) -> list[np.ndarray]:
    """Remove each quadrant's smooth detector shading (gain and vignetting).

    An off-axis BSD segment sees its own side of the field slightly brighter, and the
    segments differ in gain. Both multiply that quadrant only, so they look like a
    slope that changes smoothly across the field and integrate into a tilt and a bowl.
    The topographic term in each quadrant's share ``4 Q_i / ΣQ`` averages out over a
    field, while the shading does not. So a low-order polynomial fitted to that share is
    the shading, and each quadrant is divided by it (retrospective flat-field
    correction: Tomaževič, Likar & Pernuš, IEEE TMI 2002; Peng et al., Nat. Commun.
    2017). A real sample-wide tilt or bowl is removed with it, as AFM levelling does.
    """
    qs = [np.asarray(q, dtype=float) for q in qs]
    if degree is None or len(qs) != 4 or qs[0].ndim != 2:
        return qs
    tot = (qs[0] + qs[1] + qs[2] + qs[3]) / 4.0
    ok = np.isfinite(tot) & (np.abs(tot) > 1e-12 * np.nanmedian(np.abs(tot)))
    for q in qs:
        ok &= np.isfinite(q)
    if ok.sum() < 50:
        return qs
    A = _poly_design(tot.shape, degree)
    out = []
    # Pixels whose quadrant sum is near zero are left out of the fit: where BSD noise is
    # comparable to the signal, q / tot there explodes (values to -3000), the fitted share
    # crossed zero and up to 44 % of pixels came out NaN (10x-noise polymer phantom). The
    # real package has no such pixels, so its correction is unchanged.
    ok &= tot > 0.25 * np.nanmedian(np.abs(tot[ok]))
    if ok.sum() < 50:
        return qs
    for q in qs:
        share = np.where(ok, q / np.where(ok, tot, 1.0), np.nan)
        coef = np.linalg.lstsq(A[ok], share[ok], rcond=None)[0]
        shade = A @ coef
        floor = 0.2 * np.nanmedian(np.abs(shade[ok]))
        if not np.all(shade[ok] > floor):
            return qs  # shading model not positive over the field: leave uncorrected
        out.append(q / np.where(shade > floor, shade, np.nan))
    return out


def decompose(q1, q2, q3, q4, smooth_px: float = 0.0) -> BSDDecomposition:
    """Split four quadrant images into composition and slope asymmetries."""
    qs = [np.asarray(q, dtype=float) for q in (q1, q2, q3, q4)]
    if smooth_px:
        qs = [ndimage.gaussian_filter(np.nan_to_num(q, nan=np.nanmedian(q)), smooth_px)
              for q in qs]
    total = qs[0] + qs[1] + qs[2] + qs[3]
    med = np.nanmedian(total)
    safe = np.where(np.abs(total) > 1e-12 * abs(med), total, np.nan)
    return BSDDecomposition(total / med, (qs[0] - qs[2]) / safe, (qs[3] - qs[1]) / safe, total)


# =============================================================================
# Surface integration
# =============================================================================

def _fill(a: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=float)
    m = ~np.isfinite(a)
    if not m.any():
        return a
    idx = ndimage.distance_transform_edt(m, return_distances=False, return_indices=True)
    return a[tuple(idx)]


def _pad_odd(a: np.ndarray, axis: int) -> np.ndarray:
    """Even 2x2 extension for a gradient that is odd under mirroring along ``axis``."""
    if axis == 1:
        return np.block([[a, -a[:, ::-1]], [a[::-1, :], -a[::-1, ::-1]]])
    return np.block([[a, a[:, ::-1]], [-a[::-1, :], -a[::-1, ::-1]]])


def _freqs(shape, dx, dy):
    my, mx = shape
    wx = 2 * np.pi * np.fft.fftfreq(mx, d=dx)
    wy = 2 * np.pi * np.fft.fftfreq(my, d=dy)
    return wx[None, :], wy[:, None]


def frankot_chellappa(p: np.ndarray, q: np.ndarray, dx: float = 1.0, dy: float = 1.0,
                      pad: bool = True, lam: float = 0.0) -> np.ndarray:
    """Least-squares integrable surface from gradients p=∂z/∂x, q=∂z/∂y.

    Output units = gradient units x (dx, dy) units. Mirror padding removes the
    periodic-boundary artefacts of the plain Fourier method. ``lam`` > 0 adds a
    Tikhonov penalty ``λ||z||²`` (see :func:`frankot_chellappa_tikhonov`).
    """
    p, q = _fill(p), _fill(q)
    ny, nx = p.shape
    if pad:  # even extension: p is odd under x-mirroring, q under y-mirroring
        p, q = _pad_odd(p, 1), _pad_odd(q, 0)
    WX, WY = _freqs(p.shape, dx, dy)
    P, Q = sfft.fft2(p, workers=-1), sfft.fft2(q, workers=-1)
    den = WX ** 2 + WY ** 2 + lam
    den[0, 0] = den[0, 0] or 1.0
    Z = (-1j * WX * P - 1j * WY * Q) / den
    if not lam:
        Z[0, 0] = 0.0
    z = np.real(sfft.ifft2(Z, workers=-1))
    return z[:ny, :nx]


def poisson_integrate(p: np.ndarray, q: np.ndarray, dx: float = 1.0, dy: float = 1.0
                      ) -> np.ndarray:
    """Poisson integration with Neumann boundaries (DCT-II solver)."""
    p, q = _fill(p), _fill(q)
    ny, nx = p.shape
    # divergence of face-centred gradients; zero flux through the outer faces is the
    # Neumann condition the DCT-II Laplacian assumes
    f = np.zeros_like(p)
    gx = 0.5 * (p[:, :-1] + p[:, 1:])
    f[:, :-1] += gx / dx
    f[:, 1:] -= gx / dx
    gy = 0.5 * (q[:-1, :] + q[1:, :])
    f[:-1, :] += gy / dy
    f[1:, :] -= gy / dy
    F = sfft.dctn(f, type=2, norm="ortho")
    kx = 2 * (np.cos(np.pi * np.arange(nx) / nx) - 1) / dx ** 2
    ky = 2 * (np.cos(np.pi * np.arange(ny) / ny) - 1) / dy ** 2
    den = ky[:, None] + kx[None, :]
    den[0, 0] = 1.0
    Z = F / den
    Z[0, 0] = 0.0
    return sfft.idctn(Z, type=2, norm="ortho")


def plane_level(z: np.ndarray, mask: np.ndarray | None = None) -> np.ndarray:
    """Subtract the least-squares plane (standard AFM levelling)."""
    z = np.asarray(z, dtype=float)
    ny, nx = z.shape
    Y, X = np.mgrid[:ny, :nx]
    m = np.isfinite(z) if mask is None else (mask & np.isfinite(z))
    if m.sum() < 3:
        return z - np.nanmean(z)
    A = np.stack([X[m], Y[m], np.ones(m.sum())], -1)
    coef, *_ = np.linalg.lstsq(A, z[m], rcond=None)
    return z - (coef[0] * X + coef[1] * Y + coef[2])


# =============================================================================
# Metrics and calibration
# =============================================================================

def height_metrics(z_est: np.ndarray, z_ref: np.ndarray, mask: np.ndarray | None = None
                   ) -> dict:
    """Plane-levelled RMSE / MAE / bias (nm), Pearson r and SSIM between heights."""
    from skimage.metrics import structural_similarity

    m = np.isfinite(z_est) & np.isfinite(z_ref)
    if mask is not None:
        m &= mask
    if m.sum() < 16:
        return {"n": int(m.sum()), "rmse_nm": None, "pearson_r": None, "ssim": None}
    a, b = plane_level(z_est, m), plane_level(z_ref, m)
    d = a[m] - b[m]
    r = float(np.corrcoef(a[m], b[m])[0, 1])
    rng = float(np.ptp(b[m])) or 1.0
    fa, fb = np.where(m, a, 0.0), np.where(m, b, 0.0)
    ssim = float(structural_similarity(fa, fb, data_range=rng))
    return {"n": int(m.sum()), "rmse_nm": float(np.sqrt(np.mean(d ** 2))),
            "mae_nm": float(np.mean(np.abs(d))), "bias_nm": float(np.mean(d)),
            "afm_rms_nm": float(np.std(b[m])),
            "rmse_rel": float(np.sqrt(np.mean(d ** 2)) / (np.std(b[m]) + 1e-12)),
            "pearson_r": r, "ssim": ssim}


def _afm_slopes(z_nm: np.ndarray, dx_nm: float, dy_nm: float, sigma: float = 1.0):
    z = ndimage.gaussian_filter(_fill(z_nm), sigma) if sigma else _fill(z_nm)
    gy, gx = np.gradient(z, dy_nm, dx_nm)
    return gx, gy


_DIHEDRAL = [(swap, sx, sy) for swap in (False, True) for sx in (1, -1) for sy in (1, -1)]


def _orient(ax, ay, o):
    swap, sx, sy = o
    if swap:
        ax, ay = ay, ax
    return sx * ax, sy * ay


def best_orientation(a_x, a_y, gx, gy, mask) -> tuple[tuple, float]:
    """Pick the quadrant->axis assignment that best matches AFM slopes."""
    best = (None, -np.inf)
    for o in _DIHEDRAL:
        bx, by = _orient(a_x, a_y, o)
        m = mask & np.isfinite(bx) & np.isfinite(by)
        score = float(np.corrcoef(np.r_[bx[m], by[m]], np.r_[gx[m], gy[m]])[0, 1])
        if score > best[1]:
            best = (o, score)
    return best


def calibrate_gain(z_unit: np.ndarray, z_afm: np.ndarray, mask: np.ndarray) -> float:
    """Gain g with z_AFM ≈ g · z_unit after plane levelling.

    ``z_unit`` is the surface integrated from the raw asymmetries (g = 1).
    Calibrating in the height domain, rather than regressing slopes, avoids
    regression dilution: integration averages out quadrant noise, which would
    otherwise bias a slope fit towards zero.
    """
    m = mask & np.isfinite(z_unit) & np.isfinite(z_afm)
    a, b = plane_level(z_unit, m)[m], plane_level(z_afm, m)[m]
    return float(np.dot(a, b) / (np.dot(a, a) + 1e-30))


def _design(mask: np.ndarray, *cols: np.ndarray) -> np.ndarray:
    ny, nx = mask.shape
    Y, X = np.mgrid[:ny, :nx].astype(float)
    return np.stack([c[mask] for c in cols] + [X[mask] / nx, Y[mask] / ny,
                                               np.ones(mask.sum())], -1)


def leak_basis(comp: np.ndarray, smooth_px: float = 1.0) -> np.ndarray:
    """ln C: the height a composition leak integrates to.

    If the normalised asymmetry carries ``k·∇z + λ·∇ln C`` (backscatter yield and its
    angular distribution both change with Z), integrating it gives ``k·z + λ·ln C``,
    so the leak is removed by a term linear in ln C, not in C.
    """
    c = _fill(comp)
    c = np.where(c > 1e-6, c, 1e-6)
    lc = np.log(c)
    return ndimage.gaussian_filter(lc, smooth_px) if smooth_px else lc


def calibrate_gain_leak(z_unit: np.ndarray, z_afm: np.ndarray, basis: np.ndarray,
                        mask: np.ndarray) -> tuple[float, float]:
    """Joint fit ``z_AFM ≈ g·z_unit + c·ln C + plane``; returns (g, c).

    The plane is fitted jointly (not levelled first) because a composition step that
    spans the field would otherwise be partly absorbed by the levelling.
    """
    m = mask & np.isfinite(z_unit) & np.isfinite(z_afm) & np.isfinite(basis)
    A = _design(m, z_unit, basis)
    coef, *_ = np.linalg.lstsq(A, z_afm[m], rcond=None)
    return float(coef[0]), float(coef[1])


# =============================================================================
# Height reconstruction methods, scored on spatially held-out pixels
# =============================================================================

def frankot_chellappa_tikhonov(p: np.ndarray, q: np.ndarray, dx: float = 1.0, dy: float = 1.0,
                               cutoff: float = np.inf, pad: bool = True) -> np.ndarray:
    """Regularised Frankot-Chellappa: ``min ||∇z - (p, q)||² + λ||z||²``.

    ``λ = (2π / cutoff)²`` with ``cutoff`` in the units of ``dx``. Wavelengths much
    longer than ``cutoff`` are damped instead of being integrated from slopes whose
    small bias would otherwise grow into a large low-frequency drift; shorter ones
    are integrated as in :func:`frankot_chellappa` (``cutoff = inf`` is identical).
    """
    lam = 0.0 if not np.isfinite(cutoff) else (2 * np.pi / cutoff) ** 2
    return frankot_chellappa(p, q, dx, dy, pad=pad, lam=lam)


def row_level(z: np.ndarray, mask: np.ndarray | None = None) -> np.ndarray:
    """Line-by-line median levelling (AFM scan-line offsets)."""
    z = np.array(z, dtype=float)
    m = np.isfinite(z) if mask is None else (mask & np.isfinite(z))
    for i in np.where(m.sum(1) >= 5)[0]:
        z[i] -= np.median(z[i][m[i]])
    return z


def spatial_folds(mask: np.ndarray, axis: int = 1) -> list[tuple[np.ndarray, np.ndarray]]:
    """2-fold spatial split of ``mask`` at the median column (axis=1) or row (axis=0).

    Returns ``[(calibrate, score), (calibrate, score)]`` with the halves swapped, so
    every scored pixel is predicted by parameters fitted only on the other half.
    """
    idx = np.where(mask)[axis]
    cut = int(np.median(idx)) if idx.size else mask.shape[axis] // 2
    h = np.zeros_like(mask, dtype=bool)
    if axis == 1:
        h[:, :cut] = True
    else:
        h[:cut, :] = True
    return [(mask & ~h, mask & h), (mask & h, mask & ~h)]


def heldout_metrics(est: np.ndarray, ref: np.ndarray, tests: list[np.ndarray],
                    line_level: bool = False, ssim: bool = False) -> dict:
    """Pooled metrics over held-out halves, each plane-levelled on its own pixels.

    Heights are relative (arbitrary plane per scan), so each scored half is levelled
    separately for both maps (the convention of :func:`height_metrics`), then all
    scored pixels are pooled into one Pearson r and one RMSE. ``line_level`` also
    applies the same row-median levelling to both maps first (matched AFM levelling).
    ``ssim`` adds the pixel-weighted mean SSIM of the levelled halves.
    """
    a, b, ss, ns = [], [], [], []
    for t in tests:
        if t.sum() < 16:
            continue
        e, r = est, ref
        if line_level:
            e, r = row_level(e, t), row_level(r, t)
        le, lr = plane_level(e, t), plane_level(r, t)
        a.append(le[t])
        b.append(lr[t])
        if ssim:
            from skimage.metrics import structural_similarity
            ss.append(structural_similarity(np.where(t, le, 0.0), np.where(t, lr, 0.0),
                                            data_range=float(np.ptp(lr[t])) or 1.0))
            ns.append(t.sum())
    if not a:
        return {"n": 0, "pearson_r": None, "rmse_nm": None}
    a, b = np.concatenate(a), np.concatenate(b)
    d = a - b
    rms = float(np.std(b))
    out = {"n": int(a.size), "pearson_r": float(np.corrcoef(a, b)[0, 1]),
           "rmse_nm": float(np.sqrt(np.mean(d ** 2))), "mae_nm": float(np.mean(np.abs(d))),
           "bias_nm": float(np.mean(d)), "afm_rms_nm": rms,
           "rmse_rel": float(np.sqrt(np.mean(d ** 2)) / (rms + 1e-12))}
    if ssim:
        out["ssim"] = float(np.average(ss, weights=ns))
    return out


def composition_phases(comp: np.ndarray, valid: np.ndarray | None = None, k: float = 4.0,
                       min_frac: float = 0.01, smooth_px: float = 1.5) -> np.ndarray:
    """Material phases from BSD composition alone: 0 matrix, 1 darker, 2 brighter.

    A pixel is a minority phase if its smoothed ln C lies more than ``k`` robust sigmas
    from the median. Phases with fewer than ``min_frac`` of the pixels join the matrix.
    """
    lc = leak_basis(comp, smooth_px)
    v = np.isfinite(lc) if valid is None else (valid & np.isfinite(lc))
    med = float(np.median(lc[v]))
    s = 1.4826 * float(np.median(np.abs(lc[v] - med))) + 1e-12
    ph = np.zeros(comp.shape, np.int8)
    ph[lc < med - k * s] = 1
    ph[lc > med + k * s] = 2
    for c in (1, 2):
        if ((ph == c) & v).sum() < min_frac * v.sum():
            ph[ph == c] = 0
    return ph


def _quad_features(p, q):
    return np.stack([np.ones_like(p), p, q, p * p, p * q, q * q], -1)


@dataclass
class QuadrantModel:
    """Per-phase forward model of the normalised quadrant signals.

    ``s_i = Q_i / ΣQ = w_i0 + w_i1·p + w_i2·q + w_i3·p² + w_i4·p·q + w_i5·q²`` with
    ``(p, q)`` the surface slopes divided by ``scale``. This is the second-order
    expansion of ``I_i = η(Z)·(1 + k_i·(n·d_i) + k2_i·(n·d_i)²)`` + offset: η(Z)
    cancels in the ratio, while gain, offset, azimuth and tilt of each detector
    ``d_i`` (any swap or sign of the quadrant labels included) and the material's
    angular response sit in the fitted ``w``, one set per composition phase.
    """
    weights: dict  # phase -> (6, 4) array
    scale: float
    clip: float


def _norm_quads(qs):
    qs = [np.asarray(q, dtype=float) for q in qs]
    tot = qs[0] + qs[1] + qs[2] + qs[3]
    tot = np.where(np.abs(tot) > 1e-12 * np.nanmedian(np.abs(tot)), tot, np.nan)
    return np.stack([_fill(q / tot) for q in qs], -1)


def fit_quadrant_model(qs, gx: np.ndarray, gy: np.ndarray, phases: np.ndarray,
                       cal: np.ndarray, quadratic: bool = True, min_px: int = 2000,
                       max_px: int = 200_000, seed: int = 0) -> QuadrantModel:
    """Fit :class:`QuadrantModel` on the calibration pixels ``cal`` only.

    The fit runs in the forward direction (quadrant signal from AFM slope), so the
    quadrant noise sits in the regression target and does not bias the response.
    """
    s = _norm_quads(qs)
    m = cal & np.isfinite(gx) & np.isfinite(gy) & np.isfinite(s).all(-1)
    scale = float(np.std(np.r_[gx[m], gy[m]])) + 1e-12
    rng = np.random.default_rng(seed)
    ncol = 6 if quadratic else 3

    def fit(sel):
        idx = np.flatnonzero(sel)
        if idx.size > max_px:
            idx = rng.choice(idx, max_px, replace=False)
        F = _quad_features(gx.ravel()[idx] / scale, gy.ravel()[idx] / scale)[:, :ncol]
        w, *_ = np.linalg.lstsq(F, s.reshape(-1, 4)[idx], rcond=None)
        return np.vstack([w, np.zeros((6 - ncol, 4))])

    weights = {-1: fit(m)}
    for c in np.unique(phases[m]):
        if ((phases == c) & m).sum() >= min_px:
            weights[int(c)] = fit(m & (phases == c))
    g = np.r_[gx[m], gy[m]] / scale
    return QuadrantModel(weights, scale, float(np.percentile(np.abs(g), 99.9)) * 1.5)


def invert_quadrant_model(model: QuadrantModel, qs, phases: np.ndarray,
                          n_iter: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Per-pixel slopes ``(p, q)`` that best explain the four quadrant signals.

    Linear least-squares start, then Gauss-Newton steps on the quadratic terms.
    """
    s = _norm_quads(qs)
    P = np.zeros(phases.shape)
    Q = np.zeros(phases.shape)
    for c in np.unique(phases):
        sel = phases == c
        w = model.weights.get(int(c), model.weights[-1])
        y = s[sel] - w[0]
        B = w[1:3]  # (2, 4)
        pq = y @ B.T @ np.linalg.pinv(B @ B.T)
        for _ in range(n_iter if np.abs(w[3:]).max() > 0 else 0):
            p, q = pq[:, 0], pq[:, 1]
            f = _quad_features(p, q) @ w
            jp = w[1] + 2 * p[:, None] * w[3] + q[:, None] * w[4]  # (n, 4)
            jq = w[2] + p[:, None] * w[4] + 2 * q[:, None] * w[5]
            res = s[sel] - f
            a, b, d = (jp * jp).sum(1), (jp * jq).sum(1), (jq * jq).sum(1)
            u, v = (jp * res).sum(1), (jq * res).sum(1)
            det = a * d - b * b + 1e-12
            step = np.stack([(d * u - b * v) / det, (a * v - b * u) / det], -1)
            pq = np.clip(pq + step, -model.clip, model.clip)
        pq = np.clip(pq, -model.clip, model.clip)
        P[sel], Q[sel] = pq[:, 0], pq[:, 1]
    return P * model.scale, Q * model.scale


def _fit_bases(bases: list[np.ndarray], ref: np.ndarray, cal: np.ndarray,
               ridge: float = 1e-6) -> tuple[np.ndarray, np.ndarray]:
    """Least squares ``ref ≈ Σ c_k·basis_k + plane`` on ``cal``; full-field prediction."""
    A = _design(cal, *bases)
    sd = A.std(0)
    sd[sd == 0] = 1.0
    An = A / sd
    coef = np.linalg.solve(An.T @ An + ridge * len(An) * np.eye(An.shape[1]),
                           An.T @ ref[cal]) / sd
    ny, nx = cal.shape
    Y, X = np.mgrid[:ny, :nx].astype(float)
    pred = sum(c * b for c, b in zip(coef, bases)) + coef[-3] * X / nx + coef[-2] * Y / ny \
        + coef[-1]
    return pred, coef


def _insample_r(pred, ref, cal):
    a, b = plane_level(pred, cal)[cal], plane_level(ref, cal)[cal]
    return float(np.corrcoef(a, b)[0, 1])


_ORIENT4 = [(False, 1, 1), (False, 1, -1), (True, 1, 1), (True, 1, -1)]  # gain sign absorbs ±


class _Ctx:
    """Per-field cache of everything that does not depend on the AFM calibration half."""

    def __init__(self, dec, qs, z_afm, dx_nm, dy_nm):
        self.dec, self.qs, self.afm, self.dx, self.dy = dec, qs, z_afm, dx_nm, dy_nm
        self.ax, self.ay = _fill(dec.a_x), _fill(dec.a_y)
        self.lnc = leak_basis(dec.composition)
        self.phases = composition_phases(dec.composition)
        self.gx, self.gy = _afm_slopes(z_afm, dx_nm, dy_nm, sigma=1.5)
        self._z = {}
        self._spec = None
        self._sub = {}

    def smoothed(self, s: float) -> "_Ctx":
        """The same field with the BSD quadrants Gaussian-smoothed by ``s`` px (cached)."""
        if not s:
            return self
        if s not in self._sub:
            qs = [ndimage.gaussian_filter(np.nan_to_num(q, nan=np.nanmedian(q)), s)
                  for q in self.qs]
            sub = _Ctx(decompose(*qs), qs, self.afm, self.dx, self.dy)
            sub.gx, sub.gy = self.gx, self.gy
            self._sub[s] = sub
        return self._sub[s]

    def _fc(self, o, cutoff):
        """FC for any quadrant orientation and cutoff from 4 cached spectra."""
        if self._spec is None:
            self._spec = {(n, ax): sfft.fft2(_pad_odd(a, ax), workers=-1)
                          for n, a in (("x", self.ax), ("y", self.ay)) for ax in (0, 1)}
        swap, sx, sy = o
        P = sx * self._spec[("y" if swap else "x", 1)]
        Q = sy * self._spec[("x" if swap else "y", 0)]
        WX, WY = _freqs(P.shape, self.dx, self.dy)
        lam = 0.0 if not np.isfinite(cutoff) else (2 * np.pi / cutoff) ** 2
        den = WX ** 2 + WY ** 2 + lam
        den[0, 0] = den[0, 0] or 1.0
        Z = (-1j * WX * P - 1j * WY * Q) / den
        if not lam:
            Z[0, 0] = 0.0
        ny, nx = self.ax.shape
        return np.real(sfft.ifft2(Z, workers=-1))[:ny, :nx]

    def z(self, kind, o, cutoff=np.inf):
        key = (kind, o, cutoff)
        if key not in self._z:
            bx, by = _orient(self.ax, self.ay, o)
            if kind == "poisson":
                self._z[key] = poisson_integrate(bx, by, self.dx, self.dy)
            else:
                self._z[key] = self._fc(o, cutoff)
        return self._z[key]

    def oriented(self, kind, cal, extra=(), cutoff=np.inf):
        """Orientation picked by in-sample fit on the calibration half only."""
        best = None
        for o in _ORIENT4:
            pred, coef = _fit_bases([self.z(kind, o, cutoff), *extra], self.afm, cal)
            r = _insample_r(pred, self.afm, cal)
            if best is None or r > best[0]:
                best = (r, o, pred, coef)
        return best


def _m_fc(ctx, cal):
    r, o, pred, coef = ctx.oriented("fc", cal)
    return pred, {"orientation": o, "gain": float(coef[0])}


def _m_poisson(ctx, cal):
    r, o, pred, coef = ctx.oriented("poisson", cal)
    return pred, {"orientation": o, "gain": float(coef[0])}


def _m_tikhonov(ctx, cal):
    w = max(cal.shape) * max(ctx.dx, ctx.dy)
    best = None
    for f in (np.inf, 1.0, 0.5, 0.25):
        r, o, pred, coef = ctx.oriented("fc", cal, cutoff=w * f)
        if best is None or r > best[0]:
            best = (r, o, pred, coef, w * f)
    r, o, pred, coef, cut = best
    return pred, {"orientation": o, "gain": float(coef[0]), "cutoff_nm": float(cut)}


def _m_linear(ctx, cal):
    r, o, pred, coef = ctx.oriented("fc", cal, extra=(ctx.lnc,))
    return pred, {"orientation": o, "gain": float(coef[0]), "lnC_nm": float(coef[1])}


# Long-wavelength cutoff of the physics height (fraction of the field width), chosen per
# field. Slopes integrate small biases into a long-wavelength drift (on the fine polymer
# field the height above ~2.4 µm was anti-correlated with AFM), but where the slopes are
# accurate the long wavelengths are real relief (a fixed cutoff of 0.5 cut synthetic brass
# from r 0.989 to 0.934). So each calibration picks the cutoff by a 2-fold cross-check
# inside its own pixels (halves along x and y, each way round): no cutoff unless one
# predicts the other half better. Real package, 4 held-out halves (docs/HEIGHT_MODEL_
# TUNING.md): r brass 0.718 -> 0.760, polymer broad 0.688 -> 0.692, fine 0.315 -> 0.373;
# RMSE 22.4 -> 20.5, 29.2 -> 26.5, 12.34 -> 12.34 nm.
PHYSICS_CUTOFFS = (np.inf, 1.0, 0.5, 0.25)
CUTOFF_MARGIN = 0.0  # mean held-out r a cutoff must gain over none
_MIN_HALF_PX = 400


def _cal_halves(cal: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    ys, xs = np.where(cal)
    out = []
    for v, ax in ((xs, 1), (ys, 0)):
        a = np.zeros_like(cal)
        cut = int(np.median(v))
        if ax == 1:
            a[:, :cut] = True
        else:
            a[:cut, :] = True
        h1, h2 = cal & a, cal & ~a
        if h1.sum() >= _MIN_HALF_PX and h2.sum() >= _MIN_HALF_PX:
            out += [(h1, h2), (h2, h1)]
    return out


def _physics_pq(ctx, cal):
    model = fit_quadrant_model(ctx.qs, ctx.gx, ctx.gy, ctx.phases, cal)
    return invert_quadrant_model(model, ctx.qs, ctx.phases), model


# Stacking: the physics height and the plain Frankot-Chellappa height of the raw
# asymmetries fitted together (two gains + ln C + plane). The quadrant model is fitted
# to AFM slopes, so it suffers when those slopes are poor (AFM a few pixels off, a small
# or noisy AFM area, weak topographic contrast, a strong composition leak); the plain
# height does not depend on them. The stack is used only when the inner cross-check
# below scores it STACK_MARGIN above the physics height. Synthetic stress sweep (3
# families x 16 input changes x 2 seeds): 14 cases better, none worse (brass low relief
# r 0.865 -> 0.895, strong leak 0.894 -> 0.929, polymer 30 % AFM 0.957 -> 0.989);
# the real package is unchanged, because there the margin is not met.
STACK_MARGIN = 0.01


def _choose_cutoff(ctx, cal, extra=()) -> tuple[float, bool]:
    """Cutoff fraction and whether to stack, by mean held-out r over halves of ``cal``."""
    return _cutoff_scores(ctx, cal, extra)[:2]


def _cutoff_scores(ctx, cal, extra=()) -> tuple[float, bool, float]:
    """As ``_choose_cutoff``, plus the inner held-out r of the chosen configuration."""
    pairs = _cal_halves(cal & np.isfinite(ctx.afm))
    if not pairs:
        return np.inf, False, np.nan
    w = max(cal.shape) * max(ctx.dx, ctx.dy)
    nf = len(PHYSICS_CUTOFFS)
    score = np.zeros(2 * nf)
    for fit, test in pairs:
        (p, q), _ = _physics_pq(ctx, fit)
        o = ctx.oriented("fc", fit)[1]
        for k, f in enumerate(PHYSICS_CUTOFFS):
            z = frankot_chellappa_tikhonov(p, q, ctx.dx, ctx.dy, cutoff=w * f)
            zf = ctx.z("fc", o, w * f if np.isfinite(f) else np.inf)
            for j, bases in enumerate(([z], [z, zf])):
                pred, _ = _fit_bases([*bases, *extra], ctx.afm, fit)
                r = heldout_metrics(pred, ctx.afm, [test])["pearson_r"]
                score[j * nf + k] += -1.0 if r is None or not np.isfinite(r) else r
    score /= len(pairs)
    k = int(np.argmax(score[:nf]))
    if score[k] <= score[0] + CUTOFF_MARGIN:
        k = 0
    ks = nf + int(np.argmax(score[nf:]))
    if score[ks] > score[k] + STACK_MARGIN:
        return float(PHYSICS_CUTOFFS[ks - nf]), True, float(score[ks])
    return float(PHYSICS_CUTOFFS[k]), False, float(score[k])


# BSD smoothing before the quadrant model, chosen per field by the same inner cross-check.
# Per-pixel BSD noise is integrated into the height, and the real fields are noisy
# (Immerkaer noise estimate: signal-to-noise per pixel ~0.8 brass, ~0 polymer); but
# smoothing blurs sharp relief (synthetic Nb3Sn r 0.978 -> 0.841 at 3 px). Smoothing is
# used only when it beats none by SMOOTH_MARGIN in held-out r inside the calibration
# pixels. See docs/HEIGHT_MODEL_TUNING.md, "Noisy BSD".
SMOOTH_PX = (0.0, 1.5, 3.0)
SMOOTH_MARGIN = 0.01


def _choose_smoothing(ctx, cal, extra_of=lambda c: ()):
    """(context, cutoff, stack) of the smoothing with the best inner held-out r."""
    best = None
    for s in SMOOTH_PX:
        c = ctx.smoothed(s)
        f, stack, sc = _cutoff_scores(c, cal, extra_of(c))
        if not np.isfinite(sc):
            return c, f, stack, s
        if best is None:
            best = (sc, c, f, stack, s)
        elif sc > best[0] + (SMOOTH_MARGIN if best[4] == 0 else 0.0):
            best = (sc, c, f, stack, s)
    return best[1:]


def _physics_slopes(ctx, cal, extra=()):
    """Physics height, quadrant model, cutoff, and the extra stacked bases (may be [])."""
    f, stack = _choose_cutoff(ctx, cal, extra)
    (p, q), model = _physics_pq(ctx, cal)
    w = max(p.shape) * max(ctx.dx, ctx.dy)
    z = frankot_chellappa_tikhonov(p, q, ctx.dx, ctx.dy, cutoff=w * f)
    more = []
    if stack:
        o = ctx.oriented("fc", cal)[1]
        more = [ctx.z("fc", o, w * f if np.isfinite(f) else np.inf)]
    return z, model, f, more


def _m_physics(ctx, cal):
    z, model, f, more = _physics_slopes(ctx, cal)
    pred, coef = _fit_bases([z, *more], ctx.afm, cal)
    return pred, {"gain": float(coef[0]), "cutoff_frac": f, "stacked_fc": bool(more),
                  "phases": sorted(k for k in model.weights if k >= 0)}


def _m_physics_lnc(ctx, cal):
    c, f, stack, s = _choose_smoothing(ctx, cal, lambda c: (c.lnc,))
    (p, q), model = _physics_pq(c, cal)
    w = max(p.shape) * max(c.dx, c.dy)
    z = frankot_chellappa_tikhonov(p, q, c.dx, c.dy, cutoff=w * f)
    more = [c.z("fc", c.oriented("fc", cal)[1], w * f if np.isfinite(f) else np.inf)] \
        if stack else []
    bases = [z, *more, c.lnc]
    pred, coef = _fit_bases(bases, c.afm, cal)
    return pred, {"gain": float(coef[0]), "lnC_nm": float(coef[len(bases) - 1]),
                  "cutoff_frac": f, "stacked_fc": bool(more), "smooth_px": float(s),
                  "phases": sorted(k for k in model.weights if k >= 0)}


#: name -> (calibrate-and-predict function, description)
HEIGHT_METHODS = {
    "fc": (_m_fc, "Frankot-Chellappa, gain + plane"),
    "poisson": (_m_poisson, "DCT Poisson (Neumann), gain + plane"),
    "tikhonov": (_m_tikhonov, "Tikhonov-regularised Frankot-Chellappa, cutoff chosen on the "
                              "calibration half"),
    "linear": (_m_linear, "learned linear model: gain·z_FC + c·ln C + plane"),
    "physics": (_m_physics, "per-phase quadrant response model inverted for slopes, FC, gain"),
    "physics_lnC": (_m_physics_lnc, "per-phase quadrant response model + c·ln C; BSD "
                                   "smoothing, long-wavelength damping and stacking the "
                                   "plain FC height each used only when a cross-check "
                                   "inside the calibration pixels says so"),
}
DEFAULT_METHOD = "physics_lnC"


def heldout_benchmark(dec: BSDDecomposition, qs, z_afm: np.ndarray, mask: np.ndarray,
                      dx_nm: float, dy_nm: float, methods=None, default: str = DEFAULT_METHOD
                      ) -> tuple[dict, np.ndarray | None]:
    """Score every height method on spatially held-out AFM pixels.

    Two 2-fold splits (left/right and top/bottom at the median of the overlap); each
    split calibrates on one half and scores the other, then swaps. Every fitted
    parameter (orientation, gain, plane, ln C coefficient, Tikhonov cutoff, quadrant
    response) sees only the calibration half. The headline ``pearson_r`` /
    ``rmse_nm`` are the means over the two splits. Returns the metrics and the
    default method's map calibrated on the whole overlap.
    """
    import time

    ctx = _Ctx(dec, qs, z_afm, dx_nm, dy_nm)
    methods = list(methods or HEIGHT_METHODS)
    out = {}
    for name in methods:
        fn, desc = HEIGHT_METHODS[name]
        res = {"description": desc}
        for split, axis in (("left_right", 1), ("top_bottom", 0)):
            est = np.full(mask.shape, np.nan)
            tests, params = [], []
            for cal, test in spatial_folds(mask, axis):
                pred, par = fn(ctx, cal)
                est[test] = pred[test]
                tests.append(test)
                params.append(par)
            res[split] = heldout_metrics(est, z_afm, tests)
            res[split]["line_levelled_r"] = heldout_metrics(est, z_afm, tests,
                                                            line_level=True)["pearson_r"]
            res[split]["fold_params"] = params
        rs = [res[s]["pearson_r"] for s in ("left_right", "top_bottom")]
        es = [res[s]["rmse_nm"] for s in ("left_right", "top_bottom")]
        if None not in rs:
            res.update({"pearson_r": float(np.mean(rs)), "rmse_nm": float(np.mean(es)),
                        "afm_rms_nm": float(np.mean([res[s]["afm_rms_nm"] for s in
                                                     ("left_right", "top_bottom")]))})
        ctx._z.clear()  # runtime below includes integration from scratch
        ctx._spec = None
        ctx._sub.clear()
        t0 = time.perf_counter()
        fn(ctx, mask)
        res["runtime_ms_per_mpx"] = round((time.perf_counter() - t0) * 1e3 * 1e6 / mask.size, 1)
        out[name] = res
    full = None
    if default in HEIGHT_METHODS:
        full, par = HEIGHT_METHODS[default][0](ctx, mask)
        out["default"] = {"method": default, "params": par}
    return out, full


# =============================================================================
# Learned residual correction (ridge)
# =============================================================================

RIDGE_ALPHAS = (1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0)


def ridge_features(a_x: np.ndarray, a_y: np.ndarray, comp: np.ndarray,
                   base: np.ndarray) -> np.ndarray:
    """Standardised multiscale features for the residual ``z_AFM - base``.

    Oriented asymmetries, ln C, |grad ln C| and asymmetry magnitude at four scales, plus
    the base height and the curvature of ln C (23 channels).
    """
    ax, ay, lnc, b = _fill(a_x), _fill(a_y), _fill(leak_basis(comp)), _fill(base)
    b = (b - np.mean(b)) / (np.std(b) + 1e-12)
    chans = []
    for s in (0.0, 1.0, 3.0, 8.0):
        f = (lambda a, s=s: ndimage.gaussian_filter(a, s)) if s else (lambda a: a)
        lx, ly = np.gradient(f(lnc))
        chans += [f(ax), f(ay), f(lnc), np.hypot(lx, ly), f(np.hypot(ax, ay))]
    chans += [b, ndimage.gaussian_filter(b, 3.0),
              ndimage.laplace(ndimage.gaussian_filter(lnc, 1.0))]
    F = np.stack(chans, 0)
    mu = F.reshape(F.shape[0], -1).mean(1)[:, None, None]
    sd = F.reshape(F.shape[0], -1).std(1)[:, None, None] + 1e-12
    return (F - mu) / sd


def _ridge_solve(X: np.ndarray, y: np.ndarray, alpha: float) -> np.ndarray:
    """Ridge with an unpenalised intercept (last coefficient)."""
    xm, ym = X.mean(0), y.mean()
    Xc = X - xm
    w = np.linalg.solve(Xc.T @ Xc + alpha * len(y) * np.eye(X.shape[1]), Xc.T @ (y - ym))
    return np.r_[w, ym - xm @ w]


def _level_rmse(p: np.ndarray, z: np.ndarray, m: np.ndarray) -> float:
    d = plane_level(p, m)[m] - plane_level(z, m)[m]
    return float(np.sqrt(np.mean(d ** 2)))


def fit_ridge_residual(F: np.ndarray, residual: np.ndarray, base: np.ndarray,
                       z_afm: np.ndarray, fit: np.ndarray, val: np.ndarray,
                       max_px: int = 60000, seed: int = 0) -> dict:
    """Ridge model of the residual, with its strength and a shrink factor chosen on ``val``.

    The ridge penalty is picked from :data:`RIDGE_ALPHAS` and the correction is then
    scaled by ``shrink`` in [0, 1], both by plane-levelled RMSE on the validation pixels.
    A correction that does not help on ``val`` gets ``shrink = 0``.
    """
    rng = np.random.default_rng(seed)
    ys, xs = np.where(fit & np.isfinite(residual))
    if ys.size > max_px:
        i = rng.choice(ys.size, max_px, replace=False)
        ys, xs = ys[i], xs[i]
    X, y = F[:, ys, xs].T, residual[ys, xs]
    flat = F.reshape(F.shape[0], -1).T
    vm = val & np.isfinite(z_afm) & np.isfinite(base)
    best = None
    for a in RIDGE_ALPHAS:
        w = _ridge_solve(X, y, a)
        corr = (flat @ w[:-1] + w[-1]).reshape(base.shape)
        for k in np.linspace(0, 1, 11):
            e = _level_rmse(base + k * corr, z_afm, vm)
            if best is None or e < best[0] - 1e-9:
                best = (e, a, float(k), w)
    _, a, k, w = best
    return {"alpha": a, "shrink": k, "weights": w}


def _apply_ridge(F: np.ndarray, model: dict) -> np.ndarray:
    w = model["weights"]
    flat = F.reshape(F.shape[0], -1).T
    return model["shrink"] * (flat @ w[:-1] + w[-1]).reshape(F.shape[1:])


def footprint_folds(mask: np.ndarray) -> list[tuple[str, np.ndarray, np.ndarray, str]]:
    """Held-out halves of the AFM footprint (its bounding box), both ways, along x and y.

    Returns ``(name, train, test, axis)``. Splitting the footprint rather than the image
    keeps the halves balanced when the AFM covers only part of the SEM field.
    """
    ys, xs = np.where(mask)
    xm, ym = (xs.min() + xs.max() + 1) // 2, (ys.min() + ys.max() + 1) // 2
    left = np.zeros_like(mask)
    left[:, :xm] = True
    top = np.zeros_like(mask)
    top[:ym, :] = True
    a, b, c, d = left & mask, ~left & mask, top & mask, ~top & mask
    return [("left->right", a, b, "x"), ("right->left", b, a, "x"),
            ("top->bottom", c, d, "y"), ("bottom->top", d, c, "y")]


def _validation_strip(train: np.ndarray, test: np.ndarray, axis: str
                      ) -> tuple[np.ndarray, np.ndarray]:
    """Split ``train`` into fit and the quarter-width strip nearest the held-out half."""
    ax = 0 if axis == "x" else 1  # collapse rows (x) or columns (y)
    idx = np.where(train.any(ax))[0]
    lo, hi = idx.min(), idx.max() + 1
    w = max((hi - lo) // 4, 1)
    t = np.where(test.any(ax))[0]
    cut = slice(hi - w, hi) if t.mean() > (lo + hi) / 2 else slice(lo, lo + w)
    val = np.zeros_like(train)
    if axis == "x":
        val[:, cut] = train[:, cut]
    else:
        val[cut, :] = train[cut, :]
    return train & ~val, val


# =============================================================================
# Residual analysis
# =============================================================================

def geometry_composition_residual(z_bsd: np.ndarray, z_afm: np.ndarray, comp: np.ndarray,
                                  mask: np.ndarray, noise_nm: float | None = None,
                                  smooth_px: float = 1.5) -> dict:
    """Split ``z_BSD - z_AFM`` into a composition-explained part and the rest."""
    m = mask & np.isfinite(z_bsd) & np.isfinite(z_afm) & np.isfinite(comp)
    b = plane_level(z_afm, m)
    c = ndimage.gaussian_filter(_fill(comp), smooth_px)
    cn = (c - np.mean(c[m])) / (np.std(c[m]) + 1e-12)
    # Both heights carry an arbitrary plane (integration constant, sample tilt). Fit
    # the plane and the composition-locked false height *jointly*: levelling first
    # would absorb part of a Z step that spans the field.
    ny, nx = z_bsd.shape
    Y, X = np.mgrid[:ny, :nx].astype(float)
    d = z_bsd - z_afm
    A = np.stack([cn[m], X[m], Y[m], np.ones(m.sum())], -1)
    coef, *_ = np.linalg.lstsq(A, d[m], rcond=None)
    plane = coef[1] * X + coef[2] * Y + coef[3]
    r = np.where(m, d - plane, np.nan)
    zbias = np.where(m, coef[0] * cn, np.nan)
    r_topo = r - zbias
    var_r = float(np.nanvar(r))
    explained = 1 - float(np.nanvar(r_topo)) / var_r if var_r > 0 else 0.0
    if noise_nm is None:  # robust high-frequency noise estimate of AFM
        hf = b - ndimage.gaussian_filter(_fill(b), 1.0)
        noise_nm = float(1.4826 * np.median(np.abs(hf[m] - np.median(hf[m]))))
    tau = max(3 * noise_nm, 0.15 * float(np.std(b[m])))
    rs = ndimage.gaussian_filter(_fill(r), smooth_px)
    zbs = ndimage.gaussian_filter(_fill(zbias), smooth_px)
    cls = np.zeros(r.shape, np.int8)
    big = np.abs(rs) >= tau
    zb = big & (np.abs(zbs) >= 0.5 * np.abs(rs)) & (np.sign(zbs) == np.sign(rs))
    cls[big & ~zb] = 2
    cls[zb] = 1
    cls[~m] = -1
    n = max(m.sum(), 1)
    return {"residual_nm": r, "z_bias_nm": zbias, "residual_topo_nm": r_topo, "class_map": cls,
            "threshold_nm": float(tau), "noise_nm": float(noise_nm),
            "z_bias_coeff_nm_per_sigma": float(coef[0]),
            "residual_variance_explained_by_composition": float(np.clip(explained, 0, 1)),
            "fractions": {CLASS_LABELS[k]: float(((cls == k) & m).sum() / n) for k in (0, 1, 2)}}


# =============================================================================
# Benchmark on an aligned stack
# =============================================================================

@dataclass
class BSDBenchmark:
    status: str
    field_id: str
    dx_um: float = 0.0
    dy_um: float = 0.0
    composition: np.ndarray | None = None
    z_bsd_nm: np.ndarray | None = None
    z_bsd_poisson_nm: np.ndarray | None = None
    z_bsd_corrected_nm: np.ndarray | None = None  # gain + Z-leak corrected (if it helps)
    z_bsd_best_nm: np.ndarray | None = None  # default held-out method, calibrated on all AFM
    z_bsd_ridge_nm: np.ndarray | None = None  # + learned ridge residual (if it helps)
    z_afm_nm: np.ndarray | None = None
    residual: dict = field(default_factory=dict)
    metrics: dict = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    def summary(self) -> dict:
        res = {k: v for k, v in self.residual.items() if not isinstance(v, np.ndarray)}
        return {"status": self.status, "field_id": self.field_id, "metrics": self.metrics,
                "residual": res, "notes": self.notes}


def _quads(stack: AlignedStack) -> list[str] | None:
    names = [f"BSD_Q{i}" for i in range(1, 5)]
    if stack.has(*names):
        return names
    for fid in set(stack.source_field.values()):
        alt = [f"BSD_Q{i}@{fid}" for i in range(1, 5)]
        if stack.has(*alt):
            return alt
    return None


def _afm_layer(stack: AlignedStack) -> str | None:
    for n in ("AFM_height", "contact_height", "FIRE_height"):
        if n in stack.layers:
            return n
    cands = [n for n in stack.layers if n.startswith("AFM_height@")]
    return cands[0] if cands else None


def _to_nm(stack: AlignedStack, name: str) -> np.ndarray:
    from .data_loader import convert_length, is_length_unit

    u = stack.units.get(name)
    a = stack.layers[name]
    if u and is_length_unit(u):
        return convert_length(a, u, "nm")
    return a  # unknown units: assume nm (noted by caller)


def _choose_flat_field(raw, stack: AlignedStack, afm: str | None) -> dict | None:
    """Shading degree with the lowest 2-fold (left/right) held-out RMSE against AFM.

    Same protocol as ``cross_validated``: gain fitted on one half of the AFM overlap and
    scored on the other, both ways round. A correction must beat "none" by 2 %.
    """
    if afm is None or len(FLAT_FIELD_DEGREES) < 2:
        return None
    z_afm = _to_nm(stack, afm)
    dx_nm, dy_nm = stack.grid.dx * 1e3, stack.grid.dy * 1e3
    scores = {}
    gx, gy = _afm_slopes(z_afm, dx_nm, dy_nm)
    for d in FLAT_FIELD_DEGREES:
        flat = flat_field(raw, d)
        best_s = None
        # each degree is scored at its best BSD smoothing: on very noisy BSD the plain
        # height is mostly integrated noise, and a shading fit then wins by chance
        # (synthetic polymer, 10x noise: degree 1 picked, held-out r 0.00 instead of 0.71)
        for s in SMOOTH_PX:
            qs = flat if not s else [ndimage.gaussian_filter(
                np.nan_to_num(q, nan=np.nanmedian(q)), s) for q in flat]
            dec = decompose(*qs)
            mask = np.isfinite(dec.a_x) & np.isfinite(dec.a_y) & np.isfinite(z_afm)
            if mask.mean() < 0.05:
                return None
            o, _ = best_orientation(dec.a_x, dec.a_y, gx, gy, mask)
            z1 = frankot_chellappa(*_orient(dec.a_x, dec.a_y, o), dx_nm, dy_nm)
            half = spatial_folds(mask, 1)[0][1] | ~mask
            g_l, g_r = (calibrate_gain(z1, z_afm, mask & half),
                        calibrate_gain(z1, z_afm, mask & ~half))
            cv = heldout_metrics(np.where(half, g_r * z1, g_l * z1), z_afm,
                                 [mask & half, mask & ~half])["rmse_nm"]
            if cv is not None and (best_s is None or cv < best_s):
                best_s = cv
        scores[d] = best_s
    if scores.get(None) is None:
        return None
    best = min((d for d in scores if scores[d] is not None), key=lambda d: scores[d])
    if best is not None and scores[best] > 0.98 * scores[None]:
        best = None
    return {"degree": best, "cv_rmse_nm": {str(k): (round(v, 4) if v is not None else None)
                                            for k, v in scores.items()},
            "method": "per-quadrant polynomial shading, chosen by 2-fold spatial CV"}


#: a residual shading correction must cut the held-out RMSE by this fraction on both splits
BOWL_MIN_GAIN = 0.05
#: ... and the AFM overlap must cover at least this share of the BSD field it is applied to
BOWL_MIN_OVERLAP = 0.5


def afm_bowl_correction(z1: np.ndarray, z_afm: np.ndarray, mask: np.ndarray,
                        valid: np.ndarray, degree: int = 2) -> dict:
    """Residual detector shading, referenced to AFM and kept only if it generalises.

    Over a small field the flat field cannot tell detector vignetting from a real
    sample bowl, so a quadratic error can survive it. AFM measures the real bowl, so a
    low-order polynomial fitted to ``AFM - g·z_BSD`` is the detector part. It is fitted
    on one half of the AFM overlap and scored on the other (left/right and top/bottom,
    both ways round, gain refitted on each calibration half), and kept only if it cuts
    the held-out RMSE by :data:`BOWL_MIN_GAIN` on both splits and the overlap covers at
    least :data:`BOWL_MIN_OVERLAP` of the field (beyond that the polynomial would be
    extrapolated untested). Returns the decision, the scores and, if kept, ``shade``:
    the polynomial fitted on the whole overlap jointly with the gain ``gain``; the
    corrected height is ``gain·z1 + shade``.
    """
    A = _poly_design(z1.shape, degree)
    splits = {}
    for axis, name in ((1, "left_right"), (0, "top_bottom")):
        half = spatial_folds(mask, axis)[0][1] | ~mask
        H = [mask & half, mask & ~half]
        base, corr = np.zeros_like(z1), np.zeros_like(z1)
        for cal, tst in ((H[0], H[1]), (H[1], H[0])):
            g = calibrate_gain(z1, z_afm, cal)
            gj, c = _joint_gain_poly(z1, z_afm, A, cal)
            base[tst] = (g * z1)[tst]
            corr[tst] = (gj * z1 + A @ c)[tst]
        mb, mc = heldout_metrics(base, z_afm, H), heldout_metrics(corr, z_afm, H)
        splits[name] = {"rmse_nm": [round(mb["rmse_nm"], 4), round(mc["rmse_nm"], 4)],
                        "pearson_r": [round(mb["pearson_r"], 4), round(mc["pearson_r"], 4)]}
    overlap = float(mask.sum() / max(valid.sum(), 1))
    keep = overlap >= BOWL_MIN_OVERLAP and all(
        v["rmse_nm"][1] < (1 - BOWL_MIN_GAIN) * v["rmse_nm"][0] for v in splits.values())
    out = {"kept": bool(keep), "degree": degree, "overlap_fraction": round(overlap, 3),
           "held_out": splits,
           "rule": f"kept if held-out RMSE drops > {BOWL_MIN_GAIN:.0%} on both splits and "
                   f"AFM covers >= {BOWL_MIN_OVERLAP:.0%} of the field",
           "shade": None}
    if keep:
        gj, c = _joint_gain_poly(z1, z_afm, A, mask)
        out["shade"], out["gain"] = A @ c, gj
    return out


def _joint_gain_poly(z1, z_afm, A, m):
    """Least squares ``z_AFM ≈ g·z1 + A·c`` (gain and polynomial together: fitting the
    gain first would let the uncorrected bowl bias it)."""
    m = m & np.isfinite(z1) & np.isfinite(z_afm)
    X = np.column_stack([z1[m], A[m]])
    coef = np.linalg.lstsq(X, z_afm[m], rcond=None)[0]
    return float(coef[0]), coef[1:]


# Height calibration carried to a field without AFM. The plain model gain·z_FC + c·ln C
# (+ plane) is fitted on a field with AFM and applied to another field of the same sample
# and instrument, giving height in nm there. On the real polymer, broad -> fine: RMSE
# 12.09 nm against 11.83 with fine's own AFM and 13.34 for no height (AFM rms); fine ->
# broad: 32.77 against 31.53 and 45.42. So it recovers 83-90 % of what the field's own AFM
# would. The ln C coefficient carries most of it (-417 vs -421 nm per unit ln C on the two
# fields); the slope gain alone does not transfer (r ~ 0). docs/HEIGHT_MODEL_TUNING.md.
def _plain_ctx(dec, quads, dx_nm, dy_nm, z_afm=None):
    z = np.zeros(dec.a_x.shape) if z_afm is None else z_afm
    return _Ctx(dec, quads, z, dx_nm, dy_nm)


def transfer_calibration(dec, quads, z_afm, mask, dx_nm, dy_nm) -> dict:
    """Fit gain·z_FC + c·ln C + plane on ``mask``: the part of the height model that can be
    carried to another field of the same sample (no per-field quadrant model)."""
    ctx = _plain_ctx(dec, quads, dx_nm, dy_nm, np.where(mask, z_afm, np.nan))
    r, o, pred, coef = ctx.oriented("fc", mask, extra=(ctx.lnc,))
    return {"orientation": [bool(o[0]), int(o[1]), int(o[2])], "gain": float(coef[0]),
            "lnC_nm": float(coef[1]), "insample_r": round(float(r), 4)}


def apply_transfer_calibration(dec, quads, cal: dict, dx_nm, dy_nm) -> np.ndarray:
    """Height in nm on a field without AFM from another field's ``transfer_calibration``
    (plane-levelled: the plane is the one thing that cannot be carried)."""
    ctx = _plain_ctx(dec, quads, dx_nm, dy_nm)
    o = tuple(cal["orientation"])
    z = cal["gain"] * ctx.z("fc", o) + cal["lnC_nm"] * ctx.lnc
    return plane_level(z, np.isfinite(z))


# Quadrant orientation of the FusionScope BSD detector, learned on every package field with
# AFM overlap (brass, polymer broad and fine): all three give sign_x = sign_y = -1, and the
# best-correlated one (brass, slope r 0.31) has no axis swap. Without AFM the default
# (False, 1, 1) turns the polymer height upside down (held-out r -0.49 broad, -0.28 fine,
# against +0.49 and +0.28 with this prior, equal to the polymer's own AFM orientation).
FUSIONSCOPE_QUADRANT_ORIENTATION = (False, -1, -1)


# Residual AFM-to-BSD misalignment (sub-pixel shift and a small rotation) left after the
# registration step. The plain calibrated height (gain * Frankot-Chellappa + ln C) is fitted
# on the overlap, the AFM is warped rigidly to maximise its correlation with that height,
# and the fit is repeated once. Kept only when the correlation gain is clear.
AFM_REFINE = True
AFM_REFINE_MAX_PX = 3.0
AFM_REFINE_MAX_DEG = 2.0
AFM_REFINE_MIN_GAIN = 0.003


def _warp_rigid(a, valid, dy, dx, deg):
    """Rotate about the centre by ``deg`` and shift by (dy, dx) px; NaN where unsupported."""
    t = np.deg2rad(deg)
    R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    c = (np.array(a.shape) - 1) / 2.0
    off = c - R @ c - R @ np.array([dy, dx])
    f = ndimage.affine_transform(np.where(valid, a, 0.0), R, offset=off, order=1, cval=0.0)
    w = ndimage.affine_transform(valid.astype(float), R, offset=off, order=1, cval=0.0)
    return np.where(w > 0.999, f / np.maximum(w, 1e-12), np.nan)


def _plane_corr(a, b, m):
    m = m & np.isfinite(a) & np.isfinite(b)
    if m.sum() < 200:
        return -1.0
    pa, pb = plane_level(a, m)[m], plane_level(b, m)[m]
    return float(np.corrcoef(pa, pb)[0, 1])


def refine_afm_alignment(dec, quads, z_afm, valid, dx_nm, dy_nm):
    """Warp the AFM by the rigid shift + rotation that best matches the BSD height.

    Returns ``(z_afm_warped, info)``; the AFM is returned unchanged when the gain in
    correlation is below :data:`AFM_REFINE_MIN_GAIN` or the fit hits its bounds.
    """
    from scipy import optimize
    good = valid & np.isfinite(z_afm)
    if good.sum() < 500:
        return z_afm, {"applied": False, "reason": "overlap too small"}
    p = np.zeros(3)
    z_cur = z_afm
    r0 = None
    for _ in range(2):
        m = valid & np.isfinite(z_cur)
        ctx = _plain_ctx(dec, quads, dx_nm, dy_nm, np.where(m, z_cur, np.nan))
        _, o, _, coef = ctx.oriented("fc", m, extra=(ctx.lnc,))
        proxy = coef[0] * ctx.z("fc", o) + coef[1] * ctx.lnc
        core = ndimage.binary_erosion(good, iterations=int(AFM_REFINE_MAX_PX) + 2)
        if core.sum() < 500:
            core = good
        if r0 is None:
            r0 = _plane_corr(proxy, z_afm, core)
        def f(v):
            over = max(np.max(np.abs(v[:2])) - AFM_REFINE_MAX_PX, abs(v[2]) - AFM_REFINE_MAX_DEG)
            if over > 0:  # stay inside the bounds: a residual misalignment is small
                return 1.0 + over
            return -_plane_corr(proxy, _warp_rigid(z_afm, good, *v), core)
        best = min(((float(f(np.r_[a, b, 0.0])), np.r_[a, b, 0.0])
                    for a in (-2, -1, 0, 1, 2) for b in (-2, -1, 0, 1, 2)),
                   key=lambda t: t[0])[1]
        x0 = best if f(best) < f(p) else p
        res = optimize.minimize(f, x0, method="Nelder-Mead",
                                options={"xatol": 0.02, "fatol": 1e-5, "initial_simplex":
                                         x0 + np.array([[0, 0, 0], [0.5, 0, 0], [0, 0.5, 0],
                                                        [0, 0, 0.5]])})
        p = res.x
        z_cur = _warp_rigid(z_afm, good, *p)
    r1 = _plane_corr(proxy, z_cur, core)
    info = {"shift_px": [round(float(p[0]), 3), round(float(p[1]), 3)],
            "rotation_deg": round(float(p[2]), 3),
            "corr_before": round(r0, 4), "corr_after": round(r1, 4)}
    # an optimum at the edge of the bounds means the true match lies outside them (real
    # brass: 2.9 px and 2.0 deg there, held-out r 0.76 -> 0.57), so it is not trusted
    inside = (np.all(np.abs(p[:2]) <= 0.9 * AFM_REFINE_MAX_PX)
              and abs(p[2]) <= 0.9 * AFM_REFINE_MAX_DEG)
    ok = inside and r1 - r0 >= AFM_REFINE_MIN_GAIN
    if not inside:
        info["reason"] = "optimum at the bounds"
    info["applied"] = bool(ok)
    return (z_cur if ok else z_afm), info


def run_bsd_benchmark(stack: AlignedStack, gain: float | None = None,
                      integrator: str = "frankot_chellappa",
                      height_methods: list[str] | tuple | None = ("fc", DEFAULT_METHOD),
                      default_method: str = DEFAULT_METHOD,
                      ridge_correction: bool = False,
                      orientation_prior: dict | None = None,
                      height_prior: dict | None = None) -> BSDBenchmark:
    """BSD composition/height reconstruction and AFM benchmark on one aligned stack.

    ``height_methods`` are scored on spatially held-out AFM pixels
    (:func:`heldout_benchmark`); ``None`` runs every method in :data:`HEIGHT_METHODS`.
    The ``default_method`` map calibrated on the whole overlap is ``z_bsd_best_nm``.

    ``ridge_correction`` adds a learned ridge model of the residual ``AFM - z_default``
    (the ``default_method`` map) on multiscale features (:func:`ridge_features`). It is
    cross-validated on 4 halves of the AFM footprint (:func:`footprint_folds`) and kept
    only if it improves both the mean held-out RMSE and r of that map on the same folds.
    Tuned on the real package (docs/HEIGHT_MODEL_TUNING.md), it helps the broad PS/LDPE
    polymer field and not brass or the fine polymer field, so the pipeline enables it
    for broad polymer fields only.

    ``orientation_prior`` (``{"orientation": (swap, sx, sy), "source": str}``) sets the
    quadrant orientation when the field has no AFM to choose it: the orientation is a
    property of the detector, so one learned on another field of the same instrument
    keeps the height the right way up. With AFM the field's own choice is used.

    ``height_prior`` (``{"calibration": transfer_calibration(...), "source": str}``) gives a
    field without AFM a height in nm (``z_bsd_best_nm``) from another field's calibration.
    Fields with AFM store theirs in ``metrics["transfer_calibration"]``.
    """
    q = _quads(stack)
    bm = BSDBenchmark("ok", stack.field_id, stack.grid.dx, stack.grid.dy)
    if q is None:
        bm.status = "no 4-quadrant BSD in this field"
        if "BSD_height" in stack.layers:
            bm.notes.append("only a saved BSD height reconstruction is available")
        return bm
    raw = [stack.layers[n] for n in q]
    afm = _afm_layer(stack)
    flat = _choose_flat_field(raw, stack, afm)
    if flat is not None:
        bm.metrics["flat_field"] = flat
        if flat["degree"] is not None:
            bm.notes.append(f"BSD quadrant shading removed (degree {flat['degree']}): it "
                            "lowers the cross-validated height error against AFM")
    quads = flat_field(raw, flat["degree"]) if flat else raw
    dec = decompose(*quads)
    bm.composition = dec.composition
    valid_q = np.isfinite(dec.a_x) & np.isfinite(dec.a_y)
    dx_nm, dy_nm = stack.grid.dx * 1e3, stack.grid.dy * 1e3

    # composition vs EDS
    eds_corr = {}
    for n in stack.by_modality(Modality.EDS):
        e = stack.layers[n]
        m = valid_q & np.isfinite(e)
        if m.sum() > 100 and np.std(e[m]) > 0:
            cs = ndimage.gaussian_filter(_fill(dec.composition), 2.0)
            es = ndimage.gaussian_filter(_fill(e), 1.0)
            eds_corr[n] = round(float(np.corrcoef(cs[m], es[m])[0, 1]), 4)
    bm.metrics["composition_vs_eds_pearson"] = eds_corr
    if "BSD_composition" in stack.layers:
        v = stack.layers["BSD_composition"]
        m = valid_q & np.isfinite(v)
        bm.metrics["composition_vs_saved_reconstruction_pearson"] = round(
            float(np.corrcoef(dec.composition[m], v[m])[0, 1]), 4)

    orientation, gain_mode = (False, 1, 1), "default"
    leak = None  # (g, c) of the joint gain + Z-leak fit, when it survives CV
    bowl = None  # AFM-referenced residual shading (afm_bowl_correction), when tested
    if afm is None:
        bm.status = "no AFM overlap: BSD height not benchmarked"
        g = gain if gain is not None else 1.0
        bm.notes.append("gain unknown without AFM: BSD height is relative (shape only)")
        if orientation_prior is not None:
            orientation = tuple(orientation_prior["orientation"])
            src = orientation_prior.get("source", "another field")
            bm.metrics["quadrant_orientation"] = {
                "swap_xy": orientation[0], "sign_x": orientation[1], "sign_y": orientation[2],
                "source": src}
            bm.notes.append(f"quadrant orientation {orientation} taken from {src}: no AFM "
                            "here to choose it, and it decides whether the height is up or down")
        if height_prior is not None:
            cal, src = height_prior["calibration"], height_prior.get("source", "another field")
            z = apply_transfer_calibration(dec, quads, cal, dx_nm, dy_nm)
            bm.z_bsd_best_nm = np.where(valid_q, z, np.nan)
            bm.metrics["height_from_other_field"] = {**cal, "source": src}
            bm.notes.append(f"BSD height in nm from the calibration of {src} (gain "
                            f"{cal['gain']:.3g}, {cal['lnC_nm']:.3g} nm per unit ln C): no AFM "
                            "here. On the real polymer this recovered 83-90 % of the error "
                            "reduction the field's own AFM gives; the overall tilt is unknown")
    else:
        if stack.units.get(afm) is None:
            bm.notes.append(f"{afm} units unknown; assumed nm")
        z_afm = _to_nm(stack, afm)
        if AFM_REFINE:
            z_afm, info = refine_afm_alignment(dec, quads, z_afm, valid_q, dx_nm, dy_nm)
            bm.metrics["afm_fine_alignment"] = info
            if info.get("applied"):
                bm.notes.append(
                    f"AFM re-aligned to the BSD height by {info['shift_px']} px and "
                    f"{info['rotation_deg']} deg (height correlation {info['corr_before']} -> "
                    f"{info['corr_after']})")
        mask = valid_q & np.isfinite(z_afm)
        if mask.mean() < 0.05:
            bm.status = "AFM and BSD overlap < 5 %"
            return bm
        bm.z_afm_nm = np.where(mask, z_afm, np.nan)
        gx, gy = _afm_slopes(z_afm, dx_nm, dy_nm)
        orientation, score = best_orientation(dec.a_x, dec.a_y, gx, gy, mask)
        bm.metrics["quadrant_orientation"] = {"swap_xy": orientation[0],
                                              "sign_x": orientation[1], "sign_y": orientation[2],
                                              "slope_correlation": round(score, 4)}
        if orientation != (False, 1, 1):
            bm.notes.append(f"quadrant axes re-assigned {orientation} to match AFM slopes "
                            "(check detector orientation metadata)")
        ax, ay = _orient(dec.a_x, dec.a_y, orientation)
        if gain is None:
            # 2-fold spatial cross-validation: left/right halves
            z1 = frankot_chellappa(ax, ay, dx_nm, dy_nm)
            # balanced split at the median column of the overlap (not the array
            # middle); each scored half is plane-levelled on its own pixels
            half = spatial_folds(mask, 1)[0][1] | ~mask
            halves = [mask & half, mask & ~half]
            g_l = calibrate_gain(z1, z_afm, mask & half)
            g_r = calibrate_gain(z1, z_afm, mask & ~half)
            g = calibrate_gain(z1, z_afm, mask)
            gain_mode = "AFM-calibrated (2-fold CV)"
            cv = heldout_metrics(np.where(half, g_r * z1, g_l * z1), z_afm, halves, ssim=True)
            bm.metrics["cross_validated"] = cv
            bm.metrics["gain_fold_spread"] = round(abs(g_l - g_r) / (abs(g) + 1e-30), 4)
            # Z-leak correction: the same 2-fold CV decides whether it is kept
            lb = leak_basis(dec.composition)
            (gl, cl), (gr, cr) = (calibrate_gain_leak(z1, z_afm, lb, mask & half),
                                  calibrate_gain_leak(z1, z_afm, lb, mask & ~half))
            cv_leak = heldout_metrics(np.where(half, gr * z1 + cr * lb, gl * z1 + cl * lb),
                                      z_afm, halves, ssim=True)
            bm.metrics["z_leak_corrected_cv"] = cv_leak
            if (cv_leak["rmse_nm"] is not None and cv["rmse_nm"] is not None
                    and cv_leak["rmse_nm"] < 0.95 * cv["rmse_nm"]):
                leak = calibrate_gain_leak(z1, z_afm, lb, mask)
            # every method on spatially held-out pixels (two 2-fold splits)
            methods = list(dict.fromkeys(list(height_methods or HEIGHT_METHODS)
                                         + [default_method]))
            ho, best = heldout_benchmark(dec, quads,
                                         np.where(mask, z_afm, np.nan), mask, dx_nm, dy_nm,
                                         methods=methods, default=default_method)
            bm.metrics["held_out"] = ho
            d = ho[default_method]
            bm.metrics["held_out_default"] = {
                "method": default_method, "description": d["description"],
                "pearson_r": d.get("pearson_r"), "rmse_nm": d.get("rmse_nm"),
                "afm_rms_nm": d.get("afm_rms_nm"),
                "r_left_right": d["left_right"]["pearson_r"],
                "r_top_bottom": d["top_bottom"]["pearson_r"],
                "protocol": "2-fold spatial CV, left/right and top/bottom at the median of "
                            "the overlap; every parameter fitted on the calibration half; "
                            "each scored half plane-levelled; mean of the two splits"}
            bm.z_bsd_best_nm = np.where(valid_q, best, np.nan) if best is not None else None
            bm.metrics["transfer_calibration"] = transfer_calibration(
                dec, quads, z_afm, mask, dx_nm, dy_nm)
            par = ho.get("default", {}).get("params", {})
            if "orientation" in par:  # chosen by height-domain fit; gain sign fixes ±
                sw, sx, sy = par["orientation"]
                sg = 1 if par.get("gain", 1.0) >= 0 else -1
                bm.metrics["quadrant_orientation"]["height_fit_choice"] = {
                    "swap_xy": sw, "sign_x": sx * sg, "sign_y": sy * sg}
            bowl = afm_bowl_correction(z1, z_afm, mask, valid_q)
            if ridge_correction:
                _ridge_benchmark(bm, dec, quads, ax, ay,
                                 np.where(mask, z_afm, np.nan), mask, dx_nm, dy_nm,
                                 default_method)
        else:
            g, gain_mode = gain, "user-supplied"
    ax, ay = _orient(dec.a_x, dec.a_y, orientation)
    integ = frankot_chellappa if integrator == "frankot_chellappa" else poisson_integrate
    bm.z_bsd_nm = np.where(valid_q, integ(g * ax, g * ay, dx_nm, dy_nm), np.nan)
    bm.z_bsd_poisson_nm = np.where(valid_q, poisson_integrate(g * ax, g * ay, dx_nm, dy_nm),
                                   np.nan)
    if bowl is not None:
        shade, gj = bowl.pop("shade"), bowl.pop("gain", None)
        bm.metrics["afm_referenced_shading"] = {**bowl, "gain": gj}
        if shade is not None:
            k = gj / g if g else 1.0  # both maps are linear in the gain
            bm.z_bsd_nm = k * bm.z_bsd_nm + shade
            bm.z_bsd_poisson_nm = k * bm.z_bsd_poisson_nm + shade
            bm.notes.append("residual detector shading removed against AFM (quadratic in "
                            "AFM - BSD height): it cuts the held-out RMSE on both splits")
    bm.metrics.update({"gain": g, "gain_mode": gain_mode, "integrator": integrator})
    if leak is not None:
        z1 = integ(ax, ay, dx_nm, dy_nm)
        lb = leak_basis(dec.composition)
        bm.z_bsd_corrected_nm = np.where(valid_q, leak[0] * z1 + leak[1] * lb, np.nan)
        bm.metrics["z_leak"] = {"gain": leak[0], "leak_nm_per_lnC": leak[1],
                                "note": "kept: cuts cross-validated RMSE by > 5 %"}
        bm.notes.append(f"composition leak corrected: z = g·z_BSD + {leak[1]:.3g} nm·ln C "
                        "(Z-dependent quadrant asymmetry), kept because it improves the "
                        "cross-validated RMSE")
    if bm.z_afm_nm is not None:
        mask = np.isfinite(bm.z_afm_nm) & valid_q
        if bm.z_bsd_corrected_nm is not None:
            bm.metrics["z_leak_corrected"] = height_metrics(bm.z_bsd_corrected_nm,
                                                            bm.z_afm_nm, mask)
        bm.metrics["frankot_chellappa"] = height_metrics(bm.z_bsd_nm, bm.z_afm_nm, mask)
        bm.metrics["poisson"] = height_metrics(bm.z_bsd_poisson_nm, bm.z_afm_nm, mask)
        if "BSD_height" in stack.layers:
            bm.metrics["saved_bsd_height_reconstruction"] = height_metrics(
                _to_nm(stack, "BSD_height"), bm.z_afm_nm, mask)
        bm.residual = geometry_composition_residual(bm.z_bsd_nm, bm.z_afm_nm, dec.composition,
                                                    mask)
        cs = ndimage.gaussian_filter(_fill(dec.composition), 1.5)
        rho = float(np.corrcoef(cs[mask], plane_level(bm.z_afm_nm, mask)[mask])[0, 1])
        bm.metrics["composition_height_correlation"] = round(rho, 4)
        if abs(rho) > 0.5:
            bm.notes.append(
                f"composition and AFM height are correlated (r = {rho:.2f}): a Z-leak into the "
                "quadrant asymmetry is partly absorbed by the gain calibration, so the Z-biased "
                "fraction is a lower bound")
    return bm


def _ridge_benchmark(bm: BSDBenchmark, dec: BSDDecomposition, qs, ax, ay, z_afm, mask,
                     dx_nm: float, dy_nm: float, method: str = DEFAULT_METHOD) -> None:
    """Cross-validate a ridge residual on top of the ``method`` height map (the default
    held-out method) on 4 footprint halves; keep it only if it beats that map on the same
    folds in both mean RMSE and mean r. ``z_afm`` is NaN outside ``mask``."""
    ctx = _Ctx(dec, qs, z_afm, dx_nm, dy_nm)
    base_of = lambda cal: HEIGHT_METHODS[method][0](ctx, cal)[0]  # noqa: E731
    folds_out, shrinks, alphas = [], [], []
    for name, train, test, axis in footprint_folds(mask):
        fit, val = _validation_strip(train, test, axis)
        base_fit = base_of(fit)
        mdl = fit_ridge_residual(ridge_features(ax, ay, dec.composition, base_fit),
                                 z_afm - base_fit, base_fit, z_afm, fit, val)
        base_tr = base_of(train)
        z = base_tr + _apply_ridge(ridge_features(ax, ay, dec.composition, base_tr), mdl)
        mb, mr = height_metrics(base_tr, z_afm, test), height_metrics(z, z_afm, test)
        folds_out.append({"fold": name, "base_r": mb["pearson_r"], "ridge_r": mr["pearson_r"],
                          "base_rmse_nm": mb["rmse_nm"], "ridge_rmse_nm": mr["rmse_nm"],
                          "shrink": mdl["shrink"], "alpha": mdl["alpha"]})
        shrinks.append(mdl["shrink"])
        alphas.append(mdl["alpha"])
    mean = lambda k: float(np.mean([f[k] for f in folds_out]))  # noqa: E731
    cv = {"base_r": mean("base_r"), "ridge_r": mean("ridge_r"),
          "base_rmse_nm": mean("base_rmse_nm"), "ridge_rmse_nm": mean("ridge_rmse_nm")}
    keep = (cv["ridge_rmse_nm"] < cv["base_rmse_nm"] and cv["ridge_r"] >= cv["base_r"]
            and max(shrinks) > 0)
    bm.metrics["ridge"] = {"kept": bool(keep), "base_method": method, "cv_4fold": cv,
                           "folds": folds_out}
    if not keep:
        bm.notes.append(f"ridge residual correction tried and not kept: 4-fold held-out r "
                        f"{cv['base_r']:.3f} -> {cv['ridge_r']:.3f}, RMSE "
                        f"{cv['base_rmse_nm']:.2f} -> {cv['ridge_rmse_nm']:.2f} nm")
        return
    # final model on all AFM pixels, with the folds' median penalty and shrink
    base = base_of(mask)
    F = ridge_features(ax, ay, dec.composition, base)
    ys, xs = np.where(mask)
    rng = np.random.default_rng(0)
    if ys.size > 60000:
        i = rng.choice(ys.size, 60000, replace=False)
        ys, xs = ys[i], xs[i]
    w = _ridge_solve(F[:, ys, xs].T, (z_afm - base)[ys, xs], float(np.median(alphas)))
    mdl = {"weights": w, "shrink": float(np.median(shrinks))}
    valid = np.isfinite(dec.a_x) & np.isfinite(dec.a_y)
    bm.z_bsd_ridge_nm = np.where(valid, base + _apply_ridge(F, mdl), np.nan)
    bm.metrics["ridge"].update({"alpha": float(np.median(alphas)), "shrink": mdl["shrink"]})
    bm.metrics["ridge_corrected"] = height_metrics(bm.z_bsd_ridge_nm, z_afm, mask)
    bm.notes.append(f"ridge residual correction kept: 4-fold held-out r {cv['base_r']:.3f} -> "
                    f"{cv['ridge_r']:.3f}, RMSE {cv['base_rmse_nm']:.2f} -> "
                    f"{cv['ridge_rmse_nm']:.2f} nm")


def dihedral_options() -> list[tuple]:
    return list(itertools.product((False, True), (1, -1), (1, -1)))

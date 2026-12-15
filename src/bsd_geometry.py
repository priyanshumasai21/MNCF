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
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np
from scipy import fft as sfft
from scipy import ndimage

from .data_loader import Modality
from .registration import AlignedStack

__all__ = ["BSDDecomposition", "decompose", "frankot_chellappa", "poisson_integrate",
           "plane_level", "height_metrics", "calibrate_gain", "best_orientation",
           "geometry_composition_residual", "BSDBenchmark", "leak_basis",
           "calibrate_gain_leak", "run_bsd_benchmark",
           "CLASS_LABELS"]

CLASS_LABELS = {0: "agree", 1: "Z-biased (composition leaks into BSD height)",
                2: "AFM needed (topography BSD cannot reproduce)", -1: "no data"}


@dataclass
class BSDDecomposition:
    composition: np.ndarray
    a_x: np.ndarray
    a_y: np.ndarray
    total: np.ndarray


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


def frankot_chellappa(p: np.ndarray, q: np.ndarray, dx: float = 1.0, dy: float = 1.0,
                      pad: bool = True) -> np.ndarray:
    """Least-squares integrable surface from gradients p=∂z/∂x, q=∂z/∂y.

    Output units = gradient units x (dx, dy) units. Mirror padding removes the
    periodic-boundary artefacts of the plain Fourier method.
    """
    p, q = _fill(p), _fill(q)
    ny, nx = p.shape
    if pad:  # even extension: p is odd under x-mirroring, q under y-mirroring
        p = np.block([[p, -p[:, ::-1]], [p[::-1, :], -p[::-1, ::-1]]])
        q = np.block([[q, q[:, ::-1]], [-q[::-1, :], -q[::-1, ::-1]]])
    my, mx = p.shape
    wx = 2 * np.pi * np.fft.fftfreq(mx, d=dx)
    wy = 2 * np.pi * np.fft.fftfreq(my, d=dy)
    WX, WY = np.meshgrid(wx, wy)
    P, Q = np.fft.fft2(p), np.fft.fft2(q)
    den = WX ** 2 + WY ** 2
    den[0, 0] = 1.0
    Z = (-1j * WX * P - 1j * WY * Q) / den
    Z[0, 0] = 0.0
    z = np.real(np.fft.ifft2(Z))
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


def run_bsd_benchmark(stack: AlignedStack, gain: float | None = None,
                      integrator: str = "frankot_chellappa") -> BSDBenchmark:
    """BSD composition/height reconstruction and AFM benchmark on one aligned stack."""
    q = _quads(stack)
    bm = BSDBenchmark("ok", stack.field_id, stack.grid.dx, stack.grid.dy)
    if q is None:
        bm.status = "no 4-quadrant BSD in this field"
        if "BSD_height" in stack.layers:
            bm.notes.append("only a saved BSD height reconstruction is available")
        return bm
    dec = decompose(*(stack.layers[n] for n in q))
    bm.composition = dec.composition
    afm = _afm_layer(stack)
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
    if afm is None:
        bm.status = "no AFM overlap: BSD height not benchmarked"
        g = gain if gain is not None else 1.0
        bm.notes.append("gain unknown without AFM: BSD height is relative (shape only)")
    else:
        if stack.units.get(afm) is None:
            bm.notes.append(f"{afm} units unknown; assumed nm")
        z_afm = _to_nm(stack, afm)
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
            half = np.zeros_like(mask)
            half[:, : mask.shape[1] // 2] = True
            g_l = calibrate_gain(z1, z_afm, mask & half)
            g_r = calibrate_gain(z1, z_afm, mask & ~half)
            g = calibrate_gain(z1, z_afm, mask)
            gain_mode = "AFM-calibrated (2-fold CV)"
            cv = height_metrics(np.where(half, g_r * z1, g_l * z1), z_afm, mask)
            bm.metrics["cross_validated"] = cv
            bm.metrics["gain_fold_spread"] = round(abs(g_l - g_r) / (abs(g) + 1e-30), 4)
            # Z-leak correction: the same 2-fold CV decides whether it is kept
            lb = leak_basis(dec.composition)
            (gl, cl), (gr, cr) = (calibrate_gain_leak(z1, z_afm, lb, mask & half),
                                  calibrate_gain_leak(z1, z_afm, lb, mask & ~half))
            cv_leak = height_metrics(np.where(half, gr * z1 + cr * lb, gl * z1 + cl * lb),
                                     z_afm, mask)
            bm.metrics["z_leak_corrected_cv"] = cv_leak
            if (cv_leak["rmse_nm"] is not None and cv["rmse_nm"] is not None
                    and cv_leak["rmse_nm"] < 0.95 * cv["rmse_nm"]):
                leak = calibrate_gain_leak(z1, z_afm, lb, mask)
        else:
            g, gain_mode = gain, "user-supplied"
    ax, ay = _orient(dec.a_x, dec.a_y, orientation)
    integ = frankot_chellappa if integrator == "frankot_chellappa" else poisson_integrate
    bm.z_bsd_nm = np.where(valid_q, integ(g * ax, g * ay, dx_nm, dy_nm), np.nan)
    bm.z_bsd_poisson_nm = np.where(valid_q, poisson_integrate(g * ax, g * ay, dx_nm, dy_nm),
                                   np.nan)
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


def dihedral_options() -> list[tuple]:
    return list(itertools.product((False, True), (1, -1), (1, -1)))

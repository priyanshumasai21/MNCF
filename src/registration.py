"""Multi-scale cross-modal registration into a common physical grid (µm).

Pipeline per channel group (SE | BSD | EDS | SPM = AFM/contact/FIRE):

1. **Metadata initialisation.** Every channel already carries a ``ScanRegion`` in
   µm from :mod:`src.data_loader`. A *pull warp* maps true sample coordinates to
   a channel's metadata coordinates; identity means the metadata is correct.
2. **Coarse.** Phase correlation (Hann-windowed, sub-pixel, polarity-agnostic)
   on two modality-robust representations: normalised intensity and gradient
   magnitude. The one with the higher peak-to-sidelobe ratio (PSR) wins.
3. **Fine.** Affine refinement maximising normalised mutual information (NMI),
   accepted only if it beats translation-only NMI (no over-fitting).
4. **Local / drift.** Tile-wise phase correlation gives a residual displacement
   field. Thin-plate-spline interpolation of the reliable tiles yields both the
   **residual map** (µm) and, optionally (``tps=True``), a non-rigid correction for
   AFM thermal/piezo drift.
5. **Confidence** in [0, 1] combines PSR, NMI and tile agreement.

Fields are chained through the hierarchy (700 µm -> 60 µm -> 20 µm): a child's
reference channel is registered against its parent (or *located* inside it by
template matching when the metadata gives no position), and every channel's
pull warp is expressed relative to the true (root) frame.

Sign convention (verified by tests): if a moving image's metadata is off by
``e`` µm, the estimated pull translation is ``-e``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Iterable, Sequence

import numpy as np
from scipy import ndimage, optimize
from scipy.interpolate import RBFInterpolator, RegularGridInterpolator

from .data_loader import (Channel, CorrelativeSample, Field, Modality, ScanRegion,
                          XRAY_LINES_KEV, element_map_from_si)

__all__ = ["Raster", "CommonGrid", "Warp", "RegistrationResult", "AlignedStack",
           "phase_correlate", "nmi", "register", "align_sample", "build_stack",
           "derive_eds_maps"]


# =============================================================================
# Basic containers
# =============================================================================

@dataclass
class Raster:
    """A 2-D array with a physical region (µm)."""

    data: np.ndarray
    region: ScanRegion
    name: str = ""

    @classmethod
    def from_channel(cls, c: Channel) -> "Raster":
        if c.region is None:
            raise ValueError(f"{c.name}: no physical calibration")
        a = np.asarray(c.data, dtype=float)
        if a.ndim != 2:
            raise ValueError(f"{c.name}: expected 2-D image, got {a.shape}")
        return cls(a, c.region, c.name)

    @property
    def pixel_um(self) -> tuple[float, float]:
        ny, nx = self.data.shape
        return self.region.width_um / nx, self.region.height_um / ny


@dataclass(frozen=True)
class CommonGrid:
    """Regular pixel-centre grid in the true (registered) frame."""

    x0: float
    y0: float
    dx: float
    dy: float
    nx: int
    ny: int

    @classmethod
    def from_region(cls, r: ScanRegion, pixel_um: float | tuple[float, float]) -> "CommonGrid":
        dx, dy = (pixel_um, pixel_um) if np.isscalar(pixel_um) else pixel_um
        nx = max(int(round(r.width_um / dx)), 2)
        ny = max(int(round(r.height_um / dy)), 2)
        return cls(r.x_um, r.y_um, r.width_um / nx, r.height_um / ny, nx, ny)

    @property
    def shape(self) -> tuple[int, int]:
        return self.ny, self.nx

    @property
    def region(self) -> ScanRegion:
        return ScanRegion(self.x0, self.y0, self.dx * self.nx, self.dy * self.ny,
                          source="registered_grid")

    @property
    def xs(self) -> np.ndarray:
        return self.x0 + (np.arange(self.nx) + 0.5) * self.dx

    @property
    def ys(self) -> np.ndarray:
        return self.y0 + (np.arange(self.ny) + 0.5) * self.dy

    def mesh(self) -> tuple[np.ndarray, np.ndarray]:
        return np.meshgrid(self.xs, self.ys)

    def downsampled(self, max_side: int) -> "CommonGrid":
        f = max(1.0, max(self.nx, self.ny) / max_side)
        return CommonGrid(self.x0, self.y0, self.dx * f, self.dy * f,
                          max(int(round(self.nx / f)), 2), max(int(round(self.ny / f)), 2))

    def to_dict(self) -> dict:
        return {"x0_um": self.x0, "y0_um": self.y0, "dx_um": self.dx, "dy_um": self.dy,
                "nx": self.nx, "ny": self.ny}


@dataclass
class Warp:
    """Pull map: true-frame (x, y) µm -> source metadata (x, y) µm.

    ``M`` is a 3x3 affine; an optional displacement field (defined on ``grid``
    in the true frame) is added to (x, y) before ``M`` is applied.
    """

    M: np.ndarray = field(default_factory=lambda: np.eye(3))
    grid: CommonGrid | None = None
    disp_x: np.ndarray | None = None
    disp_y: np.ndarray | None = None

    def apply(self, X: np.ndarray, Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if self.disp_x is not None and self.grid is not None:
            pts = np.stack([Y.ravel(), X.ravel()], -1)
            kw = dict(bounds_error=False, fill_value=0.0)
            ix = RegularGridInterpolator((self.grid.ys, self.grid.xs), self.disp_x, **kw)
            iy = RegularGridInterpolator((self.grid.ys, self.grid.xs), self.disp_y, **kw)
            X = X + ix(pts).reshape(X.shape)
            Y = Y + iy(pts).reshape(Y.shape)
        M = self.M
        return M[0, 0] * X + M[0, 1] * Y + M[0, 2], M[1, 0] * X + M[1, 1] * Y + M[1, 2]

    def compose_after(self, other: "Warp") -> "Warp":
        """Return ``self ∘ other`` for affine parts (displacement kept from self)."""
        return Warp(self.M @ other.M, self.grid, self.disp_x, self.disp_y)

    @property
    def translation_um(self) -> tuple[float, float]:
        return float(self.M[0, 2]), float(self.M[1, 2])

    def correction_at(self, x: float, y: float) -> tuple[float, float]:
        """Metadata error implied at (x, y): ``(x, y) - pull(x, y)`` (affine part)."""
        px = self.M[0, 0] * x + self.M[0, 1] * y + self.M[0, 2]
        py = self.M[1, 0] * x + self.M[1, 1] * y + self.M[1, 2]
        return float(x - px), float(y - py)

    def to_dict(self) -> dict:
        return {"matrix": self.M.tolist(), "has_displacement_field": self.disp_x is not None}


def translation(tx: float, ty: float) -> np.ndarray:
    return np.array([[1.0, 0, tx], [0, 1.0, ty], [0, 0, 1.0]])


# =============================================================================
# Resampling
# =============================================================================

@dataclass
class _Then:
    """``second ∘ first``: apply ``first`` then ``second`` (displacement fields kept)."""

    first: Warp
    second: Warp

    def apply(self, X, Y):
        return self.second.apply(*self.first.apply(X, Y))


def resample(src: Raster, grid: CommonGrid, warp: Warp | None = None, order: int = 1
             ) -> np.ndarray:
    """Resample ``src`` onto ``grid``; NaN outside the source footprint.

    Anti-aliasing: the source is Gaussian-prefiltered when the grid is coarser.
    """
    a = np.asarray(src.data, dtype=float)
    nan = ~np.isfinite(a)
    if nan.any():
        a = np.where(nan, np.nanmedian(a), a)
    sdx, sdy = src.pixel_um
    ratio = max(grid.dx / sdx, grid.dy / sdy)
    if ratio > 1.3:
        a = ndimage.gaussian_filter(a, 0.45 * ratio)
    X, Y = grid.mesh()
    if warp is not None:
        X, Y = warp.apply(X, Y)
    ny, nx = a.shape
    r = src.region
    row = (Y - r.y_um) * ny / r.height_um - 0.5
    col = (X - r.x_um) * nx / r.width_um - 0.5
    out = ndimage.map_coordinates(a, [row, col], order=order, mode="nearest")
    outside = (row < -0.5) | (row > ny - 0.5) | (col < -0.5) | (col > nx - 0.5)
    if nan.any():
        m = ndimage.map_coordinates(nan.astype(float), [row, col], order=0, mode="nearest") > 0
        outside |= m
    out[outside] = np.nan
    return out


# =============================================================================
# Similarity measures
# =============================================================================

def _normalise(a: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=float)
    fin = np.isfinite(a)
    if not fin.any():
        return np.zeros_like(a)
    lo, hi = np.percentile(a[fin], [1, 99])
    a = np.clip(np.where(fin, a, np.median(a[fin])), lo, hi)
    return (a - a.mean()) / (a.std() + 1e-12)


def representation(a: np.ndarray, kind: str, sigma: float = 1.0) -> np.ndarray:
    """Modality-robust representation: 'intensity' or 'gradient' (magnitude)."""
    n = _normalise(a)
    if kind == "intensity":
        return ndimage.gaussian_filter(n, 0.5 * sigma)
    if kind == "gradient":
        return _normalise(ndimage.gaussian_gradient_magnitude(n, sigma))
    raise ValueError(kind)


def nmi(a: np.ndarray, b: np.ndarray, bins: int = 32, mask: np.ndarray | None = None) -> float:
    """Normalised mutual information (H(A)+H(B))/H(A,B) in [1, 2]."""
    m = np.isfinite(a) & np.isfinite(b)
    if mask is not None:
        m &= mask
    if m.sum() < 64:
        return 1.0
    h, _, _ = np.histogram2d(a[m], b[m], bins=bins)
    p = h / h.sum()
    px, py = p.sum(1), p.sum(0)
    ent = lambda q: -np.sum(q[q > 0] * np.log(q[q > 0]))  # noqa: E731
    hxy = ent(p)
    return float((ent(px) + ent(py)) / hxy) if hxy > 0 else 1.0


def _hann2d(shape: tuple[int, int]) -> np.ndarray:
    return np.outer(np.hanning(shape[0]), np.hanning(shape[1]))


PAIRINGS = (("intensity", "intensity"), ("gradient", "gradient"),
            ("intensity", "gradient"), ("gradient", "intensity"))


def _upsampled_peak(R: np.ndarray, py: float, px: float, ups: int = 20,
                    span: float = 1.5) -> tuple[float, float]:
    """Peak of ``real(ifft2(R))`` near (py, px), refined on a 1/ups-pixel lattice.

    Two passes: ±span px at 1/ups, then ±1/ups at 1/(10 ups) (cost O(n·N), no big FFT).
    """
    ny, nx = R.shape
    fy, fx = np.fft.fftfreq(ny), np.fft.fftfreq(nx)
    cy, cx = py, px
    # complex matrix products split into real ones: same result (to 1e-13), but the
    # real BLAS path is far faster than the complex one on common numpy builds
    Rr, Ri = np.ascontiguousarray(R.real), np.ascontiguousarray(R.imag)
    # coarse pass at 1/ups px, then 1/(10 ups) px: ~40% fewer DFT samples than a
    # 1/ups² second pass, and 1/(10 ups) px is far below any registration tolerance
    for step, half in ((1.0 / ups, span), (1.0 / ups ** 2, 1.5 / ups)):
        k = int(round(half / step))
        off = np.arange(-k, k + 1) * step
        ay, ax = 2 * np.pi * np.outer(cy + off, fy), 2 * np.pi * np.outer(fx, cx + off)
        cyy, syy, cxx, sxx = np.cos(ay), np.sin(ay), np.cos(ax), np.sin(ax)
        P = cyy @ Rr - syy @ Ri          # real part of Ey @ R
        Q = cyy @ Ri + syy @ Rr          # imaginary part
        v = P @ cxx - Q @ sxx            # real part of (Ey @ R) @ Ex
        jy, jx = np.unravel_index(int(np.argmax(v)), v.shape)
        cy, cx = cy + off[jy], cx + off[jx]
    return float(cy), float(cx)


def phase_correlate(ref: np.ndarray, mov: np.ndarray, whiten: float = 1.0,
                    upsample: int = 20) -> tuple[np.ndarray, float]:
    """Sub-pixel shift ``d`` (dy, dx) such that ``mov(x) ≈ ±ref(x - d)``, and the PSR.

    Polarity-agnostic (contrast inversion between modalities is common).
    ``whiten`` = 1 is classic phase correlation; 0.5 ("partially whitened")
    is more robust for smooth cross-modal pairs such as SE vs AFM height.
    """
    a, b = _normalise(ref), _normalise(mov)
    w = _hann2d(a.shape)
    F, G = np.fft.fft2(a * w), np.fft.fft2(b * w)
    R = G * np.conj(F)
    R /= (np.abs(R) + 1e-12) ** whiten
    r = np.real(np.fft.ifft2(R))
    sign = 1.0
    if abs(r.min()) > r.max():
        r, sign = -r, -1.0
    iy, ix = np.unravel_index(int(np.argmax(r)), r.shape)
    ny, nx = r.shape
    py = iy if iy <= ny // 2 else iy - ny
    px = ix if ix <= nx // 2 else ix - nx
    # Sub-pixel: matrix-multiply DFT upsampling of the cross-power spectrum around the
    # integer peak (Guizar-Sicairos, Thurman & Fienup 2008, Opt. Lett. 33:156). Unlike a
    # parabola through 3 samples it has no systematic pull towards the integer pixel.
    dy, dx = _upsampled_peak(sign * R, float(py), float(px), ups=upsample)
    side = np.ones_like(r, bool)
    yy, xx = np.ogrid[:ny, :nx]
    dist_y = np.minimum(np.abs(yy - iy), ny - np.abs(yy - iy))
    dist_x = np.minimum(np.abs(xx - ix), nx - np.abs(xx - ix))
    side &= ~((dist_y <= 2) & (dist_x <= 2))
    psr = (r[iy, ix] - r[side].mean()) / (r[side].std() + 1e-12)
    return np.array([dy, dx]), float(psr)


# =============================================================================
# Pairwise registration
# =============================================================================

@dataclass
class RegistrationResult:
    moving: str
    fixed: str
    warp: Warp
    method: str
    confidence: float
    grid: CommonGrid
    residual_um: np.ndarray  # residual misalignment estimate on ``grid``
    metrics: dict = field(default_factory=dict)

    @property
    def residual_rms_um(self) -> float:
        r = self.residual_um[np.isfinite(self.residual_um)]
        return float(np.sqrt(np.mean(r ** 2))) if r.size else float("nan")

    def summary(self) -> dict:
        g = self.grid
        cx, cy = g.x0 + g.dx * g.nx / 2, g.y0 + g.dy * g.ny / 2
        ex, ey = self.warp.correction_at(cx, cy)
        A = self.warp.M[:2, :2]
        return {"moving": self.moving, "fixed": self.fixed, "method": self.method,
                "confidence": round(self.confidence, 4),
                "correction_um": [round(ex, 4), round(ey, 4)],
                "scale": [round(float(np.hypot(*A[:, 0])), 5), round(float(np.hypot(*A[:, 1])), 5)],
                "rotation_deg": round(float(np.degrees(np.arctan2(A[1, 0], A[0, 0]))), 4),
                "residual_rms_um": round(self.residual_rms_um, 4),
                "warp": self.warp.to_dict(), **{k: v for k, v in self.metrics.items()}}


def _affine_about(p: np.ndarray, cx: float, cy: float) -> np.ndarray:
    a, b, tx, c, e, ty = p
    A = np.array([[1 + a, b], [c, 1 + e]])
    t = np.array([tx, ty]) + np.array([cx, cy]) - A @ np.array([cx, cy])
    return np.array([[A[0, 0], A[0, 1], t[0]], [A[1, 0], A[1, 1], t[1]], [0, 0, 1.0]])


def _true_bbox(region: ScanRegion, warp: Warp) -> tuple[float, float, float, float]:
    """Bounding box in the true frame of a source region under a pull warp."""
    Minv = np.linalg.inv(warp.M)
    xs = [region.x_um, region.x_max_um]
    ys = [region.y_um, region.y_max_um]
    pts = np.array([[x, y, 1.0] for x in xs for y in ys]) @ Minv.T
    return pts[:, 0].min(), pts[:, 1].min(), pts[:, 0].max(), pts[:, 1].max()


def wide_search(fixed: Raster, moving: Raster, fixed_warp: Warp, init: Warp,
                max_side: int = 256, tol_px: float = 3.0, min_votes: int = 2,
                min_gain: float = 0.1
                ) -> tuple[np.ndarray, int, float] | None:
    """Translation of ``moving`` (µm, true frame) found by masked NCC on the union grid.

    Phase correlation on the moving footprint cannot find a shift that is a large
    fraction of the field, nor one that leaves little nominal overlap (the brass
    AFM of the FusionScope package is 12 µm off a 24 µm field). Here both images
    go onto a grid covering both footprints and masked normalised cross-correlation
    (Padfield 2012) is run for every representation pairing and both signs, i.e.
    eight independent estimates. A shift is returned only if at least
    ``min_votes`` of them agree within ``tol_px`` grid pixels: (shift (dx, dy),
    votes, spread in µm). None if there is no consensus, or if the best |r| over the
    overlap does not rise by ``min_gain`` (and by half) over the saved placement.
    """
    from skimage.registration import phase_cross_correlation
    a = _true_bbox(fixed.region, fixed_warp)
    b = _true_bbox(moving.region, init)
    x0, y0 = min(a[0], b[0]), min(a[1], b[1])
    x1, y1 = max(a[2], b[2]), max(a[3], b[3])
    px = max(max(fixed.pixel_um), max(moving.pixel_um), (x1 - x0) / max_side,
             (y1 - y0) / max_side)
    g = CommonGrid.from_region(ScanRegion(x0, y0, x1 - x0, y1 - y0), px)
    F = resample(fixed, g, fixed_warp)
    Mv = resample(moving, g, init)
    shifts = []
    for kf, km in PAIRINGS:
        fr, mr = representation(F, kf), representation(Mv, km)
        fm, mm = np.isfinite(fr), np.isfinite(mr)
        if fm.mean() < 0.05 or mm.mean() < 0.05:
            return None
        for sign in (1.0, -1.0):
            try:
                sh = phase_cross_correlation(np.nan_to_num(fr), sign * np.nan_to_num(mr),
                                             reference_mask=fm, moving_mask=mm,
                                             overlap_ratio=0.25)[0]
            except Exception:  # pragma: no cover - degenerate masks
                continue
            shifts.append(np.asarray(sh, float))
    if len(shifts) < min_votes:
        return None
    S = np.array(shifts)
    votes = [(np.linalg.norm(S - s, axis=1) <= tol_px) for s in S]
    best = max(range(len(S)), key=lambda i: votes[i].sum())
    n = int(votes[best].sum())
    if n < min_votes:
        return None
    d = np.median(S[votes[best]], axis=0)  # (dy, dx) in grid pixels
    spread = float(np.max(np.linalg.norm(S[votes[best]] - d, axis=1)) * px)
    shift = np.array([d[1] * g.dx, d[0] * g.dy])
    # Votes can agree on a wrong place when the texture repeats (domain patterns),
    # so the shift must also beat the saved placement on the overlap itself.
    s0 = _overlap_score(F, Mv)
    s1 = _overlap_score(F, resample(moving, g, Warp(translation(-shift[0], -shift[1]) @ init.M)))
    if not (s1 > s0 + min_gain and s1 > 1.5 * s0):
        return None
    return shift, n, spread


def _overlap_score(F: np.ndarray, M: np.ndarray, min_px: int = 200) -> float:
    """Best |Pearson r| over the representation pairings, on the joint overlap."""
    best = 0.0
    for kf, km in PAIRINGS:
        a, b = representation(F, kf), representation(M, km)
        m = np.isfinite(a) & np.isfinite(b)
        if m.sum() < min_px:
            return 0.0
        av, bv = a[m] - a[m].mean(), b[m] - b[m].mean()
        den = np.sqrt((av ** 2).sum() * (bv ** 2).sum())
        if den > 0:
            best = max(best, abs(float((av * bv).sum() / den)))
    return best


def register(fixed: Raster, moving: Raster, *, grid: CommonGrid | None = None,
             fixed_warp: Warp | None = None, init: Warp | None = None,
             model: str = "affine", tps: bool = False, tiles: int = 4,
             max_side: int = 192, wide: bool = True, stability: bool = True
             ) -> RegistrationResult:
    """Register ``moving`` to ``fixed``; returns the pull warp of ``moving``.

    ``grid`` defaults to the moving footprint at the coarser of the two pixel
    sizes. ``fixed_warp`` places the fixed raster in the true frame (identity
    for a root reference); ``init`` initialises the moving warp.
    """
    fixed_warp = fixed_warp or Warp()
    init = init or Warp(fixed_warp.M.copy())
    wide = wide_search(fixed, moving, fixed_warp, init) if wide else None
    if wide is not None and np.hypot(*wide[0]) > 2 * max(max(fixed.pixel_um),
                                                         max(moving.pixel_um)):
        init = Warp(translation(-wide[0][0], -wide[0][1]) @ init.M)
    else:
        wide = None
    if grid is None:
        px = max(max(fixed.pixel_um), max(moving.pixel_um))
        if wide is None:
            grid = CommonGrid.from_region(moving.region, px)
        else:  # the moving footprint where the wide search put it
            bx0, by0, bx1, by1 = _true_bbox(moving.region, init)
            grid = CommonGrid.from_region(ScanRegion(bx0, by0, bx1 - bx0, by1 - by0), px)
    g = grid.downsampled(max_side)
    f_img = resample(fixed, g, fixed_warp)
    valid_f = np.isfinite(f_img)
    if valid_f.mean() < 0.2:
        return _failed(fixed, moving, grid, init, "insufficient overlap with fixed image")

    # ---- coarse: phase correlation on two representations --------------------
    m0 = resample(moving, g, init)
    best = None
    for kind in PAIRINGS:  # (fixed repr, moving repr); SE vs AFM height = intensity/gradient
        fr = representation(np.where(valid_f, f_img, np.nan), kind[0])
        mr = representation(m0, kind[1])
        d, psr = phase_correlate(fr, mr, whiten=0.75)
        if best is None or psr > best[2]:
            best = (kind, d, psr)
    kind, d, psr = best
    max_shift = 0.35 * np.array(g.shape)
    if np.any(np.abs(d) > max_shift):
        d = np.zeros(2)
        psr = min(psr, 3.0)
    band_axis = None
    if stability:
        lam, vec = structure_tensor(representation(
            np.nan_to_num(f_img, nan=float(np.nanmean(f_img))), kind[0]), 1.5)
        if lam[0] > 0 and lam[1] / lam[0] < BAND_CONDITION:
            # 1-D pattern: the shift along the band is noise; keep only the component
            # across it (strong axis, (x, y)) before the NMI test sees it
            band_axis = vec[:, 0]
            dxy = np.array([d[1] * g.dx, d[0] * g.dy])
            dxy = band_axis * float(dxy @ band_axis)
            d = np.array([dxy[1] / g.dy, dxy[0] / g.dx])
    M_t = translation(d[1] * g.dx, d[0] * g.dy) @ init.M
    nmi_before = nmi(_normalise(f_img), _normalise(m0))
    m_t = resample(moving, g, Warp(M_t))
    nmi_t = nmi(_normalise(f_img), _normalise(m_t))
    M_best, nmi_best, method = M_t, nmi_t, f"phase_correlation[{kind[0]}/{kind[1]}]"
    if nmi_t < nmi_before - 1e-3:  # phase correlation made it worse: keep init
        M_best, nmi_best, method = init.M.copy(), nmi_before, "metadata"

    # ---- fine: affine NMI maximisation ----------------------------------------
    if model == "affine":
        cx, cy = g.x0 + g.dx * g.nx / 2, g.y0 + g.dy * g.ny / 2
        fn = _normalise(f_img)

        tmax = 3.0 * max(g.dx, g.dy)  # refinement may only nudge the translation

        def cost(p):
            if np.any(np.abs(p[[0, 1, 3, 4]]) > 0.03) or abs(p[2]) > tmax or abs(p[5]) > tmax:
                return 10.0
            M = _affine_about(p, cx, cy) @ M_best
            mv = resample(moving, g, Warp(M))
            if np.isfinite(mv).mean() < 0.5:
                return 10.0
            return -nmi(fn, _normalise(mv))

        res = optimize.minimize(cost, np.zeros(6), method="Powell",
                                options={"xtol": 1e-3, "ftol": 1e-4, "maxiter": 2000})
        if -res.fun > nmi_best + 2e-3:
            M_best, nmi_best = _affine_about(res.x, cx, cy) @ M_best, -res.fun
            method += "+affine_nmi"
    warp = Warp(M_best)

    # ---- stability: conditioning + sub-window bootstrap -----------------------
    stab = None
    if stability:
        gcx0, gcy0 = g.x0 + g.dx * g.nx / 2, g.y0 + g.dy * g.ny / 2
        stab = shift_stability(f_img, resample(moving, g, warp), g, kind)
        e_new = np.array(warp.correction_at(gcx0, gcy0))
        e_ini = np.array(Warp(init.M).correction_at(gcx0, gcy0))
        if stab["ill_conditioned"] or band_axis is not None:
            stab["ill_conditioned"] = True
            # A field crossing only a smooth band: keep the image estimate across the
            # band (well conditioned) and the metadata along it (unconstrained).
            v = np.array(stab["strong_axis"])
            de = e_new - e_ini
            de_kept = v * float(de @ v)
            warp = Warp(translation(-de_kept[0], -de_kept[1]) @ init.M)
            M_best = warp.M
            method += "+band_projected"
            stab["dropped_along_band_um"] = [round(float(x), 4) for x in de - de_kept]

    # ---- local tiles: residual field (+ optional TPS) -------------------------
    residual, tile_info, disp = _tile_residuals(fixed, moving, grid, fixed_warp, warp, kind,
                                                tiles)
    if tps and disp is not None:
        warp = Warp(M_best, grid, disp[0], disp[1])
        residual_after, tile_info_after, _ = _tile_residuals(fixed, moving, grid, fixed_warp,
                                                             warp, kind, tiles)
        tile_info["rms_before_tps_um"] = tile_info["rms_um"]
        tile_info["rms_after_tps_um"] = tile_info_after["rms_um"]
        residual = residual_after
        tile_info["valid_fraction"] = tile_info_after["valid_fraction"]
        tile_info["agree_fraction"] = tile_info_after["agree_fraction"]
        method += "+tps"

    # sanity gate: a weak match that implies a large jump is rejected
    gcx, gcy = g.x0 + g.dx * g.nx / 2, g.y0 + g.dy * g.ny / 2
    e1, e0 = warp.correction_at(gcx, gcy), Warp(init.M).correction_at(gcx, gcy)
    jump = math.hypot(e1[0] - e0[0], e1[1] - e0[1]) / max(g.dx * g.nx, g.dy * g.ny)
    if psr < 8.0 and jump > 0.05 and wide is None:
        res = _failed(fixed, moving, grid, init,
                      f"rejected: weak match (PSR {psr:.1f}) implied a {jump:.0%} jump")
        res.metrics.update({"psr": round(psr, 3), "rejected_method": method})
        res.confidence = 0.1
        return res
    psr_score = float(np.clip((psr - 5.0) / 15.0, 0, 1))
    nmi_score = float(np.clip((nmi_best - 1.0) / 0.2, 0, 1))
    tile_score = tile_info["valid_fraction"] * tile_info["agree_fraction"]
    conf = 0.4 * psr_score + 0.3 * nmi_score + 0.3 * tile_score
    if wide is not None:
        method = f"wide_ncc[{wide[1]}/8 agree]+" + method
        conf = max(conf, 0.25 + 0.05 * wide[1])  # independent pairings agree
    if stab is not None:
        # confidence cannot exceed what the measured (bootstrap) stability supports
        tol = max(STABILITY_TOL_UM, 2 * max(g.dx, g.dy))
        stab["tolerance_um"] = round(tol, 4)
        stab["stability_score"] = round(float(np.exp(-0.5 * (stab["sigma_major_um"] / tol) ** 2)),
                                        4)
        conf = min(conf, stab["stability_score"])
    metrics = {"psr": round(psr, 3), "nmi_before": round(nmi_before, 4),
               "nmi_after": round(nmi_best, 4), "representation": "/".join(kind),
               "grid_pixel_um": round(grid.dx, 5), **tile_info}
    if stab is not None:
        metrics["uncertainty"] = stab
    if wide is not None:
        metrics["wide_search"] = {"shift_um": [round(float(v), 4) for v in wide[0]],
                                  "votes": wide[1], "spread_um": round(wide[2], 4)}
    return RegistrationResult(moving.name, fixed.name, warp, method, float(conf), grid,
                              residual, metrics)


#: placement tolerance (µm) that the bootstrap spread is scored against
STABILITY_TOL_UM = 0.25
#: structure-tensor eigenvalue ratio below which a field is a 1-D (band-only) pattern
BAND_CONDITION = 0.08


def structure_tensor(a: np.ndarray, sigma: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Eigenvalues (descending) and eigenvectors (columns, (x, y)) of the mean
    gradient outer product of ``a``: how well each direction constrains a shift."""
    n = _normalise(np.where(np.isfinite(a), a, np.nan))
    gy = ndimage.gaussian_filter1d(ndimage.gaussian_filter1d(n, sigma, 0, order=1), sigma, 1)
    gx = ndimage.gaussian_filter1d(ndimage.gaussian_filter1d(n, sigma, 1, order=1), sigma, 0)
    m = np.isfinite(a)
    m = ndimage.binary_erosion(m, iterations=max(2, int(3 * sigma)))
    if m.sum() < 16:
        return np.zeros(2), np.eye(2)
    J = np.array([[np.mean(gx[m] ** 2), np.mean(gx[m] * gy[m])],
                  [np.mean(gx[m] * gy[m]), np.mean(gy[m] ** 2)]])
    w, v = np.linalg.eigh(J)
    return w[::-1], v[:, ::-1]


def shift_stability(f_img: np.ndarray, m_img: np.ndarray, g: CommonGrid, kind: tuple[str, str],
                    frac: float = 0.7) -> dict:
    """Measured stability of a registration on grid ``g`` (both images resampled there).

    * **Conditioning:** eigenvalues of the structure tensor of the fixed image's
      representation. A ratio below :data:`BAND_CONDITION` means one direction carries
      almost no texture (a straight band): a shift along it is not observable.
    * **Bootstrap:** the residual shift is re-estimated on five overlapping
      sub-windows (four corners and the centre, ``frac`` of each side) with two
      representation pairings. The second moment of those residuals about zero
      (spread plus any bias) gives an anisotropic 1-sigma ellipse.
    """
    fr = representation(np.nan_to_num(f_img, nan=float(np.nanmean(f_img))), kind[0])
    lam, vec = structure_tensor(fr, 1.5)
    cond = float(lam[1] / lam[0]) if lam[0] > 0 else 0.0
    ny, nx = g.shape
    h, w = max(int(ny * frac), 8), max(int(nx * frac), 8)
    starts = [(0, 0), (0, nx - w), (ny - h, 0), (ny - h, nx - w), ((ny - h) // 2, (nx - w) // 2)]
    res = []
    for kk in {kind, ("gradient", "gradient")}:
        for oy, ox in starts:
            a, b = f_img[oy:oy + h, ox:ox + w], m_img[oy:oy + h, ox:ox + w]
            if np.isfinite(a).mean() < 0.8 or np.isfinite(b).mean() < 0.8:
                continue
            a = np.nan_to_num(a, nan=float(np.nanmean(a)))
            b = np.nan_to_num(b, nan=float(np.nanmean(b)))
            d, psr = phase_correlate(representation(a, kk[0]), representation(b, kk[1]),
                                     whiten=0.75, upsample=10)
            res.append((d[1] * g.dx, d[0] * g.dy, psr))
    floor = 0.25 * max(g.dx, g.dy)
    lim = 0.2 * min(h * g.dy, w * g.dx)
    R = np.array([(x, y) for x, y, _ in res if math.hypot(x, y) < lim]) if res else np.zeros((0, 2))
    n_fail = len(res) - len(R)
    if len(R) >= 3:
        C = R.T @ R / len(R) + floor ** 2 * np.eye(2)
    else:  # the sub-windows cannot even agree on a peak: nothing measured
        C = (0.1 * min(g.nx * g.dx, g.ny * g.dy)) ** 2 * np.eye(2)
    # failed sub-windows widen the ellipse in proportion
    C *= 1.0 + 2.0 * n_fail / max(len(res), 1)
    ce, cv = np.linalg.eigh(C)
    strong = vec[:, 0]
    ill = cond < BAND_CONDITION
    out = {"condition": round(cond, 4), "ill_conditioned": bool(ill),
           "strong_axis": [round(float(strong[0]), 4), round(float(strong[1]), 4)],
           "sigma_major_um": round(float(np.sqrt(ce[1])), 4),
           "sigma_minor_um": round(float(np.sqrt(ce[0])), 4),
           "major_axis_deg": round(float(np.degrees(np.arctan2(cv[1, 1], cv[0, 1]))) % 180, 2),
           "sigma_x_um": round(float(np.sqrt(C[0, 0])), 4),
           "sigma_y_um": round(float(np.sqrt(C[1, 1])), 4),
           "bootstrap_n": len(res), "bootstrap_failed": n_fail}
    if ill:
        # along the band only the metadata constrains the placement: report the
        # well-conditioned sigma and mark the band direction unconstrained
        across = float(np.sqrt(strong @ C @ strong))
        out.update({"sigma_across_band_um": round(across, 4), "sigma_along_band_um": None,
                    "sigma_major_um": round(across, 4)})
    return out


def _failed(fixed: Raster, moving: Raster, grid: CommonGrid, init: Warp, why: str):
    res = np.full(grid.shape, max(grid.dx, grid.dy) * 5)
    return RegistrationResult(moving.name, fixed.name, init, "metadata_only", 0.0, grid, res,
                              {"note": why})


def _tile_residuals(fixed: Raster, moving: Raster, grid: CommonGrid, fixed_warp: Warp,
                    warp: Warp, kind: str, tiles: int):
    f = resample(fixed, grid, fixed_warp)
    m = resample(moving, grid, warp)
    ny, nx = grid.shape
    th, tw = ny // tiles, nx // tiles
    centers, shifts, ok = [], [], []
    floor = 0.5 * max(grid.dx, grid.dy)  # sub-pixel precision floor
    if th < 16 or tw < 16:
        res = np.full(grid.shape, 2 * floor)
        return res, {"valid_fraction": 0.0, "agree_fraction": 0.0, "rms_um": float(2 * floor),
                     "tiles": 0}, None
    for i in range(tiles):
        for j in range(tiles):
            sl = (slice(i * th, (i + 1) * th), slice(j * tw, (j + 1) * tw))
            fi, mi = f[sl], m[sl]
            cy = grid.y0 + (i * th + th / 2) * grid.dy
            cx = grid.x0 + (j * tw + tw / 2) * grid.dx
            centers.append((cx, cy))
            if np.isfinite(fi).mean() < 0.8 or np.isfinite(mi).mean() < 0.8 or \
                    np.nanstd(fi) < 1e-9 or np.nanstd(mi) < 1e-9:
                shifts.append((0.0, 0.0))
                ok.append(False)
                continue
            d, psr = phase_correlate(representation(fi, kind[0]), representation(mi, kind[1]),
                                     whiten=0.75)
            good = psr > 6.0 and np.all(np.abs(d) < 0.25 * min(th, tw))
            shifts.append((d[1] * grid.dx, d[0] * grid.dy))
            ok.append(bool(good))
    centers, shifts, ok = np.array(centers), np.array(shifts), np.array(ok)
    X, Y = grid.mesh()
    pts = np.stack([X.ravel(), Y.ravel()], -1)
    disp = None
    mag = np.zeros(grid.shape)
    if ok.sum() >= 4:
        smooth = 1e-3 * len(ok)
        try:
            rbf_x = RBFInterpolator(centers[ok], shifts[ok, 0], kernel="thin_plate_spline",
                                    smoothing=smooth, degree=1)
            rbf_y = RBFInterpolator(centers[ok], shifts[ok, 1], kernel="thin_plate_spline",
                                    smoothing=smooth, degree=1)
        except np.linalg.LinAlgError:  # reliable tiles all in one row/column
            rbf_x = rbf_y = None
        if rbf_x is not None:
            dxm, dym = rbf_x(pts).reshape(grid.shape), rbf_y(pts).reshape(grid.shape)
            disp = (dxm, dym)
            mag = np.hypot(dxm, dym)
    # uncertainty where tiles were unreliable: nearest-tile inflation
    unc_tile = np.where(ok, floor, 4 * floor)
    nearest = RBFInterpolator(centers, unc_tile, kernel="linear", degree=0)(pts).reshape(
        grid.shape)
    residual = np.hypot(mag, np.clip(nearest, floor, None))
    agree = np.hypot(shifts[ok, 0], shifts[ok, 1]) < 2 * max(grid.dx, grid.dy) if ok.any() \
        else np.array([])
    info = {"tiles": int(len(ok)), "valid_fraction": float(ok.mean()),
            "agree_fraction": float(agree.mean()) if agree.size else 0.0,
            "rms_um": float(np.sqrt(np.mean(np.hypot(shifts[ok, 0], shifts[ok, 1]) ** 2)))
            if ok.any() else float("nan")}
    return residual, info, disp


def locate_in_parent(parent: Raster, child: Raster) -> tuple[float, float, float]:
    """Find a child of known size but unknown position inside a parent image.

    Returns ``(x_um, y_um, score)`` for the child's top-left corner (template
    matching on gradient magnitude, both polarities).
    """
    from skimage.feature import match_template

    px = max(parent.pixel_um)
    cw = max(int(round(child.region.width_um / px)), 4)
    ch = max(int(round(child.region.height_um / px)), 4)
    small = Raster(child.data, ScanRegion(0, 0, child.region.width_um, child.region.height_um))
    g = CommonGrid(0, 0, child.region.width_um / cw, child.region.height_um / ch, cw, ch)
    tmpl = resample(small, g)
    best = (0.0, 0.0, -np.inf)
    for kind in ("gradient", "intensity"):
        P = representation(parent.data, kind)
        T = representation(tmpl, kind)
        if T.shape[0] >= P.shape[0] or T.shape[1] >= P.shape[1]:
            continue
        for sign in (1, -1):
            r = match_template(P, sign * T)
            iy, ix = np.unravel_index(int(np.argmax(r)), r.shape)
            if r[iy, ix] > best[2]:
                pdx, pdy = parent.pixel_um
                best = (parent.region.x_um + ix * pdx, parent.region.y_um + iy * pdy,
                        float(r[iy, ix]))
    return best


def _level(a: np.ndarray) -> np.ndarray:
    """Remove a least-squares plane (AFM tilt) so intensity matching sees topography."""
    a = np.asarray(a, float)
    ny, nx = a.shape
    y, x = np.mgrid[:ny, :nx]
    m = np.isfinite(a)
    if m.sum() < 3:
        return a
    A = np.c_[x[m], y[m], np.ones(int(m.sum()))]
    c = np.linalg.lstsq(A, a[m], rcond=None)[0]
    return a - (c[0] * x + c[1] * y + c[2])


def consensus_locate(refs: Sequence[tuple[Raster, Warp]], moving: Raster,
                     widths_um: Iterable[float] | None = None, *, template_px: int = 128,
                     tol_um: float | None = None, min_refs: int = 2, min_score: float = 0.3,
                     level: bool = False, min_margin: float = 0.1) -> dict | None:
    """Locate ``moving`` inside several independent references by template matching.

    Each reference (a raster and its pull warp) is resampled onto a true-frame grid,
    and ``moving`` (resized to each candidate true width in ``widths_um``; default:
    its nominal width) is matched against it with normalised cross-correlation on
    intensity and gradient magnitude, both contrast signs. Every reference casts one
    vote (its best peak). A placement is returned only if at least ``min_refs``
    references agree within ``tol_um`` (default: 1 µm or 3 working pixels) at the
    same width: outlier references are left out and reported. A vote also needs a
    peak that is distinctive: at least ``min_margin`` above the best peak half a
    template away, so a repeating texture (filament lattice, ring) cannot vote. Returns the median
    top-left corner (true frame, µm), the width, the agreeing references, their spread
    (an empirical uncertainty) and the mean score; None without such a consensus.
    """
    from skimage.feature import match_template

    W, H = moving.region.width_um, moving.region.height_um
    widths = sorted({round(float(w), 6) for w in (widths_um or [W])}, reverse=True)
    mv = _level(moving.data) if level else np.asarray(moving.data, float)
    best = None
    for w in widths:
        h = w * H / W
        px = max(w / template_px, max(max(r.pixel_um) for r, _ in refs) * 0.999)
        tol = tol_um if tol_um is not None else max(1.0, 3 * px)
        tg = CommonGrid(0, 0, w / max(int(round(w / px)), 4), h / max(int(round(h / px)), 4),
                        max(int(round(w / px)), 4), max(int(round(h / px)), 4))
        sm = ndimage.gaussian_filter(mv, max(0.5 * tg.dx / moving.pixel_um[0] - 0.5, 0))
        T = resample(Raster(sm, ScanRegion(0, 0, w, h)), tg)
        votes = []
        for r, wr in refs:
            x0, y0, x1, y1 = _true_bbox(r.region, wr)
            g = CommonGrid.from_region(ScanRegion(x0, y0, x1 - x0, y1 - y0), px)
            if g.nx <= tg.nx + 2 or g.ny <= tg.ny + 2:
                continue
            rs = ndimage.gaussian_filter(np.asarray(r.data, float),
                                         max(0.5 * px / r.pixel_um[0] - 0.5, 0))
            P = resample(Raster(rs, r.region), g, wr)
            if np.isfinite(P).mean() < 0.9:
                continue
            P = np.nan_to_num(P, nan=float(np.nanmean(P)))
            top = None
            for kind in ("intensity", "gradient"):
                c = match_template(representation(P, kind), representation(T, kind))
                for sign in (1.0, -1.0):
                    cc = sign * c
                    iy, ix = np.unravel_index(int(np.argmax(cc)), cc.shape)
                    if top is None or cc[iy, ix] > top[0]:
                        # distinctiveness: best peak minus the best one a half
                        # template away (repeating textures give no margin)
                        ex = cc.copy()
                        ry, rx = max(tg.ny // 2, 2), max(tg.nx // 2, 2)
                        ex[max(iy - ry, 0):iy + ry + 1, max(ix - rx, 0):ix + rx + 1] = -np.inf
                        second = float(ex.max()) if np.isfinite(ex).any() else -1.0
                        top = (float(cc[iy, ix]), g.x0 + ix * g.dx, g.y0 + iy * g.dy, kind, sign,
                               float(cc[iy, ix]) - second)
            votes.append({"reference": r.name, "score": round(top[0], 4),
                          "x_um": round(top[1], 4), "y_um": round(top[2], 4),
                          "representation": top[3], "sign": int(top[4]),
                          "margin": round(top[5], 4)})
        votes = [v for v in votes if v["score"] >= min_score and v["margin"] >= min_margin]
        if len(votes) < min_refs:
            continue
        P = np.array([[v["x_um"], v["y_um"]] for v in votes])
        agree = [np.linalg.norm(P - p, axis=1) <= tol for p in P]
        i = max(range(len(P)), key=lambda k: (agree[k].sum(),
                                              np.mean([votes[j]["score"] for j in
                                                       np.flatnonzero(agree[k])])))
        sel = np.flatnonzero(agree[i])
        if len(sel) < min_refs:
            continue
        xy = np.median(P[sel], axis=0)
        spread = P[sel] - xy
        sig = np.sqrt(np.mean(spread ** 2, axis=0) + (0.5 * px) ** 2)
        cand = {"x_um": float(xy[0]), "y_um": float(xy[1]), "width_um": w, "height_um": h,
                "n_agree": int(len(sel)), "n_refs": len(votes),
                "mean_score": float(np.mean([votes[j]["score"] for j in sel])),
                "mean_margin": float(np.mean([votes[j]["margin"] for j in sel])),
                "sigma_um": [float(sig[0]), float(sig[1])], "pixel_um": px,
                "agreeing": [votes[j]["reference"] for j in sel],
                "outliers": [votes[j]["reference"] for j in range(len(votes)) if j not in sel],
                "votes": votes}
        if best is None or (cand["n_agree"], cand["mean_score"]) > (best["n_agree"],
                                                                     best["mean_score"]):
            best = cand
    return best


def _placement_warp(moving: Raster, loc: dict) -> Warp:
    """Pull warp that puts ``moving``'s metadata region onto the located true region."""
    r = moving.region
    sx, sy = r.width_um / loc["width_um"], r.height_um / loc["height_um"]
    return Warp(np.array([[sx, 0, r.x_um - sx * loc["x_um"]],
                          [0, sy, r.y_um - sy * loc["y_um"]], [0, 0, 1.0]]))


def _consensus_confidence(loc: dict) -> float:
    """Confidence of a consensus placement: agreeing references, NCC, and spread."""
    n = loc["n_agree"]
    base = 0.3 + 0.15 * min(n - 1, 3) + 0.4 * float(np.clip((loc["mean_score"] - 0.3) / 0.4,
                                                            0, 1))
    sig = max(loc["sigma_um"])
    return float(np.clip(base, 0, 0.95) * np.exp(-0.5 * (sig / max(STABILITY_TOL_UM * 2,
                                                                  2 * loc["pixel_um"])) ** 2))


# =============================================================================
# Sample-level alignment
# =============================================================================

GROUP_OF = {Modality.SE: "SE", Modality.BSD: "BSD", Modality.EDS: "EDS", Modality.AFM: "SPM",
            Modality.CONTACT: "SPM", Modality.FIRE: "SPM", Modality.UNKNOWN: "OTHER"}
_REF_PREFERENCE = ("SE", "BSD", "SPM", "EDS", "OTHER")
SAMPLE_ELEMENTS = {"brass": ("Cu", "Zn"), "ps_ldpe": ("C", "O"),
                   "nb3sn": ("C", "N", "O", "Al", "Si", "Cu", "Nb", "Sn", "Ta")}


def _image_channels(f: Field) -> list[Channel]:
    return [c for c in f.channels.values()
            if c.kind == "image" and c.region is not None and c.image_shape is not None]


def _same_scan(a: Channel, b: Channel) -> bool:
    return (a.image_shape == b.image_shape and a.region is not None and b.region is not None
            and np.allclose(a.region.bounds, b.region.bounds, atol=1e-6))


#: scan-line jitter must exceed column-to-column variation by this factor to be removed
STRIPE_RATIO = 3.0


def _line_steps(a: np.ndarray, axis: int) -> np.ndarray:
    """Median step between neighbouring lines along ``axis`` (0: rows)."""
    d = np.diff(a, axis=axis)
    return np.nanmedian(d, axis=1 - axis)


def stripe_score(a: np.ndarray) -> float:
    """Scan-line jitter: robust spread of row-to-row median steps over the same for
    columns. An image without line artefacts scores about 1 (the content is the same
    in both directions on average); a charging or drift-striped frame scores far above.
    """
    a = np.asarray(a, float)
    if a.ndim != 2 or min(a.shape) < 16 or not np.isfinite(a).any():
        return 1.0
    r, c = _line_steps(a, 0), _line_steps(a, 1)
    mad = lambda v: float(np.nanmedian(np.abs(v - np.nanmedian(v)))) + 1e-12
    return mad(r) / mad(c)


def destripe(a: np.ndarray) -> np.ndarray:
    """Remove scan-line offsets ("align rows" by median of differences, the standard SPM
    and SEM line levelling), only when :func:`stripe_score` exceeds
    :data:`STRIPE_RATIO`.

    The cumulative median step between rows is the line-offset profile and is
    subtracted in full. Keeping its slow part was tried: charging offsets drift like a
    random walk, so the slow part leaves horizontal banding that the registration then
    reads as a 1-D band pattern and loses the shift along it.
    """
    a = np.asarray(a, float)
    if stripe_score(a) < STRIPE_RATIO:
        return a
    steps = np.nan_to_num(_line_steps(a, 0))
    prof = np.concatenate([[0.0], np.cumsum(steps)])
    return a - prof[:, None]


def _group_raster(chs: Sequence[Channel], group: str) -> Raster:
    """A representative image for a channel group (used to register the group), with
    scan-line stripes removed when the frame has them (:func:`destripe`)."""
    r = _group_raster_raw(chs, group)
    return Raster(destripe(r.data), r.region, r.name)


def _group_raster_raw(chs: Sequence[Channel], group: str) -> Raster:
    lead = _group_leader(chs, group)
    same = [c for c in chs if _same_scan(c, lead)]
    if group == "BSD":
        quads = [c for c in same if c.quadrant]
        if len(quads) >= 2:
            return Raster(sum(np.asarray(c.data, float) for c in quads), lead.region, "BSD_sum")
    if group == "EDS" and len(same) >= 2:
        stack = np.stack([_normalise(ndimage.gaussian_filter(np.asarray(c.data, float), 1.0))
                          for c in same], -1).reshape(-1, len(same))
        stack -= stack.mean(0)
        _, _, vt = np.linalg.svd(stack, full_matrices=False)
        pc1 = (stack @ vt[0]).reshape(lead.image_shape)
        return Raster(pc1, lead.region, "EDS_PC1")
    a = np.asarray(lead.data, float)
    if group == "EDS":
        a = ndimage.gaussian_filter(a, 1.0)
    return Raster(a, lead.region, lead.name)


def _group_leader(chs: Sequence[Channel], group: str) -> Channel:
    order = {"SE": ("SE",), "BSD": ("BSD_composition", "BSD_Q1", "BSD_sum", "BSD"),
             "SPM": ("AFM_height", "contact_height", "FIRE_height", "AFM_phase"),
             }.get(group, ())
    for name in order:
        for c in chs:
            if c.name == name:
                return c
    # EDS (and fallbacks): finest map set; ties broken by how many maps share the scan
    return max(chs, key=lambda c: (np.prod(c.image_shape), sum(_same_scan(c, d) for d in chs),
                                   c.name != "EDS_total"))


def derive_eds_maps(sample: CorrelativeSample) -> list[str]:
    """Add element maps integrated from EDS spectrum images where maps are missing."""
    added = []
    elements = SAMPLE_ELEMENTS.get(sample.sample_type, ())
    for f in sample.fields.values():
        for si in [c for c in f.channels.values() if c.kind == "spectrum_image"]:
            if si.energy_axis_keV is None or si.region is None:
                continue
            for el in elements:
                name = f"EDS_{el}"
                if name in f.channels or el not in XRAY_LINES_KEV:
                    continue
                e = si.energy_axis_keV
                from .data_loader import _DEFAULT_LINE
                line_e = XRAY_LINES_KEV[el][_DEFAULT_LINE[el]]
                if not (e[0] < line_e < e[-1]):
                    continue

                def loader(si=si, el=el):
                    return element_map_from_si(si, el)[0]
                ch = Channel(name=name, modality=Modality.EDS, kind="image", source=si.source,
                             units="counts", region=si.region, pixel_size_um=si.pixel_size_um,
                             shape=si.image_shape, dtype="float64", element=el,
                             xray_line=_DEFAULT_LINE[el], field_id=f.field_id,
                             notes=[f"derived from {si.name} ({el} {_DEFAULT_LINE[el]} window, "
                                    "background-subtracted)"], _loader=loader)
                f.channels[name] = ch
                added.append(f"{f.field_id}:{name}")
        # total-count map for registration and SNR estimates
        for si in [c for c in f.channels.values() if c.kind == "spectrum_image"]:
            if "EDS_total" not in f.channels and si.region is not None:
                f.channels["EDS_total"] = Channel(
                    name="EDS_total", modality=Modality.EDS, kind="image", source=si.source,
                    units="counts", region=si.region, pixel_size_um=si.pixel_size_um,
                    shape=si.image_shape, dtype="float64", field_id=f.field_id,
                    notes=[f"total counts of {si.name}"],
                    _loader=lambda si=si: np.asarray(si.data, float).sum(-1))
                added.append(f"{f.field_id}:EDS_total")
    return added


@dataclass
class SampleAlignment:
    """Pull warps for every image channel, plus all registration diagnostics."""

    sample: CorrelativeSample
    field_warps: dict[str, Warp] = field(default_factory=dict)
    channel_warps: dict[tuple[str, str], Warp] = field(default_factory=dict)
    channel_results: dict[tuple[str, str], RegistrationResult] = field(default_factory=dict)
    field_results: dict[str, RegistrationResult] = field(default_factory=dict)
    shared_scan: dict[tuple[str, str], str] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    # field -> (parent, 3x3 pull map parent-frame µm -> this field's frame µm) for fields
    # placed in their parent from the images (separate sessions); such a field is the
    # root of its own frame, so registrations inside it are unaffected
    frame_links: dict[str, tuple[str, np.ndarray]] = field(default_factory=dict)

    def frame_of(self, field_id: str) -> str:
        """Id of the field whose frame ``field_id`` lives in (a linked field or a root)."""
        f = field_id
        while True:
            if f in self.frame_links:
                return f
            p = self.sample.fields[f].parent_id
            if p is None:
                return f
            f = p

    def _to_top(self, frame: str) -> np.ndarray:
        M = np.eye(3)
        while frame in self.frame_links:
            parent, pull = self.frame_links[frame]
            M = np.linalg.inv(pull) @ M      # this frame -> parent's frame
            frame = self.frame_of(parent)
        return M

    def frame_map(self, a: str, b: str) -> np.ndarray | None:
        """3x3 map from frame ``a`` coordinates to frame ``b`` coordinates (None if same)."""
        if a == b:
            return None
        return np.linalg.inv(self._to_top(b)) @ self._to_top(a)

    def confidence(self, field_id: str, name: str) -> float:
        key = (field_id, name)
        if key in self.channel_results:
            c = self.channel_results[key].confidence
        elif key in self.shared_scan:
            lead = self.shared_scan[key]
            c = self.channel_results[(field_id, lead)].confidence \
                if (field_id, lead) in self.channel_results else 1.0
        else:
            c = 1.0
        # a frame link (image placement) relates frames; it does not weaken the field's
        # own layers in its own frame
        fr = None if field_id in self.frame_links else self.field_results.get(field_id)
        return float(c * (fr.confidence if fr else 1.0) ** 0.5)

    def summary(self) -> dict:
        return {
            "fields": {fid: r.summary() for fid, r in self.field_results.items()},
            "channels": {f"{k[0]}:{k[1]}": r.summary() for k, r in self.channel_results.items()},
            "shared_scan": {f"{k[0]}:{k[1]}": v for k, v in self.shared_scan.items()},
            "notes": list(self.notes),
        }


def align_sample(sample: CorrelativeSample, *, tps_spm: bool = True, model: str = "affine",
                 derive_eds: bool = True) -> SampleAlignment:
    """Register every field to its parent and every channel group to its field reference."""
    if derive_eds:
        derive_eds_maps(sample)
    al = SampleAlignment(sample)
    order = _topological(sample)
    for fid in order:
        f = sample.fields[fid]
        chs = _image_channels(f)
        if not chs:
            al.field_warps[fid] = al.field_warps.get(f.parent_id, Warp()) if f.parent_id \
                else Warp()
            continue
        groups: dict[str, list[Channel]] = {}
        for c in chs:
            groups.setdefault(GROUP_OF[c.modality], []).append(c)
        ref_group = next(g for g in _REF_PREFERENCE if g in groups)
        ref_ch = _group_leader(groups[ref_group], ref_group)
        ref_raster = _group_raster(groups[ref_group], ref_group)
        # ---- field placement relative to parent ------------------------------
        A_F = Warp()
        if f.parent_id:
            parent = sample.fields[f.parent_id]
            A_P = al.field_warps.get(f.parent_id, Warp())
            p_ch = _counterpart(parent, ref_ch, groups)
            if p_ch is not None:
                p_raster = Raster.from_channel(p_ch)
                # the parent channel sits where its own registration put it (affine part:
                # its TPS drift field is a local correction, too noisy to chain)
                p_warp = Warp(al.channel_warps.get((f.parent_id, p_ch.name), A_P).M.copy())
                moving = ref_raster
                placed = f.placement is not None and "pull_M" in f.placement
                if placed:
                    # image-based pose (rotation, scale, shift) from the parent's frame to
                    # this field's own metadata frame; refine the shift only, on the
                    # footprint where the pose puts the field, without the wide search
                    # (a lattice-like sample would let it jump to a look-alike site)
                    init = Warp(np.asarray(f.placement["pull_M"], float) @ A_P.M)
                    bx0, by0, bx1, by1 = _true_bbox(ref_raster.region, init)
                    px = max(max(p_raster.pixel_um), max(ref_raster.pixel_um))
                    grid = CommonGrid.from_region(ScanRegion(bx0, by0, bx1 - bx0, by1 - by0), px)
                    res = register(p_raster, moving, fixed_warp=p_warp, init=init,
                                   model="translation", grid=grid, wide=False)
                    res.metrics["parent_channel"] = p_ch.name
                    res.metrics["placement"] = {k: v for k, v in f.placement.items()
                                                if k != "pull_M"}
                    shift = np.hypot(*(res.warp.M[:2, 2] - init.M[:2, 2]))
                    if shift > 3 * px:  # refinement left the verified pose: keep the pose
                        res.warp = Warp(init.M.copy())
                        al.notes.append(f"{fid}: refinement moved {shift:.2f} µm off the "
                                        "image placement; placement kept")
                    # confidence from the placement's own checks: the refinement at the
                    # overview's pixel size is weak evidence on its own
                    z, q = f.placement.get("z"), f.placement.get("quarters_agree")
                    if z is not None and q is not None:
                        res.confidence = max(res.confidence,
                                             float(min(1.0, z / 10.0) * q / 4.0))
                    res.method = f"image_placement+{res.method}"
                    al.notes.append(f"{fid}: placed in {f.parent_id} from the images "
                                    f"({f.nesting_evidence})")
                    al.field_results[fid] = res
                    # the field keeps its own frame (everything inside it registers as
                    # before); the pose links the two frames for stacks that mix them
                    al.frame_links[fid] = (f.parent_id, res.warp.M.copy())
                    A_F = Warp()
                elif not ref_raster.region.absolute:
                    x, y, score = locate_in_parent(p_raster, ref_raster)
                    shift = translation(ref_raster.region.x_um - x, ref_raster.region.y_um - y)
                    init = Warp(shift @ A_P.M)
                    al.notes.append(f"{fid}: located inside {f.parent_id} by template matching "
                                    f"at ({x:.4g}, {y:.4g}) µm, score {score:.2f}")
                else:
                    init = Warp(A_P.M.copy())
                if not placed:
                    res = register(p_raster, moving, fixed_warp=p_warp, init=init,
                                   model="translation")
                    res.metrics["parent_channel"] = p_ch.name
                    res = _second_route(al, parent, p_ch, p_raster, p_warp, moving, res)
                    al.field_results[fid] = res
                    A_F = Warp(res.warp.M)
            else:
                A_F = Warp(A_P.M.copy())
                al.notes.append(f"{fid}: no channel comparable with parent {f.parent_id}; "
                                "metadata placement kept")
        al.field_warps[fid] = A_F
        # ---- groups inside the field -----------------------------------------
        for gname, members in groups.items():
            lead = _group_leader(members, gname)
            if gname == ref_group or _same_scan(lead, ref_ch) and gname in ("SE", "BSD"):
                lead_warp = A_F
                if gname != ref_group:
                    al.shared_scan[(fid, lead.name)] = ref_ch.name
            else:
                fixed = ref_raster
                if gname == "EDS" and "BSD" in groups and ref_group != "BSD":
                    fixed = _group_raster(groups["BSD"], "BSD")  # composition vs composition
                res = register(fixed, _group_raster(members, gname), fixed_warp=A_F,
                               init=Warp(A_F.M.copy()), model=model,
                               tps=(tps_spm and gname == "SPM"))
                if fixed is not ref_raster and res.confidence < WEAK_EDS_CONFIDENCE:
                    res = _eds_second_route(res, ref_raster, ref_ch.name,
                                            _group_raster(members, gname), A_F, model)
                if gname == "SPM":
                    _cross_check(res, f, _group_raster(members, gname), A_F, model)
                al.channel_results[(fid, lead.name)] = res
                lead_warp = res.warp
            for c in members:
                if c is lead or _same_scan(c, lead):
                    al.channel_warps[(fid, c.name)] = lead_warp
                    if c is not lead:
                        al.shared_scan[(fid, c.name)] = lead.name
                else:
                    res = register(Raster.from_channel(lead), Raster.from_channel(c),
                                   fixed_warp=lead_warp, init=Warp(lead_warp.M.copy()),
                                   model=model)
                    al.channel_results[(fid, c.name)] = res
                    al.channel_warps[(fid, c.name)] = res.warp
        if "SPM" in groups and "SPM" != ref_group:
            _relocate_weak_spm(al, sample, f, groups, ref_ch, A_F)
    return al


#: below this confidence an SPM placement is re-tested by consensus template location
WEAK_SPM_CONFIDENCE = 0.3
#: below this confidence an EDS placement against BSD is re-tried against the field
#: reference (SE): grain channelling contrast puts edges into every BSD quadrant that the
#: element maps do not have
WEAK_EDS_CONFIDENCE = 0.3


def _eds_second_route(res: RegistrationResult, ref: Raster, ref_name: str, moving: Raster,
                      A_F: Warp, model: str) -> RegistrationResult:
    """Register the EDS group against the field reference too and keep the more
    confident placement; if the two agree, their agreement is scored a contrario."""
    alt = register(ref, moving, fixed_warp=A_F, init=Warp(A_F.M.copy()), model=model)
    e1 = np.array(res.summary()["correction_um"])
    e2 = np.array(alt.summary()["correction_um"])
    floor = 2 * max(max(ref.pixel_um), max(moving.pixel_um))
    agree = float(np.hypot(*(e1 - e2))) <= floor
    cons = consensus_confidence([e1, e2], moving.region, floor) if agree else 0.0
    best = alt if alt.confidence > res.confidence else res
    best.metrics["eds_routes"] = {
        "bsd": {"correction_um": [round(float(v), 4) for v in e1],
                "confidence": round(res.confidence, 4)},
        ref_name: {"correction_um": [round(float(v), 4) for v in e2],
                   "confidence": round(alt.confidence, 4)},
        "kept": ref_name if best is alt else "bsd", "agree": agree}
    if agree:
        best.confidence = max(best.confidence, cons)
    if best is alt:
        best.method = f"{ref_name}_route+{best.method}"
    return best


def _field_references(al: SampleAlignment, f: Field, exclude: Iterable[str] = ()
                      ) -> list[tuple[Raster, Warp]]:
    """Independent, already-placed SEM references of a field: SE, BSD (composition) and
    each EDS element map, each with its own registered pull warp."""
    A_F = al.field_warps.get(f.field_id, Warp())
    out = []
    skip = set(exclude)
    for c in _image_channels(f):
        if c.name in skip or c.name in ("EDS_total",) or GROUP_OF[c.modality] == "SPM":
            continue
        if GROUP_OF[c.modality] not in ("SE", "BSD", "EDS"):
            continue
        if c.modality == Modality.BSD and c.name not in ("BSD_composition", "BSD_sum"):
            continue
        w = al.channel_warps.get((f.field_id, c.name), A_F)
        try:
            out.append((Raster.from_channel(c), w))
        except ValueError:
            continue
    return out


def _reference_trust(al: SampleAlignment, f: Field, names: Iterable[str]) -> float:
    """How well the agreeing references are themselves placed: the best of their own
    registration confidences (1 for a reference that defines the field's frame).

    A map located inside references inherits their placement: if every reference
    was itself placed badly (e.g. EDS maps registered to a BSD image striped by
    charging), agreement among them only says where the bad placement put them.
    """
    best = 0.0
    for n in names:
        r = al.channel_results.get((f.field_id, n))
        w = al.channel_warps.get((f.field_id, n))
        if r is None and w is not None:  # a group member shares its leader's registration
            r = next((v for (fid, _), v in al.channel_results.items()
                      if fid == f.field_id and np.allclose(v.warp.M, w.M)), None)
        best = max(best, 1.0 if r is None else float(r.confidence))
    return best


def _spm_widths(sample: CorrelativeSample, moving: Raster) -> list[float]:
    """Candidate true scan widths: the saved one, plus the width the scan would have at
    the pixel size of every other SPM scan in this sample (a scan saved with another
    scan's size or calibration). Rounded to 0.1 %, duplicates removed."""
    W = moving.region.width_um
    nx = moving.data.shape[1]
    out = {W}
    for f in sample.fields.values():
        for c in _image_channels(f):
            if GROUP_OF[c.modality] != "SPM" or c.region is None or not c.image_shape:
                continue
            w = nx * c.region.width_um / c.image_shape[1]
            if abs(w - W) > 0.05 * W and all(abs(w - o) > 1e-3 * o for o in out):
                out.add(w)
    return sorted(out)


def _relocate_weak_spm(al: SampleAlignment, sample: CorrelativeSample, f: Field,
                       groups: dict[str, list[Channel]], ref_ch: Channel, A_F: Warp) -> None:
    """Re-place an SPM group whose registration to the SEM is weak or was rejected.

    The SPM image is located inside every independent SEM reference of the field (SE,
    BSD and each EDS element map) by :func:`consensus_locate`; candidate scan widths
    are the saved one and those of other SPM scans with the same pixel count. A new
    placement needs at least two references that agree, and it replaces the weak one
    only if its confidence is higher.
    """
    lead = _group_leader(groups["SPM"], "SPM")
    key = (f.field_id, lead.name)
    old = al.channel_results.get(key)
    if old is None or (old.method != "metadata_only" and old.confidence >= WEAK_SPM_CONFIDENCE):
        return
    if old.metrics.get("cross_check", {}).get("agrees"):
        return  # an independent height reference already confirms it
    refs = _field_references(al, f)
    if len(refs) < 2:
        return
    moving = _group_raster(groups["SPM"], "SPM")
    try:
        loc = consensus_locate(refs, moving, _spm_widths(sample, moving), level=True)
    except Exception as e:  # pragma: no cover - a failed attempt keeps the old placement
        al.notes.append(f"{f.field_id}: SPM consensus location failed ({e})")
        return
    if loc is None:
        old.metrics["consensus_locate"] = "no two references agree"
        return
    conf = _consensus_confidence(loc) * _reference_trust(al, f, loc["agreeing"])
    warp = _placement_warp(moving, loc)
    cx, cy = loc["x_um"] + loc["width_um"] / 2, loc["y_um"] + loc["height_um"] / 2
    a, b = old.warp.correction_at(cx, cy), warp.correction_at(cx, cy)
    d_old = float(math.hypot(a[0] - b[0], a[1] - b[1]))
    tol = max(1.0, 3 * loc["pixel_um"])
    if old.method != "metadata_only" and d_old <= tol and \
            abs(loc["width_um"] - moving.region.width_um) <= 0.05 * moving.region.width_um:
        # the consensus confirms the weak placement: keep it, combine confidences
        old.metrics["consensus_locate"] = {**_loc_summary(loc, conf), "agrees": True,
                                           "difference_um": round(d_old, 4)}
        old.confidence = 1.0 - (1.0 - old.confidence) * (1.0 - conf)
        return
    if conf <= old.confidence:
        old.metrics["consensus_locate"] = _loc_summary(loc, conf)
        return
    grid = CommonGrid.from_region(ScanRegion(loc["x_um"], loc["y_um"], loc["width_um"],
                                             loc["height_um"]), loc["pixel_um"])
    res = RegistrationResult(lead.name, "+".join(loc["agreeing"]), warp,
                             f"consensus_locate[{loc['n_agree']}/{loc['n_refs']} references]",
                             conf, grid, np.full(grid.shape, float(max(loc["sigma_um"]))),
                             {"consensus": _loc_summary(loc, conf),
                              "replaced": {"method": old.method,
                                           "confidence": round(old.confidence, 4),
                                           **({"note": old.metrics["note"]}
                                              if "note" in old.metrics else {})},
                              "uncertainty": {"sigma_x_um": round(loc["sigma_um"][0], 4),
                                              "sigma_y_um": round(loc["sigma_um"][1], 4),
                                              "sigma_major_um": round(max(loc["sigma_um"]), 4),
                                              "source": "spread of agreeing references"}})
    W = moving.region.width_um
    if abs(loc["width_um"] - W) > 0.05 * W:
        res.metrics["scan_size_um"] = {"saved": round(W, 4), "found": round(loc["width_um"], 4)}
        al.notes.append(f"{f.field_id}: {lead.name} matches the SEM only as a "
                        f"{loc['width_um']:.4g} µm scan (saved as {W:.4g} µm); "
                        f"{loc['n_agree']} references agree within "
                        f"{max(loc['sigma_um']):.2f} µm")
    al.channel_results[key] = res
    for c in groups["SPM"]:
        if c is lead or _same_scan(c, lead):
            al.channel_warps[(f.field_id, c.name)] = warp


def _loc_summary(loc: dict, conf: float) -> dict:
    return {"top_left_um": [round(loc["x_um"], 4), round(loc["y_um"], 4)],
            "width_um": round(loc["width_um"], 4), "agreeing": loc["agreeing"],
            "outliers": loc["outliers"], "mean_ncc": round(loc["mean_score"], 4),
            "sigma_um": [round(v, 4) for v in loc["sigma_um"]], "confidence": round(conf, 4)}


def _second_route(al: SampleAlignment, parent: Field, p_ch: Channel, p_raster: Raster,
                  p_warp: Warp, moving: Raster, res: RegistrationResult) -> RegistrationResult:
    """Place a nested field a second, independent way and reconcile the two routes.

    Route A (``res``) registers the child to its parent counterpart (same modality
    where possible). Route B locates the child inside the parent's other references
    (SE/BSD/EDS maps) by :func:`consensus_locate`. If the routes agree, the
    confidences combine as independent tests. If A is weak or disagrees, A is re-run
    from B's placement; when that agrees with B it is used, otherwise B is used if it
    is the more confident one.
    """
    refs = _field_references(al, parent, exclude=(p_ch.name,))
    if len(refs) < 2:
        return res
    try:
        loc = consensus_locate(refs, moving, level=GROUP_OF.get(p_ch.modality) == "SPM"
                               or "height" in moving.name.lower())
    except Exception as e:  # pragma: no cover
        res.metrics["second_route"] = {"error": str(e)}
        return res
    if loc is None:
        res.metrics["second_route"] = {"result": "no two references agree"}
        return res
    conf_b = _consensus_confidence(loc) * _reference_trust(al, parent, loc["agreeing"])
    tol = max(1.0, 3 * loc["pixel_um"])
    warp_b = _placement_warp(moving, loc)
    r = moving.region
    cx, cy = loc["x_um"] + loc["width_um"] / 2, loc["y_um"] + loc["height_um"] / 2

    def diff(w: Warp) -> float:
        a, b = w.correction_at(cx, cy), warp_b.correction_at(cx, cy)
        return float(math.hypot(a[0] - b[0], a[1] - b[1]))

    info = {"method": "consensus_locate", **_loc_summary(loc, conf_b),
            "route_a": {"method": res.method, "confidence": round(res.confidence, 4),
                        "difference_um": round(diff(res.warp), 4)}}
    if res.method != "metadata_only" and diff(res.warp) <= tol:
        info["agrees"] = True
        res.confidence = 1.0 - (1.0 - res.confidence) * (1.0 - conf_b)
        res.metrics["second_route"] = info
        return res
    # re-run route A from route B's placement (same-modality refinement)
    bx0, by0, bx1, by1 = _true_bbox(r, warp_b)
    px = max(max(p_raster.pixel_um), max(moving.pixel_um))
    grid = CommonGrid.from_region(ScanRegion(bx0, by0, bx1 - bx0, by1 - by0), px)
    try:
        res2 = register(p_raster, moving, fixed_warp=p_warp, init=warp_b, grid=grid,
                        model="translation", wide=False)
        res2.metrics["parent_channel"] = p_ch.name
    except Exception:  # pragma: no cover
        res2 = None
    if res2 is not None and not res2.method.startswith("metadata") and \
            res2.confidence >= WEAK_SPM_CONFIDENCE and diff(res2.warp) <= tol:
        info["agrees"] = True
        info["route_a_restarted"] = {"method": res2.method,
                                     "confidence": round(res2.confidence, 4),
                                     "difference_um": round(diff(res2.warp), 4)}
        res2.confidence = 1.0 - (1.0 - res2.confidence) * (1.0 - conf_b)
        res2.method = "consensus_locate+" + res2.method
        res2.metrics["second_route"] = info
        return res2
    info["agrees"] = False
    if conf_b > res.confidence:
        out = RegistrationResult(moving.name, "+".join(loc["agreeing"]), warp_b,
                                 f"consensus_locate[{loc['n_agree']}/{loc['n_refs']} references]",
                                 conf_b, grid, np.full(grid.shape, float(max(loc["sigma_um"]))),
                                 {"second_route": info, "parent_channel": p_ch.name})
        return out
    res.confidence = min(res.confidence, 0.25)  # contested
    res.metrics["second_route"] = info
    return res


# Coarse phase correlation accepts |shift| <= 0.35 of the grid on each axis, so a failed
# registration lands anywhere in a window 0.7 x 0.7 of the moving frame.
SEARCH_FRACTION = 0.7


def consensus_confidence(points_um, region: ScanRegion, floor_um: float,
                         n_tests: int = 1) -> float:
    """Confidence that independent placements agree because they are right.

    A contrario test (Desolneux, Moisan & Morel, IJCV 2000; *From Gestalt Theory to
    Image Analysis*, 2008): under the null hypothesis that each route failed, its
    correction is uniform over the search window, so k routes fall within the observed
    radius r of the first with probability p**(k-1), p = pi r**2 / window area. The
    number of false alarms is n_tests * p**(k-1), and the confidence 1 - NFA. ``r`` is
    the largest pairwise distance, at least ``floor_um`` (registration precision).

    Failed routes are not uniform: on the real packages 48 of 70 deliberately wrong
    registrations (the AFM, FIRE and BSD-height maps flipped or rotated) fell back to
    the saved stage position. Agreement within ``r`` of zero correction is therefore no
    evidence and scores 0. Away from zero, 0 of 86 pairs of failed routes agreed within
    1 µm, where this model predicts 0.3-1.3 % (``tools/consensus_null.py``).
    """
    P = np.asarray(points_um, float).reshape(-1, 2)
    if len(P) < 2:
        return 0.0
    r = max(floor_um, float(np.max(np.linalg.norm(P[:, None] - P[None], axis=-1))))
    if float(np.linalg.norm(P.mean(0))) <= r + floor_um:
        return 0.0  # where every failed route lands: the saved position
    area = (SEARCH_FRACTION * region.width_um) * (SEARCH_FRACTION * region.height_um)
    p = min(1.0, math.pi * r * r / max(area, 1e-12))
    return float(max(0.0, 1.0 - n_tests * p ** (len(P) - 1)))


def _cross_check(res: RegistrationResult, f: Field, moving: Raster, A_F: Warp, model: str,
                 ref_name: str = "BSD_height", tol_um: float = 0.5) -> None:
    """Register the AFM a second time, to an independent height reference.

    A saved BSD height reconstruction shares the SE/BSD frame but carries height
    contrast, so it is an independent estimate of the same placement. Agreement
    (within ``tol_um`` or two reference pixels) combines the two confidences as
    independent tests; disagreement caps the confidence at 0.25 ("contested", above
    the 0.1 of a metadata-only fallback) and ``difference_um`` is the size of the
    placement uncertainty.
    """
    ch = f.channels.get(ref_name)
    if ch is None or ch.region is None or res.method == "metadata_only":
        return
    try:
        ref = Raster.from_channel(ch)
        r2 = register(ref, moving, fixed_warp=A_F, init=Warp(A_F.M.copy()), model=model)
    except Exception as e:  # pragma: no cover - defensive: the check must not sink alignment
        res.metrics["cross_check"] = {"reference": ref_name, "error": str(e)}
        return
    g = res.grid
    cx, cy = g.x0 + g.dx * g.nx / 2, g.y0 + g.dy * g.ny / 2
    e1, e2 = res.warp.correction_at(cx, cy), r2.warp.correction_at(cx, cy)
    diff = float(math.hypot(e1[0] - e2[0], e1[1] - e2[1]))
    agrees = r2.method != "metadata_only" and diff <= max(tol_um, 2 * max(ref.pixel_um))
    before = res.confidence
    tol = max(tol_um, 2 * max(ref.pixel_um))
    tie = None
    floor = 2 * max(max(ref.pixel_um), max(moving.pixel_um))
    consensus = None
    if agrees:
        # two routes that each look weak still agree only rarely by chance
        consensus = consensus_confidence([e1, e2], moving.region, floor)
        res.confidence = max(1.0 - (1.0 - before) * (1.0 - r2.confidence), consensus)
    else:
        res.confidence = min(before, 0.25)
        tie = _tie_break(res, f, A_F, model, e1, e2, (cx, cy), tol, exclude=ref_name)
        if tie and tie["votes_main"] >= 1 and tie["votes_reference"] == 0:
            # same-scan maps share one scan, so together they are one independent route
            side = np.mean([v["correction_um"] for v in tie["votes"]
                            if v["sides_with"] == "main"], axis=0)
            # three routes were compared (main, reference, same-scan maps): three pairs
            consensus = consensus_confidence([e1, side], moving.region, floor, n_tests=3)
            # discounted by the chance that the dissenting reference is the right one
            res.confidence = max(res.confidence, consensus * (1.0 - r2.confidence))
    res.metrics["cross_check"] = {
        "reference": ref_name, "method": r2.method,
        "correction_um": [round(float(v), 4) for v in e2],
        "difference_um": round(diff, 4), "agrees": bool(agrees),
        "confidence_before": round(before, 4), "reference_confidence": round(r2.confidence, 4),
        **({"consensus_confidence": round(consensus, 4)} if consensus is not None else {}),
        **({"tie_break": tie} if tie else {})}


# Channels recorded in the same scan as AFM height: their placement is the AFM's, but
# their contrast (stiffness, adhesion, phase) is not topography, so matching them to
# the SEM is a further vote when the two height references disagree.
_SAME_SCAN = ("FIRE_stiffness", "FIRE_adhesion", "AFM_phase")


def _same_frame(a, b, tol: float = 0.02) -> bool:
    """Same scan frame, to within ``tol`` of its size (sidecars round differently)."""
    size = max(a.width_um, a.height_um, 1e-9)
    return all(abs(p - q) <= tol * size for p, q in ((a.x_um, b.x_um), (a.y_um, b.y_um),
                                                   (a.width_um, b.width_um),
                                                   (a.height_um, b.height_um)))


def _tie_break(res: RegistrationResult, f: Field, A_F: Warp, model: str, e_main, e_ref,
               at: tuple[float, float], tol: float, exclude: str) -> dict | None:
    afm = f.channels.get("AFM_height")
    fixed_ch = next((f.channels[n] for n in ("SE", "BSD_composition")
                     if n in f.channels and n != exclude and f.channels[n].region), None)
    if afm is None or afm.region is None or fixed_ch is None:
        return None
    fixed = Raster.from_channel(fixed_ch)
    votes = []
    for n in _SAME_SCAN:
        c = f.channels.get(n)
        if c is None or c.region is None or not _same_frame(c.region, afm.region):
            continue
        try:
            r = register(fixed, Raster.from_channel(c), fixed_warp=A_F,
                         init=Warp(A_F.M.copy()), model=model)
        except Exception:  # pragma: no cover - a failed vote is no vote
            continue
        if r.method == "metadata_only":
            continue
        e = r.warp.correction_at(*at)
        d_main = math.hypot(e[0] - e_main[0], e[1] - e_main[1])
        d_ref = math.hypot(e[0] - e_ref[0], e[1] - e_ref[1])
        votes.append({"channel": n, "fixed": fixed_ch.name,
                      "correction_um": [round(float(v), 4) for v in e],
                      "sides_with": ("main" if d_main <= tol and d_main < d_ref else
                                     "reference" if d_ref <= tol else "neither")})
    if not votes:
        return None
    return {"votes": votes,
            "votes_main": sum(v["sides_with"] == "main" for v in votes),
            "votes_reference": sum(v["sides_with"] == "reference" for v in votes)}


def _counterpart(parent: Field, ref_ch: Channel, groups: dict[str, list[Channel]]
                 ) -> Channel | None:
    pch = _image_channels(parent)
    if not pch:
        return None
    names = {c.name: c for c in pch}
    if ref_ch.name in names:
        return names[ref_ch.name]
    for g in ("SPM", "SE", "BSD", "EDS"):
        if g in groups:
            for c in groups[g]:
                if c.name in names:
                    return names[c.name]
    for pref in ("SE", "BSD_composition", "AFM_height"):
        if pref in names:
            return names[pref]
    return None


def _topological(sample: CorrelativeSample) -> list[str]:
    out: list[str] = []

    def visit(fid: str) -> None:
        out.append(fid)
        for c in sample.fields[fid].children:
            visit(c)
    for f in sample.root_fields:
        visit(f.field_id)
    out += [fid for fid in sample.fields if fid not in out]
    return out


# =============================================================================
# Aligned stacks (what downstream modules consume)
# =============================================================================

@dataclass
class AlignedStack:
    """All channels resampled onto one field's grid in the registered frame."""

    sample_id: str
    sample_type: str
    field_id: str
    grid: CommonGrid
    layers: dict[str, np.ndarray]
    units: dict[str, str | None]
    modality: dict[str, Modality]
    source_field: dict[str, str]
    confidence: dict[str, float]
    residual_um: np.ndarray  # worst-case residual over registered layers
    notes: list[str] = field(default_factory=list)
    native_pixel_um: dict[str, float] = field(default_factory=dict)  # modality -> finest
    layer_pixel_um: dict[str, float] = field(default_factory=dict)   # layer -> native pixel

    def has(self, *names: str) -> bool:
        return all(n in self.layers for n in names)

    def by_modality(self, *mods: Modality) -> list[str]:
        return [n for n, m in self.modality.items() if m in mods]

    def coverage(self, name: str) -> float:
        return float(np.isfinite(self.layers[name]).mean())

    def summary(self) -> dict:
        return {"field_id": self.field_id, "grid": self.grid.to_dict(),
                "layers": {n: {"units": self.units[n], "modality": self.modality[n].value,
                               "from_field": self.source_field[n],
                               "coverage": round(self.coverage(n), 4),
                               "confidence": round(self.confidence[n], 4)}
                           for n in self.layers},
                "residual_um": {"median": float(np.nanmedian(self.residual_um)),
                                "p95": float(np.nanpercentile(self.residual_um, 95))},
                "notes": self.notes}


def build_stack(al: SampleAlignment, field_id: str, pixel_um: float | None = None,
                include_ancestors: bool = True, include_descendants: bool = True,
                min_coverage: float = 0.05) -> AlignedStack:
    s = al.sample
    f = s.fields[field_id]
    if f.region is None:
        raise ValueError(f"{field_id}: no physical region")
    own = _image_channels(f)
    if pixel_um is None:
        cands = [min(c.pixel_size_um) for c in own if c.pixel_size_um
                 and c.modality != Modality.EDS] or \
                [min(c.pixel_size_um) for c in own if c.pixel_size_um]
        pixel_um = min(cands) if cands else f.region.width_um / 256
    A_F = al.field_warps.get(field_id, Warp())
    inv = np.linalg.inv(A_F.M)
    # A field placed in its parent with rotation / scale (image placement across
    # sessions) keeps its own frame: the stack grid is its own scan, and every layer is
    # pulled through own -> true (A_F⁻¹) -> source. Otherwise the stack is in the true
    # frame, as before.
    bx0, by0, bx1, by1 = _true_bbox(f.region, A_F)
    grid = CommonGrid.from_region(ScanRegion(bx0, by0, bx1 - bx0, by1 - by0), pixel_um)
    home = al.frame_of(field_id)

    def via(w: Warp | None, fid: str):
        """Pull warp for a layer of ``fid`` on this stack's grid (frames linked by an
        image placement differ by a rotation / scale / shift)."""
        T = al.frame_map(home, al.frame_of(fid))
        if T is None:
            return w
        return _Then(Warp(T), w or Warp())

    fields = [field_id]
    if include_ancestors:
        p = f.parent_id
        while p:
            fields.append(p)
            p = s.fields[p].parent_id
    if include_descendants:
        stack_ids = list(f.children)
        while stack_ids:
            c = stack_ids.pop()
            fields.append(c)
            stack_ids += s.fields[c].children

    layers, units, mods, src, conf, native, layer_px = {}, {}, {}, {}, {}, {}, {}
    residual = np.full(grid.shape, 0.5 * pixel_um)
    notes = []
    for fid in fields:
        for c in _image_channels(s.fields[fid]):
            name = c.name if fid == field_id or c.name not in layers else f"{c.name}@{fid}"
            if name in layers:
                continue
            warp = al.channel_warps.get((fid, c.name), al.field_warps.get(fid, Warp()))
            arr = resample(Raster.from_channel(c), grid, via(warp, fid))
            cov = float(np.isfinite(arr).mean())
            if cov < min_coverage:
                continue
            layers[name], units[name], mods[name], src[name] = arr, c.units, c.modality, fid
            if c.pixel_size_um:
                layer_px[name] = min(c.pixel_size_um)
                if layer_px[name] <= 4 * grid.dx:  # coarse context layers do not count
                    key_m = c.modality.value
                    native[key_m] = min(native.get(key_m, np.inf), min(c.pixel_size_um))
            conf[name] = al.confidence(fid, c.name)
            if fid != field_id:
                continue  # context layers from other fields do not set this field's residual
            key = (fid, c.name)
            rr = al.channel_results.get(key) or (al.channel_results.get(
                (fid, al.shared_scan[key])) if key in al.shared_scan else None)
            for r in (rr, al.field_results.get(fid)):
                if r is None:
                    continue
                if r.method == "metadata_only":
                    notes.append(f"{name}: registration rejected ({r.metrics.get('note', '')}); "
                                 "metadata placement used, excluded from the residual map")
                    continue
                rg = Raster(r.residual_um, r.grid.region)
                rr_on = resample(rg, grid)
                residual = np.fmax(residual, np.where(np.isfinite(arr), rr_on, np.nan))
    return AlignedStack(s.sample_id, s.sample_type, field_id, grid, layers, units, mods, src,
                        conf, residual, notes, native, layer_px)

"""Calibrated per-pixel uncertainty of the BSD-derived height.

The BSD height (4-quadrant photometric stereo, :mod:`src.bsd_geometry`) is a point
estimate. The planner needs to know *where* it can be trusted, in nm, so that it books
AFM only where BSD cannot say what the height is. This module predicts a per-pixel 1-σ
error ``sigma_nm`` of the BSD height relative to AFM and checks that it is calibrated:
where it says 5 nm, the real |BSD − AFM| error has an RMS of about 5 nm.

Two stages
----------
1. **Ensemble spread** ``σ_ens`` (:func:`bsd_height_ensemble`). Each member redoes the
   reconstruction with the choices that are not pinned down by the data perturbed:

   * noise resampling of the four quadrants (robust high-frequency noise estimate);
   * block bootstrap of the AFM calibration pixels (Poisson block weights) for the
     joint gain / Z-leak / plane fit, with the quadrant->axis orientation re-chosen in
     every replicate (orientation ambiguity shows up as spread);
   * integrator: Frankot-Chellappa and DCT-Poisson alternate between members;
   * registration jitter: the BSD height is shifted by a Gaussian sub-pixel offset whose
     width is the AFM registration uncertainty.

   ``σ_ens`` is the standard deviation over members. On its own it is far too small
   where the forward model is wrong (it measures *precision*, not *accuracy*).

2. **Calibration map** (:class:`HeightUncertaintyCalibrator`). A heteroscedastic
   log-linear model, ``log σ = β·f``, fitted by Gaussian negative log-likelihood on
   out-of-fold errors, maps local features to the expected error:

   ``log σ_ens``, local relief of the BSD height, slope × registration σ,
   composition-edge strength (Z leaks into the asymmetry at Z steps), distance from the
   AFM calibration pixels, and the in-sample residual RMS of the gain fit (a field-level
   scale that lets one map transfer between fields with 4 nm and 40 nm relief).

   Interval multipliers ``k68`` / ``k95`` are the empirical quantiles of the
   standardised residual ``|e|/σ`` on the calibration data (split-conformal), so the
   intervals ``±k·σ`` hold their coverage even when errors are not Gaussian.

Calibration data come from **cross-fitting** inside the AFM footprint: the footprint is
split in two along its long axis, the gain is fitted on one part and the errors are
taken on the other, so the map never learns from in-sample (optimistic) errors.

Errors follow the convention of :func:`src.bsd_geometry.height_metrics`: BSD and AFM
are compared after removing the best plane over the evaluated region.

Entry points
------------
* :func:`predict_height_uncertainty` – per-pixel σ for an :class:`AlignedStack`;
* :func:`roi_height_uncertainty` – ROI aggregate (predicted RMS error in nm, and the
  same relative to the local relief, in [0, 1], for the planner);
* :func:`calibration_metrics` – reliability bins, coverage, Spearman, per-ROI scores.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage, optimize, stats

from .bsd_geometry import decompose, frankot_chellappa, leak_basis, poisson_integrate

__all__ = ["FEATURES", "EnsembleResult", "HeightUncertainty", "HeightUncertaintyCalibrator",
           "estimate_noise", "bsd_height_ensemble", "cross_fit_samples", "split_mask",
           "strip_folds",
           "OFFSET", "predict_height_uncertainty", "predict_from_arrays", "roi_height_uncertainty",
           "calibration_metrics", "isotonic_fit", "synthetic_case", "DEFAULT_PRIOR",
           "attach_to_benchmark", "LocalErrorModel", "fit_local_error_model",
           "local_error_features"]

FEATURES = ("log_sig_ens", "log_relief", "log_slope_reg", "log_curv", "log_comp_edge",
            "log_dist", "log_cv_rel")
# every length feature is divided by the *regional* relief R of the BSD height (its std
# in a window of 1/8 of the field), and log R enters the model as a fixed offset:
# σ = R · exp(β·f). The map is then scale-free: it transfers between fields with 4 nm
# and 60 nm relief, and between regions of one field whose relief differs several-fold
# (on the real fields the BSD-height std tracks the AFM std between the two halves of
# the AFM footprint within 30 %, while the gain-fit residual does not). ``log_cv_rel``
# (cross-validated gain-fit RMSE / AFM rms in the calibration pixels) says how much of
# the relief BSD explains at all.
OFFSET = "log_scale"
FIELD_LEVEL = ("log_cv_rel",)  # constant within a field

# Prior calibration map fitted on synthetic phantoms only (brass, PS/LDPE, Nb3Sn,
# seeds 0-5, 192 px, `python tools/uncertainty_report.py --no-real --seeds 0 1 2 3 4 5
# --fit-prior`, equal weight per field). With enough AFM its intercept is refitted on
# the field (pooled shape, field scale); otherwise it is used as is. Coefficients:
# intercept, then FEATURES.
DEFAULT_PRIOR = {"beta": [-0.497379, 0.767806, -0.006136, -0.206034, 0.101299, -0.088682,
                          -0.374106, -0.076387],
                 "features": ["log_sig_ens", "log_relief", "log_slope_reg", "log_curv",
                              "log_comp_edge", "log_dist", "log_cv_rel"],
                 "k68": 0.7499, "k95": 2.0277,
                 "source": "synthetic phantoms, seeds 0-5, 3-fold cross-fit"}

_GAUSS_K68, _GAUSS_K95 = 0.9945, 1.96


# =============================================================================
# Small helpers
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


def estimate_noise(img: np.ndarray, sigma: float = 1.0) -> float:
    """Robust white-noise σ of an image from its high-frequency residual (MAD)."""
    a = _fill(img)
    hf = a - ndimage.gaussian_filter(a, sigma)
    v = hf[np.isfinite(img)] if np.isfinite(img).any() else hf.ravel()
    mad = float(np.median(np.abs(v - np.median(v))))
    # residual of white noise after subtracting a σ=1 Gaussian blur keeps 1-1/(4πσ²)
    return 1.4826 * mad / np.sqrt(max(1 - 1 / (4 * np.pi * sigma ** 2), 1e-3))


def _local_std(z: np.ndarray, w: int) -> np.ndarray:
    m = ndimage.uniform_filter(z, w)
    m2 = ndimage.uniform_filter(z * z, w)
    return np.sqrt(np.clip(m2 - m * m, 0, None))


def _plane_design(shape, idx):
    ny, nx = shape
    yy, xx = np.divmod(idx, nx)
    return xx / nx, yy / ny


def _remove_plane(d: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """``d`` minus its least-squares plane over ``mask`` (NaN outside the mask)."""
    out = np.full(d.shape, np.nan)
    m = mask & np.isfinite(d)
    if m.sum() < 3:
        return out
    idx = np.flatnonzero(m)
    X, Y = _plane_design(d.shape, idx)
    A = np.stack([X, Y, np.ones_like(X)], -1)
    coef, *_ = np.linalg.lstsq(A, d.ravel()[idx], rcond=None)
    out.ravel()[idx] = d.ravel()[idx] - A @ coef
    return out


def split_mask(mask: np.ndarray, axis: int | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Split a mask into two spatial halves (equal pixel counts) along its long axis."""
    ys, xs = np.nonzero(mask)
    if axis is None:
        axis = 1 if np.ptp(xs) >= np.ptp(ys) else 0
    coord = xs if axis == 1 else ys
    cut = np.median(coord)
    a = np.zeros_like(mask, bool)
    sel = coord <= cut
    a[ys[sel], xs[sel]] = True
    return a, mask & ~a


_DIHEDRAL = [(swap, sx, sy) for swap in (False, True) for sx in (1, -1) for sy in (1, -1)]


def _orient(ax, ay, o):
    swap, sx, sy = o
    if swap:
        ax, ay = ay, ax
    return sx * ax, sy * ay


def _wcorr(a, b, w):
    w = w / w.sum()
    am, bm = (w * a).sum(), (w * b).sum()
    cov = (w * (a - am) * (b - bm)).sum()
    return cov / np.sqrt((w * (a - am) ** 2).sum() * (w * (b - bm) ** 2).sum() + 1e-300)


# =============================================================================
# Stage 1: ensemble
# =============================================================================

@dataclass
class EnsembleResult:
    z_ref_nm: np.ndarray          # unperturbed reconstruction in the AFM frame (nm)
    sigma_ens_nm: np.ndarray      # std over members (nm)
    features: dict[str, np.ndarray]
    meta: dict = field(default_factory=dict)


def _block_weights(shape, block_px: int, rng) -> np.ndarray:
    ny, nx = shape
    by, bx = -(-ny // block_px), -(-nx // block_px)
    w = rng.poisson(1.0, (by, bx)).astype(float)
    return np.kron(w, np.ones((block_px, block_px)))[:ny, :nx]


def bsd_height_ensemble(quads, dx_nm: float, dy_nm: float, z_afm: np.ndarray,
                        fit_mask: np.ndarray, *, n_members: int = 12,
                        reg_sigma_px: float = 1.0, block_px: int | None = None,
                        orientation: tuple | None = None, leak: bool | str = "auto",
                        seed: int = 0, max_fit_px: int = 60000) -> EnsembleResult:
    """Ensemble of BSD height reconstructions calibrated on AFM inside ``fit_mask``.

    ``quads`` are the four aligned quadrant images (Q1..Q4), ``z_afm`` the AFM height in
    nm on the same grid (NaN where absent). Returns the reference height, the member
    spread and the per-pixel features used by the calibration map.
    """
    t0 = time.perf_counter()
    qs = [np.asarray(q, float) for q in quads]
    shape = qs[0].shape
    ny, nx = shape
    rng = np.random.default_rng(seed)
    dec0 = decompose(*qs)
    valid = np.isfinite(dec0.a_x) & np.isfinite(dec0.a_y)
    fit = fit_mask & valid & np.isfinite(z_afm)
    if fit.sum() < 50:
        raise ValueError("fewer than 50 AFM calibration pixels")
    if block_px is None:
        block_px = int(max(8, round(min(ny, nx) / 16)))
    noise = [estimate_noise(q) for q in qs]
    lb = leak_basis(dec0.composition)

    # calibration pixels: a fixed random subsample keeps every fit O(max_fit_px)
    fidx = np.flatnonzero(fit)
    if fidx.size > max_fit_px:
        fidx = np.sort(rng.choice(fidx, max_fit_px, replace=False))
    Xf, Yf = _plane_design(shape, fidx)
    zf = z_afm.ravel()[fidx]
    za = ndimage.gaussian_filter(_fill(z_afm), 1.0)
    gy, gx = np.gradient(za, dy_nm, dx_nm)
    gcat = np.r_[gx.ravel()[fidx], gy.ravel()[fidx]]
    # halves of the calibration pixels for the leak keep/drop decision
    h1, _ = split_mask(fit)
    in_h1 = h1.ravel()[fidx]

    def choose_orientation(ax, ay, w):
        if orientation is not None:
            return orientation, None
        ww = np.r_[w, w]
        scores = []
        for o in _DIHEDRAL:
            bx, by = _orient(ax, ay, o)
            scores.append(_wcorr(np.r_[bx.ravel()[fidx], by.ravel()[fidx]], gcat, ww))
        k = int(np.argmax(scores))
        return _DIHEDRAL[k], scores

    def solve(z1, lbs, w, use_leak):
        cols = [z1.ravel()[fidx]] + ([lbs.ravel()[fidx]] if use_leak else []) + \
               [Xf, Yf, np.ones_like(Xf)]
        A = np.stack(cols, -1)
        sw = np.sqrt(w)
        coef, *_ = np.linalg.lstsq(A * sw[:, None], zf * sw, rcond=None)
        return coef, A

    def predict(coef, z1, lbs, use_leak):
        Y, X = np.mgrid[:ny, :nx]
        out = coef[0] * z1 + coef[-3] * X / nx + coef[-2] * Y / ny + coef[-1]
        if use_leak:
            out = out + coef[1] * lbs
        return out

    # ---- reference member (no perturbation) -------------------------------------
    w1 = np.ones(fidx.size)
    o_ref, scores_ref = choose_orientation(dec0.a_x, dec0.a_y, w1)
    ax, ay = _orient(dec0.a_x, dec0.a_y, o_ref)
    z1_ref = frankot_chellappa(ax, ay, dx_nm, dy_nm)
    # 2-fold cross-fitted RMSE inside the calibration pixels (plane-levelled per fold,
    # like the test error), with and without the Z-leak term
    P = np.stack([Xf, Yf, np.ones_like(Xf)], -1)
    rm = {}
    for ul in (False, True):
        e2 = []
        for tr in (in_h1, ~in_h1):
            coef, A = solve(z1_ref, lb, tr.astype(float), ul)
            d = (A @ coef - zf)[~tr]
            pc, *_ = np.linalg.lstsq(P[~tr], d, rcond=None)
            e2.append((d - P[~tr] @ pc) ** 2)
        rm[ul] = float(np.sqrt(np.mean(np.concatenate(e2))))
    if leak == "auto":  # keep the Z-leak term only if it cuts the CV RMSE by > 5 %
        use_leak = rm[True] < 0.95 * rm[False]
    else:
        use_leak = bool(leak)
    coef_ref, A_ref = solve(z1_ref, lb, w1, use_leak)
    z_ref = predict(coef_ref, z1_ref, lb, use_leak)
    fit_rmse = float(np.sqrt(np.mean((A_ref @ coef_ref - zf) ** 2)))
    cv_rmse = rm[use_leak]

    # ---- perturbed members (streaming mean / variance) -------------------------------
    mean = np.zeros(shape)
    m2 = np.zeros(shape)
    orients, gains = [], []
    for i in range(n_members):
        qn = [q + s * rng.standard_normal(shape) for q, s in zip(qs, noise)]
        dec = decompose(*qn)
        w = _block_weights(shape, block_px, rng).ravel()[fidx]
        if w.sum() < 10:
            w = np.ones_like(w)
        o, _ = choose_orientation(dec.a_x, dec.a_y, w)
        bx, by = _orient(dec.a_x, dec.a_y, o)
        integ = frankot_chellappa if i % 2 == 0 else poisson_integrate
        z1 = integ(bx, by, dx_nm, dy_nm)
        d = rng.normal(0.0, reg_sigma_px, 2) if reg_sigma_px > 0 else (0.0, 0.0)
        z1 = ndimage.shift(z1, d, order=1, mode="nearest")
        # model choice: with leak="auto" half of the members flip the Z-leak decision,
        # so an unidentified leak term shows up as spread at composition edges
        ul = use_leak ^ bool(leak == "auto" and (i // 2) % 2 == 1)
        lbs = ndimage.shift(lb, d, order=1, mode="nearest") if ul else lb
        coef, _ = solve(z1, lbs, w, ul)
        zm = predict(coef, z1, lbs, ul)
        delta = zm - mean
        mean += delta / (i + 1)
        m2 += delta * (zm - mean)
        orients.append(o)
        gains.append(float(coef[0]))
    sig = np.sqrt(m2 / max(n_members - 1, 1))
    sig = np.where(valid, sig, np.nan)
    z_ref = np.where(valid, z_ref, np.nan)

    afm_rms = float(np.std(zf - P @ np.linalg.lstsq(P, zf, rcond=None)[0]))
    feats = _features(z_ref, sig, dec0.composition, fit, dx_nm, dy_nm, reg_sigma_px,
                      max(cv_rmse, fit_rmse), afm_rms)
    o_votes = {str(o): sum(1 for x in orients if x == o) for o in set(orients)}
    meta = {"n_members": n_members, "orientation_ref": o_ref, "orientation_votes": o_votes,
            "orientation_scores": None if scores_ref is None else
            [round(float(s), 4) for s in scores_ref],
            "gain_ref": float(coef_ref[0]), "gain_cv": float(np.std(gains) /
                                                               (abs(np.mean(gains)) + 1e-30)),
            "leak_used": bool(use_leak), "fit_rmse_nm": fit_rmse, "cv_rmse_nm": cv_rmse,
            "quadrant_noise": [float(s) for s in noise], "reg_sigma_px": float(reg_sigma_px),
            "block_px": block_px, "n_fit_px": int(fidx.size),
            "runtime_s": round(time.perf_counter() - t0, 3)}
    return EnsembleResult(z_ref, sig, feats, meta)


def _features(z_ref, sig, comp, fit, dx_nm, dy_nm, reg_sigma_px, cv_rmse, afm_rms
              ) -> dict:
    zf = _fill(z_ref)
    eps = 1e-3 * max(cv_rmse, 1e-6)
    relief = _local_std(zf, 9)
    W = int(max(16, round(max(zf.shape) / 8)))
    # regional relief: std of the BSD height in a window of 1/8 of the field
    scale = ndimage.gaussian_filter(_local_std(zf, W), W / 4) + 10 * eps
    cv_rel = max(cv_rmse, 1e-9) / max(afm_rms, 1e-9)
    gy, gx = np.gradient(ndimage.gaussian_filter(zf, 0.7), dy_nm, dx_nm)
    slope_reg = np.hypot(gx, gy) * reg_sigma_px * np.hypot(dx_nm, dy_nm) / np.sqrt(2)
    # curvature x pixel²: where AFM tip / beam blur and integration differ most
    curv = np.abs(ndimage.gaussian_laplace(zf, 1.0))
    lc = np.log(np.clip(_fill(comp), 1e-6, None))
    cy, cx = np.gradient(ndimage.gaussian_filter(lc, 1.0))
    edge = ndimage.gaussian_filter(np.hypot(cx, cy), 1.0)
    dist = ndimage.distance_transform_edt(~fit) if (~fit).any() else np.zeros(fit.shape)
    n = max(fit.shape)
    return {
        "log_sig_ens": np.log((_fill(sig) + eps) / scale),
        "log_relief": np.log((relief + eps) / scale),
        "log_slope_reg": np.log((slope_reg + eps) / scale),
        "log_curv": np.log((curv + eps) / scale),
        "log_comp_edge": np.log(edge + 1e-4),
        "log_dist": np.log1p(dist / (0.05 * n)),
        "log_cv_rel": np.full(fit.shape, np.log(cv_rel)),
        OFFSET: np.log(scale),
    }


# =============================================================================
# Stage 2: calibration map
# =============================================================================

def _err_against_afm(z_ref, z_afm, region):
    """Plane-levelled BSD-minus-AFM error over ``region`` (NaN elsewhere)."""
    return _remove_plane(z_ref - z_afm, region & np.isfinite(z_ref) & np.isfinite(z_afm))


def strip_folds(mask: np.ndarray, k: int) -> list[np.ndarray]:
    """``k`` contiguous strips of ``mask`` with equal pixel counts along its long axis."""
    if k == 2:
        return list(split_mask(mask))
    ys, xs = np.nonzero(mask)
    coord = xs if np.ptp(xs) >= np.ptp(ys) else ys
    edges = np.quantile(coord, np.linspace(0, 1, k + 1))
    lab = np.clip(np.searchsorted(edges, coord, side="right") - 1, 0, k - 1)
    out = []
    for i in range(k):
        f = np.zeros_like(mask, bool)
        f[ys[lab == i], xs[lab == i]] = True
        out.append(f)
    return out


def cross_fit_samples(quads, dx_nm, dy_nm, z_afm, mask, *, n_samples: int = 20000,
                      n_folds: int = 3, seed: int = 0, group: str = "", **ens_kw) -> dict:
    """Out-of-fold (features, error) pairs from one field.

    The mask is cut into ``n_folds`` contiguous strips; for each strip the gain is fitted
    on the others and the error is taken on the strip, plane-levelled per strip as
    :func:`height_metrics` does. Three folds keep the fit region (2/3 of the AFM pixels)
    close to the full footprint, so the out-of-fold error scale is not inflated by a gain
    fitted on far fewer pixels than the final one.
    """
    rng = np.random.default_rng(seed + 7)
    folds = strip_folds(mask, n_folds)
    F, O, E = [], [], []
    per = n_samples // n_folds
    for k, te in enumerate(folds):
        tr = mask & ~te
        ens = bsd_height_ensemble(quads, dx_nm, dy_nm, z_afm, tr, seed=seed + k, **ens_kw)
        e = _err_against_afm(ens.z_ref_nm, z_afm, te)
        idx = np.flatnonzero(np.isfinite(e) & np.isfinite(ens.sigma_ens_nm))
        if idx.size > per:
            idx = rng.choice(idx, per, replace=False)
        F.append(np.stack([ens.features[f].ravel()[idx] for f in FEATURES], -1))
        O.append(ens.features[OFFSET].ravel()[idx])
        E.append(e.ravel()[idx])
    F, O, E = np.concatenate(F), np.concatenate(O), np.concatenate(E)
    return {"X": F, "offset": O, "e": E, "group": np.full(len(E), group, dtype=object)}


@dataclass
class HeightUncertaintyCalibrator:
    """Heteroscedastic log-linear map ``log σ = β0 + β·f`` plus conformal multipliers."""

    beta: np.ndarray | None = None
    mu: np.ndarray | None = None
    sd: np.ndarray | None = None
    k68: float = _GAUSS_K68
    k95: float = _GAUSS_K95
    ridge: float = 1e-2
    features: tuple = FEATURES
    source: str = ""

    def fit(self, X: np.ndarray, e: np.ndarray, offset: np.ndarray | None = None,
            weights: np.ndarray | None = None, drop: tuple = ()
            ) -> "HeightUncertaintyCalibrator":
        """Gaussian-NLL fit of ``log σ`` on standardised features.

        ``drop`` switches features off; drop field-level features (``log_cv_rel``) when
        fitting one field alone, where they take only the values of its two folds.
        """
        off = np.zeros(len(e)) if offset is None else np.asarray(offset, float)
        ok = np.all(np.isfinite(X), 1) & np.isfinite(e) & np.isfinite(off)
        X, e, off = X[ok], e[ok], off[ok]
        w = np.ones(len(e)) if weights is None else np.asarray(weights, float)[ok]
        w = w / w.mean()
        self.mu = X.mean(0)
        sd = X.std(0)
        # a feature that is constant in the training data (a field-level feature when
        # one field is fitted alone) carries no information: switch it off
        self.mu = np.where(sd > 1e-6, self.mu, 0.0)
        off_cols = [self.features.index(f) for f in drop if f in self.features]
        sd[off_cols] = 0.0
        self.sd = np.where(sd > 1e-6, sd, np.inf)
        Z = np.c_[np.ones(len(e)), (X - self.mu) / self.sd]
        # work in units of the offset scale: e' = e / exp(offset)
        e = e * np.exp(-off)
        e2 = e ** 2 + 1e-12
        lam = self.ridge * len(e)

        def nll(b):
            s = Z @ b
            r = e2 * np.exp(-2 * s)
            f = np.sum(w * (s + 0.5 * r)) + 0.5 * lam * np.sum(b[1:] ** 2)
            g = Z.T @ (w * (1 - r)) + lam * np.r_[0.0, b[1:]]
            return f, g

        b0 = np.zeros(Z.shape[1])
        b0[0] = 0.5 * np.log(np.mean(e2))
        res = optimize.minimize(nll, b0, jac=True, method="L-BFGS-B")
        self.beta = res.x
        z = np.abs(e) / self._sigma_std(Z)
        self.k68 = float(np.quantile(z, 0.6827))
        self.k95 = float(np.quantile(z, 0.9545))
        return self

    def rescaled(self, X: np.ndarray, e: np.ndarray, offset: np.ndarray | None = None,
                 source: str = "") -> "HeightUncertaintyCalibrator":
        """Copy with the intercept refitted on (X, e): keeps the pooled shape, adopts
        this field's error scale (one parameter, so a small AFM footprint suffices)."""
        import copy

        new = copy.deepcopy(self)
        s = self.predict(X, offset)
        ok = np.isfinite(s) & np.isfinite(e) & (s > 0)
        ratio2 = float(np.mean((e[ok] / s[ok]) ** 2))
        new.beta = self.beta.copy()
        new.beta[0] += 0.5 * np.log(max(ratio2, 1e-12))
        z = np.abs(e[ok]) / (s[ok] * np.sqrt(ratio2))
        new.k68 = float(np.quantile(z, 0.6827))
        new.k95 = float(np.quantile(z, 0.9545))
        new.source = source or (self.source + " + field scale")
        return new

    def _sigma_std(self, Z):
        return np.exp(Z @ self.beta)

    def predict(self, X: np.ndarray, offset: np.ndarray | None = None) -> np.ndarray:
        Z = np.c_[np.ones(len(X)), (X - self.mu) / self.sd]
        off = 0.0 if offset is None else np.asarray(offset, float)
        return self._sigma_std(Z) * np.exp(off)

    def predict_maps(self, feats: dict[str, np.ndarray]) -> np.ndarray:
        shape = feats[self.features[0]].shape
        X = np.stack([feats[f].ravel() for f in self.features], -1)
        off = feats[OFFSET].ravel() if OFFSET in feats else np.zeros(X.shape[0])
        out = np.full(X.shape[0], np.nan)
        ok = np.all(np.isfinite(X), 1) & np.isfinite(off)
        out[ok] = self.predict(X[ok], off[ok])
        return out.reshape(shape)

    def to_dict(self) -> dict:
        # coefficients in raw feature units: log σ = c0 + Σ c_j f_j
        c = self.beta[1:] / self.sd
        c0 = self.beta[0] - float(np.dot(c, self.mu))
        return {"beta": [round(float(c0), 6)] + [round(float(v), 6) for v in c],
                "features": list(self.features), "k68": round(self.k68, 4),
                "k95": round(self.k95, 4), "source": self.source}

    @classmethod
    def from_dict(cls, d: dict) -> "HeightUncertaintyCalibrator":
        b = np.asarray(d["beta"], float)
        n = len(b) - 1
        return cls(beta=b, mu=np.zeros(n), sd=np.ones(n), k68=float(d["k68"]),
                   k95=float(d["k95"]), features=tuple(d.get("features", FEATURES)),
                   source=d.get("source", ""))


def isotonic_fit(x: np.ndarray, y: np.ndarray, n_knots: int = 64):
    """Monotone (non-decreasing) regression of ``y`` on ``x`` by pool-adjacent-violators.

    Returns a callable ``f(x_new)`` (linear interpolation between knots). Used as the
    single-feature baseline: expected squared error as a monotone function of σ_ens.
    """
    o = np.argsort(x)
    xs, ys = x[o], y[o]
    # pre-bin to n_knots quantile bins so PAV is cheap and stable
    edges = np.unique(np.quantile(xs, np.linspace(0, 1, n_knots + 1)))
    bi = np.clip(np.searchsorted(edges, xs, side="right") - 1, 0, len(edges) - 2)
    cnt = np.bincount(bi, minlength=len(edges) - 1).astype(float)
    keep = cnt > 0
    bx = (np.bincount(bi, xs, minlength=len(edges) - 1)[keep] / cnt[keep])
    by = (np.bincount(bi, ys, minlength=len(edges) - 1)[keep] / cnt[keep])
    w = cnt[keep]
    vals, wts, xsb = list(by), list(w), [[v] for v in bx]
    i = 0
    while i < len(vals) - 1:
        if vals[i] > vals[i + 1]:
            nv = (vals[i] * wts[i] + vals[i + 1] * wts[i + 1]) / (wts[i] + wts[i + 1])
            vals[i:i + 2], wts[i:i + 2] = [nv], [wts[i] + wts[i + 1]]
            xsb[i:i + 2] = [xsb[i] + xsb[i + 1]]
            i = max(i - 1, 0)
        else:
            i += 1
    kx = np.array([np.mean(b) for b in xsb])
    ky = np.array(vals)
    return lambda xn: np.interp(xn, kx, ky)


# =============================================================================
# Validation metrics
# =============================================================================

def calibration_metrics(sigma: np.ndarray, err: np.ndarray, *, k68: float = _GAUSS_K68,
                        k95: float = _GAUSS_K95, n_bins: int = 10,
                        roi_px: int | None = None, shape: tuple | None = None,
                        seed: int = 0) -> dict:
    """Reliability of a predicted 1-σ against observed errors.

    ``sigma`` and ``err`` are flat arrays (or maps of equal shape). Reports the binned
    reliability curve (RMS of σ vs RMS of error, quantile bins of σ), the expected
    normalised calibration error ENCE = mean_bins |RMSE_obs - RMS_σ| / RMS_σ, the
    overall ratio RMSE/RMS(σ) (1 = calibrated scale), interval coverage at ±k68·σ and
    ±k95·σ, and Spearman ρ(σ, |e|). With ``roi_px`` and map inputs the same is done on
    ROI tiles (predicted ROI RMS = sqrt(mean σ²)).
    """
    s_map, e_map = np.asarray(sigma, float), np.asarray(err, float)
    s, e = s_map.ravel(), e_map.ravel()
    ok = np.isfinite(s) & np.isfinite(e) & (s > 0)
    s, e = s[ok], e[ok]
    out = {"n": int(ok.sum())}
    if out["n"] < 20:
        return out
    edges = np.quantile(s, np.linspace(0, 1, n_bins + 1))
    bi = np.clip(np.searchsorted(edges, s, side="right") - 1, 0, n_bins - 1)
    pred, obs, cnt = [], [], []
    for b in range(n_bins):
        m = bi == b
        if m.sum() == 0:
            continue
        pred.append(float(np.sqrt(np.mean(s[m] ** 2))))
        obs.append(float(np.sqrt(np.mean(e[m] ** 2))))
        cnt.append(int(m.sum()))
    pred, obs = np.array(pred), np.array(obs)
    rng = np.random.default_rng(seed)
    sub = rng.choice(len(s), min(len(s), 200000), replace=False)
    out.update({
        "bins": {"pred_rms": [round(v, 5) for v in pred], "obs_rms": [round(v, 5) for v in obs],
                 "count": cnt},
        "ence": float(np.mean(np.abs(obs - pred) / pred)),
        "rmse_over_rms_sigma": float(np.sqrt(np.mean(e ** 2)) / np.sqrt(np.mean(s ** 2))),
        "coverage_68": float(np.mean(np.abs(e) <= k68 * s)),
        "coverage_95": float(np.mean(np.abs(e) <= k95 * s)),
        "spearman": float(stats.spearmanr(s[sub], np.abs(e[sub])).statistic),
        "bin_spearman": float(stats.spearmanr(pred, obs).statistic) if len(pred) > 2 else None,
        "nll_gauss": float(np.mean(np.log(s) + 0.5 * (e / s) ** 2 + 0.5 * np.log(2 * np.pi))),
    })
    if roi_px and s_map.ndim == 2:
        ny, nx = s_map.shape
        P, O = [], []
        for y in range(0, ny - roi_px + 1, roi_px):
            for x in range(0, nx - roi_px + 1, roi_px):
                ss = s_map[y:y + roi_px, x:x + roi_px]
                ee = e_map[y:y + roi_px, x:x + roi_px]
                m = np.isfinite(ss) & np.isfinite(ee)
                if m.mean() < 0.5:
                    continue
                P.append(np.sqrt(np.mean(ss[m] ** 2)))
                O.append(np.sqrt(np.mean(ee[m] ** 2)))
        P, O = np.array(P), np.array(O)
        if len(P) >= 4:
            out["roi"] = {"n": len(P), "roi_px": roi_px,
                          "spearman": float(stats.spearmanr(P, O).statistic),
                          "ence": float(np.mean(np.abs(O - P) / P)),
                          "median_ratio_obs_pred": float(np.median(O / P)),
                          "within_factor_2": float(np.mean((O / P > 0.5) & (O / P < 2)))}
    return out


# =============================================================================
# Local error model (default with enough AFM)
# =============================================================================

def _otsu(v: np.ndarray) -> float:
    v = v[np.isfinite(v)]
    hist, edges = np.histogram(v, 256)
    c = (edges[:-1] + edges[1:]) / 2
    w = np.cumsum(hist).astype(float)
    m = np.cumsum(hist * c)
    wt, mt = w[-1], m[-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        between = (mt * w - m * wt) ** 2 / (w * (wt - w))
    return float(c[int(np.nanargmax(between[:-1]))])


def local_error_features(z_ref: np.ndarray, comp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Per-pixel features of the expected BSD-height error, and the regional relief.

    Features: log composition-edge strength (Z leaks into the asymmetry at Z steps),
    log slope of the BSD height, and log(1 + distance to the nearest composition
    boundary). The regional relief (std of the BSD height in a window of 1/8 of the
    field) sets the error scale where relief changes across a field.
    """
    zf = _fill(z_ref)
    n = max(zf.shape)
    w = relief_window(zf.shape)
    relief = ndimage.gaussian_filter(_local_std(zf, w), max(4, n // 32))
    lc = np.log(np.clip(_fill(comp), 1e-6, None))
    cy, cx = np.gradient(ndimage.gaussian_filter(lc, 1.0))
    edge = ndimage.gaussian_filter(np.hypot(cx, cy), 1.0)
    gy, gx = np.gradient(ndimage.gaussian_filter(zf, 1.0))
    slope = np.hypot(gx, gy)
    ls = ndimage.gaussian_filter(lc, 1.5)
    lab = ls > _otsu(ls)
    bnd = lab ^ ndimage.binary_erosion(lab)
    dist = ndimage.distance_transform_edt(~bnd) if bnd.any() else np.full(zf.shape, float(n))
    X = np.stack([np.log(edge + 1e-4), np.log(slope + 1e-6), np.log1p(dist)], -1)
    relief = np.maximum(relief, 0.25 * np.nanmedian(relief)) + 1e-6
    return X, relief


K_MODE = "max"  # band width from the worst cross-fit split (see fit)
# Applicability domain: pixels whose regional BSD relief exceeds this quantile of the
# relief seen in the cross-fit calibration errors are flagged as extrapolated. σ there is
# not widened beyond c · relief, which already grows with the relief: on the real fields
# (tools/sigma_heldout.py, 12 held-out halves) an extra (relief / limit) ** 0.5 factor
# over-covered the flagged pixels (68 % band: 0.83, 95 %: 0.97) and worsened the interval
# score (Gneiting & Raftery 2007) on every field; leave-one-field-out picked no widening.
EXTRAP_QUANTILE = 0.99
EXTRAP_GAMMA = 0.0


# Pixels whose composition lies outside what the AFM calibration saw (Mondrian conformal
# prediction, Vovk et al. 2005: the group gets its own band). On the real held-out halves
# such pixels err 1.2-4.5x more than the rest, and on the fine polymer field the 95 % band
# covered 58 % of them. Inside the calibration pixels the cross-fit already holds out one
# half; its pixels outside the other half's ln C range give the group's own multiplier.
NOVEL_CONFORMAL = True
NOVEL_MIN_PX = 200
NOVEL_QUANTILES = (0.005, 0.995)


def smoothed_lnc(comp: np.ndarray) -> np.ndarray:
    return ndimage.gaussian_filter(np.log(np.clip(_fill(comp), 1e-6, None)), 1.5)


def composition_novelty(lnc: np.ndarray, rng_: tuple[float, float, float]) -> np.ndarray:
    """> 0 where smoothed ln C lies outside the calibration range (in IQRs beyond it)."""
    lo, hi, iq = rng_
    return np.maximum(lo - lnc, lnc - hi) / max(iq, 1e-9)


def lnc_range(lnc: np.ndarray, mask: np.ndarray) -> tuple[float, float, float]:
    v = lnc[mask & np.isfinite(lnc)]
    lo, hi = np.quantile(v, NOVEL_QUANTILES)
    q1, q3 = np.quantile(v, [0.25, 0.75])
    return float(lo), float(hi), float(q3 - q1)


# Composition between the calibrated phases: inside the ln C range but rare in it (an
# interface or a third phase the AFM crossed only briefly). On the real held-out halves
# of the fine polymer field the 95 % band covered 77-87 % of such pixels; they get their
# own Mondrian group, measured the same way as the out-of-range group above.
GAP_CONFORMAL = True
GAP_DENSITY = 0.2   # calibration density (1 = uniform over the range) below which a pixel counts
GAP_BINS = 64
GAP_POOL = np.median


def lnc_density(lnc: np.ndarray, mask: np.ndarray) -> tuple[float, float, np.ndarray]:
    """Smoothed histogram of calibration ln C over its range, normalised to mean 1."""
    v = lnc[mask & np.isfinite(lnc)]
    lo, hi = np.quantile(v, NOVEL_QUANTILES)
    h, _ = np.histogram(v, bins=GAP_BINS, range=(lo, hi))
    h = ndimage.gaussian_filter1d(h.astype(float), 1.0)
    return float(lo), float(hi), h / max(h.mean(), 1e-12)


def composition_gap(lnc: np.ndarray, dens: tuple) -> np.ndarray:
    """True where ln C lies inside the calibration range but in a sparse part of it."""
    lo, hi, h = dens
    f = np.nan_to_num((lnc - lo) / max(hi - lo, 1e-12), nan=-1.0)
    inside = (f >= 0) & (f <= 1)
    idx = np.clip((f * len(h)).astype(int), 0, len(h) - 1)
    return inside & (h[idx] < GAP_DENSITY)


def relief_window(shape) -> int:
    """Window (px) of the regional relief: 1/8 of the field, at least 16 px."""
    return int(max(16, max(shape) // 8))


def spread_from_extrapolated(sigma: np.ndarray, extrap: np.ndarray, valid: np.ndarray,
                             length_px: float) -> np.ndarray:
    """Raise σ near extrapolated areas to their spread RMS σ.

    The BSD height is integrated from slopes, so its error is mostly low-frequency
    (84-89 % of the variance above 15 px on the real held-out halves where σ failed): an
    area with more relief than AFM ever calibrated leaks its error into the low-relief
    pixels around it. σ² of the extrapolated pixels is smoothed with a Gaussian of
    ``length_px`` (normalised by all valid pixels, so the spill fades with distance and
    with how little of the neighbourhood is extrapolated) and σ becomes the larger of the
    two. Fields without extrapolated pixels are unchanged.
    """
    if not extrap.any():
        return sigma
    s2 = np.where(extrap & valid, np.nan_to_num(sigma) ** 2, 0.0)
    den = ndimage.gaussian_filter(valid.astype(float), length_px)
    spill = np.sqrt(ndimage.gaussian_filter(s2, length_px) / np.maximum(den, 1e-9))
    return np.where(valid, np.maximum(sigma, spill), sigma)


@dataclass
class LocalErrorModel:
    """σ = max(c · regional relief, exp(β·f)) with split-conformal multipliers.

    The two terms cover the two failure modes seen on the real PS/LDPE fields with
    held-out spatial halves: the error scale moves with the relief across a broad field
    (one half 9 nm, the other 55 nm), and inside a fine field the large errors sit at
    phase boundaries and on steep slopes. Both are fitted on cross-fitted errors only.
    """

    c_relief: float = 1.0
    beta: np.ndarray | None = None
    mu: np.ndarray | None = None
    sd: np.ndarray | None = None
    k68: float = _GAUSS_K68
    k95: float = _GAUSS_K95
    ridge: float = 1e-2
    relief_cal: float = np.inf  # applicability-domain limit (nm of regional relief)
    novel_rho: float = 1.0  # σ multiplier for composition outside the calibration range
    lnc_cal: tuple | None = None  # (lo, hi, IQR) of smoothed ln C over the AFM pixels
    gap_rho: float = 1.0  # σ multiplier for composition rare inside the calibration range
    lnc_dens: tuple | None = None  # (lo, hi, density histogram) of calibration ln C

    def _edge_sigma(self, X):
        return np.exp(np.c_[np.ones(len(X)), (X - self.mu) / self.sd] @ self.beta)

    def _base_sigma(self, X: np.ndarray, relief: np.ndarray) -> np.ndarray:
        return np.maximum(self.c_relief * relief, self._edge_sigma(X))

    def sigma(self, X: np.ndarray, relief: np.ndarray) -> np.ndarray:
        """Pixel σ, × (relief / limit) ** EXTRAP_GAMMA outside the calibrated range (γ = 0:
        no extra factor; :func:`spread_from_extrapolated` handles the spill instead)."""
        widen = np.maximum(1.0, relief / self.relief_cal) ** EXTRAP_GAMMA
        return self._base_sigma(X, relief) * widen

    def extrapolated(self, relief: np.ndarray) -> np.ndarray:
        """True where the relief is beyond anything the calibration errors covered."""
        return np.asarray(relief) > self.relief_cal

    def fit(self, X: np.ndarray, relief: np.ndarray, e: np.ndarray,
            group: np.ndarray | None = None) -> "LocalErrorModel":
        ok = np.all(np.isfinite(X), 1) & np.isfinite(relief) & np.isfinite(e)
        X, relief, e = X[ok], relief[ok], e[ok]
        g = np.zeros(len(e), int) if group is None else np.asarray(group)[ok]
        # ratio of RMS values, not RMS of the ratio: flat regions (relief near 0) must
        # not set the scale for the whole field. Per cross-fit split, then the geometric
        # mean, so one split with a wrong gain does not set the scale alone.
        ratios = [np.sqrt(np.mean(e[g == k] ** 2) / np.mean(relief[g == k] ** 2))
                  for k in np.unique(g)]
        self.c_relief = float(np.exp(np.mean(np.log(np.maximum(ratios, 1e-12)))))
        self.mu, sd = X.mean(0), X.std(0)
        self.sd = np.where(sd > 1e-9, sd, np.inf)
        Z = np.c_[np.ones(len(e)), (X - self.mu) / self.sd]
        e2 = e ** 2 + 1e-12
        lam = self.ridge * len(e)

        def nll(b):
            s = Z @ b
            r = e2 * np.exp(-2 * s)
            return (np.sum(s + 0.5 * r) + 0.5 * lam * np.sum(b[1:] ** 2),
                    Z.T @ (1 - r) + lam * np.r_[0.0, b[1:]])

        b0 = np.zeros(Z.shape[1])
        b0[0] = 0.5 * np.log(np.mean(e2))
        self.beta = optimize.minimize(nll, b0, jac=True, method="L-BFGS-B").x
        self.relief_cal = float(np.quantile(relief, EXTRAP_QUANTILE))
        z = np.abs(e) / self._base_sigma(X, relief)
        ks = [(np.quantile(z[g == k], 0.6827), np.quantile(z[g == k], 0.9545))
              for k in np.unique(g)]
        if K_MODE == "max":
            self.k68, self.k95 = (float(max(k[i] for k in ks)) for i in (0, 1))
        elif K_MODE == "mean":
            self.k68, self.k95 = (float(np.mean([k[i] for k in ks])) for i in (0, 1))
        else:
            self.k68 = float(np.quantile(z, 0.6827))
            self.k95 = float(np.quantile(z, 0.9545))
        return self

    def predict_map(self, z_ref: np.ndarray, comp: np.ndarray) -> np.ndarray:
        return self.predict_maps(z_ref, comp)[0]

    def predict_maps(self, z_ref: np.ndarray, comp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """σ map and the extrapolation mask (both NaN / False outside the BSD height)."""
        X, relief = local_error_features(z_ref, comp)
        s = self.sigma(X.reshape(-1, X.shape[-1]), relief.ravel()).reshape(relief.shape)
        ok = np.isfinite(z_ref) & np.isfinite(s)
        ex = ok & self.extrapolated(relief)
        if (self.lnc_cal is not None and self.novel_rho > 1.0) or \
                (self.lnc_dens is not None and self.gap_rho > 1.0):
            lnc = smoothed_lnc(comp)
            if self.lnc_cal is not None and self.novel_rho > 1.0:
                s = s * np.where(composition_novelty(lnc, self.lnc_cal) > 0, self.novel_rho, 1.0)
            if self.lnc_dens is not None and self.gap_rho > 1.0:
                s = s * np.where(composition_gap(lnc, self.lnc_dens), self.gap_rho, 1.0)
        s = spread_from_extrapolated(s, ex, ok, relief_window(relief.shape))
        return np.where(ok, s, np.nan), ex

    def to_dict(self) -> dict:
        return {"model": "max(c*relief, exp(b*[log edge, log slope, log1p dist]))",
                "c_relief": round(self.c_relief, 5),
                "beta": [round(float(v), 5) for v in self.beta],
                "k68": round(self.k68, 4), "k95": round(self.k95, 4),
                "relief_cal_nm": round(self.relief_cal, 3),
                "novel_composition_rho": round(self.novel_rho, 3),
                "between_phase_rho": round(self.gap_rho, 3),
                "extrapolation": f"relief > q{EXTRAP_QUANTILE:g} of calibration relief; "
                                 "σ² of those pixels spread over the relief window"}


def fit_local_error_model(quads, dx_nm, dy_nm, z_afm, mask, *, seed: int = 0,
                          n_samples: int = 40000, **ens_kw) -> LocalErrorModel:
    """Fit :class:`LocalErrorModel` on cross-fitted errors inside ``mask``.

    The AFM pixels are cut in half along x and along y; the gain is fitted on each half
    and the error taken on the other. Errors across both directions matter: one split
    alone misses the relief change along the other axis of a broad field.
    """
    rng = np.random.default_rng(seed + 11)
    comp = decompose(*[np.asarray(q, float) for q in quads]).composition
    pairs = []
    for axis in (1, 0):  # halves along x and along y, each both ways round
        a, b = split_mask(mask, axis)
        if a.sum() >= 50 and b.sum() >= 50:
            pairs += [(a, b), (b, a)]
    Xs, Rs, Es, Gs = [], [], [], []
    lnc = smoothed_lnc(comp)
    nov_X, nov_R, nov_E = [], [], []  # held-out pixels outside the fitting half's ln C range
    gap_X, gap_R, gap_E = [], [], []  # held-out pixels in a sparse part of that range
    for k, (tr, te) in enumerate(pairs):
        ens = bsd_height_ensemble(quads, dx_nm, dy_nm, z_afm, tr, n_members=2,
                                  seed=seed + k, **ens_kw)
        e = _err_against_afm(ens.z_ref_nm, z_afm, te)
        X, relief = local_error_features(ens.z_ref_nm, comp)
        nv = np.isfinite(e) & (composition_novelty(lnc, lnc_range(lnc, tr & np.isfinite(z_afm)))
                               > 0)
        nov_X.append(X[nv])
        nov_R.append(relief[nv])
        nov_E.append(e[nv])
        gp = np.isfinite(e) & composition_gap(lnc, lnc_density(lnc, tr & np.isfinite(z_afm)))
        gap_X.append(X[gp])
        gap_R.append(relief[gp])
        gap_E.append(e[gp])
        idx = np.flatnonzero(np.isfinite(e))
        if idx.size > n_samples // len(pairs):
            idx = rng.choice(idx, n_samples // len(pairs), replace=False)
        Xs.append(X.reshape(-1, X.shape[-1])[idx])
        Rs.append(relief.ravel()[idx])
        Es.append(e.ravel()[idx])
        Gs.append(np.full(idx.size, k))
    model = LocalErrorModel().fit(np.concatenate(Xs), np.concatenate(Rs), np.concatenate(Es),
                                  np.concatenate(Gs))
    model.lnc_cal = lnc_range(lnc, mask & np.isfinite(z_afm))
    if NOVEL_CONFORMAL and pairs:
        Xn, Rn, En = (np.concatenate(v) for v in (nov_X, nov_R, nov_E))
        if En.size >= NOVEL_MIN_PX:
            z = np.abs(En) / model._base_sigma(Xn, Rn)
            model.novel_rho = float(max(1.0, np.quantile(z, 0.9545) / model.k95))
    model.lnc_dens = lnc_density(lnc, mask & np.isfinite(z_afm))
    if GAP_CONFORMAL and pairs:
        per = []  # each split's own multiplier, so one split's quirk cannot set it alone
        for Xg, Rg, Eg in zip(gap_X, gap_R, gap_E):
            if Eg.size >= NOVEL_MIN_PX:
                z = np.abs(Eg) / model._base_sigma(Xg, Rg)
                per.append(float(np.quantile(z, 0.9545) / model.k95))
        if len(per) >= 2:
            model.gap_rho = float(max(1.0, GAP_POOL(per)))
    return model


# =============================================================================
# Prediction for a stack / arrays
# =============================================================================

@dataclass
class HeightUncertainty:
    status: str
    z_nm: np.ndarray | None = None          # BSD height, AFM frame (nm)
    sigma_nm: np.ndarray | None = None      # calibrated 1-σ (nm)
    sigma_ens_nm: np.ndarray | None = None  # raw ensemble spread (nm)
    k68: float = _GAUSS_K68
    k95: float = _GAUSS_K95
    calibrated_by: str = "none"
    afm_rms_nm: float | None = None
    meta: dict = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    # True where the field's BSD relief is outside what the AFM calibration covered:
    # σ there is an extrapolation (widened), and AFM is the way to pin the height down.
    extrapolated: np.ndarray | None = None

    def extrapolated_fraction(self) -> float | None:
        if self.extrapolated is None or self.z_nm is None:
            return None
        n = np.isfinite(self.z_nm).sum()
        return float(self.extrapolated.sum() / n) if n else None

    def half_width(self, level: float = 0.95) -> np.ndarray:
        """Half width of the ``level`` interval (0.68 or 0.95) in nm."""
        return (self.k68 if level < 0.8 else self.k95) * self.sigma_nm

    def summary(self) -> dict:
        s = self.sigma_nm
        return {"status": self.status, "calibrated_by": self.calibrated_by,
                "k68": self.k68, "k95": self.k95, "afm_rms_nm": self.afm_rms_nm,
                "sigma_nm_median": None if s is None else float(np.nanmedian(s)),
                "sigma_ens_nm_median": None if self.sigma_ens_nm is None
                else float(np.nanmedian(self.sigma_ens_nm)),
                "extrapolated_fraction": self.extrapolated_fraction(),
                "meta": self.meta, "notes": self.notes}


def _reg_sigma_px(stack, afm_name: str) -> float:
    """Registration 1-σ of the AFM layer in pixels (a prior; the map rescales it)."""
    conf = float(stack.confidence.get(afm_name, 0.5))
    sig_um = float(np.clip(0.05 + 0.25 * (1 - conf), 0.5 * stack.grid.dx, 0.5))
    return sig_um / stack.grid.dx


def predict_from_arrays(quads, dx_nm: float, dy_nm: float, z_afm: np.ndarray | None, *,
                        n_members: int = 12, reg_sigma_px: float = 1.0,
                        calibrator: HeightUncertaintyCalibrator | dict | None = None,
                        self_calibrate: bool | str = "auto", min_afm_px: int = 2000,
                        seed: int = 0, **ens_kw) -> HeightUncertainty:
    """Per-pixel calibrated σ of the BSD height (see module docstring).

    The gain is fitted on all AFM pixels. The calibration map is, in order of
    preference:

    * ``calibrator`` if given (a fitted :class:`HeightUncertaintyCalibrator` or its dict);
    * ``self_calibrate="auto"`` (default) or ``"local"`` with at least ``min_afm_px``
      AFM pixels: :class:`LocalErrorModel`, σ = max(c · regional relief, exp(β·f)) on
      edge / slope / boundary-distance features, fitted on 2-fold cross-fitted errors.
      On the real PS/LDPE fields with held-out spatial halves it covers 82 % / 94 %
      (broad) and 71 % / 96 % (fine) at the 68 / 95 % bands and ranks errors at
      Spearman 0.15 / 0.32, against 51 % / 84 %, 67 % / 95 % and 0.06 / 0.06 for the prior map
      (``tools/sigma_heldout.py``). Pixels with more regional relief than the
      calibration errors covered are returned in ``extrapolated``; their σ² is spread
      over the relief window, because the integrated height error is low-frequency;
    * ``self_calibrate="prior"``: the pooled prior :data:`DEFAULT_PRIOR` with its
      intercept refitted on this field's cross-fitted AFM errors (the previous default);
    * ``self_calibrate="full"``: every coefficient fitted on this field alone;
    * otherwise :data:`DEFAULT_PRIOR` unchanged.

    The cross-fit ensembles use the same number of members: the spread of a smaller
    ensemble is biased low in log space, which the refitted intercept would carry over.
    """
    t0 = time.perf_counter()
    if z_afm is None or np.isfinite(z_afm).sum() < 50:
        return HeightUncertainty("no AFM overlap: BSD height gain unknown, no σ in nm",
                                 notes=["σ needs AFM somewhere in the field to fix the gain"])
    mask = np.isfinite(z_afm)
    ens = bsd_height_ensemble(quads, dx_nm, dy_nm, z_afm, mask, n_members=n_members,
                              reg_sigma_px=reg_sigma_px, seed=seed, **ens_kw)
    notes = []
    if isinstance(calibrator, dict):
        calibrator = HeightUncertaintyCalibrator.from_dict(calibrator)
    how = "user"
    local = None
    if calibrator is None:
        prior = HeightUncertaintyCalibrator.from_dict(DEFAULT_PRIOR)
        enough = mask.sum() >= min_afm_px
        if self_calibrate in (True, "auto", "local") and (enough or self_calibrate != "auto"):
            local = fit_local_error_model(quads, dx_nm, dy_nm, z_afm, mask, seed=seed,
                                          reg_sigma_px=reg_sigma_px, **ens_kw)
            how = "local error model (field cross-fit)"
        elif self_calibrate in ("prior", "full") and (enough or self_calibrate == "full"):
            cf = cross_fit_samples(quads, dx_nm, dy_nm, z_afm, mask, n_members=n_members,
                                   reg_sigma_px=reg_sigma_px, seed=seed, **ens_kw)
            if self_calibrate == "full":
                calibrator = HeightUncertaintyCalibrator(source="field cross-fit").fit(
                    cf["X"], cf["e"], cf["offset"], drop=FIELD_LEVEL)
                how = "field cross-fit"
            else:
                calibrator = prior.rescaled(cf["X"], cf["e"], cf["offset"],
                                            source="synthetic prior + field scale")
                how = "synthetic prior + field scale"
        else:
            calibrator = prior
            how = "synthetic prior"
            notes.append("synthetic prior map used as is" + (
                "" if enough else " (too little AFM to rescale it on this field)"))
    meta = dict(ens.meta)
    if local is not None:
        comp = decompose(*[np.asarray(q, float) for q in quads]).composition
        sigma, extrap = local.predict_maps(ens.z_ref_nm, comp)
        meta["calibrator"] = local.to_dict()
        frac = float(extrap.sum() / max(1, np.isfinite(ens.z_ref_nm).sum()))
        if frac >= 0.05:
            notes.append(f"{100 * frac:.0f} % of the field has more BSD relief than any "
                         "AFM-calibrated area: σ there and around it is extrapolated and may "
                         "still be too small; an AFM frame there would pin the height down")
        calibrator = local
    else:
        sigma = calibrator.predict_maps(ens.features)
        sigma = np.where(np.isfinite(ens.z_ref_nm), sigma, np.nan)
        meta["calibrator"] = calibrator.to_dict()
    meta["runtime_total_s"] = round(time.perf_counter() - t0, 3)
    if len(meta.get("orientation_votes", {})) > 1:
        notes.append(f"quadrant orientation is ambiguous across bootstrap replicates "
                     f"({meta['orientation_votes']}): height is uncertain beyond noise")
    afm_rms = float(np.nanstd(_remove_plane(z_afm, mask)))
    return HeightUncertainty("ok", ens.z_ref_nm, sigma, ens.sigma_ens_nm, calibrator.k68,
                             calibrator.k95, how, afm_rms, meta, notes,
                             extrap if local is not None else None)


def predict_height_uncertainty(stack, *, n_members: int = 12,
                               calibrator: HeightUncertaintyCalibrator | dict | None = None,
                               self_calibrate: bool | str = "auto", seed: int = 0,
                               **kw) -> HeightUncertainty:
    """Calibrated per-pixel σ (nm) of the BSD height for an :class:`AlignedStack`."""
    from .bsd_geometry import _afm_layer, _quads, _to_nm

    q = _quads(stack)
    if q is None:
        return HeightUncertainty("no 4-quadrant BSD in this field")
    afm = _afm_layer(stack)
    z_afm = _to_nm(stack, afm) if afm else None
    reg = kw.pop("reg_sigma_px", None)
    if reg is None:
        reg = _reg_sigma_px(stack, afm) if afm else 1.0
    return predict_from_arrays([stack.layers[n] for n in q], stack.grid.dx * 1e3,
                               stack.grid.dy * 1e3, z_afm, n_members=n_members,
                               reg_sigma_px=reg, calibrator=calibrator,
                               self_calibrate=self_calibrate, seed=seed, **kw)


def roi_height_uncertainty(unc: HeightUncertainty, sl) -> dict | None:
    """ROI aggregate of the per-pixel σ.

    Returns the predicted RMS height error in the ROI (nm), its 95 % half width, and
    ``relative`` = σ_ROI / (σ_ROI + relief), in [0, 1], where relief is the RMS of the
    BSD height in the ROI floored at the field AFM rms / 4 (so a flat ROI does not
    turn every small error into "unknown"). ``relative`` is the drop-in value for the
    planner's ``topography_unknown`` where BSD height covers the ROI.
    """
    if unc.sigma_nm is None:
        return None
    s = unc.sigma_nm[sl]
    m = np.isfinite(s)
    if m.mean() < 0.5:
        return None
    rms = float(np.sqrt(np.mean(s[m] ** 2)))
    z = unc.z_nm[sl]
    zz = z[np.isfinite(z)]
    relief = float(np.std(zz)) if zz.size > 3 else 0.0
    relief = max(relief, 0.25 * (unc.afm_rms_nm or 0.0), 1e-9)
    ex = None if unc.extrapolated is None else float(unc.extrapolated[sl][m].mean())
    return {"sigma_rms_nm": rms, "half_width_95_nm": unc.k95 * rms, "relief_nm": relief,
            "relative": float(np.clip(rms / (rms + relief), 0.0, 1.0)),
            "coverage": float(m.mean()), "calibrated_by": unc.calibrated_by,
            "extrapolated_fraction": ex}


def attach_to_benchmark(bm, unc: HeightUncertainty) -> None:
    """Store σ on a :class:`BSDBenchmark` (attributes read by the planner hook)."""
    bm.height_uncertainty = unc
    bm.metrics["height_uncertainty"] = unc.summary()


# =============================================================================
# Synthetic cases with exact ground truth (tests and the report)
# =============================================================================

def synthetic_case(family: str = "brass", seed: int = 0, n: int = 192, *,
                   afm_cols: float = 1.0, reg_err_px: float = 0.6,
                   afm_noise_nm: float | None = None, tip_px: float = 0.7) -> dict:
    """A BSD + AFM field from the phantoms of :mod:`src.synthetic`.

    The AFM is the true height, tip-blurred, with noise, a plane and a sub-pixel
    misregistration of ``reg_err_px`` in a random direction, covering the left
    ``afm_cols`` fraction of the field. Returns quads, z_afm (nm), dx_nm, z_true.
    """
    from .synthetic import (Window, brass_phantom, nb3sn_phantom, ps_ldpe_phantom,
                            render_bsd_quadrants)

    rng = np.random.default_rng(1000 * seed + {"brass": 1, "ps_ldpe": 2, "nb3sn": 3}[family])
    if family == "brass":
        ph, L = brass_phantom(seed), 20.0
        c = rng.uniform(-15, 15, 2)
        win = Window(c[0] - L / 2, c[1] - L / 2, L, L, n, n)
        bsd_kw, an = {"noise": 0.004, "z_leak_um": 2.5}, 0.15
    elif family == "ps_ldpe":
        ph, L = ps_ldpe_phantom(seed), 16.0
        c = rng.uniform(-8, 8, 2)
        win = Window(c[0] - L / 2, c[1] - L / 2, L, L, n, n)
        bsd_kw, an = {"noise": 0.02}, 0.5
    elif family == "nb3sn":
        ph, L = nb3sn_phantom(seed), 20.0
        a = rng.uniform(-0.4, 0.4) - np.pi / 2
        c = 255 * np.array([np.cos(a), np.sin(a)])
        win = Window(c[0] - L / 2, c[1] - L / 2, L, L, n, n)
        bsd_kw, an = {"noise": 0.01, "z_leak_um": 1.0}, 0.4
    else:
        raise ValueError(family)
    r = ph.render(win)
    quads = render_bsd_quadrants(r, win, rng, **bsd_kw)
    z = r["height_nm"]
    ang = rng.uniform(0, 2 * np.pi)
    sh = reg_err_px * np.array([np.sin(ang), np.cos(ang)])
    za = ndimage.shift(ndimage.gaussian_filter(z, tip_px), sh, order=3, mode="nearest")
    Y, X = np.mgrid[:n, :n]
    tilt = rng.normal(0, 0.02, 2)
    za = za + tilt[0] * X + tilt[1] * Y
    za = za + (afm_noise_nm if afm_noise_nm is not None else an) * rng.standard_normal(z.shape)
    if afm_cols < 1.0:
        za[:, int(round(afm_cols * n)):] = np.nan
    dx_nm = win.pixel_um[0] * 1e3
    return {"quads": [quads[i] for i in (1, 2, 3, 4)], "z_afm": za, "z_true": z,
            "dx_nm": dx_nm, "dy_nm": win.pixel_um[1] * 1e3, "family": family, "seed": seed,
            "reg_err_px": reg_err_px}

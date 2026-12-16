"""Tune the BSD height model on the real package with held-out spatial folds.

Baseline is the repository detector-physics model: Frankot-Chellappa integration of the
quadrant asymmetries with the quadrant orientation, gain, ln C composition-leak term and
plane all fitted on the training half (``calibrate_gain_leak``). Candidate models learn
only the residual ``AFM - baseline`` on the training half and are applied to the
held-out half:

* ``ridge``   ridge regression on multiscale hand features
* ``trees``   histogram gradient boosting on the same features (shallow, regularised)
* ``cnn``     small residual U-Net on patches (dihedral augmentation, dropout, weight
              decay, early stopping on an inner validation strip of the training half)

Every correction is shrunk: ``final = base + alpha * correction`` where alpha is chosen
on the inner validation strip, so a correction that does not generalise inside the
training half is switched off (alpha = 0) before it ever sees the test half.

Folds (as in the report): train left / score right, train right / score left, train
top / score bottom, train bottom / score top.

Scores on the held-out half after plane levelling: Pearson r, RMSE, and outlier
metrics: P95 and mean of the worst 5 % of absolute errors, RMSE at phase boundaries
(top 10 % |grad ln C|) and on steep slopes (top 10 % AFM slope).

    python tools/tune_height_model.py <npz_dir> <out_dir> [--stress]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.bsd_geometry import (_fill, _orient, _DIHEDRAL, decompose,  # noqa: E402
                              frankot_chellappa, leak_basis, plane_level)

RNG = np.random.default_rng(0)


# =============================================================================
# data
# =============================================================================

def load_field(p: Path, bin_by: int = 1) -> dict:
    # the full SEM field is kept: integrating only the AFM footprint changes the
    # Frankot-Chellappa boundary conditions and is not what the repo does
    d = np.load(p)
    quads, z, mask = d["quads"].astype(float), d["afm_nm"].astype(float), d["mask"]
    dx, dy = float(d["dx_nm"]), float(d["dy_nm"])
    if bin_by > 1:
        ny, nx = (mask.shape[0] // bin_by) * bin_by, (mask.shape[1] // bin_by) * bin_by

        def b(a):
            a = a[..., :ny, :nx]
            return np.nanmean(a.reshape(*a.shape[:-2], ny // bin_by, bin_by, nx // bin_by,
                                        bin_by), axis=(-3, -1))
        quads, z = b(quads), b(np.where(mask, z, np.nan))
        mask = np.isfinite(z) & np.all(np.isfinite(quads), 0)
        dx, dy = dx * bin_by, dy * bin_by
    return {"name": p.stem, "quads": quads, "afm": np.where(mask, z, np.nan), "mask": mask,
            "dx": dx, "dy": dy}


def folds(mask: np.ndarray) -> list[tuple[str, np.ndarray, str]]:
    """Halves of the AFM footprint (its bounding box), both ways round, along x and y."""
    ys, xs = np.where(mask)
    xm, ym = (xs.min() + xs.max() + 1) // 2, (ys.min() + ys.max() + 1) // 2
    left = np.zeros_like(mask)
    left[:, :xm] = True
    top = np.zeros_like(mask)
    top[:ym, :] = True
    return [("L->R", left & mask, "x"), ("R->L", ~left & mask, "x"),
            ("T->B", top & mask, "y"), ("B->T", ~top & mask, "y")]


def inner_split(train: np.ndarray, test: np.ndarray, axis: str) -> tuple[np.ndarray, np.ndarray]:
    """Fit / validation split inside the training half: the validation strip is the
    quarter of the training half that touches the test half (closest to its statistics)."""
    ys, xs = np.where(train)
    oy, ox = np.where(test)
    fit, val = train.copy(), np.zeros_like(train)
    if axis == "x":
        lo, hi = xs.min(), xs.max() + 1
        w = (hi - lo) // 4
        near_hi = ox.mean() > (lo + hi) / 2
        cut = slice(hi - w, hi) if near_hi else slice(lo, lo + w)
        val[:, cut] = train[:, cut]
    else:
        lo, hi = ys.min(), ys.max() + 1
        w = (hi - lo) // 4
        near_hi = oy.mean() > (lo + hi) / 2
        cut = slice(hi - w, hi) if near_hi else slice(lo, lo + w)
        val[cut, :] = train[cut, :]
    fit &= ~val
    return fit, val


# =============================================================================
# non-rigid AFM refinement: smooth (affine) warp from local shifts
# =============================================================================

def afm_warp(field: dict, ph: dict, tiles: int = 6, min_r: float = 0.35,
             max_shift_px: float = 40.0, order: int = 1) -> tuple[dict, dict]:
    """Correct AFM drift (shear, scale) left after the rigid registration.

    The AFM footprint is cut into ``tiles x tiles`` windows. In each, the AFM height is
    phase-correlated with ln C (the composition map: phase boundaries are physical and
    do not depend on the height model). Windows whose ln C / AFM correlation is weak
    (|r| < ``min_r``) or whose shift is implausible are dropped, and a low-order
    polynomial displacement field (``order`` 1 = affine, 6 parameters) is fitted to the
    rest with iterative outlier rejection. The AFM is resampled through that field.
    Few parameters means the warp can only remove smooth drift, not fit pixel detail.
    """
    from skimage.registration import phase_cross_correlation

    m = field["mask"]
    ys, xs = np.where(m)
    y0, y1, x0, x1 = ys.min(), ys.max() + 1, xs.min(), xs.max() + 1
    lnc = ndimage.gaussian_filter(_fill(ph["lnc"]), 2.0)
    z = ndimage.gaussian_filter(_fill(np.where(m, field["afm"], np.nan)), 2.0)
    mm_all = m & ph["valid"]
    sign = np.sign(np.corrcoef(lnc[mm_all], z[mm_all])[0, 1]) or 1.0
    H, W = (y1 - y0) // tiles, (x1 - x0) // tiles
    pts = []
    for i in range(tiles):
        for j in range(tiles):
            sl = (slice(y0 + i * H, y0 + (i + 1) * H), slice(x0 + j * W, x0 + (j + 1) * W))
            mm = m[sl]
            if mm.mean() < 0.8:
                continue
            a, b = plane_level(sign * lnc[sl]), plane_level(z[sl])
            r = float(np.corrcoef(a[mm], b[mm])[0, 1])
            if r < min_r:
                continue
            sh, _, _ = phase_cross_correlation(a, b, upsample_factor=4, normalization=None)
            if np.hypot(*sh) > max_shift_px:
                continue
            pts.append((y0 + (i + 0.5) * H, x0 + (j + 0.5) * W, sh[0], sh[1], r))
    info = {"tiles_used": len(pts), "tiles_total": tiles * tiles}
    if len(pts) < 6:
        info["applied"] = False
        return field, info
    P = np.array(pts)
    ny, nx = m.shape

    def design(yy, xx):
        u, v = yy / ny, xx / nx
        cols = [np.ones_like(u), u, v]
        if order >= 2:
            cols += [u * u, u * v, v * v]
        return np.stack(cols, -1)

    keep = np.ones(len(P), bool)
    for _ in range(3):  # iterative outlier rejection (3 x MAD)
        A = design(P[keep, 0], P[keep, 1])
        cy, *_ = np.linalg.lstsq(A, P[keep, 2], rcond=None)
        cx, *_ = np.linalg.lstsq(A, P[keep, 3], rcond=None)
        Aall = design(P[:, 0], P[:, 1])
        res = np.hypot(Aall @ cy - P[:, 2], Aall @ cx - P[:, 3])
        mad = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep]))) + 0.5
        new = res < 3 * mad
        if new.sum() < 6 or (new == keep).all():
            break
        keep = new
    Y, X = np.mgrid[:ny, :nx].astype(float)
    D = design(Y, X)
    dy, dx = D @ cy, D @ cx
    # the AFM moves by +shift to match ln C: sample it at (y - dy, x - dx)
    zw = ndimage.map_coordinates(_fill(field["afm"]), [Y - dy, X - dx], order=1, mode="nearest")
    mw = ndimage.map_coordinates(m.astype(float), [Y - dy, X - dx], order=0, mode="constant") > 0.5
    f = dict(field)
    f["afm"], f["mask"] = np.where(mw, zw, np.nan), mw
    span = np.hypot(dy[m], dx[m])
    info.update({"applied": True, "tiles_kept": int(keep.sum()),
                 "shift_px_mean": float(span.mean()), "shift_px_max": float(span.max()),
                 "shift_um_max": float(span.max() * field["dx"] / 1e3),
                 "coef_y": cy.round(3).tolist(), "coef_x": cx.round(3).tolist()})
    return f, info


# =============================================================================
# baseline: repo detector-physics model, fitted on a mask
# =============================================================================

def _afm_slopes(z, dx, dy):
    gy, gx = np.gradient(ndimage.gaussian_filter(_fill(z), 1.0), dy, dx)
    return gx, gy


def physics(field: dict, quads: np.ndarray | None = None) -> dict:
    q = field["quads"] if quads is None else quads
    dec = decompose(*q)
    return {"ax": dec.a_x, "ay": dec.a_y, "lnc": leak_basis(dec.composition),
            "valid": np.isfinite(dec.a_x) & np.isfinite(dec.a_y)}


def fit_baseline(field: dict, ph: dict, fit: np.ndarray) -> dict:
    """Orientation, gain, ln C leak and plane fitted on ``fit`` pixels only."""
    z, dx, dy = field["afm"], field["dx"], field["dy"]
    m = fit & ph["valid"] & np.isfinite(z)
    gx, gy = _afm_slopes(z, dx, dy)
    best = (None, -np.inf)
    for o in _DIHEDRAL:
        bx, by = _orient(ph["ax"], ph["ay"], o)
        s = float(np.corrcoef(np.r_[bx[m], by[m]], np.r_[gx[m], gy[m]])[0, 1])
        if s > best[1]:
            best = (o, s)
    ax, ay = _orient(ph["ax"], ph["ay"], best[0])
    z1 = frankot_chellappa(ax, ay, dx, dy)
    ny, nx = z.shape
    Y, X = np.mgrid[:ny, :nx].astype(float)
    A = np.stack([z1[m], ph["lnc"][m], X[m] / nx, Y[m] / ny, np.ones(m.sum())], -1)
    coef, *_ = np.linalg.lstsq(A, z[m], rcond=None)
    return {"orientation": best[0], "coef": coef}


def apply_baseline(field: dict, ph: dict, bl: dict) -> np.ndarray:
    ax, ay = _orient(ph["ax"], ph["ay"], bl["orientation"])
    z1 = frankot_chellappa(ax, ay, field["dx"], field["dy"])
    ny, nx = z1.shape
    Y, X = np.mgrid[:ny, :nx].astype(float)
    c = bl["coef"]
    return c[0] * z1 + c[1] * ph["lnc"] + c[2] * X / nx + c[3] * Y / ny + c[4]


# =============================================================================
# features for the residual models
# =============================================================================

def features(ph: dict, base: np.ndarray, orientation) -> np.ndarray:
    ax, ay = _orient(_fill(ph["ax"]), _fill(ph["ay"]), orientation)
    lnc = _fill(ph["lnc"])
    b = _fill(base)
    b = (b - np.mean(b)) / (np.std(b) + 1e-12)
    chans = []
    for s in (0.0, 1.0, 3.0, 8.0):
        f = (lambda a: ndimage.gaussian_filter(a, s)) if s else (lambda a: a)
        lx, ly = np.gradient(f(lnc))
        chans += [f(ax), f(ay), f(lnc), np.hypot(lx, ly), f(np.hypot(ax, ay))]
    chans += [b, ndimage.gaussian_filter(b, 3.0), ndimage.laplace(ndimage.gaussian_filter(lnc, 1.0))]
    F = np.stack(chans, 0)
    mu = F.reshape(F.shape[0], -1).mean(1)[:, None, None]
    sd = F.reshape(F.shape[0], -1).std(1)[:, None, None] + 1e-12
    return ((F - mu) / sd).astype(np.float32)


# =============================================================================
# metrics
# =============================================================================

def metrics(pred: np.ndarray, field: dict, ph: dict, test: np.ndarray) -> dict:
    z = field["afm"]
    m = test & np.isfinite(pred) & np.isfinite(z)
    a, b = plane_level(pred, m), plane_level(z, m)
    e = np.abs(a[m] - b[m])
    lx, ly = np.gradient(ndimage.gaussian_filter(_fill(ph["lnc"]), 1.0))
    gl = np.hypot(lx, ly)[m]
    gx, gy = _afm_slopes(z, field["dx"], field["dy"])
    sl = np.hypot(gx, gy)[m]
    k = max(1, int(0.05 * e.size))
    worst = np.sort(e)[-k:]
    bnd, stp = gl >= np.quantile(gl, 0.9), sl >= np.quantile(sl, 0.9)
    return {"r": float(np.corrcoef(a[m], b[m])[0, 1]),
            "rmse": float(np.sqrt(np.mean(e ** 2))),
            "p95": float(np.quantile(e, 0.95)), "worst5_mean": float(worst.mean()),
            "rmse_boundary": float(np.sqrt(np.mean(e[bnd] ** 2))),
            "rmse_steep": float(np.sqrt(np.mean(e[stp] ** 2))),
            "afm_rms": float(np.std(b[m]))}


def _shrink(base, corr, z, val) -> float:
    """alpha in [0, 1] minimising validation RMSE (after plane levelling)."""
    best = (0.0, np.inf)
    for a in np.linspace(0, 1, 11):
        p = base + a * corr
        m = val & np.isfinite(p) & np.isfinite(z)
        d = plane_level(p, m)[m] - plane_level(z, m)[m]
        r = float(np.sqrt(np.mean(d ** 2)))
        if r < best[1] - 1e-9:
            best = (float(a), r)
    return best[0]


# =============================================================================
# residual models
# =============================================================================

def _sample_px(m: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    ys, xs = np.where(m)
    if ys.size > n:
        i = RNG.choice(ys.size, n, replace=False)
        ys, xs = ys[i], xs[i]
    return ys, xs


def fit_ridge(F, res, fit, alpha_grid=(1e-2, 1e-1, 1, 10, 100, 1000)):
    from sklearn.linear_model import RidgeCV
    ys, xs = _sample_px(fit & np.isfinite(res), 60000)
    X, y = F[:, ys, xs].T, res[ys, xs]
    mdl = RidgeCV(alphas=alpha_grid).fit(X, y)
    return lambda: mdl.predict(F.reshape(F.shape[0], -1).T).reshape(F.shape[1:]), \
        {"alpha": float(mdl.alpha_)}


def fit_trees(F, res, fit, val):
    from sklearn.ensemble import HistGradientBoostingRegressor
    ys, xs = _sample_px(fit & np.isfinite(res), 60000)
    vy, vx = _sample_px(val & np.isfinite(res), 20000)
    best = None
    for depth in (2, 3, 4):
        for leaf in (200, 800):
            mdl = HistGradientBoostingRegressor(
                max_depth=depth, min_samples_leaf=leaf, learning_rate=0.05, max_iter=400,
                l2_regularization=1.0, early_stopping=False, random_state=0)
            mdl.fit(F[:, ys, xs].T, res[ys, xs])
            # pick n_iter on the validation strip (staged predictions)
            errs = [np.mean((p - res[vy, vx]) ** 2)
                    for p in mdl.staged_predict(F[:, vy, vx].T)]
            it = int(np.argmin(errs)) + 1
            if best is None or errs[it - 1] < best[0]:
                best = (errs[it - 1], depth, leaf, it)
    _, depth, leaf, it = best
    mdl = HistGradientBoostingRegressor(max_depth=depth, min_samples_leaf=leaf,
                                        learning_rate=0.05, max_iter=it, l2_regularization=1.0,
                                        early_stopping=False, random_state=0)
    mdl.fit(F[:, ys, xs].T, res[ys, xs])
    return lambda: mdl.predict(F.reshape(F.shape[0], -1).T).reshape(F.shape[1:]), \
        {"max_depth": depth, "min_samples_leaf": leaf, "n_iter": it}


def fit_cnn(F, res, fit, val, epochs=60, patch=48, width=16, seed=0):
    import torch
    from torch import nn

    torch.manual_seed(seed)
    dev = "mps" if torch.backends.mps.is_available() else "cpu"
    C = F.shape[0]

    class Block(nn.Module):
        def __init__(s, i, o):
            super().__init__()
            s.n = nn.Sequential(nn.Conv2d(i, o, 3, padding=1), nn.GroupNorm(4, o), nn.GELU(),
                                nn.Dropout2d(0.1), nn.Conv2d(o, o, 3, padding=1),
                                nn.GroupNorm(4, o), nn.GELU())

        def forward(s, x):
            return s.n(x)

    class UNet(nn.Module):
        def __init__(s):
            super().__init__()
            s.e1, s.e2 = Block(C, width), Block(width, 2 * width)
            s.mid = Block(2 * width, 2 * width)
            s.d1 = Block(4 * width, width)
            s.out = nn.Conv2d(2 * width, 1, 1)
            s.pool = nn.AvgPool2d(2)

        def forward(s, x):
            a = s.e1(x)
            b = s.e2(s.pool(a))
            c = s.mid(s.pool(b))
            c = nn.functional.interpolate(c, size=b.shape[-2:], mode="bilinear",
                                          align_corners=False)
            d = s.d1(torch.cat([b, c], 1))
            d = nn.functional.interpolate(d, size=a.shape[-2:], mode="bilinear",
                                          align_corners=False)
            return s.out(torch.cat([a, d], 1))[:, 0]

    sc = float(np.nanstd(res[fit])) + 1e-9
    R = np.where(np.isfinite(res), res / sc, 0.0).astype(np.float32)
    ny, nx = R.shape
    p = min(patch, ny // 2, nx // 2)
    p -= p % 4

    def patches(m, n):
        out = []
        tries = 0
        while len(out) < n and tries < 50 * n:
            tries += 1
            y, x = RNG.integers(0, ny - p + 1), RNG.integers(0, nx - p + 1)
            w = m[y:y + p, x:x + p]
            if w.mean() > 0.9:
                out.append((y, x))
        return out

    tr, va = patches(fit, 600), patches(val, 150)
    if len(tr) < 20 or len(va) < 5:
        return None, {"skipped": "too few patches"}
    Ft = torch.tensor(F, device=dev)
    Rt = torch.tensor(R, device=dev)
    Mf = torch.tensor(fit.astype(np.float32), device=dev)
    Mv = torch.tensor(val.astype(np.float32), device=dev)
    # channel sign flips under mirroring: ax odd in x, ay odd in y (channels 5k, 5k+1)
    sx = torch.ones(C, device=dev)
    sy = torch.ones(C, device=dev)
    sx[[5 * k for k in range(4)]] = -1
    sy[[5 * k + 1 for k in range(4)]] = -1

    def batch(lst, m, aug):
        xs, ys, ms = [], [], []
        for (y, x) in lst:
            a, r, mm = Ft[:, y:y + p, x:x + p], Rt[y:y + p, x:x + p], m[y:y + p, x:x + p]
            if aug:
                if RNG.random() < 0.5:
                    a, r, mm = torch.flip(a, [2]) * sx[:, None, None], torch.flip(r, [1]), torch.flip(mm, [1])
                if RNG.random() < 0.5:
                    a, r, mm = torch.flip(a, [1]) * sy[:, None, None], torch.flip(r, [0]), torch.flip(mm, [0])
            xs.append(a)
            ys.append(r)
            ms.append(mm)
        return torch.stack(xs), torch.stack(ys), torch.stack(ms)

    def lvl_loss(pred, tgt, m):
        # residual is compared after removing a per-patch mean (heights carry a free offset)
        d = (pred - tgt) * m
        n = m.sum((1, 2)).clamp(min=1)
        mu = d.sum((1, 2)) / n
        return ((((pred - tgt) - mu[:, None, None]) * m) ** 2).sum() / n.sum()

    net = UNet().to(dev)
    opt = torch.optim.AdamW(net.parameters(), lr=2e-3, weight_decay=1e-3)
    vx, vy, vm = batch(va, Mv, False)
    best, best_state, bad = np.inf, None, 0
    for ep in range(epochs):
        net.train()
        order = RNG.permutation(len(tr))
        for i in range(0, len(order), 32):
            xb, yb, mb = batch([tr[j] for j in order[i:i + 32]], Mf, True)
            opt.zero_grad()
            loss = lvl_loss(net(xb), yb, mb)
            loss.backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            v = float(lvl_loss(net(vx), vy, vm))
        if v < best - 1e-4:
            best, bad = v, 0
            best_state = {k: t.detach().clone() for k, t in net.state_dict().items()}
        else:
            bad += 1
            if bad >= 8:
                break
    net.load_state_dict(best_state)
    net.eval()

    def predict():
        with torch.no_grad():
            out = net(Ft[None])[0].cpu().numpy()
        return out * sc

    return predict, {"epochs_run": ep + 1, "val_loss": round(best, 4), "patch": p,
                     "width": width, "device": dev}


# =============================================================================
# one field, one fold
# =============================================================================

def run_fold(field: dict, train: np.ndarray, test: np.ndarray, axis: str, models: list[str],
             test_quads: np.ndarray | None = None) -> dict:
    ph = physics(field)
    ph_test = physics(field, test_quads) if test_quads is not None else ph
    fit, val = inner_split(train & ph["valid"] & field["mask"], test & field["mask"], axis)
    out = {}
    # baseline: fitted on the whole training half, as in the repo
    bl = fit_baseline(field, ph, train & field["mask"])
    base_test = apply_baseline(field, ph_test, bl)
    out["baseline"] = {"test": metrics(base_test, field, ph_test, test & field["mask"])}
    out["baseline"]["train"] = metrics(apply_baseline(field, ph, bl), field, ph,
                                       train & field["mask"])
    if not models:
        return out
    # learned residuals: baseline refitted on the inner fit part, so the validation
    # strip is clean for early stopping and shrinkage
    bl_fit = fit_baseline(field, ph, fit)
    base_fit = apply_baseline(field, ph, bl_fit)
    res = field["afm"] - base_fit
    F = features(ph, base_fit, bl_fit["orientation"])
    F_test = features(ph_test, base_test, bl["orientation"])
    base_full = apply_baseline(field, ph, bl)
    F_full = features(ph, base_full, bl["orientation"])
    corrs = {}
    for name in models:
        t0 = time.perf_counter()
        if name == "ridge":
            pred, info = fit_ridge(F, res, fit)
        elif name == "trees":
            pred, info = fit_trees(F, res, fit, val)
        elif name == "cnn":
            pred, info = fit_cnn(F, res, fit, val)
        else:
            raise ValueError(name)
        if pred is None:
            out[name] = {"info": info}
            continue
        alpha = _shrink(base_fit, pred(), field["afm"], val)
        info["alpha"] = alpha
        # apply the residual model to features of the full-train baseline
        F[...] = F_test
        corr_test = pred()
        F[...] = F_full
        corr_train = pred()
        corrs[name] = (alpha * corr_test, alpha * corr_train)
        out[name] = {"info": info, "seconds": round(time.perf_counter() - t0, 1),
                     "test": metrics(base_test + alpha * corr_test, field, ph_test,
                                     test & field["mask"]),
                     "train": metrics(base_full + alpha * corr_train, field, ph,
                                      train & field["mask"]),
                     "test_unshrunk": metrics(base_test + corr_test, field, ph_test,
                                              test & field["mask"])}
    # ensemble: average of the shrunk ridge and CNN corrections (trees overfit, left out)
    ens = [corrs[k] for k in ("ridge", "cnn") if k in corrs]
    if len(ens) == 2:
        ct, cr = np.mean([e[0] for e in ens], 0), np.mean([e[1] for e in ens], 0)
        out["ridge+cnn"] = {"test": metrics(base_test + ct, field, ph_test, test & field["mask"]),
                            "train": metrics(base_full + cr, field, ph, train & field["mask"])}
    return out


def add_noise(quads: np.ndarray, factor: float) -> np.ndarray:
    hf = quads - ndimage.gaussian_filter(np.nan_to_num(quads), (0, 1, 1))
    sd = 1.4826 * np.nanmedian(np.abs(hf - np.nanmedian(hf, axis=(1, 2), keepdims=True)),
                               axis=(1, 2), keepdims=True)
    return quads + RNG.normal(size=quads.shape) * sd * np.sqrt(max(factor ** 2 - 1, 0))


def shift_afm(field: dict, um: float) -> dict:
    f = dict(field)
    s = um * 1e3 / field["dx"]
    z = ndimage.shift(_fill(field["afm"]), (0, s), order=1, mode="nearest")
    m = ndimage.shift(field["mask"].astype(float), (0, s), order=0, mode="constant") > 0.5
    m &= field["mask"]
    f["afm"], f["mask"] = np.where(m, z, np.nan), m
    return f


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("npz_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--models", nargs="*", default=["ridge", "trees", "cnn"])
    ap.add_argument("--fields", nargs="*")
    ap.add_argument("--stress", action="store_true")
    ap.add_argument("--skip-clean", action="store_true", help="stress cases only")
    ap.add_argument("--warp", action="store_true", help="add the AFM drift-corrected case")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = sorted(Path(a.npz_dir).glob("*.npz"))
    if a.fields:
        paths = [p for p in paths if p.stem in a.fields]
    results = {}
    for p in paths:
        field = load_field(p)
        print(f"== {p.stem}: {field['mask'].shape}, {field['dx']:.1f} nm/px", flush=True)
        cases = {} if a.skip_clean else {"clean": (field, None)}
        if a.warp:
            fw, winfo = afm_warp(field, physics(field))
            print(f"   warp: {winfo}", flush=True)
            cases["warped"] = (fw, None)
        if a.stress:
            for k in (2, 4):
                cases[f"noise_x{k}"] = (field, k)
            for um in (0.25, 0.5, 1.0):
                cases[f"afm_shift_{um}um"] = (shift_afm(field, um), None)
            for b in (2, 4):
                cases[f"bin_{b}x"] = (load_field(p, b), None)
        results[p.stem] = {}
        for case, (f, noise) in cases.items():
            per = []
            fl = folds(f["mask"])
            for i, (fname, train, axis) in enumerate(fl):
                test = fl[i ^ 1][1]
                tq = add_noise(f["quads"], noise) if noise else None
                r = run_fold(f, train, test, axis, a.models, tq)
                per.append({"fold": fname, **r})
                line = " ".join(f"{k} {v['test']['r']:.3f}" for k, v in r.items() if "test" in v)
                print(f"   {case:16s} {fname}: {line}", flush=True)
            results[p.stem][case] = per
            (out / "tuning_results.json").write_text(json.dumps(results, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""NumPy port of site/workbench/core.js phantom() for the bsd_only case (one BSD image + AFM).
Same physics, a different random stream, plus randomised settings so a model cannot learn one setting."""
import numpy as np
from scipy.ndimage import uniform_filter, shift as ndshift

N = 256


def box(a, r):  # core.js blur(): separable box, mean of the in-image pixels
    if r <= 0:
        return a
    k = 2 * r + 1
    num = uniform_filter(a, size=k, mode='constant', cval=0.0)
    den = uniform_filter(np.ones_like(a), size=k, mode='constant', cval=0.0)
    return num / den


def grad(a):
    gx = np.gradient(a, axis=1)
    gy = np.gradient(a, axis=0)
    return gx, gy


def plane_level(a):
    y, x = np.mgrid[0:N, 0:N]
    A = np.c_[np.ones(N * N), x.ravel(), y.ravel()]
    c, *_ = np.linalg.lstsq(A, a.ravel(), rcond=None)
    return a - (A @ c).reshape(N, N)


def make(rs, randomise=True):
    g = int(rs.integers(15, 160)) if randomise else 34
    znf = float(rs.uniform(0.05, 0.9)) if randomise else 0.38
    relief = float(rs.uniform(0.2, 1.5)) if randomise else 1.0
    sx, sy = rs.uniform(0, N, g), rs.uniform(0, N, g)
    zn = (rs.random(g) < znf).astype(np.float32)
    y, x = np.mgrid[0:N, 0:N].astype(np.float32)
    d = np.sqrt((x[..., None] - sx) ** 2 + (y[..., None] - sy) ** 2)
    o = np.argsort(d, axis=2)
    d1 = np.take_along_axis(d, o[..., :1], 2)[..., 0]
    d2 = np.take_along_axis(d, o[..., 1:2], 2)[..., 0]
    comp = zn[o[..., 0]]
    bound = np.exp(-((d2 - d1) ** 2) / 6)
    compS = box(comp, 1)
    groove = float(rs.uniform(2, 10)) if randomise else 6.0
    step = float(rs.uniform(0, 6)) * (1 if rs.random() < 0.8 else -1) if randomise else 3.0
    h = -groove * bound + step * compS
    for _ in range(22):
        bx, by, s = rs.uniform(0, N), rs.uniform(0, N), 10 + rs.uniform() * 28
        a = (rs.uniform() - 0.35) * 30 * relief
        h += a * np.exp(-((x - bx) ** 2 + (y - by) ** 2) / (2 * s * s))
    bsd_noise = float(rs.uniform(0.005, 0.03)) if randomise else 0.01
    contrast = float(rs.uniform(0.08, 0.35)) if randomise else 0.22
    bsd = 1 + contrast * compS + bsd_noise * rs.standard_normal((N, N))
    if randomise and rs.random() < 0.5:  # shading
        sh = rs.uniform(0, 0.3)
        bsd *= 1 + sh * ((x / N - 0.5) + 0.6 * (y / N - 0.5) ** 2)
    afm_noise = float(rs.uniform(0.1, 1.0)) if randomise else 0.4
    afm = h + afm_noise * rs.standard_normal((N, N))
    return bsd.astype(np.float32), plane_level(afm).astype(np.float32), h


def pair_shifted(rs, max_shift=15):
    """BSD and AFM where AFM content is moved by t: afm(x) = h(x - t)."""
    bsd, afm, h = make(rs)
    t = rs.uniform(-max_shift, max_shift, 2)
    afm_s = ndshift(afm, (t[1], t[0]), order=1, mode='nearest')
    return bsd, afm_s, t

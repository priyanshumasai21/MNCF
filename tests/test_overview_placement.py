"""Placement of a small field in a lattice-like overview (src.overview_placement)."""

import numpy as np
import pytest
from scipy import ndimage

from src.overview_placement import place_field

UP = 4  # field pixels per overview pixel


def _wire(n=240, period=22.0, unique=True, seed=0):
    """Hexagonal lattice of sub-elements, each a cluster of filament dots, at UP x res.

    ``unique``: every sub-element has its own random filament arrangement (as in a real
    wire). Otherwise every sub-element is identical (a perfect lattice).
    """
    rng = np.random.default_rng(seed)
    N = n * UP
    img = np.zeros((N, N))
    p = period * UP
    base = rng.uniform(-0.36 * p, 0.36 * p, (16, 2))
    for j in range(-1, int(N / (p * 0.866)) + 2):
        for i in range(-1, int(N / p) + 2):
            cy, cx = j * p * 0.866, i * p + (p / 2 if j % 2 else 0)
            pts = rng.uniform(-0.36 * p, 0.36 * p, (16, 2)) if unique else base
            for dy, dx in pts:
                if dy * dy + dx * dx > (0.38 * p) ** 2:
                    continue
                y, x = int(cy + dy), int(cx + dx)
                if 0 <= y < N and 0 <= x < N:
                    img[y, x] = 1.0
    img = ndimage.gaussian_filter(img, 1.2 * UP) * 50
    img += 0.05 * rng.standard_normal(img.shape)
    return img


def _cut(hi, cy, cx, ang, w=48):
    """Field of w overview px (w*UP hi-res px) centred at (cy, cx) overview px, such that
    rotating it by +ang reproduces the overview there."""
    R = int(w * UP * 0.75)
    Y, X = cy * UP, cx * UP
    patch = hi[Y - R:Y + R, X - R:X + R]
    rot = ndimage.rotate(patch, -ang, reshape=False, order=1)
    k = R - w * UP // 2
    return rot[k:k + w * UP, k:k + w * UP]


def _overview(hi):
    n = hi.shape[0] // UP
    return hi.reshape(n, UP, n, UP).mean((1, 3))


FAST = dict(coarse_step=3.0, fine_span=2.0, scales=(1.0,), lattice_band=(6.0, 0.8),
            fine_band=(2.0, 0.6), z_min=5.0)


def test_unique_filaments_are_placed():
    hi = _wire(unique=True, seed=1)
    ov = _overview(hi)
    fld = _cut(hi, 110, 130, 23.0)
    r = place_field(ov, (1.0, 1.0), fld, 1.0 / UP, **FAST)
    assert r.status == "placed", r.notes
    assert abs(r.y_px - 110) < 1.5 and abs(r.x_px - 130) < 1.5
    assert abs((r.angle_deg - 23.0 + 180) % 360 - 180) < 1.0
    assert not r.mirror
    assert sum(q["agrees"] for q in r.quarters) >= 3


def test_perfect_lattice_is_reported_ambiguous():
    hi = _wire(unique=False, seed=2)
    ov = _overview(hi)
    fld = _cut(hi, 110, 130, 23.0)
    r = place_field(ov, (1.0, 1.0), fld, 1.0 / UP, **FAST)
    assert r.status == "ambiguous"
    assert r.x_px is None and r.notes and "not placed" in r.notes[-1]
    assert len(r.candidates) >= 2

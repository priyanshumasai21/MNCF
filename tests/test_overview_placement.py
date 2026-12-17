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


@pytest.mark.parametrize("mirror", [False, True])
def test_pull_matrix_matches_the_placement_geometry(mirror):
    """pull_matrix inverts the pose place_field reports, point by point."""
    from src.overview_placement import _pose_point, pull_matrix

    pose = {"y_px": 50.0, "x_px": 60.0, "angle_deg": 30.0, "mirror": mirror, "scale": 1.05}
    dx, origin, centre, n = 0.7, (-300.0, 400.0), (0.0, -30.0), 11
    tp = dx / pose["scale"]  # template pixel in field µm
    M = pull_matrix(pose, origin, dx, centre)
    c = (n - 1) / 2
    for u, v in [(0, 0), (0, 10), (10, 3), (7, 7), (5, 5)]:
        oy, ox = _pose_point(u, v, pose["y_px"], pose["x_px"], pose["angle_deg"], mirror, n)
        ov_um = np.array([origin[0] + (ox + 0.5) * dx, origin[1] + (oy + 0.5) * dx, 1.0])
        want = (centre[0] + (v - c) * tp, centre[1] + (u - c) * tp)
        assert (M @ ov_um)[:2] == pytest.approx(want, abs=1e-9)


def test_package_nests_field_only_with_a_matching_cached_placement(tmp_path, monkeypatch):
    import json

    import tifffile

    import src.overview_placement as OP
    from src.fusionscope_package import load_package_sample
    from src.registration import align_sample

    d = tmp_path / "Wire_Dataset" / "data" / "Superconducting_Wire" / "AFM_SEM_EDS"
    d.mkdir(parents=True)
    rng = np.random.default_rng(0)
    for name, w, x0, y0, n in (("se_700um_1000px", 700, -300, 400, 64),
                               ("se_60um_4000px", 60, -30, -60, 64)):
        tifffile.imwrite(d / f"{name}.tif", rng.random((n, n)).astype(np.float32))
        (d / f"{name}.json").write_text(json.dumps({
            "region_origin_x_um": x0, "region_origin_y_um": y0, "scan_width_um": w,
            "scan_height_um": w, "shape_yx_pixels": [n, n], "signal_units": "a.u."}))
    known = tmp_path / "known.json"
    monkeypatch.setattr(OP, "KNOWN", known)
    s = load_package_sample(d.parents[2])
    assert s.fields["correlated_60um"].parent_id is None  # no verified placement: separate
    entry = {"sample": "nb3sn", "overview_file": "se_700um_1000px.tif",
             "field_file": "se_60um_4000px.tif",
             "overview_sha256": OP.file_sha256(d / "se_700um_1000px.tif"),
             "field_sha256": "0" * 64,
             "pose": {"y_px": 30.0, "x_px": 20.0, "angle_deg": 19.5, "mirror": False, "scale": 1.0},
             "overview_pixel_um": 700 / 64, "checks": {"score": 0.5, "runner_up": 0.4, "z": 8.0,
                                                       "quarters_agree": 4},
             "method": "test"}
    OP.save_pose(entry)
    s = load_package_sample(d.parents[2])
    assert s.fields["correlated_60um"].parent_id is None  # hash mismatch: not used
    entry["field_sha256"] = OP.file_sha256(d / "se_60um_4000px.tif")
    OP.save_pose(entry)
    s = load_package_sample(d.parents[2])
    f = s.fields["correlated_60um"]
    assert f.parent_id == "overview_700um" and "image placement" in f.nesting_evidence
    assert f.placement["z"] == 8.0 and "pull_M" not in f.describe()["placement"]
    al = align_sample(s)
    assert "correlated_60um" in al.frame_links
    assert np.allclose(al.field_warps["correlated_60um"].M, np.eye(3))  # own frame kept
    a = al.frame_map("correlated_60um", "overview_700um")
    b = al.frame_map("overview_700um", "correlated_60um")
    assert np.allclose(a @ b, np.eye(3))
    assert al.frame_map("correlated_60um", "correlated_60um") is None

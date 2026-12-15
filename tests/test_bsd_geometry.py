"""4-quadrant BSD: integration exactness, orientation, gain CV, Z-bias detection."""

import copy

import numpy as np
import pytest

from src.bsd_geometry import (CLASS_LABELS, calibrate_gain, decompose, frankot_chellappa,
                              geometry_composition_residual, height_metrics, plane_level,
                              poisson_integrate, run_bsd_benchmark)


def _analytic(n=128, L=20.0):
    """Non-periodic smooth surface with exact gradients (x, y in µm, z in nm)."""
    x = np.linspace(0, L, n)
    X, Y = np.meshgrid(x, x)
    k = 2 * np.pi / 7.3
    z = 5 * np.sin(k * X) * np.cos(0.7 * k * Y) + 0.02 * (X - 8) ** 2 + 0.3 * X
    p = 5 * k * np.cos(k * X) * np.cos(0.7 * k * Y) + 0.04 * (X - 8) + 0.3
    q = -5 * 0.7 * k * np.sin(k * X) * np.sin(0.7 * k * Y)
    d = x[1] - x[0]
    return z, p, q, d


@pytest.mark.parametrize("integrator", [frankot_chellappa, poisson_integrate])
def test_integrators_reconstruct_analytic_surface(integrator):
    z, p, q, d = _analytic()
    zr = integrator(p, q, d, d)
    m = height_metrics(zr, z)
    assert m["pearson_r"] > 0.995
    assert m["rmse_rel"] < 0.1


def test_frankot_chellappa_padding_beats_periodic():
    z, p, q, d = _analytic()
    pad = height_metrics(frankot_chellappa(p, q, d, d, pad=True), z)["rmse_nm"]
    nopad = height_metrics(frankot_chellappa(p, q, d, d, pad=False), z)["rmse_nm"]
    assert pad < nopad


def test_integrators_tolerate_nan_gradients():
    z, p, q, d = _analytic(96)
    p[40:44, 40:44] = np.nan
    zr = frankot_chellappa(p, q, d, d)
    assert np.isfinite(zr).all()
    assert height_metrics(zr, z)["pearson_r"] > 0.99


def test_plane_level_removes_tilt():
    Y, X = np.mgrid[:50, :60]
    z = 0.3 * X - 0.2 * Y + 4
    assert np.abs(plane_level(z)).max() < 1e-9


def test_decompose_separates_composition_and_slope():
    rng = np.random.default_rng(0)
    C = 1 + 0.2 * (rng.random((64, 64)) > 0.5)
    sx, sy = 0.05, -0.02
    k = 6.0
    q = {1: C * (1 + k * sx), 2: C * (1 - k * sy), 3: C * (1 - k * sx), 4: C * (1 + k * sy)}
    dec = decompose(q[1], q[2], q[3], q[4])
    assert np.allclose(dec.a_x, k * sx / 2)
    assert np.allclose(dec.a_y, k * sy / 2)
    assert np.corrcoef(dec.composition.ravel(), C.ravel())[0, 1] > 0.999


def test_calibrate_gain_recovers_scale():
    z, *_ = _analytic()
    rng = np.random.default_rng(1)
    zu = z / 3.7 + 0.01 * rng.standard_normal(z.shape)
    assert calibrate_gain(zu, z, np.ones(z.shape, bool)) == pytest.approx(3.7, rel=0.02)


def test_z_bias_detected_when_composition_leaks():
    rng = np.random.default_rng(2)
    from scipy import ndimage
    z_afm = ndimage.gaussian_filter(rng.standard_normal((128, 128)), 6) * 30
    comp = np.zeros((128, 128))
    comp[:, 64:] = 1.0
    mask = np.ones_like(comp, bool)
    leak = geometry_composition_residual(z_afm + 3.0 * comp, z_afm, comp, mask, noise_nm=0.1)
    clean = geometry_composition_residual(z_afm + 0.05 * rng.standard_normal(comp.shape), z_afm,
                                          comp, mask, noise_nm=0.1)
    assert leak["residual_variance_explained_by_composition"] > 0.8
    assert clean["residual_variance_explained_by_composition"] < 0.1
    assert leak["fractions"][CLASS_LABELS[1]] > clean["fractions"][CLASS_LABELS[1]]
    assert set(np.unique(leak["class_map"])) <= {-1, 0, 1, 2}


def test_benchmark_on_phantoms(results):
    for st, fid in (("brass", "AFM"), ("ps_ldpe", "field_30um")):
        bm = results[st].benchmarks[fid]
        fc = bm.metrics["frankot_chellappa"]
        assert bm.status == "ok"
        assert fc["pearson_r"] > 0.9 and fc["rmse_rel"] < 0.5, (st, fc)
        assert bm.metrics["cross_validated"]
        assert bm.metrics["gain_fold_spread"] < 0.25
        o = bm.metrics["quadrant_orientation"]
        assert (o["swap_xy"], o["sign_x"], o["sign_y"]) == (False, 1, 1)
    # brass composition must follow the Zn map, not anticorrelate with it
    eds = results["brass"].benchmarks["SEM+EDS"].metrics["composition_vs_eds_pearson"]
    assert eds["EDS_Zn"] > 0.5 and eds["EDS_Cu"] < -0.5


def test_no_bsd_status(results):
    for bm in results["nb3sn"].benchmarks.values():
        assert bm.status.startswith("no 4-quadrant BSD")


def test_quadrant_orientation_detected_when_mislabelled(results):
    st = copy.copy(results["brass"].stacks["AFM"])
    st.layers = dict(st.layers)
    st.layers["BSD_Q1"], st.layers["BSD_Q3"] = st.layers["BSD_Q3"], st.layers["BSD_Q1"]
    bm = run_bsd_benchmark(st)
    o = bm.metrics["quadrant_orientation"]
    assert o["sign_x"] == -1 and not o["swap_xy"]
    assert bm.metrics["frankot_chellappa"]["pearson_r"] > 0.9


def test_joint_gain_leak_fit_removes_composition_leak():
    """a = k·∇z + λ·∇lnC integrates to k·z + λ·lnC; the joint fit must undo both."""
    from src.bsd_geometry import calibrate_gain_leak, leak_basis

    z, p, q, d = _analytic(128)
    Y, X = np.mgrid[:128, :128]
    from scipy import ndimage
    # checkerboard "grains", edges blurred like a real beam profile
    comp = ndimage.gaussian_filter(1 + 0.25 * (((X // 32) + (Y // 32)) % 2), 2.0)
    lc = np.log(comp)
    gy, gx = np.gradient(lc, d, d)
    k, lam = 0.05, 3.0
    z_unit = frankot_chellappa(k * p + lam * gx, k * q + lam * gy, d, d)
    mask = np.ones_like(z, bool)
    raw = height_metrics(calibrate_gain(z_unit, z, mask) * z_unit, z)
    g, c = calibrate_gain_leak(z_unit, z, leak_basis(comp, 0.0), mask)
    fixed = height_metrics(g * z_unit + c * leak_basis(comp, 0.0), z)
    assert abs(g - 1 / k) / (1 / k) < 0.05
    assert abs(c + lam / k) / (lam / k) < 0.1
    assert fixed["rmse_rel"] < 0.5 * raw["rmse_rel"]
    assert fixed["pearson_r"] > 0.99

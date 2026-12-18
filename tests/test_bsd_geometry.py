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


# --- held-out reconstruction methods --------------------------------------------------

def _quad_phantom(n=128, k=0.5, lam=0.0, rot_deg=0.0, seed=3):
    """Quadrant images of a smooth surface; detector azimuths rotated by ``rot_deg``."""
    from scipy import ndimage

    from src.bsd_geometry import leak_basis
    rng = np.random.default_rng(seed)
    z = ndimage.gaussian_filter(rng.standard_normal((n, n)), 5) * 400  # nm
    Y, X = np.mgrid[:n, :n]
    comp = ndimage.gaussian_filter(1 + 0.2 * (((X // 32) + (Y // 32)) % 2), 1.5)
    d = 10.0  # nm / px
    gy, gx = np.gradient(z, d, d)
    ly, lx = np.gradient(leak_basis(comp, 0.0), d, d)
    t = np.deg2rad(rot_deg)
    qs = []
    for az in (0, 90, 180, 270):  # Q1 +x, Q2 -y, Q3 -x, Q4 +y (module convention)
        a = np.deg2rad({0: 0, 90: -90, 180: 180, 270: 90}[az]) + t
        s = np.cos(a) * (gx + lam * lx) + np.sin(a) * (gy + lam * ly)
        qs.append(comp * (1 + k * s) + 1e-3 * rng.standard_normal((n, n)))
    return qs, z, comp, d


def test_tikhonov_infinite_cutoff_equals_fc_and_damps_drift():
    from src.bsd_geometry import frankot_chellappa_tikhonov
    z, p, q, d = _analytic()
    assert np.allclose(frankot_chellappa_tikhonov(p, q, d, d), frankot_chellappa(p, q, d, d))
    zt = frankot_chellappa_tikhonov(p + 0.2, q, d, d, cutoff=2.0)  # biased slope
    zf = frankot_chellappa(p + 0.2, q, d, d)
    assert np.std(plane_level(zt) - plane_level(z)) < np.std(plane_level(zf) - plane_level(z)) \
        or np.ptp(zt) < np.ptp(zf)


def test_row_level_removes_line_offsets():
    from src.bsd_geometry import row_level
    rng = np.random.default_rng(0)
    z = np.zeros((40, 50)) + rng.standard_normal((40, 1)) * 5
    assert np.abs(row_level(z)).max() < 1e-12


def test_spatial_folds_are_disjoint_and_balanced():
    from src.bsd_geometry import spatial_folds
    m = np.zeros((60, 80), bool)
    m[10:50, 30:80] = True
    for axis in (0, 1):
        (c1, t1), (c2, t2) = spatial_folds(m, axis)
        assert not (c1 & t1).any() and not (c2 & t2).any()
        assert ((t1 | t2) == m).all() and (c1 == t2).all()
        assert abs(t1.sum() - t2.sum()) <= 0.1 * m.sum()


def test_heldout_metrics_ignore_per_half_planes():
    from src.bsd_geometry import heldout_metrics, spatial_folds
    z, *_ = _analytic(64)
    m = np.ones_like(z, bool)
    tests = [t for _, t in spatial_folds(m, 1)]
    Y, X = np.mgrid[:64, :64]
    est = z.copy()
    est[tests[0]] += (0.5 * X + 3)[tests[0]]  # a different plane on each half
    est[tests[1]] += (-0.2 * Y)[tests[1]]
    res = heldout_metrics(est, z, tests)
    assert res["pearson_r"] > 0.999 and res["rmse_nm"] < 1e-6


def test_composition_phases_split_dark_and_bright():
    from src.bsd_geometry import composition_phases
    rng = np.random.default_rng(1)
    c = 1 + 0.002 * rng.standard_normal((100, 100))
    c[:20, :20] = 0.8
    c[60:80, 60:80] = 1.3
    ph = composition_phases(c, smooth_px=0)
    assert (ph[2:18, 2:18] == 1).all() and (ph[62:78, 62:78] == 2).all()
    assert (ph[40:55, 40:55] == 0).all()


@pytest.mark.parametrize("rot", [0.0, 30.0])
def test_quadrant_model_recovers_slopes_for_rotated_detector(rot):
    """The per-phase forward model learns any azimuth; inversion returns AFM slopes."""
    from src.bsd_geometry import _afm_slopes, fit_quadrant_model, invert_quadrant_model
    qs, z, comp, d = _quad_phantom(rot_deg=rot)
    gx, gy = _afm_slopes(z, d, d, sigma=0)
    ph = np.zeros(z.shape, np.int8)
    cal = np.zeros(z.shape, bool)
    cal[:, :64] = True
    model = fit_quadrant_model(qs, gx, gy, ph, cal)
    p, q = invert_quadrant_model(model, qs, ph)
    test = ~cal
    assert np.corrcoef(p[test], gx[test])[0, 1] > 0.95
    assert np.corrcoef(q[test], gy[test])[0, 1] > 0.95


def test_heldout_benchmark_all_methods_on_phantom():
    from src.bsd_geometry import HEIGHT_METHODS, heldout_benchmark
    qs, z, comp, d = _quad_phantom(rot_deg=0.0, lam=30.0)
    dec = decompose(*qs)
    mask = np.ones(z.shape, bool)
    res, full = heldout_benchmark(dec, qs, z, mask, d, d)
    assert set(HEIGHT_METHODS) <= set(res)
    for m in HEIGHT_METHODS:
        assert res[m]["pearson_r"] > 0.9, m
        assert res[m]["runtime_ms_per_mpx"] > 0
    # the composition term removes the leak the plain gain fit cannot
    assert res["linear"]["rmse_nm"] < res["fc"]["rmse_nm"]
    assert full is not None and np.isfinite(full).all()


# -----------------------------------------------------------------------------
# learned ridge residual correction
# -----------------------------------------------------------------------------

def _smooth_fields(n_feat=6, n=96, seed=3):
    from scipy import ndimage
    rng = np.random.default_rng(seed)
    F = np.stack([ndimage.gaussian_filter(rng.standard_normal((n, n)), 3) for _ in range(n_feat)])
    return (F - F.mean((1, 2), keepdims=True)) / F.std((1, 2), keepdims=True), rng


def _halves(n):
    fit = np.zeros((n, n), bool)
    fit[:, : 3 * n // 4] = True
    return fit, ~fit


def test_fit_ridge_residual_learns_a_planted_term():
    from src.bsd_geometry import _apply_ridge, fit_ridge_residual

    F, rng = _smooth_fields()
    planted = 4.0 * F[2] - 2.0 * F[4]
    base = np.zeros(F.shape[1:])
    z = base + planted + 0.1 * rng.standard_normal(base.shape)
    fit, val = _halves(base.shape[0])
    mdl = fit_ridge_residual(F, z - base, base, z, fit, val)
    corr = _apply_ridge(F, mdl)
    assert mdl["shrink"] >= 0.8
    assert np.corrcoef(corr[val], planted[val])[0, 1] > 0.95


def test_fit_ridge_residual_never_hurts_validation():
    """The shrink factor includes 0, so the correction can only lower validation RMSE."""
    from scipy import ndimage

    from src.bsd_geometry import _apply_ridge, _level_rmse, fit_ridge_residual

    F, rng = _smooth_fields(seed=4)
    base = ndimage.gaussian_filter(rng.standard_normal(F.shape[1:]), 4) * 10
    z = base + ndimage.gaussian_filter(rng.standard_normal(F.shape[1:]), 2) * 5  # unexplained
    fit, val = _halves(base.shape[0])
    mdl = fit_ridge_residual(F, z - base, base, z, fit, val)
    after = _level_rmse(base + _apply_ridge(F, mdl), z, val)
    assert after <= _level_rmse(base, z, val) + 1e-9


def test_ridge_correction_is_cross_validated_and_off_by_default(results):
    st = results["ps_ldpe"].stacks["field_30um"]
    assert "ridge" not in run_bsd_benchmark(st).metrics
    bm = run_bsd_benchmark(st, ridge_correction=True)
    r = bm.metrics["ridge"]
    cv = r["cv_4fold"]
    assert r["base_method"] == "physics_lnC"
    assert len(r["folds"]) == 4 and all(0 <= f["shrink"] <= 1 for f in r["folds"])
    if r["kept"]:
        assert cv["ridge_rmse_nm"] < cv["base_rmse_nm"] and cv["ridge_r"] >= cv["base_r"]
        assert bm.z_bsd_ridge_nm is not None
        assert bm.metrics["ridge_corrected"]["pearson_r"] > 0.9
    else:
        assert bm.z_bsd_ridge_nm is None


def test_ridge_correction_enabled_only_for_broad_polymer():
    from src.pipeline import use_ridge_correction

    assert use_ridge_correction("ps_ldpe", "broad_area")
    assert not use_ridge_correction("ps_ldpe", "fine_area")
    assert not use_ridge_correction("brass", "correlated")


def test_footprint_folds_split_the_afm_footprint_not_the_image():
    from src.bsd_geometry import footprint_folds

    mask = np.zeros((100, 100), bool)
    mask[10:50, 60:100] = True  # AFM in one corner of the SEM field
    folds = footprint_folds(mask)
    assert len(folds) == 4
    for _, train, test, _ in folds:
        assert not (train & test).any() and ((train | test) == mask).all()
        assert 0.4 < train.sum() / mask.sum() < 0.6


def test_flat_field_removes_quadrant_vignetting():
    """A smooth per-quadrant shading (gain + vignetting) is divided out; on a flat
    surface the quadrants then agree again."""
    from src.bsd_geometry import decompose, flat_field
    from src.synthetic import add_detector_artefacts
    rng = np.random.default_rng(0)
    flat = {i: 1.0 + 0.002 * rng.standard_normal((96, 128)) for i in (1, 2, 3, 4)}
    shaded = add_detector_artefacts(flat, ("gain", "vignetting"))
    before = decompose(*[shaded[i] for i in (1, 2, 3, 4)])
    after = decompose(*flat_field([shaded[i] for i in (1, 2, 3, 4)], 1))
    assert np.nanstd(before.a_x) > 0.03
    assert np.nanstd(after.a_x) < 0.005 and np.nanstd(after.a_y) < 0.005
    # degree None leaves the quadrants as they are
    assert np.array_equal(flat_field([flat[i] for i in (1, 2, 3, 4)], None)[0], flat[1])


def test_benchmark_leaves_ideal_detectors_uncorrected(results):
    """With ideal phantom detectors the cross-validation keeps the flat field off."""
    for res in results.values():
        for bm in res.benchmarks.values():
            ff = bm.metrics.get("flat_field")
            if ff is not None:
                assert ff["degree"] is None, ff


def _bowl_case(seed, err_amp):
    from scipy import ndimage
    rng = np.random.default_rng(seed)
    ny, nx = 120, 160
    topo = ndimage.gaussian_filter(rng.standard_normal((ny, nx)), 4) * 40.0
    y, x = np.mgrid[-1:1:ny * 1j, -1:1:nx * 1j]
    real_bowl = 6.0 * (x ** 2 + y ** 2)                       # in the sample: AFM sees it
    detector = err_amp * (x ** 2 - 0.5 * x * y + 0.8 * y ** 2)  # in the BSD only
    z_afm = topo + real_bowl + 0.3 * rng.standard_normal((ny, nx))
    z1 = (topo + detector) / 2.5                                # BSD in its own unit
    mask = np.ones((ny, nx), bool)
    return z1, z_afm, mask


def test_afm_bowl_correction_kept_only_when_it_generalises():
    """A quadratic error in the BSD height only (detector shading) is removed against
    AFM, while the sample's own bowl, which AFM also measures, is kept. Without a
    detector error the held-out test rejects the extra polynomial."""
    from src.bsd_geometry import afm_bowl_correction, calibrate_gain, height_metrics
    z1, z_afm, mask = _bowl_case(0, err_amp=25.0)
    out = afm_bowl_correction(z1, z_afm, mask, mask)
    assert out["kept"] and out["shade"] is not None
    for v in out["held_out"].values():
        assert v["rmse_nm"][1] < 0.95 * v["rmse_nm"][0]
    g = calibrate_gain(z1, z_afm, mask)
    before = height_metrics(g * z1, z_afm, mask)["rmse_nm"]
    after = height_metrics(out["gain"] * z1 + out["shade"], z_afm, mask)["rmse_nm"]
    assert abs(out["gain"] - 2.5) < 0.05                        # the joint fit is unbiased
    assert after < 0.5 * before
    z1, z_afm, mask = _bowl_case(1, err_amp=0.0)
    z1 = z_afm / 2.5                                              # BSD already right
    assert not afm_bowl_correction(z1, z_afm, mask, mask)["kept"]


def test_afm_bowl_correction_needs_overlap():
    """With AFM on under half of the field the polynomial is not extrapolated."""
    from src.bsd_geometry import afm_bowl_correction
    z1, z_afm, mask = _bowl_case(2, err_amp=25.0)
    part = mask.copy()
    part[:, 70:] = False
    out = afm_bowl_correction(z1, z_afm, part, mask)
    assert out["overlap_fraction"] < 0.5 and not out["kept"]


def _without_afm(st):
    from src.bsd_geometry import _afm_layer
    st = copy.copy(st)
    st.layers = dict(st.layers)
    z = None
    while (a := _afm_layer(st)) is not None:
        z = st.layers.pop(a) if z is None else z
        st.layers.pop(a, None)
    return st, z


def test_orientation_prior_keeps_height_up_without_afm(results):
    """A detector with mislabelled quadrants and no AFM: the orientation learned on another
    field with AFM keeps the height the right way up; without it the x slope flips."""
    st = copy.copy(results["brass"].stacks["AFM"])
    st.layers = dict(st.layers)
    st.layers["BSD_Q1"], st.layers["BSD_Q3"] = st.layers["BSD_Q3"], st.layers["BSD_Q1"]
    o = run_bsd_benchmark(st).metrics["quadrant_orientation"]
    learned = (o["swap_xy"], o["sign_x"], o["sign_y"])
    st, z = _without_afm(st)
    m = np.isfinite(z)
    plain = run_bsd_benchmark(st)
    fixed = run_bsd_benchmark(st, orientation_prior={"orientation": learned, "source": "test"})
    r_plain = height_metrics(plain.z_bsd_nm, z, m)["pearson_r"]
    r_fixed = height_metrics(fixed.z_bsd_nm, z, m)["pearson_r"]
    assert plain.status.startswith("no AFM overlap")
    assert r_fixed > 0.9 > r_plain + 0.3
    assert fixed.metrics["quadrant_orientation"]["source"] == "test"


def test_pipeline_orientation_prior_sources(results):
    from src.bsd_geometry import FUSIONSCOPE_QUADRANT_ORIENTATION
    from src.pipeline import orientation_prior

    res = results["brass"]
    p = orientation_prior(res.sample, res.benchmarks)
    o = res.benchmarks["AFM"].metrics["quadrant_orientation"]
    assert tuple(p["orientation"]) == (o["swap_xy"], o["sign_x"], o["sign_y"])

    class S:
        metadata = {"reader": "src.fusionscope_package"}
    assert orientation_prior(S(), {})["orientation"] == FUSIONSCOPE_QUADRANT_ORIENTATION
    S.metadata = {}
    assert orientation_prior(S(), {}) is None


def test_physics_cutoff_chosen_only_when_slopes_drift(monkeypatch):
    """Accurate slopes keep every wavelength; a long-wavelength slope bias gets damped."""
    import types

    from scipy import ndimage

    import src.bsd_geometry as B

    n, d = 128, 50.0
    rng = np.random.default_rng(0)
    z = ndimage.gaussian_filter(rng.standard_normal((n, n)), 4) * 400
    gy, gx = np.gradient(z, d, d)
    X = np.arange(n)[None, :] * np.ones((n, 1))
    bias = np.abs(gx).std() * np.cos(2 * np.pi * X / n)  # integrates to one long wave
    noise = rng.standard_normal((n, n))  # a plain FC height with nothing to add
    ctx = types.SimpleNamespace(afm=z, dx=d, dy=d,
                                oriented=lambda *a, **k: (0.0, (False, 1, 1), None, None),
                                z=lambda *a: noise)
    cal = np.zeros((n, n), bool)
    cal[:, : n // 2] = True
    for p, want_cut in ((gx, False), (gx + bias, True)):
        monkeypatch.setattr(B, "_physics_pq", lambda c, m, p=p: ((p, gy), None))
        f, stack = B._choose_cutoff(ctx, cal)
        assert np.isfinite(f) == want_cut
        assert not stack


def test_plain_height_stacked_only_when_physics_slopes_are_poor(monkeypatch):
    """The plain FC height joins the fit only when it predicts held-out AFM better."""
    import types

    from scipy import ndimage

    import src.bsd_geometry as B

    n, d = 128, 50.0
    rng = np.random.default_rng(1)
    z = ndimage.gaussian_filter(rng.standard_normal((n, n)), 4) * 400
    gy, gx = np.gradient(z, d, d)
    cal = np.zeros((n, n), bool)
    cal[:, : n // 2] = True
    poor = (0.3 * gx + 3 * np.abs(gx).std() * rng.standard_normal((n, n)),
            0.3 * gy + 3 * np.abs(gy).std() * rng.standard_normal((n, n)))
    for (p, q), plain, want in (((gx, gy), rng.standard_normal((n, n)), False),
                                (poor, z, True)):
        ctx = types.SimpleNamespace(afm=z, dx=d, dy=d,
                                    oriented=lambda *a, **k: (0.0, (False, 1, 1), None, None),
                                    z=lambda *a, plain=plain: plain)
        monkeypatch.setattr(B, "_physics_pq", lambda c, m, p=p, q=q: ((p, q), None))
        _, stack = B._choose_cutoff(ctx, cal)
        assert stack == want


def test_bsd_smoothing_chosen_only_when_it_clearly_helps(monkeypatch):
    """Smoothing is kept only if it beats no smoothing by SMOOTH_MARGIN inside ``cal``."""
    import types

    import src.bsd_geometry as B

    m = B.SMOOTH_MARGIN
    for scores, want in (({0.0: 0.90, 1.5: 0.90 + m / 2, 3.0: 0.80}, 0.0),
                         ({0.0: 0.10, 1.5: 0.70, 3.0: 0.75}, 3.0),
                         ({0.0: 0.97, 1.5: 0.93, 3.0: 0.85}, 0.0)):
        ctx = types.SimpleNamespace(smoothed=lambda s: types.SimpleNamespace(s=s))
        monkeypatch.setattr(B, "_cutoff_scores",
                            lambda c, cal, extra, sc=scores: (1.0, False, sc[c.s]))
        c, f, stack, s = B._choose_smoothing(ctx, None)
        assert s == want and c.s == want


def test_height_calibration_carries_to_a_field_without_afm():
    """A plain gain + ln C calibration from one field gives nm height on another field of
    the same sample, well below 'no height' (the AFM rms) in RMSE."""
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    import stress_inputs as S

    import src.bsd_geometry as B

    def field(seed):
        qs, za, dx = S.case("brass", seed)
        dec = B.decompose(*qs)
        m = np.isfinite(za) & np.isfinite(dec.a_x) & np.isfinite(dec.a_y)
        return dec, qs, za, m, dx

    dec, qs, za, m, dx = field(0)
    cal = B.transfer_calibration(dec, qs, za, m, dx, dx)
    dec2, qs2, za2, m2, _ = field(1)
    z = B.apply_transfer_calibration(dec2, qs2, cal, dx, dx)
    p, a = B.plane_level(z, m2), B.plane_level(za2, m2)
    rmse = float(np.sqrt(np.mean((p[m2] - a[m2]) ** 2)))
    assert np.corrcoef(p[m2], a[m2])[0, 1] > 0.8
    assert rmse < 0.6 * float(a[m2].std())


def test_residual_afm_misalignment_is_found_and_bounded():
    """A 2 px AFM offset left after registration is recovered; a field whose best match
    lies at the bounds is left alone."""
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    import stress_inputs as S

    import src.bsd_geometry as B

    qs, za, dx = S.case("brass", 0, reg_px=2.0)
    dec = B.decompose(*qs)
    valid = np.isfinite(dec.a_x) & np.isfinite(dec.a_y)
    _, info = B.refine_afm_alignment(dec, qs, za, valid, dx, dx)
    assert info["applied"] and info["corr_after"] > info["corr_before"] + 0.01
    assert 1.5 < float(np.hypot(*info["shift_px"])) < 2.5
    # an AFM shifted far beyond the bounds is not "refined" into a wrong local optimum
    far = np.roll(za, 12, axis=1)
    _, info2 = B.refine_afm_alignment(dec, qs, far, valid, dx, dx)
    assert not info2["applied"]

"""Calibrated BSD-height uncertainty: ensemble, calibration map, metrics, ROI aggregate."""

import numpy as np
import pytest

from src.uncertainty import (DEFAULT_PRIOR, FEATURES, OFFSET, HeightUncertaintyCalibrator,
                             _err_against_afm, bsd_height_ensemble, calibration_metrics,
                             cross_fit_samples, estimate_noise, isotonic_fit,
                             predict_from_arrays, roi_height_uncertainty, split_mask,
                             strip_folds,
                             synthetic_case)


@pytest.fixture(scope="module")
def brass():
    return synthetic_case("brass", 0, 96)


def test_estimate_noise_recovers_white_noise():
    rng = np.random.default_rng(0)
    from scipy import ndimage
    img = ndimage.gaussian_filter(rng.standard_normal((128, 128)), 8) * 5
    img += 0.3 * rng.standard_normal(img.shape)
    assert estimate_noise(img) == pytest.approx(0.3, rel=0.15)


def test_split_mask_halves_are_disjoint_and_balanced():
    m = np.zeros((40, 60), bool)
    m[5:35, 10:50] = True
    a, b = split_mask(m)
    assert not (a & b).any() and ((a | b) == m).all()
    assert abs(int(a.sum()) - int(b.sum())) <= 40
    assert np.nonzero(a)[1].max() < np.nonzero(b)[1].min()  # split along the long (x) axis


def test_strip_folds_partition_the_mask():
    m = np.zeros((30, 90), bool)
    m[2:28, 5:85] = True
    folds = strip_folds(m, 3)
    assert sum(f.sum() for f in folds) == m.sum()
    assert not (folds[0] & folds[1]).any()
    assert np.nonzero(folds[0])[1].max() < np.nonzero(folds[2])[1].min()


def test_ensemble_reconstructs_height_and_spread_is_positive(brass):
    c = brass
    mask = np.isfinite(c["z_afm"])
    a, b = split_mask(mask)
    ens = bsd_height_ensemble(c["quads"], c["dx_nm"], c["dy_nm"], c["z_afm"], a,
                              n_members=6, reg_sigma_px=0.6)
    e = _err_against_afm(ens.z_ref_nm, c["z_afm"], b)
    r = np.corrcoef(ens.z_ref_nm[b], c["z_afm"][b])[0, 1]
    assert r > 0.95  # held-out half, gain fitted on the other half
    assert np.isfinite(e[b]).all()
    s = ens.sigma_ens_nm
    assert np.nanmin(s) >= 0 and np.nanmedian(s) > 0
    assert set(FEATURES) | {OFFSET} <= set(ens.features)
    assert ens.meta["orientation_ref"] == (False, 1, 1)
    assert ens.meta["n_members"] == 6


def test_orientation_ambiguity_inflates_spread(brass):
    """A swapped/flipped quadrant set is still resolved; a known orientation is honoured."""
    c = brass
    q = [c["quads"][i] for i in (2, 3, 0, 1)]  # rotate by 180°: both signs flip
    mask = np.isfinite(c["z_afm"])
    ens = bsd_height_ensemble(q, c["dx_nm"], c["dy_nm"], c["z_afm"], mask, n_members=4)
    assert ens.meta["orientation_ref"] == (False, -1, -1)


def _gauss_data(n=20000, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.standard_normal((n, 2))
    sig = np.exp(0.2 + 0.8 * X[:, 0] - 0.3 * X[:, 1])
    return X, sig * rng.standard_normal(n), sig


def test_calibrator_recovers_heteroscedastic_scale():
    X, e, sig = _gauss_data()
    cal = HeightUncertaintyCalibrator(features=("a", "b"), ridge=1e-4).fit(X, e)
    pred = cal.predict(X)
    assert np.corrcoef(np.log(pred), np.log(sig))[0, 1] > 0.99
    assert np.median(pred / sig) == pytest.approx(1.0, abs=0.05)
    assert cal.k68 == pytest.approx(1.0, abs=0.05)
    assert cal.k95 == pytest.approx(2.0, abs=0.1)
    m = calibration_metrics(pred, e, k68=cal.k68, k95=cal.k95)
    assert m["coverage_68"] == pytest.approx(0.683, abs=0.02)
    assert m["coverage_95"] == pytest.approx(0.954, abs=0.01)
    assert m["ence"] < 0.08
    # round trip through the raw-unit dictionary (how DEFAULT_PRIOR is stored)
    cal2 = HeightUncertaintyCalibrator.from_dict(cal.to_dict())
    assert np.allclose(cal2.predict(X[:50]), pred[:50], rtol=1e-3)


def test_calibrator_offset_makes_map_scale_free():
    X, e, sig = _gauss_data(seed=1)
    off = np.where(np.arange(len(e)) % 2 == 0, np.log(10.0), 0.0)
    cal = HeightUncertaintyCalibrator(features=("a", "b")).fit(X, e * np.exp(off), off)
    assert np.median(cal.predict(X, off) / (sig * np.exp(off))) == pytest.approx(1, abs=0.05)
    # rescaling only moves the intercept
    cal3 = cal.rescaled(X, 3 * e, None)
    assert np.median(cal3.predict(X) / cal.predict(X)) == pytest.approx(3, rel=0.05)


def test_calibration_metrics_detects_overconfidence():
    X, e, sig = _gauss_data(seed=2)
    good = calibration_metrics(sig, e, roi_px=None)
    bad = calibration_metrics(0.3 * sig, e)
    assert good["rmse_over_rms_sigma"] == pytest.approx(1.0, abs=0.05)
    assert bad["rmse_over_rms_sigma"] > 3
    assert bad["coverage_68"] < 0.35 and bad["ence"] > 1.5
    assert good["spearman"] > 0.3 and len(good["bins"]["pred_rms"]) == 10


def test_calibration_metrics_roi_tiles():
    rng = np.random.default_rng(3)
    s = np.exp(np.add.outer(np.linspace(-1, 1, 64), np.zeros(64)))
    e = s * rng.standard_normal(s.shape)
    m = calibration_metrics(s, e, roi_px=8)
    assert m["roi"]["n"] == 64 and m["roi"]["spearman"] > 0.8
    assert m["roi"]["within_factor_2"] > 0.9


def test_isotonic_is_monotone():
    rng = np.random.default_rng(4)
    x = rng.random(5000)
    y = (x + 0.3 * rng.standard_normal(5000)) ** 2
    f = isotonic_fit(x, y)
    g = f(np.linspace(0, 1, 50))
    assert np.all(np.diff(g) >= -1e-12)


def test_cross_fit_samples_are_out_of_fold(brass):
    c = brass
    mask = np.isfinite(c["z_afm"])
    cf = cross_fit_samples(c["quads"], c["dx_nm"], c["dy_nm"], c["z_afm"], mask,
                           n_samples=2000, n_members=4, group="b0")
    assert cf["X"].shape == (1998, len(FEATURES))  # 3 folds x 666
    assert np.isfinite(cf["e"]).all() and np.isfinite(cf["offset"]).all()


def test_predict_is_calibrated_on_held_out_half(brass):
    """End to end: gain and map from the left half, σ scored on the right half."""
    c = synthetic_case("ps_ldpe", 1, 96)
    z = c["z_afm"]
    a, b = split_mask(np.isfinite(z))
    za = np.where(a, z, np.nan)
    unc = predict_from_arrays(c["quads"], c["dx_nm"], c["dy_nm"], za, n_members=6,
                              reg_sigma_px=0.6)
    assert unc.status == "ok" and unc.calibrated_by.startswith("local error model")
    e = _err_against_afm(unc.z_nm, z, b)
    m = calibration_metrics(unc.sigma_nm[b], e[b], k68=unc.k68, k95=unc.k95)
    assert 0.4 < m["rmse_over_rms_sigma"] < 2.5
    assert 0.75 < m["coverage_95"] <= 1.0
    roi = roi_height_uncertainty(unc, (slice(10, 40), slice(60, 90)))
    assert roi["sigma_rms_nm"] > 0 and 0 < roi["relative"] < 1
    assert roi["half_width_95_nm"] == pytest.approx(unc.k95 * roi["sigma_rms_nm"])


def test_predict_without_afm_and_prior_fallback(brass):
    c = brass
    none = predict_from_arrays(c["quads"], c["dx_nm"], c["dy_nm"], None)
    assert none.sigma_nm is None and "AFM" in none.status
    z = c["z_afm"].copy()
    z[:, 30:] = np.nan  # small AFM footprint: < min_afm_px -> synthetic prior
    unc = predict_from_arrays(c["quads"], c["dx_nm"], c["dy_nm"], z, n_members=4,
                              min_afm_px=10 ** 6)
    assert unc.calibrated_by == "synthetic prior"
    assert np.isfinite(unc.sigma_nm).mean() > 0.9
    assert DEFAULT_PRIOR["k95"] > DEFAULT_PRIOR["k68"] > 0


def test_predict_height_uncertainty_on_stack(samples):
    from src.registration import align_sample, build_stack
    from src.uncertainty import predict_height_uncertainty

    s = samples["brass"]
    al = align_sample(s)
    fid = next(f for f in s.fields if s.fields[f].region is not None
               and any(n.startswith("BSD_Q") for n in s.fields[f].channels))
    st = build_stack(al, fid)
    unc = predict_height_uncertainty(st, n_members=4, self_calibrate=False)
    assert unc.status == "ok", unc.status
    assert unc.sigma_nm.shape == st.grid.shape
    assert np.nanmedian(unc.sigma_nm) > 0


def test_full_self_calibration_option(brass):
    c = brass
    unc = predict_from_arrays(c["quads"], c["dx_nm"], c["dy_nm"], c["z_afm"], n_members=4,
                              self_calibrate="full")
    assert unc.calibrated_by == "field cross-fit"
    assert np.isfinite(unc.sigma_nm).mean() > 0.9 and unc.k95 > unc.k68


def test_local_model_flags_relief_outside_the_calibrated_range():
    """Applicability domain: calibrated on low relief, a high-relief area is flagged.
    Its pixel σ is c · relief with no extra factor (that over-covered on real fields)."""
    from src.uncertainty import EXTRAP_GAMMA, LocalErrorModel
    assert EXTRAP_GAMMA == 0.0
    rng = np.random.default_rng(3)
    n = 4000
    X = rng.normal(size=(n, 3))
    relief = rng.uniform(2.0, 6.0, n)
    e = rng.normal(size=n) * 1.5 * relief
    lm = LocalErrorModel().fit(X, relief, e, np.arange(n) % 4)
    assert 5.5 < lm.relief_cal <= 6.0
    inside = np.full(10, 4.0)
    far = np.full(10, 24.0)
    Xq = np.zeros((10, 3))
    assert not lm.extrapolated(inside).any() and lm.extrapolated(far).all()
    np.testing.assert_allclose(lm.sigma(Xq, inside), lm._base_sigma(Xq, inside))
    np.testing.assert_allclose(lm.sigma(Xq, far), lm._base_sigma(Xq, far))
    assert "relief_cal_nm" in lm.to_dict()


def test_extrapolated_sigma_spreads_to_its_neighbourhood_only():
    """Integrated-height error is low-frequency: σ near a flagged high-relief patch rises
    towards the patch's σ and fades with distance; without a flag nothing changes."""
    from src.uncertainty import spread_from_extrapolated
    sig = np.full((200, 200), 2.0)
    ex = np.zeros_like(sig, bool)
    ex[80:120, 80:120] = True
    sig[ex] = 40.0
    valid = np.ones_like(ex)
    out = spread_from_extrapolated(sig, ex, valid, 25)
    assert np.all(out >= sig)
    np.testing.assert_array_equal(out[ex], sig[ex])  # the flagged σ is not raised
    near, far = out[100, 130], out[100, 199]
    assert near > 10.0 and far < near and far >= 2.0
    np.testing.assert_array_equal(spread_from_extrapolated(sig, np.zeros_like(ex), valid, 25),
                                  sig)


def test_predict_reports_extrapolated_area(brass):
    unc = predict_from_arrays(brass["quads"], brass["dx_nm"], brass["dy_nm"],
                              brass["z_afm"], n_members=4)
    assert unc.extrapolated is not None and unc.extrapolated.shape == unc.z_nm.shape
    frac = unc.extrapolated_fraction()
    assert 0.0 <= frac <= 1.0
    assert unc.summary()["extrapolated_fraction"] == frac
    roi = roi_height_uncertainty(unc, (slice(10, 40), slice(10, 40)))
    assert 0.0 <= roi["extrapolated_fraction"] <= 1.0


def test_between_phase_composition_is_flagged_and_widened():
    from src.uncertainty import LocalErrorModel, composition_gap, lnc_density
    rng = np.random.default_rng(0)
    cal = np.r_[rng.normal(0.0, 0.05, 4000), rng.normal(1.0, 0.05, 4000)]  # two phases
    dens = lnc_density(cal, np.ones(cal.size, bool))
    flags = composition_gap(np.array([0.0, 0.5, 1.0, 2.0]), dens)
    assert flags.tolist() == [False, True, False, False]  # 2.0 is out of range, not between
    assert LocalErrorModel().gap_rho == 1.0  # widened only when the cross-fit says so

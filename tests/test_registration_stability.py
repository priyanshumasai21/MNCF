"""Registration stability: band-only fields, bootstrap uncertainty, consensus location.

All on synthetic phantoms with known injected offsets.
"""

import numpy as np
import pytest
from scipy import ndimage

from src.data_loader import ScanRegion
from src.registration import (Raster, Warp, _placement_warp, _upsampled_peak,
                              consensus_locate, register, structure_tensor)
from src.synthetic import Window, nb3sn_phantom, render_se


def _nb3sn_pair(x, y, err, seed=1):
    """SE (truth) and AFM height whose metadata is wrong by ``err`` (true = meta + err)."""
    ph = nb3sn_phantom(0)
    rng = np.random.default_rng(seed)
    w = Window(x, y, 20, 20, 200, 200)
    ws = Window(x + err[0], y + err[1], 20, 20, 160, 160)
    se = render_se(ph.render(w), w, rng)
    h = ph.render(ws)["height_nm"] + 0.3 * rng.standard_normal((160, 160))
    return (Raster(se, ScanRegion(x, y, 20, 20), "SE"),
            Raster(h, ScanRegion(x, y, 20, 20), "AFM_height"))


@pytest.mark.parametrize("err", [(0.6, -0.4), (-0.5, 0.3)])
def test_band_only_field_keeps_metadata_along_band(err):
    """A 20 µm field on the Cu stabiliser / Ta barrier only: the bands run along x, so
    the y offset is recovered and x is left at the metadata, flagged unconstrained."""
    F, M = _nb3sn_pair(-10, -272, err)
    r = register(F, M, model="translation")
    sm = r.summary()
    u = sm["uncertainty"]
    assert u["ill_conditioned"] and u["condition"] < 0.05
    assert abs(abs(u["strong_axis"][1]) - 1) < 0.01          # constrained across the band (y)
    assert u["sigma_along_band_um"] is None
    assert abs(sm["correction_um"][1] - err[1]) < 0.1         # across: recovered
    assert abs(sm["correction_um"][0]) < 0.05                 # along: metadata kept
    assert "band_projected" in sm["method"]


def test_isotropic_field_is_not_projected_and_has_small_sigma():
    err = (-0.5, 0.3)
    F, M = _nb3sn_pair(-10, -240, err)                        # filament lattice
    sm = register(F, M, model="translation").summary()
    u = sm["uncertainty"]
    assert not u["ill_conditioned"] and u["condition"] > 0.5
    assert np.hypot(sm["correction_um"][0] - err[0], sm["correction_um"][1] - err[1]) < 0.1
    assert u["sigma_major_um"] < 0.25 and sm["confidence"] > 0.5


def test_structure_tensor_condition():
    y, x = np.mgrid[:96, :96]
    stripes = np.sin(y / 3.0)
    lam, vec = structure_tensor(stripes, 1.0)
    assert lam[1] / lam[0] < 0.01 and abs(vec[1, 0]) > 0.99   # strong axis = y
    blobs = ndimage.gaussian_filter(np.random.default_rng(0).standard_normal((96, 96)), 3)
    lam, _ = structure_tensor(blobs, 1.0)
    assert lam[1] / lam[0] > 0.3


def test_unstable_match_gets_low_confidence():
    """Unrelated content: whatever peak is found, the bootstrap cannot reproduce it."""
    rng = np.random.default_rng(5)
    a = ndimage.gaussian_filter(rng.standard_normal((160, 160)), 3)
    b = ndimage.gaussian_filter(rng.standard_normal((160, 160)), 3)
    r = register(Raster(a, ScanRegion(0, 0, 20, 20)), Raster(b, ScanRegion(0, 0, 20, 20)),
                 model="translation")
    assert r.confidence < 0.3


def _texture(seed, n=600):
    rng = np.random.default_rng(seed)
    return ndimage.gaussian_filter(rng.standard_normal((n, n)), 4)


def test_consensus_locate_finds_mislabelled_scan_size():
    """A 20 µm scan saved as 60 µm (and 7 µm off) is placed by two independent
    references (contrast-inverted and nonlinearly mapped), with the true width."""
    tex = _texture(0)                                         # 60 µm at 0.1 µm/px
    ref1 = Raster(tex, ScanRegion(0, 0, 60, 60), "SE")
    ref2 = Raster(-np.tanh(2 * tex / tex.std()), ScanRegion(0, 0, 60, 60), "EDS_Cu")
    x0, y0 = 21.3, 13.7                                       # true top-left of the scan
    i0, j0 = int(round(y0 * 10)), int(round(x0 * 10))
    crop = tex[i0:i0 + 200, j0:j0 + 200]
    afm = ndimage.zoom(crop, 0.8, order=1) + 0.02 * np.random.default_rng(1).standard_normal(
        (160, 160))
    moving = Raster(afm, ScanRegion(x0 - 7, y0 + 5, 60, 60), "AFM_height")  # wrong size+place
    loc = consensus_locate([(ref1, Warp()), (ref2, Warp())], moving, [60, 20])
    assert loc is not None and loc["n_agree"] == 2
    assert loc["width_um"] == pytest.approx(20)
    assert np.hypot(loc["x_um"] - x0, loc["y_um"] - y0) < 0.5
    w = _placement_warp(moving, loc)
    # the pull warp maps the true top-left onto the saved top-left
    px, py = w.M[:2, :2] @ np.array([x0, y0]) + w.M[:2, 2]
    assert np.hypot(px - moving.region.x_um, py - moving.region.y_um) < 1.5
    assert loc["sigma_um"][0] < 0.5


def test_consensus_locate_needs_two_distinct_references():
    tex = _texture(2)
    ref = Raster(tex, ScanRegion(0, 0, 60, 60), "SE")
    moving = Raster(tex[100:300, 150:350], ScanRegion(15, 10, 20, 20), "AFM_height")
    assert consensus_locate([(ref, Warp())], moving) is None  # one vote is not a consensus
    # a repeating lattice gives no distinctive peak: no vote, no placement
    y, x = np.mgrid[:600, :600]
    lat = np.sin(x / 4.0) * np.sin(y / 4.0)
    refs = [(Raster(lat, ScanRegion(0, 0, 60, 60), "SE"), Warp()),
            (Raster(-lat, ScanRegion(0, 0, 60, 60), "EDS_Nb"), Warp())]
    assert consensus_locate(refs, Raster(lat[100:300, 100:300],
                                         ScanRegion(10, 10, 20, 20))) is None


def test_upsampled_peak_matches_complex_formula():
    rng = np.random.default_rng(0)
    R = np.fft.fft2(rng.standard_normal((64, 48)))
    R /= np.abs(R)
    cy, cx = _upsampled_peak(R, 3.0, -2.0)
    # reference: the same lattice evaluated with complex arithmetic
    fy, fx = np.fft.fftfreq(64), np.fft.fftfreq(48)
    off = np.arange(-30, 31) / 20
    v = np.real(np.exp(2j * np.pi * np.outer(3.0 + off, fy)) @ R @
                np.exp(2j * np.pi * np.outer(fx, -2.0 + off)))
    jy, jx = np.unravel_index(int(np.argmax(v)), v.shape)
    assert abs(cy - (3.0 + off[jy])) <= 1.5 / 20 and abs(cx - (-2.0 + off[jx])) <= 1.5 / 20


def test_destripe_removes_scan_line_offsets_and_leaves_clean_frames():
    """Charging-like random-walk line offsets are removed by row levelling (median of
    differences); a frame without line artefacts is returned unchanged."""
    from src.registration import STRIPE_RATIO, destripe, stripe_score
    rng = np.random.default_rng(3)
    clean = ndimage.gaussian_filter(rng.standard_normal((160, 200)), 3)
    assert stripe_score(clean) < 2.0
    assert destripe(clean) is not None and np.array_equal(destripe(clean), clean)
    offs = np.cumsum(0.05 * rng.standard_normal(160))          # random walk per line
    striped = clean + offs[:, None]
    assert stripe_score(striped) > STRIPE_RATIO
    fixed = destripe(striped)
    assert stripe_score(fixed) < 2.0
    # the texture survives: high correlation with the clean frame after removing rows' means
    a = fixed - fixed.mean(1, keepdims=True)
    b = clean - clean.mean(1, keepdims=True)
    assert np.corrcoef(a.ravel(), b.ravel())[0, 1] > 0.95


def test_charged_bsd_reference_no_longer_misplaces_eds():
    """Brass phantom, seed 0, BSD quadrants with charging stripes: the EDS maps used to
    be placed 28 µm off (confidence 0.006); with row levelling they land within 0.3 µm
    of the injected error (0.45, 0.30) µm."""
    import tempfile
    from pathlib import Path
    import src.synthetic as syn
    from src.data_loader import load_all_samples
    from src.registration import align_sample
    orig = syn.render_bsd_quadrants
    with tempfile.TemporaryDirectory() as tmp:
        syn.render_bsd_quadrants = lambda *a, **k: syn.add_detector_artefacts(
            orig(*a, **k), ("charging",))
        try:
            syn.write_synthetic_dataset(Path(tmp), which=("brass",), seed=0,
                                        inject_errors=True)
        finally:
            syn.render_bsd_quadrants = orig
        al = align_sample(load_all_samples(Path(tmp))["brass"])
    r = al.channel_results[("SEM+EDS", "EDS_Cu")]
    cx, cy = r.summary()["correction_um"]
    tx, ty = syn.INJECTED_ERRORS_UM["brass"]["EDS"]
    assert np.hypot(cx - tx, cy - ty) < 0.3 and r.confidence > 0.5


def test_channelling_falls_back_to_the_se_route():
    """Grain channelling contrast in every BSD quadrant misled the EDS-vs-BSD match
    (seed 1: 15.5 µm off at confidence 0.006). The weak BSD placement is retried
    against SE and the more confident route is kept: within 0.3 µm."""
    import tempfile
    from pathlib import Path
    import src.synthetic as syn
    from src.data_loader import load_all_samples
    from src.registration import align_sample
    orig = syn.render_bsd_quadrants
    with tempfile.TemporaryDirectory() as tmp:
        syn.render_bsd_quadrants = lambda *a, **k: syn.add_detector_artefacts(
            orig(*a, **k), ("channelling",))
        try:
            syn.write_synthetic_dataset(Path(tmp), which=("brass",), seed=1,
                                        inject_errors=True)
        finally:
            syn.render_bsd_quadrants = orig
        al = align_sample(load_all_samples(Path(tmp))["brass"])
    r = al.channel_results[("SEM+EDS", "EDS_Cu")]
    routes = r.metrics["eds_routes"]
    assert routes["kept"] == "SE" and routes["bsd"]["confidence"] < 0.3
    cx, cy = r.summary()["correction_um"]
    tx, ty = syn.INJECTED_ERRORS_UM["brass"]["EDS"]
    assert np.hypot(cx - tx, cy - ty) < 0.3

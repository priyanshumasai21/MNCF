"""Registration: sign convention, sub-pixel offset recovery, TPS, nesting, confidence."""

import json
import math

import numpy as np
import pytest

from src.data_loader import ScanRegion
from src.registration import (CommonGrid, Raster, Warp, locate_in_parent, nmi, phase_correlate,
                              register, resample, translation)
from src.synthetic import Window, brass_phantom, render_se


@pytest.fixture(scope="module")
def brass_se():
    rng = np.random.default_rng(1)
    ph = brass_phantom(0)
    sem = Window(-20, -20, 40, 40, 256, 256)
    return ph, Raster(render_se(ph.render(sem), sem, rng), ScanRegion(-20, -20, 40, 40), "SE")


def _afm(ph, err, rng, meta=(-8.0, -6.0)):
    true = Window(meta[0] + err[0], meta[1] + err[1], 20, 20, 200, 200)
    h = ph.render(true)["height_nm"]
    return Raster(h + 0.3 * rng.standard_normal(h.shape), ScanRegion(meta[0], meta[1], 20, 20),
                  "AFM")


def test_phase_correlate_recovers_integer_and_subpixel_shift():
    rng = np.random.default_rng(0)
    a = np.cumsum(np.cumsum(rng.standard_normal((128, 128)), 0), 1)
    from scipy import ndimage
    b = ndimage.shift(a, (3.4, -5.7), order=3, mode="reflect")
    d, psr = phase_correlate(a, b)
    # d = (dy, dx) displacement of the moving image content relative to the reference
    assert d == pytest.approx((3.4, -5.7), abs=0.25)
    assert psr > 8


def test_warp_sign_convention():
    w = Warp(translation(-0.7, 1.1))  # pull warp: true -> metadata coordinates
    assert w.correction_at(0.0, 0.0) == pytest.approx((0.7, -1.1))
    assert w.translation_um == pytest.approx((-0.7, 1.1))


@pytest.mark.parametrize("err", [(0.7, -1.1), (-1.5, 0.4), (0.0, 0.0)])
def test_register_se_afm_recovers_metadata_error(brass_se, err):
    ph, se = brass_se
    afm = _afm(ph, err, np.random.default_rng(2))
    res = register(se, afm)
    got = res.summary()["correction_um"]
    assert math.hypot(got[0] - err[0], got[1] - err[1]) < 0.2, (got, err)
    assert 0.3 < res.confidence <= 1.0
    assert res.residual_um.shape == res.grid.shape
    assert res.metrics["nmi_after"] >= res.metrics["nmi_before"] - 1e-3


def test_registration_rejects_unrelated_image(brass_se):
    _, se = brass_se
    noise = Raster(np.random.default_rng(5).standard_normal((200, 200)),
                   ScanRegion(-8, -6, 20, 20), "noise")
    res = register(se, noise)
    assert res.confidence < 0.35
    assert math.hypot(*res.summary()["correction_um"]) < 2.0  # no wild jump


def test_tps_reduces_residual_for_scan_drift(brass_se):
    ph, se = brass_se
    rng = np.random.default_rng(3)
    meta = ScanRegion(-8, -6, 20, 20)
    g = CommonGrid.from_region(meta, 0.1)
    X, Y = g.mesh()
    # true sample position = metadata + smooth, position-dependent drift (up to ~0.6 µm)
    drift_x = 0.6 * ((Y - meta.y_um) / meta.height_um) ** 2
    from scipy import ndimage
    yy, xx = np.mgrid[0:200, 0:200]
    base = Window(-10, -8, 24, 24, 240, 240)
    hb = ph.render(base)["height_nm"]
    col = (X + drift_x - base.x) / (base.w / base.nx) - 0.5
    row = (Y - base.y) / (base.h / base.ny) - 0.5
    h = ndimage.map_coordinates(hb, [row, col], order=1) + 0.2 * rng.standard_normal(X.shape)
    afm = Raster(h, meta, "AFM")
    aff = register(se, afm, tps=False)
    tps = register(se, afm, tps=True)
    assert "tps" in tps.method
    assert tps.metrics["rms_after_tps_um"] <= tps.metrics["rms_before_tps_um"] + 1e-6
    assert np.nanmedian(tps.residual_um) <= np.nanmedian(aff.residual_um) + 0.02


def test_locate_in_parent(brass_se):
    ph, se = brass_se
    child_true = Window(-2.0, 4.0, 12, 12, 120, 120)
    c = Raster(ph.render(child_true)["height_nm"], ScanRegion(0, 0, 12, 12, absolute=False),
               "AFM")
    x, y, score = locate_in_parent(se, c)
    assert (x, y) == pytest.approx((-2.0, 4.0), abs=0.6)
    assert score > 0.2


def test_nmi_properties():
    rng = np.random.default_rng(0)
    a = rng.random((64, 64))
    assert nmi(a, a) > nmi(a, rng.random((64, 64)))
    assert nmi(a, 1 - a) == pytest.approx(nmi(a, a), rel=1e-6)  # polarity-agnostic


def test_resample_identity_and_outside_is_nan(brass_se):
    _, se = brass_se
    g = CommonGrid.from_region(se.region, se.pixel_um[0])
    out = resample(se, g)
    assert np.nanmax(np.abs(out - se.data)) < 0.2 * np.nanstd(se.data)
    g2 = CommonGrid.from_region(ScanRegion(100, 100, 5, 5), 0.5)
    assert np.isnan(resample(se, g2)).all()


def test_sample_alignment_recovers_injected_errors(results, gt_root):
    gt = json.loads((gt_root / "ground_truth.json").read_text())
    errs = gt["injected_registration_errors_um"]
    al = results["brass"].alignment
    afm = al.field_results["AFM"].summary()["correction_um"]
    assert afm == pytest.approx(errs["brass"]["AFM"], abs=0.15)
    eds = al.channel_results[("SEM+EDS", "EDS_Cu")].summary()["correction_um"]
    assert eds == pytest.approx(errs["brass"]["EDS"], abs=0.3)  # EDS pixel = 0.625 µm
    n20 = results["nb3sn"].alignment.field_results["nested_afm_20um"].summary()["correction_um"]
    assert n20 == pytest.approx(errs["nb3sn"]["nested_afm_20um"], abs=0.15)
    spm = results["ps_ldpe"].alignment.channel_results[("field_30um", "AFM_height")]
    assert spm.summary()["correction_um"] == pytest.approx(errs["ps_ldpe"]["SPM"], abs=0.15)


def test_aligned_stack_layers_share_grid(results):
    for r in results.values():
        for st in r.stacks.values():
            for name, a in st.layers.items():
                assert a.shape == st.grid.shape, name
                assert 0.0 <= st.confidence[name] <= 1.0
            assert st.residual_um.shape == st.grid.shape


def test_phase_correlate_subpixel_is_unbiased():
    """Upsampled-DFT refinement: mean error well under 0.05 px on random sub-pixel shifts."""
    import numpy as np
    from scipy import ndimage

    from src.registration import phase_correlate

    rng = np.random.default_rng(3)
    big = ndimage.gaussian_filter(rng.standard_normal((300, 300)), 2)
    errs = []
    for _ in range(12):
        d = rng.uniform(-3, 3, 2)
        ref = big[80:208, 80:208]
        mov = ndimage.shift(big, d, order=3)[80:208, 80:208]
        est, psr = phase_correlate(ref, mov)
        errs.append(np.abs(est - d))
        assert psr > 10
    assert np.mean(errs) < 0.05


def test_consensus_confidence_a_contrario():
    """Agreement away from the saved position is strong evidence even between weak
    routes; agreement at zero correction (where failed routes fall back) is none."""
    from src.data_loader import ScanRegion
    from src.registration import consensus_confidence
    reg = ScanRegion(0.0, 0.0, 30.0, 30.0)
    far = consensus_confidence([(3.5, -3.9), (3.3, -3.6)], reg, 0.2)
    assert far > 0.99
    assert consensus_confidence([(0.05, 0.0), (0.0, 0.1)], reg, 0.2) == 0.0
    loose = consensus_confidence([(3.0, -3.0), (9.0, 4.0)], reg, 0.2)
    assert loose < 0.5
    # more comparisons, more chances of a false alarm
    assert consensus_confidence([(3.5, -3.9), (3.3, -3.6)], reg, 0.2, n_tests=3) < far
    # a third route that agrees makes chance agreement far less likely
    assert consensus_confidence([(3.0, -3.0), (4.5, -3.0), (3.7, -2.2)], reg, 0.2) > \
        consensus_confidence([(3.0, -3.0), (4.5, -3.0)], reg, 0.2)


def test_located_placement_inherits_reference_trust():
    """A map located inside reference maps cannot be more trustworthy than their own
    placement; group members share their leader's registration."""
    from src.data_loader import Field, ScanRegion
    from src.registration import (CommonGrid, RegistrationResult, SampleAlignment, Warp,
                                  _reference_trust, translation)
    g = CommonGrid.from_region(ScanRegion(0, 0, 10, 10), 1.0)
    w = Warp(translation(22.0, -19.0))
    al = SampleAlignment(sample=None)
    al.channel_results[("f", "EDS_Cu")] = RegistrationResult(
        "EDS_Cu", "BSD", w, "wide_ncc", 0.006, g, np.zeros(g.shape))
    al.channel_warps[("f", "EDS_Cu")] = w
    al.channel_warps[("f", "EDS_Zn")] = Warp(w.M.copy())  # same group, no own result
    f = Field("f", region=ScanRegion(0, 0, 10, 10))
    assert _reference_trust(al, f, ["EDS_Cu", "EDS_Zn"]) == pytest.approx(0.006)
    assert _reference_trust(al, f, ["SE", "EDS_Zn"]) == 1.0  # SE defines the frame

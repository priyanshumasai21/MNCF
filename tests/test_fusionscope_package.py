"""FusionScope package reader and the wide (union-grid) registration search."""
import json
from pathlib import Path

import numpy as np
import pytest
import tifffile
from scipy import ndimage

from src.data_loader import ScanRegion, load_all_samples
from src.fusionscope_package import (discover_package_samples, load_package_sample,
                                     region_from_sidecar)
from src.registration import Raster, register, wide_search
from src.registration import Warp


# ----------------------------------------------------------------------------- sidecars
def test_region_from_three_sidecar_layouts():
    brass = {"frame_info": {"xStart": 0.0, "xEnd": 9.9, "yStart": -5.0, "yEnd": 4.9},
             "shape": [100, 100]}
    r = region_from_sidecar(brass)
    assert (r.x_um, r.y_um, r.width_um, r.height_um) == pytest.approx((-0.05, -5.05, 10, 10))
    poly = {"source_frame_info": {"xStart": 1.0, "xEnd": 2.98, "yStart": 0.0, "yEnd": 1.98},
            "shape_yx": [100, 100]}
    assert region_from_sidecar(poly).width_um == pytest.approx(2.0)
    wire = {"region_origin_x_um": -3.0, "region_origin_y_um": 4.0, "scan_width_um": 60,
            "scan_height_um": 60, "shape_yx_pixels": [500, 500]}
    r = region_from_sidecar(wire)
    assert (r.x_um, r.y_um, r.width_um) == (-3.0, 4.0, 60.0)
    assert region_from_sidecar({"units": "um"}) is None


def _write(d, name, arr, meta):
    d.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(d / f"{name}.tif", np.asarray(arr, np.float32))
    (d / f"{name}.json").write_text(json.dumps(meta))


def _frame(x0, x1, y0, y1, n, units="um"):
    return {"units": units, "shape": [n, n],
            "frame_info": {"xStart": x0, "xEnd": x1, "yStart": y0, "yEnd": y1}}


def test_wire_package_layout_and_nesting(tmp_path):
    d = tmp_path / "Wire_Dataset" / "data" / "Superconducting_Wire" / "AFM_SEM_EDS"
    rng = np.random.default_rng(0)

    def wire(name, w, x0, y0, n, units="a.u."):
        _write(d, name, rng.random((n, n)), {"region_origin_x_um": x0, "region_origin_y_um": y0,
                                             "scan_width_um": w, "scan_height_um": w,
                                             "shape_yx_pixels": [n, n], "signal_units": units})
    wire("se_60um_4000px", 60, -30, -60, 64)
    wire("afm_topography_retrace_60um_500px", 60, -30, -60, 50, "um")
    wire("afm_topography_retrace_20um_500px", 20, -10, -30, 50, "um")
    wire("afm_phase_retrace_20um_500px", 20, -10, -30, 50, "rad")
    wire("se_700um_1000px", 700, -300, 400, 32)
    for el in ("Cu", "Nb"):
        wire(f"eds_{el}_60um_1000px", 60, -30, -60, 40)
    found = discover_package_samples(tmp_path)
    assert set(found) == {"nb3sn"}
    s = load_package_sample(found["nb3sn"])
    assert set(s.fields) == {"overview_700um", "correlated_60um", "nested_afm_20um"}
    assert s.fields["nested_afm_20um"].parent_id == "correlated_60um"
    se = s.fields["correlated_60um"].channels["SE"]
    assert se.data.shape == (16, 16) and se.pixel_size_um == pytest.approx((3.75, 3.75))
    assert s.fields["correlated_60um"].channels["AFM_height"].units == "µm"
    assert s.fields["correlated_60um"].channels["EDS_Cu"].element == "Cu"
    # load_all_samples routes package folders to this reader
    assert load_all_samples(tmp_path)["nb3sn"].sample_id == "fusionscope_nb3sn"


def test_brass_layout_maps_quadrants_and_reconstructions(tmp_path):
    root = tmp_path / "FusionScope_Hackathon_Brass_Dataset_X" / "data" / "Brass"
    s_dir, e_dir = root / "SEM_BSD_AFM", root / "EDS"
    sem = _frame(10, 19.9, -20, -10.1, 100, "Instrument signal; physical units not encoded")
    for n in ("sem_secondary_electron", "bsd_NE", "bsd_NW", "bsd_SW", "bsd_SE",
              "composition_processed"):
        _write(s_dir, n, np.ones((100, 100)), sem)
    _write(s_dir, "height_shape_from_shading_processed", np.zeros((100, 100)),
           _frame(10, 19.9, -20, -10.1, 100))
    _write(s_dir, "afm_height_retrace_processed", np.zeros((50, 50)),
           _frame(8, 17.8, -19, -9.2, 50))
    _write(e_dir, "eds_Cu_element_map", np.ones((9, 9)), _frame(8, 24, -22, -6, 9, "%"))
    s = load_package_sample(tmp_path / "FusionScope_Hackathon_Brass_Dataset_X")
    f = s.fields["correlated"]
    assert {f"BSD_Q{i}" for i in range(1, 5)} <= set(f.channels)
    assert f.channels["BSD_Q1"].source.name == "bsd_NE.tif"
    assert f.channels["BSD_Q3"].source.name == "bsd_SW.tif"   # opposite of Q1
    assert f.channels["SE"].units == "a.u." and f.channels["BSD_height"].units == "µm"
    assert f.region.width_um == pytest.approx(10.0)
    assert f.channels["AFM_height"].region.x_um == pytest.approx(7.9)


# ----------------------------------------------------------------------------- wide search
def _texture(n, seed):
    rng = np.random.default_rng(seed)
    return ndimage.gaussian_filter(rng.standard_normal((n, n)), 3)


def test_wide_search_recovers_a_large_offset_with_little_overlap():
    big = _texture(400, 1)                                   # true scene, 0.1 µm pixels
    fixed = Raster(big[100:380, 120:400], ScanRegion(12.0, 10.0, 28.0, 28.0), "SE")
    true_x, true_y = 13.4, 4.5                               # AFM really sits here
    mv = big[45:285, 134:374] * -2.0 + 1.0                   # inverted contrast, 24 µm
    nominal = ScanRegion(true_x - 10.5, true_y + 6.3, 24.0, 24.0)
    moving = Raster(mv, nominal, "AFM_height")
    w = wide_search(fixed, moving, Warp(), Warp())
    assert w is not None
    (dx, dy), votes, _ = w
    assert votes >= 2
    assert (dx, dy) == pytest.approx((10.5, -6.3), abs=0.3)
    res = register(fixed, moving)
    assert res.method.startswith("wide_ncc")
    assert res.summary()["correction_um"] == pytest.approx([10.5, -6.3], abs=0.3)


def test_wide_search_refuses_a_periodic_pattern():
    y, x = np.mgrid[:300, :300]
    pat = np.sin(x / 4.0) + np.sin(y / 4.0)                 # repeats every ~2.5 µm
    fixed = Raster(pat, ScanRegion(0, 0, 30, 30), "SE")
    moving = Raster(pat[50:250, 50:250], ScanRegion(5.0, 5.0, 20, 20), "AFM_height")
    # the saved placement is already right; a periodic copy must not be preferred
    assert wide_search(fixed, moving, Warp(), Warp()) is None


# ----------------------------------------------------------------------------- cross-check
def _field_with_height_ref(ref_shift_um):
    from src.data_loader import Channel, Field, Modality
    big = _texture(400, 2)
    reg = ScanRegion(0.0, 0.0, 40.0, 40.0)

    def ch(name, mod, arr, region):
        return Channel(name=name, modality=mod, kind="image", source=Path("x"), region=region,
                       shape=arr.shape, _data=arr)
    sh = int(round(ref_shift_um / 0.1))
    f = Field("f", region=reg)
    f.channels["SE"] = ch("SE", Modality.SE, big, reg)
    f.channels["BSD_height"] = ch("BSD_height", Modality.BSD, np.roll(big, sh, axis=1), reg)
    afm = big[100:300, 120:320] * 3.0
    f.channels["AFM_height"] = ch("AFM_height", Modality.AFM, afm,
                                  ScanRegion(12.0 - 1.0, 10.0 + 0.5, 20.0, 20.0))
    return f


@pytest.mark.parametrize("ref_shift,agrees", [(0.0, True), (3.0, False)])
def test_cross_check_with_independent_height_reference(ref_shift, agrees):
    from src.registration import _cross_check
    f = _field_with_height_ref(ref_shift)
    mv = Raster.from_channel(f.channels["AFM_height"])
    res = register(Raster.from_channel(f.channels["SE"]), mv)
    assert res.summary()["correction_um"] == pytest.approx([1.0, -0.5], abs=0.2)
    before = res.confidence
    _cross_check(res, f, mv, Warp(), "affine")
    cc = res.metrics["cross_check"]
    assert cc["agrees"] is agrees
    if agrees:
        assert res.confidence >= before
    else:
        assert res.confidence <= 0.25 and cc["difference_um"] > 2.0


def test_same_scan_channels_break_a_contested_cross_check():
    from src.data_loader import Channel, Modality
    from src.registration import _cross_check
    f = _field_with_height_ref(3.0)                      # the height reference is off by 3 µm
    afm = f.channels["AFM_height"]
    big = _texture(400, 2)
    stiff = np.tanh(big[100:300, 120:320] * 4.0)         # same scan, non-topographic contrast
    f.channels["FIRE_stiffness"] = Channel(name="FIRE_stiffness", modality=Modality.FIRE,
                                           kind="image", source=Path("x"), region=afm.region,
                                           shape=stiff.shape, _data=stiff)
    mv = Raster.from_channel(afm)
    res = register(Raster.from_channel(f.channels["SE"]), mv)
    _cross_check(res, f, mv, Warp(), "affine")
    cc = res.metrics["cross_check"]
    assert cc["agrees"] is False
    tb = cc["tie_break"]
    assert tb["votes_main"] == 1 and tb["votes_reference"] == 0
    # a contrario consensus of main + same-scan map, discounted by the chance that the
    # dissenting reference is right: here the shifted reference registers confidently
    # itself, so two confident routes disagree and the placement stays contested
    assert cc["consensus_confidence"] > 0.99 and cc["reference_confidence"] > 0.9
    want = cc["consensus_confidence"] * (1 - cc["reference_confidence"])
    assert res.confidence == pytest.approx(max(0.25, want), abs=1e-4)

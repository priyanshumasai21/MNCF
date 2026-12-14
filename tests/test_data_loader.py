"""Tests for src/data_loader.py: units, metadata parsing, classification, full loads."""

import json

import numpy as np
import pytest

from src import data_loader as dl
from src.data_loader import Modality, load_sample


# --------------------------------------------------------------------------- units
@pytest.mark.parametrize("raw,expected", [
    ("um", "µm"), ("μm", "µm"), ("µm", "µm"), ("micron", "µm"), ("nm", "nm"),
    ("m", "m"), ("keV", "keV"), ("cts", "counts"), ("deg", "deg"), ("MPa", "MPa"),
    ("weird", "weird"), (None, None),
])
def test_canonical_unit(raw, expected):
    assert dl.canonical_unit(raw) == expected


@pytest.mark.parametrize("value,default,expected_um", [
    (60, "um", 60.0), ("60 µm", None, 60.0), ("0.7 mm", None, 700.0), ("250nm", None, 0.25),
    ({"value": 20, "unit": "um"}, None, 20.0), ([5e-6, "m"], None, 5.0), ("1.5e3 nm", None, 1.5),
    (60, None, None), ("abc", None, None), (True, "um", None),
])
def test_parse_length_um(value, default, expected_um):
    got = dl.parse_length_um(value, default)
    assert got == pytest.approx(expected_um) if expected_um is not None else got is None


@pytest.mark.parametrize("value,expected", [
    ("60 x 45 µm", (60, 45)), ("700×700 um", (700, 700)), ([20, 10, "um"], (20, 10)),
    ({"x": 1, "y": 2, "unit": "mm"}, (1000, 2000)), ("60 µm", None),
])
def test_parse_length_pair(value, expected):
    got = dl.parse_length_pair_um(value)
    assert got == (pytest.approx(expected) if expected else None)


def test_convert_length_roundtrip():
    a = np.array([1e-9, 2e-9])
    np.testing.assert_allclose(dl.convert_length(a, "m", "nm"), [1, 2])
    with pytest.raises(ValueError):
        dl.convert_length(1.0, "counts", "nm")


# --------------------------------------------------------------------------- metadata
def test_metaview_nested_and_suffix():
    mv = dl.MetaView({"Scan": {"Scan_Size_um": 60, "center": {"x": 1, "y": 2, "unit": "mm"}}})
    val, unit, path = mv.find("scansize")
    assert val == 60 and unit == "µm"
    r = mv.find("x", parent_hint=("center",))
    assert r[0] == 1 and mv.sibling_unit(r[2]) == "mm"


# --------------------------------------------------------------------------- classification
@pytest.mark.parametrize("stem,meta,shape,name,modality", [
    ("Brass_SE", {}, (256, 256), "SE", Modality.SE),
    ("InLens_image", {}, (256, 256), "SE", Modality.SE),
    ("Brass_BSD_Q3", {}, (256, 256), "BSD_Q3", Modality.BSD),
    ("BSE_quadrant_B", {}, (256, 256), "BSD_Q2", Modality.BSD),
    ("bsd_seg_d", {}, (256, 256), "BSD_Q4", Modality.BSD),
    ("BSD_composition", {}, (256, 256), "BSD_composition", Modality.BSD),
    ("BSD_topography_reconstruction", {}, (256, 256), "BSD_height", Modality.BSD),
    ("EDS_Cu_Ka", {}, (64, 64), "EDS_Cu", Modality.EDS),
    ("Nb3Sn_EDS_Sn_La", {}, (64, 64), "EDS_Sn", Modality.EDS),  # 'Nb3Sn' is not Nb/Sn
    ("EDS_Si", {}, (64, 64), "EDS_Si", Modality.EDS),
    ("map_7", {"element": "Ta"}, (64, 64), "EDS_Ta", Modality.EDS),
    ("EDS_SI", {}, (32, 32, 1024), "EDS_SI", Modality.EDS),
    ("spectrum_point_3", {}, (2048,), "EDS_point_spectrum", Modality.EDS),
    ("AFM_Height", {}, (256, 256), "AFM_height", Modality.AFM),
    ("topo_retrace", {}, (256, 256), "AFM_height_retrace", Modality.AFM),
    ("afm_phase", {}, (256, 256), "AFM_phase", Modality.AFM),
    ("contact_mode_friction", {}, (256, 256), "contact_friction", Modality.CONTACT),
    ("LFM_trace", {}, (256, 256), "contact_friction", Modality.CONTACT),
    ("FIRE_Youngs_modulus", {}, (256, 256), "FIRE_modulus", Modality.FIRE),
    ("ps_ldpe_fire_adhesion", {}, (256, 256), "FIRE_adhesion", Modality.FIRE),
    ("img001", {"detector": "SE"}, (256, 256), "SE", Modality.SE),
])
def test_classify(stem, meta, shape, name, modality):
    c = dl._classify(stem, dl.MetaView(meta), "", shape)
    assert (c.name, c.modality) == (name, modality)


def test_element_line_detection():
    c = dl._classify("Brass_EDS_Zn_Ka", dl.MetaView({}), "", (64, 64))
    assert c.element == "Zn" and c.xray_line == "Ka"


# --------------------------------------------------------------------------- full loads
def test_three_samples_discovered(samples):
    assert set(samples) == {"brass", "ps_ldpe", "nb3sn"}
    for s in samples.values():
        for rep in s.check_completeness().values():
            assert not rep.get("missing_expected"), rep


def test_nb3sn_hierarchy_and_coordinates(samples):
    s = samples["nb3sn"]
    ov, c60, n20 = (s.fields[k] for k in ("overview_700um", "correlated_60um", "nested_afm_20um"))
    assert ov.parent_id is None and c60.parent_id == ov.field_id and n20.parent_id == c60.field_id
    # overview stage centre given in mm -> µm
    assert ov.region.bounds == pytest.approx((-350, -350, 350, 350))
    assert c60.region.bounds == pytest.approx((-30, -285, 30, -225))
    # nested AFM given relative to parent -> translated into the stage frame
    assert n20.region.bounds == pytest.approx((-8, -267, 12, -247))
    assert n20.region.source == "parent_relative"
    afm = s.get("AFM_height", field_id="nested_afm_20um")
    assert afm.pixel_size_um == pytest.approx((0.125, 0.125))
    assert afm.units == "nm"
    with pytest.raises(KeyError):
        s.get("AFM_height")  # ambiguous: two fields have AFM_height


def test_nb3sn_rgb_maps_flagged(samples):
    c = samples["nb3sn"].get("EDS_Nb", field_id="overview_700um")
    assert c.data.ndim == 2 and c.units == "a.u."
    assert any("RGB" in n for n in c.notes)


def test_brass_units_spectra_and_preview(samples):
    s = samples["brass"]
    afm = s.get("AFM_height")
    assert afm.units == "m"  # preserved exactly as exported
    assert np.nanstd(afm.data_as("nm")) > 1.0  # nm-scale relief
    assert afm.region.width_um == pytest.approx(20)
    assert s.fields[afm.field_id].parent_id is not None  # nested in the SEM field

    se = s.get("SE")
    assert se.preview_path is not None and se.preview_path.name == "Brass_SE_preview.png"
    assert se.pixel_size_um == pytest.approx((40 / 256, 40 / 256))
    assert se.region.center_um == pytest.approx((1250, -340))

    si = s.get("EDS_SI")
    assert si.data.shape == (32, 32, 1024)
    assert si.energy_axis_keV[1] - si.energy_axis_keV[0] == pytest.approx(0.02)
    pt = s.get("EDS_point_spectrum")
    assert pt.kind == "spectrum" and pt.energy_axis_keV[-1] == pytest.approx(1023 * 0.02)
    # Cu Kα peak sits at the right energy
    e = pt.energy_axis_keV
    win = (e > 7.6) & (e < 8.4)
    assert e[win][np.argmax(pt.data[win])] == pytest.approx(8.048, abs=0.04)
    assert s.get("BSD_height").units == "nm"
    assert {c.name for c in s.channels(Modality.BSD)} >= {f"BSD_Q{i}" for i in range(1, 5)}


def test_element_map_from_si_matches_eds_map(samples):
    s = samples["brass"]
    m, info = dl.element_map_from_si(s.get("EDS_SI"), "Zn")
    assert m.shape == (32, 32) and info["line"] == "Ka"
    # Zn-rich β phase correlates with the measured Zn map (downsampled 64->32)
    zn = s.get("EDS_Zn").data.astype(float).reshape(32, 2, 32, 2).mean((1, 3))
    assert np.corrcoef(m.ravel(), zn.ravel())[0, 1] > 0.3
    ta = dl.element_map_from_si(s.get("EDS_SI"), "Cu", "Ka")[1]
    assert any("Ta" in o for o in ta["overlaps"])  # Cu Kα / Ta Lα overlap is reported


def test_polymer_stack_split_and_si_orientation(samples):
    s = samples["ps_ldpe"]
    q = [s.get(f"BSD_Q{i}") for i in range(1, 5)]
    assert all(c.data.shape == (192, 192) for c in q)
    assert not np.allclose(q[0].data, q[2].data)
    si = s.get("EDS_SI")
    assert si.data.shape == (48, 48, 512)  # stored E,Y,X -> reoriented to Y,X,E
    assert si.energy_axis_keV[1] == pytest.approx(0.01)
    assert s.get("FIRE_modulus").units == "MPa"
    assert s.get("contact_friction").modality == Modality.CONTACT
    r = s.get("SE").region
    assert r.bounds == pytest.approx((-15, -15, 15, 15)) and r.source == "bounds"


def test_coordinate_transforms_roundtrip(samples):
    c = samples["brass"].get("SE")
    x, y = c.pixel_to_um(10, 20)
    r, col = c.um_to_pixel(x, y)
    assert (r, col) == pytest.approx((10, 20))
    xs, ys = c.coords_um()
    assert xs[20] == pytest.approx(x) and ys[10] == pytest.approx(y)


def test_missing_channel_reported(tmp_path):
    from src.synthetic import write_brass

    root = write_brass(tmp_path)
    (root / "EDS" / "Brass_EDS_Zn_Ka.tif").unlink()
    s = load_sample(root)
    rep = s.check_completeness()["correlated"]
    assert rep["missing_expected"] == ["EDS_Zn"]
    assert rep["derivable_from_EDS_SI"] == ["EDS_Zn"]


def test_size_only_nesting_and_unknown(tmp_path):
    d = tmp_path / "mystery"
    (d / "big").mkdir(parents=True)
    (d / "small").mkdir()
    np.save(d / "big" / "SE.npy", np.zeros((10, 10), np.float32))
    (d / "big" / "SE.json").write_text(json.dumps({"scan_size": "100 um"}))
    np.save(d / "small" / "AFM_height.npy", np.zeros((10, 10), np.float32))
    (d / "small" / "AFM_height.json").write_text(json.dumps({"scan_size": "10 um", "unit": "nm"}))
    np.save(d / "small" / "weird.npy", np.zeros((10, 10), np.float32))
    s = load_sample(d)
    assert s.sample_type == "unknown"
    small = s.fields["small"]
    assert small.parent_id == "big" and "size only" in small.nesting_evidence
    assert not small.region.absolute
    assert any("unclassified" in w for w in s.warnings)


def test_inspect_cli(synthetic_root, tmp_path, capsys):
    import inspect_dataset

    out = tmp_path / "summary.json"
    rc = inspect_dataset.main([str(synthetic_root), "--json", str(out)])
    text = capsys.readouterr().out
    assert rc == 0
    assert "nested_afm_20um" in text and "Completeness" in text
    data = json.loads(out.read_text())
    assert {v["sample_type"] for v in data.values()} == {"brass", "ps_ldpe", "nb3sn"}

"""Closed loop on the polymer and wire phantoms, and on a (fake) SPM twin surface."""
import numpy as np
import pytest

from src.closed_loop import FAMILIES, run_loop, setup_family
from src.twin_adapter import DTMicroscopeAFM, RoutedInstrument
from src.closed_loop import PhantomInstrument


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    return tmp_path_factory.mktemp("fam")


@pytest.mark.parametrize("family", ["ps_ldpe", "nb3sn"])
def test_point_eds_lowers_composition_error(data, family):
    su = setup_family(data, family, 0, n_rois=4)
    assert su.rois and all(r["roi_id"].startswith(family) for r in su.rois)
    r = run_loop(su.stack, su.rois, su.instrument(), policy="point_eds_all", budget_min=8,
                 sample_has=su.has, sample_type=family)
    first, last = r.steps[0], r.steps[-1]
    assert len(r.steps) == 5  # 4 point spectra at 2 min each
    assert last.zn_peak_err < first.zn_peak_err  # composition tracer at the feature peaks


def test_eds_calibration(data):
    poly = setup_family(data, "ps_ldpe", 0, n_rois=2).eds_cal
    # O is below the survey's detection limit: it borrows the detector gain of C
    assert set(poly) == {"C", "O"} and poly["O"] == (poly["C"][0], 0.0)
    wire = setup_family(data, "nb3sn", 0, n_rois=2).eds_cal
    assert set(wire) == {"Cu", "Nb", "Sn", "Ta"}  # the a.u. overview maps are left alone
    for g, b in wire.values():
        assert 40 < g < 80 and 0 <= b < 5  # survey maps: Poisson(60 * fraction + 1)
    assert setup_family(data, "brass", 0, n_rois=2).eds_cal is None  # brass unchanged


def test_families_table():
    assert set(FAMILIES) == {"brass", "ps_ldpe", "nb3sn"}
    for f in FAMILIES.values():
        assert f.tracer in f.tracer_of


class BumpyTwin:
    """5 x 5 µm field of 30 nm bumps, in metres; artefacts add a 0.5 nm offset."""

    def __init__(self):
        self.x_min, self.x_max, self.y_min, self.y_max = -2.5e-6, 2.5e-6, -2.5e-6, 2.5e-6
        xs = np.linspace(-2.5, 2.5, 128)
        X, Y = np.meshgrid(xs, xs, indexing="ij")
        rng = np.random.default_rng(3)
        h = np.zeros_like(X)
        for cx, cy, r in zip(rng.uniform(-2.5, 2.5, 25), rng.uniform(-2.5, 2.5, 25),
                             rng.uniform(0.2, 0.6, 25)):
            h += 30 * np.exp(-((X - cx) ** 2 + (Y - cy) ** 2) / r ** 2)
        self.h = (h * 1e-9)[None]
        self.scans = 0

    def get_scan(self, channels=None, modification=None):
        self.scans += 1
        return self.h + (0.5e-9 if modification else 0.0)


def test_loop_scored_against_twin_surface(tmp_path):
    from src.twin_loop import setup_twin, twin_surface_phantom
    twin = BumpyTwin()
    afm = DTMicroscopeAFM(twin)
    su, truth, info = setup_twin(afm, tmp_path, n_rois=4, artefact="pid")
    assert info["twin_field_um"] == pytest.approx(5.0) and info["artefact_rmse_nm"] < 0.01
    # the true surface is the twin's clean scan, placed on the stage field
    xs = np.linspace(-2.5, 2.5, 128)
    ph = twin_surface_phantom(xs, xs, twin.h[0] * 1e9, (10.0, 20.0))
    np.testing.assert_allclose(ph.props(np.array([10.0 + xs[5]]), np.array([20.0 + xs[7]]))
                               ["height_nm"], twin.h[0, 5, 7] * 1e9, rtol=1e-6)
    n0 = twin.scans
    inst = RoutedInstrument(PhantomInstrument(truth, 0), {"afm": afm})
    r = run_loop(su.stack, su.rois, inst, policy="afm_all", budget_min=25, sample_has=su.has,
                 sample_type="brass")
    assert twin.scans - n0 == 1  # one live twin scan for the one AFM action
    assert r.steps[-1].height_rmse_nm < r.steps[0].height_rmse_nm


def test_zoom_bsd_does_not_degrade_polymer_height(data):
    """Zoomed BSD frames carry the survey's detector physics (no composition leak on the
    polymer), so merging them must not make the BSD height worse than the survey's."""
    assert FAMILIES["ps_ldpe"].z_leak_um == 0.0 and FAMILIES["brass"].z_leak_um == 2.5
    su = setup_family(data, "ps_ldpe", 0, n_rois=4)
    assert su.instrument().z_leak_um == 0.0
    r = run_loop(su.stack, su.rois, su.instrument(), policy="zoom_bsd_all", budget_min=4,
                 sample_has=su.has, sample_type="ps_ldpe")
    h0, h1 = r.steps[0].height_rmse_nm, r.steps[-1].height_rmse_nm
    assert len(r.steps) == 5 and h1 <= h0 * 1.02

"""Twin adapter against stand-ins with the DTMicroscope AFM interface.

The real twin (github.com/pycroscopy/DTMicroscope) is not a dependency; these
stand-ins copy its interface: ``get_scan(channels, modification)`` returning a
``[channel, x, y]`` array (local class) or ``(list, shape, dtype)`` (Pyro5 server),
and scan limits ``x_min .. y_max`` in metres.
"""
import numpy as np
import pytest

from src.twin_adapter import DTMicroscopeAFM, FrameMap, RoutedInstrument


class FakeTwin:
    """5 x 4 µm field, height in metres = 2 nm * x_um + 1 nm * y_um (a tilted plane)."""

    def __init__(self, serialise=False):
        self.x_min, self.x_max, self.y_min, self.y_max = 0.0, 5e-6, -2e-6, 2e-6
        xs = np.linspace(self.x_min, self.x_max, 51)
        ys = np.linspace(self.y_min, self.y_max, 41)
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        self.h = (2e-9 * X * 1e6 + 1e-9 * Y * 1e6)[None]
        self.serialise = serialise
        self.calls = []

    def get_scan(self, channels=None, modification=None):
        self.calls.append((channels, modification))
        a = self.h + (0.5e-9 if modification else 0.0)
        return (a.tolist(), a.shape, str(a.dtype)) if self.serialise else a


@pytest.mark.parametrize("serialise", [False, True])
def test_afm_resamples_onto_stage_coordinates(serialise):
    t = DTMicroscopeAFM(FakeTwin(serialise), frame=FrameMap(100.0, 50.0, 0.0, 0.0))
    X = np.array([[101.0, 103.0], [104.5, 100.0]])
    Y = np.array([[50.0, 51.0], [49.0, 52.0]])
    h = t.acquire("afm", X, Y)["AFM_height"]
    np.testing.assert_allclose(h, 2 * (X - 100) + (Y - 50), atol=1e-6)  # nm


def test_outside_field_is_nan_and_other_actions_refused():
    t = DTMicroscopeAFM(FakeTwin(), frame=FrameMap(0.0, 0.0, 0.0, 0.0))
    h = t.acquire("afm", np.array([1.0, 9.0]), np.array([0.0, 0.0]))["AFM_height"]
    assert np.isfinite(h[0]) and np.isnan(h[1])
    with pytest.raises(ValueError):
        t.acquire("point_eds", np.zeros(2), np.zeros(2))


def test_centred_frame_and_artefacts_vs_truth():
    tw = FakeTwin()
    t = DTMicroscopeAFM(tw, modification=[{"effect": "real_tip", "kwargs": {}}])
    X, Y = np.meshgrid(np.linspace(20, 22, 5), np.linspace(-3, -1, 5), indexing="ij")
    meas = t.acquire("afm", X, Y)["AFM_height"]
    true = t.truth(X, Y)["height_nm"]
    # centred: stage (21, -2) is the twin's centre (2.5 µm, 0) -> 5 nm
    assert t.frame.to_twin(21.0, -2.0) == pytest.approx((2.5e-6, 0.0))
    np.testing.assert_allclose(meas - true, 0.5, atol=1e-9)
    assert tw.calls[0][1] is not None and tw.calls[1][1] is None


def test_routed_instrument_and_closed_loop_ingest():
    from src.closed_loop import _ingest
    from src.registration import AlignedStack

    class Phantom:
        name = "phantom"

        def acquire(self, aid, X, Y):
            return {"EDS_Zn": np.ones_like(X)}

        def truth(self, X, Y):
            return {"height_nm": np.zeros_like(X)}

    tw = DTMicroscopeAFM(FakeTwin(), frame=FrameMap(0.0, 0.0, 0.0, 0.0))
    inst = RoutedInstrument(Phantom(), {"afm": tw})
    X = np.array([[1.0, 9.0]])
    Y = np.zeros_like(X)
    assert "EDS_Zn" in inst.acquire("eds_map", X, Y)
    data = inst.acquire("afm", X, Y)
    assert inst.truth(X, Y)["height_nm"].shape == X.shape
    st = AlignedStack.__new__(AlignedStack)
    st.layers = {"AFM_height": np.full((1, 2), 7.0)}
    st.units = {"AFM_height": "nm"}
    _ingest(st, (slice(0, 1), slice(0, 2)), data)
    assert st.layers["AFM_height"][0, 0] == pytest.approx(2.0)
    assert st.layers["AFM_height"][0, 1] == 7.0  # outside the twin's field: kept

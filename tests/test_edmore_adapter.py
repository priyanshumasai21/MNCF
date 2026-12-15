"""EdmoreSEM against a fake SmartSEM EM-API client (the EDMORE app is not needed)."""
import numpy as np
import pytest
import tifffile

from src.twin_adapter import EdmoreSEM, FrameMap, RoutedInstrument


def specimen(x_m, y_m):
    """Smooth, non-symmetric test pattern in stage metres."""
    u, v = x_m * 1e6, y_m * 1e6
    return 100 + 40 * np.sin(u / 1.7) * np.cos(v / 2.3) + 2.0 * u - 1.0 * v


class FakeEmApi:
    """Renders ``specimen`` like the twin: frame centred on the stage, rows to −y."""

    def __init__(self, mirror_x=False, ref_width_m=1e-3):
        self.s = {"x": 1e-3, "y": 2e-3, "z": 5e-3, "t": 0.0, "r": 0.0, "m": 0.0}
        self.mag, self.ref, self.det, self.mirror = 1000.0, ref_width_m, "InLens", mirror_x
        self.grabs = []

    def Get(self, name, value=0):
        if name == "AP_MAG":
            return 0, self.mag
        if name == "AP_WIDTH":
            return 0, self.ref / self.mag
        if name == "DP_STAGE_IS":
            return 0, "Idle"
        if name == "DP_SCAN_ROT":
            return 0, "Off"
        return 1004, 0

    def Set(self, name, value):
        if name == "AP_MAG":
            self.mag = float(value)
        elif name == "DP_DETECTOR_TYPE":
            self.det = value
        return 0, value

    def GetStagePosition(self):
        s = self.s
        return 0, s["x"], s["y"], s["z"], s["t"], s["r"], s["m"]

    def MoveStage(self, x, y, z, t, r, m=0.0):
        self.s.update(x=x, y=y, z=z, t=t, r=r, m=m)
        return 0

    def Grab(self, x, y, w, h, red, filename):
        W, H = 512, 384
        px = (self.ref / self.mag) / W
        cols = (np.arange(W) + 0.5 - W / 2) * px
        rows = (H / 2 - (np.arange(H) + 0.5)) * px
        if self.mirror:
            cols = -cols
        X, Y = np.meshgrid(self.s["x"] + cols, self.s["y"] + rows)
        img = specimen(X, Y) * (1.0 if self.det == "InLens" else 0.5)
        tifffile.imwrite(filename, img.astype(np.float32))
        self.grabs.append((self.det, filename))
        return 0


def _box(cx=3.0, cy=-2.0, half=4.0, n=40):
    return np.meshgrid(np.linspace(cx - half, cx + half, n), np.linspace(cy - half, cy + half, n))


def test_acquire_resamples_se_and_bse_onto_the_box(tmp_path):
    c = FakeEmApi()
    t = EdmoreSEM(c, frame=FrameMap(0.0, 0.0, 1e-3, 2e-3, y_sign=-1.0), workdir=str(tmp_path))
    X, Y = _box()
    out = t.acquire("zoom_bsd", X, Y)
    assert set(out) == {"SE", "BSD_composition"}
    xm, ym = t.frame.to_twin(X, Y)
    truth = specimen(xm, ym)
    ok = np.isfinite(out["SE"])
    assert ok.mean() > 0.95
    assert np.nanmax(np.abs(out["SE"] - truth)) < 1.5        # bilinear, ~0.1 µm pixels
    assert np.allclose(out["BSD_composition"][ok], 0.5 * out["SE"][ok], atol=1e-3)
    # the stage went to the box centre and the field covers the box with margin
    assert c.s["x"] == pytest.approx(1e-3 + 3e-6) and c.s["y"] == pytest.approx(2e-3 + 2e-6)
    assert c.ref / c.mag == pytest.approx(1.1 * 8e-6 * 4 / 3, rel=1e-6)
    assert [d for d, _ in c.grabs] == ["InLens", "ESB"]


def test_y_down_stack_maps_to_stage_y_up():
    f = FrameMap(10.0, 10.0, 0.0, 0.0, y_sign=-1.0)
    x, y = f.to_twin(np.array([10.0, 11.0]), np.array([10.0, 12.0]))
    assert x[1] == pytest.approx(1e-6) and y[1] == pytest.approx(-2e-6)


@pytest.mark.parametrize("mirror", [False, True])
def test_calibrate_axes_finds_the_column_direction(tmp_path, mirror):
    c = FakeEmApi(mirror_x=mirror)
    t = EdmoreSEM(c, workdir=str(tmp_path))
    cal = t.calibrate_axes(width_m=20e-6)
    assert cal["col_sign"] == (-1.0 if mirror else 1.0)
    assert cal["row_sign"] == 1.0
    assert abs(abs(cal["x"]["col_px"]) - cal["x"]["expected_px"]) < 1.0
    # after calibration the samples match the specimen even for a mirrored scan
    t.frame = FrameMap(0.0, 0.0, 1e-3, 2e-3, y_sign=-1.0)
    X, Y = _box()
    se = t.acquire("zoom_bsd", X, Y)["SE"]
    xm, ym = t.frame.to_twin(X, Y)
    assert np.nanmax(np.abs(se - specimen(xm, ym))) < 1.5


def test_routes_zoom_to_sem_and_refuses_eds(tmp_path):
    t = EdmoreSEM(FakeEmApi(), workdir=str(tmp_path))
    with pytest.raises(ValueError):
        t.acquire("eds_map", *_box())

    class Default:
        name = "phantom"

        def acquire(self, a, X, Y):
            return {"default": np.zeros_like(X)}
    r = RoutedInstrument(Default(), {"zoom_bsd": t})
    assert "SE" in r.acquire("zoom_bsd", *_box()) and "default" in r.acquire("afm", *_box())

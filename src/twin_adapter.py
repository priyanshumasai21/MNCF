"""Digital-twin instruments for the closed loop.

:class:`DTMicroscopeAFM` connects the hackathon's SPM digital twin (University of
Tennessee, Knoxville: https://github.com/pycroscopy/DTMicroscope) to
:mod:`src.closed_loop` as the AFM. The twin replays a pre-acquired AFM dataset and
can add real-instrument artefacts (tip convolution, tip doubling, PID lag).

It works with either

* the twin's Pyro5 server (``run_server_afm``, port 9092), via
  :meth:`DTMicroscopeAFM.from_pyro`, or
* the twin's Python class ``AFM_Microscope``, via :meth:`DTMicroscopeAFM.from_local`.

Both expose ``get_scan(channels=..., modification=...)`` and the scan limits
``x_min, x_max, y_min, y_max`` in metres; the server returns arrays serialised as
``(list, shape, dtype)``. Scans are indexed ``[channel, x, y]``.

Our stack uses stage micrometres, the twin uses its own metres. :class:`FrameMap`
places the twin's scan field on our field (by default centred on it, 1 µm = 1e-6 m).
The adapter scans once per ``acquire`` and resamples the height channel onto the
requested ``X_um, Y_um`` (bilinear; outside the twin's field = NaN, which
:func:`src.closed_loop._ingest` leaves unwritten).

:class:`RoutedInstrument` sends each action to a different instrument, for example
AFM to the twin and everything else to :class:`src.closed_loop.PhantomInstrument`.

Check a running twin with::

    python -m src.twin_adapter --pyro PYRO:microscope.server@localhost:9092 \\
        --data-path dset_spm1.h5 --data-source Compound_Dataset_1

:class:`EdmoreSEM` connects the Berlin site's SEM twin (EDMORE app, simulated ZEISS
GeminiSEM 500: https://github.com/ben-mengz/EDMORE) through its SmartSEM-style EM
API (port 8300, client ``sem_twin.client.EmApiCtrl``). For ``zoom_bsd`` it moves the
stage to the box, sets the magnification so the field covers it, grabs an SE frame
(InLens) and a material-contrast frame (ESB), and resamples both onto the box. The
twin has no 4-quadrant BSD and no EDS, so it returns ``SE`` and ``BSD_composition``
(not ``BSD_Q1..4``); route ``afm`` / ``eds_*`` elsewhere. Check a running app with::

    python -m src.twin_adapter --edmore 127.0.0.1:8300
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, field

import numpy as np

__all__ = ["FrameMap", "DTMicroscopeAFM", "EdmoreSEM", "RoutedInstrument"]

_TO_NM = {"m": 1e9, "um": 1e3, "µm": 1e3, "nm": 1.0, "pm": 1e-3}


def _as_array(r) -> np.ndarray:
    """Twin results: ndarray (local class) or (list, shape, dtype) (Pyro5 server)."""
    if isinstance(r, (tuple, list)) and len(r) == 3 and isinstance(r[1], (tuple, list)) \
            and isinstance(r[2], str):
        return np.array(r[0], dtype=r[2]).reshape(r[1])
    return np.asarray(r)


@dataclass
class FrameMap:
    """Stage µm -> twin metres: ``x_m = (X_um - x0_um) * m_per_um + x0_m`` (same for y)."""
    x0_um: float
    y0_um: float
    x0_m: float
    y0_m: float
    m_per_um: float = 1e-6
    #: -1 when the twin's y axis points the other way (SEM stage y up, our y down)
    y_sign: float = 1.0

    def to_twin(self, X_um, Y_um):
        return ((np.asarray(X_um) - self.x0_um) * self.m_per_um + self.x0_m,
                (np.asarray(Y_um) - self.y0_um) * self.m_per_um * self.y_sign + self.y0_m)


@dataclass
class DTMicroscopeAFM:
    """AFM from the DTMicroscope twin; implements ``acquire`` for ``afm``."""
    client: object
    frame: FrameMap | None = None
    channel: str = "HeightRetrace"
    height_unit: str = "m"
    #: twin artefacts, e.g. ``[{"effect": "real_tip", "kwargs": {...}}]`` (None = ideal)
    modification: list | None = None
    name: str = "DTMicroscope AFM twin"
    scans: int = field(default=0, init=False)

    # --- construction --------------------------------------------------------
    @classmethod
    def from_pyro(cls, uri: str = "PYRO:microscope.server@localhost:9092", *,
                  data_path: str | None = None, data_source: str | None = None, **kw):
        """Connect to the twin's Pyro5 server (start it with ``run_server_afm``)."""
        import Pyro5.api  # optional dependency: pip install pyro5
        proxy = Pyro5.api.Proxy(uri)
        if data_path is not None:
            proxy.initialize_microscope("AFM", data_path=data_path)
            proxy.setup_microscope(data_source=data_source)
        return cls(proxy, **kw)

    @classmethod
    def from_local(cls, data_path: str, *, data_source: str | None = None, **kw):
        """Use the twin's ``AFM_Microscope`` class in this process."""
        from DTMicroscope.base.afm import AFM_Microscope  # pip install the twin
        m = AFM_Microscope(data_path=data_path)
        m.setup_microscope(data_source=data_source)
        return cls(m, **kw)

    # --- geometry ------------------------------------------------------------
    def limits_m(self) -> tuple[float, float, float, float]:
        c = self.client
        return (float(c.x_min), float(c.x_max), float(c.y_min), float(c.y_max))

    def centred_on(self, X_um, Y_um) -> "DTMicroscopeAFM":
        """Place the twin's field centre on the centre of ``X_um, Y_um``; returns self."""
        x0, x1, y0, y1 = self.limits_m()
        self.frame = FrameMap(float(np.mean([np.min(X_um), np.max(X_um)])),
                              float(np.mean([np.min(Y_um), np.max(Y_um)])),
                              0.5 * (x0 + x1), 0.5 * (y0 + y1))
        return self

    # --- measurement -----------------------------------------------------------
    def scan_height_nm(self, modification=None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(x_m, y_m, height_nm[x, y]) of the twin's whole field."""
        a = _as_array(self.client.get_scan(channels=[self.channel], modification=modification))
        self.scans += 1
        h = a[0] if a.ndim == 3 else a
        x0, x1, y0, y1 = self.limits_m()
        xs = np.linspace(x0, x1, h.shape[0])
        ys = np.linspace(y0, y1, h.shape[1])
        return xs, ys, h.astype(float) * _TO_NM.get(self.height_unit, 1.0)

    def _sample(self, xs, ys, h, X_um, Y_um) -> np.ndarray:
        from scipy.interpolate import RegularGridInterpolator
        if self.frame is None:
            self.centred_on(X_um, Y_um)
        xm, ym = self.frame.to_twin(X_um, Y_um)
        f = RegularGridInterpolator((xs, ys), h, bounds_error=False, fill_value=np.nan)
        pts = np.stack([np.ravel(xm), np.ravel(ym)], axis=-1)
        return f(pts).reshape(np.shape(X_um))

    def acquire(self, action_id: str, X_um, Y_um) -> dict[str, np.ndarray]:
        if action_id != "afm":
            raise ValueError(f"{self.name} only performs 'afm', not {action_id!r}")
        xs, ys, h = self.scan_height_nm(self.modification)
        return {"AFM_height": self._sample(xs, ys, h, X_um, Y_um)}

    def truth(self, X_um, Y_um) -> dict[str, np.ndarray]:
        """Artefact-free height (the twin's stored data) at the same points."""
        xs, ys, h = self.scan_height_nm(None)
        return {"height_nm": self._sample(xs, ys, h, X_um, Y_um)}


@dataclass
class RoutedInstrument:
    """Send each action to its own instrument; everything else to ``default``."""
    default: object
    routes: dict[str, object] = field(default_factory=dict)

    @property
    def name(self) -> str:
        parts = [f"{a}->{getattr(i, 'name', type(i).__name__)}" for a, i in self.routes.items()]
        return f"routed({', '.join(parts)}; default {getattr(self.default, 'name', '')})"

    def acquire(self, action_id: str, X_um, Y_um):
        return self.routes.get(action_id, self.default).acquire(action_id, X_um, Y_um)

    def __getattr__(self, item):  # truth(), phantom, ... come from the default instrument
        if item in ("default", "routes"):
            raise AttributeError(item)
        return getattr(self.default, item)


@dataclass
class EdmoreSEM:
    """SEM from the EDMORE GeminiSEM twin; implements ``acquire`` for ``zoom_bsd``.

    Image geometry (from the twin's renderer, ``sem_twin/instrument.py``): the frame
    is centred on the stage position, image rows run towards stage −y, and scan
    rotation plus stage rotation turn the frame by φ = −(scanrot + r). The column
    direction is assumed to be +x; :meth:`calibrate_axes` measures both signs with
    two stage moves and stores them.
    """
    client: object
    frame: FrameMap | None = None
    se_detector: str = "InLens"
    bse_detector: str = "ESB"
    margin: float = 1.1          # field width / box width
    settle_s: float = 60.0       # stage move timeout
    workdir: str | None = None
    name: str = "EDMORE SEM twin (GeminiSEM 500)"
    col_sign: float = 1.0        # +1: columns run towards stage +x
    row_sign: float = 1.0        # +1: rows run towards stage −y
    frames: int = field(default=0, init=False)

    @classmethod
    def from_host(cls, host: str = "127.0.0.1", port: int = 8300, **kw) -> "EdmoreSEM":
        from sem_twin.client import EmApiCtrl  # the app's Python, or vendor/sem-twin
        c = EmApiCtrl(host, port)
        c.InitialiseRemoting()
        return cls(c, **kw)

    # --- low-level -------------------------------------------------------------
    def _get(self, name: str) -> float:
        code, v = self.client.Get(name, 0)[:2]
        if code != 0:
            raise RuntimeError(f"Get({name}) returned code {code}")
        return float(v)

    def _set(self, name: str, value) -> None:
        r = self.client.Set(name, value)
        code = r[0] if isinstance(r, (tuple, list)) else r
        if code != 0:
            raise RuntimeError(f"Set({name}, {value}) returned code {code}")

    def stage_m(self) -> tuple[float, ...]:
        r = self.client.GetStagePosition()
        if r[0] != 0:
            raise RuntimeError(f"GetStagePosition returned code {r[0]}")
        return tuple(float(v) for v in r[1:7])

    def _rotation_rad(self) -> float:
        rot = 0.0
        try:
            st = self.client.Get("DP_SCAN_ROT", 0)[1]
            if str(st).lower() in ("1", "on", "1.0"):
                rot = self._get("AP_SCANROTATION")
        except Exception:
            rot = 0.0
        return -np.radians(rot + self.stage_m()[4])

    def move_to(self, x_m: float, y_m: float) -> None:
        import time
        x, y, z, t, r, m = self.stage_m()
        code = self.client.MoveStage(x_m, y_m, z, t, r, m)
        code = code[0] if isinstance(code, (tuple, list)) else code
        if code != 0:
            raise RuntimeError(f"MoveStage refused (code {code})")
        t0 = time.monotonic()
        while time.monotonic() - t0 < self.settle_s:
            st = self.client.Get("DP_STAGE_IS", 0)[1]
            if str(st).lower() in ("idle", "0", "0.0"):
                return
            time.sleep(0.05)
        raise TimeoutError("stage did not settle")

    def set_field_width(self, width_m: float) -> None:
        w, mag = self._get("AP_WIDTH"), self._get("AP_MAG")
        self._set("AP_MAG", mag * w / width_m)

    def grab(self, detector: str) -> tuple[np.ndarray, float, float, float, float]:
        """(image, pixel size m, centre x m, centre y m, φ rad) of one full frame."""
        import os
        import tempfile
        from .data_loader import _read_tiff
        self._set("DP_DETECTOR_TYPE", detector)
        d = self.workdir or tempfile.mkdtemp(prefix="edmore_")
        path = os.path.join(d, f"grab_{self.frames:04d}_{detector}.tif")
        r = self.client.Grab(0, 0, 1024, 768, 0, path)
        code = r[0] if isinstance(r, (tuple, list)) else r
        if code != 0:
            raise RuntimeError(f"Grab returned code {code}")
        img = np.asarray(_read_tiff(__import__("pathlib").Path(path)), dtype=float)
        if img.ndim == 3:
            img = img[..., :3].mean(-1)
        self.frames += 1
        px = self._get("AP_WIDTH") / img.shape[1]
        x, y = self.stage_m()[:2]
        return img, px, x, y, self._rotation_rad()

    # --- geometry ----------------------------------------------------------------
    def centred_on(self, X_um, Y_um) -> "EdmoreSEM":
        """Put the centre of ``X_um, Y_um`` at the present stage position; returns self."""
        x, y = self.stage_m()[:2]
        self.frame = FrameMap(float(np.mean([np.min(X_um), np.max(X_um)])),
                              float(np.mean([np.min(Y_um), np.max(Y_um)])), x, y, y_sign=-1.0)
        return self

    def _sample(self, img, px, xc, yc, phi, X_um, Y_um) -> np.ndarray:
        from scipy import ndimage
        xm, ym = self.frame.to_twin(X_um, Y_um)
        dx, dy = np.asarray(xm) - xc, np.asarray(ym) - yc
        u = (dx * np.cos(phi) + dy * np.sin(phi)) / px * self.col_sign
        v = (-dx * np.sin(phi) + dy * np.cos(phi)) / px * self.row_sign
        h, w = img.shape
        col = u + w / 2 - 0.5
        row = h / 2 - v - 0.5
        return ndimage.map_coordinates(img, [np.ravel(row), np.ravel(col)], order=1,
                                       mode="constant", cval=np.nan).reshape(np.shape(X_um))

    def calibrate_axes(self, width_m: float = 20e-6) -> dict:
        """Measure the image direction of stage +x and +y with two moves; sets the signs."""
        from scipy import ndimage
        from skimage.registration import phase_cross_correlation

        def prep(a):  # high-pass + Hann window: ramps and frame edges must not dominate
            a = a - ndimage.gaussian_filter(a, max(a.shape) / 32)
            return a * np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
        x0, y0 = self.stage_m()[:2]
        self.set_field_width(width_m)
        ref = prep(self.grab(self.se_detector)[0])
        out = {}
        for axis, (mx, my) in {"x": (width_m / 8, 0.0), "y": (0.0, width_m / 8)}.items():
            self.move_to(x0 + mx, y0 + my)
            img, px = self.grab(self.se_detector)[:2]
            (srow, scol), *_ = phase_cross_correlation(ref, prep(img), upsample_factor=4)
            out[axis] = {"row_px": float(srow), "col_px": float(scol),
                         "expected_px": float(width_m / 8 / px)}
            self.move_to(x0, y0)
        # moving the stage by +x moves the specimen in the image by -x: ref ≈ img shifted
        self.col_sign = 1.0 if out["x"]["col_px"] > 0 else -1.0
        self.row_sign = 1.0 if out["y"]["row_px"] < 0 else -1.0
        out["col_sign"], out["row_sign"] = self.col_sign, self.row_sign
        return out

    # --- measurement ---------------------------------------------------------------
    def acquire(self, action_id: str, X_um, Y_um) -> dict[str, np.ndarray]:
        if action_id not in ("zoom_bsd", "se"):
            raise ValueError(f"{self.name} performs 'zoom_bsd', not {action_id!r}")
        if self.frame is None:
            self.centred_on(X_um, Y_um)
        xm, ym = self.frame.to_twin(X_um, Y_um)
        self.move_to(float(np.mean([np.min(xm), np.max(xm)])),
                     float(np.mean([np.min(ym), np.max(ym)])))
        span = max(np.ptp(xm), np.ptp(ym) * 4 / 3, 1e-7)  # 4:3 frame
        self.set_field_width(self.margin * span)
        out = {}
        for layer, det in (("SE", self.se_detector), ("BSD_composition", self.bse_detector)):
            img, px, xc, yc, phi = self.grab(det)
            out[layer] = self._sample(img, px, xc, yc, phi, X_um, Y_um)
        return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Check a digital-twin connection")
    ap.add_argument("--edmore", default=None, metavar="HOST:PORT",
                    help="check the EDMORE SEM twin (e.g. 127.0.0.1:8300) instead of the AFM")
    ap.add_argument("--pyro", default="PYRO:microscope.server@localhost:9092")
    ap.add_argument("--data-path", default=None, help="dataset file on the twin's machine")
    ap.add_argument("--data-source", default=None)
    ap.add_argument("--channel", default="HeightRetrace")
    a = ap.parse_args(argv)
    if a.edmore:
        return _check_edmore(a.edmore)
    try:
        t = DTMicroscopeAFM.from_pyro(a.pyro, data_path=a.data_path, data_source=a.data_source,
                                      channel=a.channel)
        x0, x1, y0, y1 = t.limits_m()
        print(f"connected: {a.pyro}")
        print(f"field: x {x0 * 1e6:.3f}..{x1 * 1e6:.3f} µm, y {y0 * 1e6:.3f}..{y1 * 1e6:.3f} µm")
        X, Y = np.meshgrid(np.linspace(-1, 1, 5), np.linspace(-1, 1, 5), indexing="ij")
        h = t.acquire("afm", X, Y)["AFM_height"]
        print(f"{a.channel} on a 2×2 µm patch at the field centre: "
              f"{np.nanmin(h):.2f}..{np.nanmax(h):.2f} nm (range {np.nanmax(h) - np.nanmin(h):.2f})")
    except Exception as e:  # report the real reason
        print(f"twin check failed: {type(e).__name__}: {e}")
        return 1
    print("OK: the closed loop can use this twin as its AFM.")
    return 0


def _check_edmore(addr: str) -> int:
    host, _, port = addr.rpartition(":")
    try:
        t = EdmoreSEM.from_host(host or "127.0.0.1", int(port or 8300))
        x, y = t.stage_m()[:2]
        print(f"connected: {addr}; stage x {x * 1e3:.4f} mm, y {y * 1e3:.4f} mm; "
              f"field {t._get('AP_WIDTH') * 1e6:.1f} µm")
        cal = t.calibrate_axes()
        print(f"axes: stage +x -> {cal['x']['col_px']:+.1f} col px, +y -> "
              f"{cal['y']['row_px']:+.1f} row px (expected {cal['x']['expected_px']:.1f}); "
              f"signs col {cal['col_sign']:+.0f}, row {cal['row_sign']:+.0f}")
        X, Y = np.meshgrid(np.linspace(-5, 5, 64), np.linspace(-5, 5, 64))
        r = t.acquire("zoom_bsd", X, Y)
        for k, v in r.items():
            print(f"{k}: {np.isfinite(v).mean():.0%} covered, mean {np.nanmean(v):.1f}")
    except Exception as e:
        print(f"twin check failed: {type(e).__name__}: {e}")
        return 1
    print("OK: the closed loop can use this twin for SE/BSE zooms.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

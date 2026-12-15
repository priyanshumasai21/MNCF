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

No public API was available for the INL Virtual SEM Simulator, so it has no adapter
yet; any SEM twin with a "scan this box" call fits the same ``acquire`` signature.
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, field

import numpy as np

__all__ = ["FrameMap", "DTMicroscopeAFM", "RoutedInstrument"]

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

    def to_twin(self, X_um, Y_um):
        return ((np.asarray(X_um) - self.x0_um) * self.m_per_um + self.x0_m,
                (np.asarray(Y_um) - self.y0_um) * self.m_per_um + self.y0_m)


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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Check a DTMicroscope AFM twin connection")
    ap.add_argument("--pyro", default="PYRO:microscope.server@localhost:9092")
    ap.add_argument("--data-path", default=None, help="dataset file on the twin's machine")
    ap.add_argument("--data-source", default=None)
    ap.add_argument("--channel", default="HeightRetrace")
    a = ap.parse_args(argv)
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


if __name__ == "__main__":
    sys.exit(main())

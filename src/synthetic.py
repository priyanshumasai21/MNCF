"""Synthetic multi-modal phantoms and dataset writer.

Each phantom is a *continuous* material model evaluated at physical coordinates
(µm), so any field of view (700 µm overview, 60 µm correlated, 20 µm nested AFM)
can be rendered consistently at any pixel size. This gives exact ground truth for:

* the loader (units, scan regions, nesting, odd file formats) - Step 1;
* registration (known offsets between fields) and BSD photometric stereo
  (known height map vs. known Z contrast) - Step 2.

4-quadrant BSD forward model (documented convention used across the project)::

    Q_i = C(x, y) * (1 + k * (s · d_i)) + noise,   s = ∇z (dimensionless slope)
    d_1 = (+1, 0), d_2 = (0, -1), d_3 = (-1, 0), d_4 = (0, +1)

with image rows pointing down (+y). Q1/Q3 and Q2/Q4 are opposing pairs, so
(Q1 - Q3) ∝ ∂z/∂x and (Q4 - Q2) ∝ ∂z/∂y, while ΣQ ∝ C (composition / mean Z).

Run ``python -m src.synthetic --out data/synthetic`` to write all three datasets.
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
from scipy import ndimage

QUADRANT_DIRS = {1: (1.0, 0.0), 2: (0.0, -1.0), 3: (-1.0, 0.0), 4: (0.0, 1.0)}

# relative line intensities (rough, for spectrum shape only)
_LINES = {
    "C": [(0.277, 1.0)], "N": [(0.392, 1.0)], "O": [(0.525, 1.0)],
    "Al": [(1.487, 1.0)], "Si": [(1.740, 1.0)],
    "Cu": [(8.048, 1.0), (8.905, 0.13), (0.930, 0.35)],
    "Zn": [(8.639, 1.0), (9.572, 0.13), (1.012, 0.35)],
    "Nb": [(2.166, 1.0), (2.257, 0.4), (16.615, 0.3)],
    "Sn": [(3.444, 1.0), (3.663, 0.5), (25.271, 0.2)],
    "Ta": [(1.710, 1.0), (8.146, 0.6), (9.343, 0.3)],
}
_MEAN_Z = {"C": 6, "N": 7, "O": 8, "Al": 13, "Si": 14, "Cu": 29, "Zn": 30, "Nb": 41, "Sn": 50,
           "Ta": 73, "H": 1}


@dataclass(frozen=True)
class Window:
    """Field of view in µm (top-left x, y; size) rendered at (ny, nx) pixels."""

    x: float
    y: float
    w: float
    h: float
    nx: int
    ny: int

    def grid(self) -> tuple[np.ndarray, np.ndarray]:
        xs = self.x + (np.arange(self.nx) + 0.5) * self.w / self.nx
        ys = self.y + (np.arange(self.ny) + 0.5) * self.h / self.ny
        return np.meshgrid(xs, ys)

    @property
    def pixel_um(self) -> tuple[float, float]:
        return self.w / self.nx, self.h / self.ny

    @property
    def center(self) -> tuple[float, float]:
        return self.x + self.w / 2, self.y + self.h / 2


@dataclass
class Phantom:
    """Material model: ``props(X, Y)`` -> composition fractions, height (nm), extras."""

    name: str
    elements: tuple[str, ...]
    props: Callable[[np.ndarray, np.ndarray], dict[str, np.ndarray]]

    def render(self, win: Window) -> dict[str, np.ndarray]:
        X, Y = win.grid()
        out = self.props(X, Y)
        comp = np.stack([out.get(f"c_{e}", np.zeros_like(X)) for e in self.elements], -1)
        out["mean_Z"] = comp @ np.array([_MEAN_Z[e] for e in self.elements], float)
        return out


# -----------------------------------------------------------------------------
# Phantom definitions
# -----------------------------------------------------------------------------

def _noise_field(seed: int, extent_um: float, corr_um: float, n: int = 1024) -> Callable:
    """Smooth random field on [-extent/2, extent/2]^2 sampled bilinearly anywhere."""
    rng = np.random.default_rng(seed)
    base = ndimage.gaussian_filter(rng.standard_normal((n, n)), corr_um / extent_um * n)
    base = (base - base.mean()) / base.std()
    def f(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
        r = (Y / extent_um + 0.5) * (n - 1)
        c = (X / extent_um + 0.5) * (n - 1)
        return ndimage.map_coordinates(base, [r, c], order=1, mode="reflect")
    return f


def brass_phantom(seed: int = 0) -> Phantom:
    """Two-phase α/β brass: β (Zn-rich, higher mean Z) islands, polishing relief + scratches."""
    phase = _noise_field(seed, 80.0, 2.5)
    rough = _noise_field(seed + 1, 80.0, 0.3)
    orient = _noise_field(seed + 2, 80.0, 6.0)  # grain orientation -> polishing rate

    def props(X, Y):
        p = phase(X, Y)
        beta = 1.0 / (1.0 + np.exp(-p / 0.08))  # soft phase boundary
        zn = 0.30 * (1 - beta) + 0.46 * beta
        scratch = 4.0 * np.exp(-((0.6 * X + 0.8 * Y) % 9.0 - 4.5) ** 2 / 0.05)
        # β relief depends on grain orientation, so height is not a proxy for composition
        relief = 10.0 * beta * np.tanh(1.5 * orient(X, Y))
        h = relief + 1.5 * rough(X, Y) - scratch  # nm
        return {"c_Cu": 1 - zn, "c_Zn": zn, "height_nm": h, "phase_beta": beta}

    return Phantom("brass", ("Cu", "Zn"), props)


def ps_ldpe_phantom(seed: int = 0) -> Phantom:
    """PS droplets in an LDPE matrix: PS stiff (≈3 GPa) and raised; LDPE soft (≈0.2 GPa)."""
    rng = np.random.default_rng(seed)
    n = 70
    cx, cy = rng.uniform(-20, 20, n), rng.uniform(-20, 20, n)
    rad = rng.uniform(0.6, 2.4, n)

    def props(X, Y):
        ps = np.zeros_like(X)
        for x0, y0, r in zip(cx, cy, rad):
            d = np.hypot(X - x0, Y - y0)
            ps = np.maximum(ps, 1.0 / (1.0 + np.exp((d - r) / 0.08)))
        dome = np.zeros_like(X)
        for x0, y0, r in zip(cx, cy, rad):
            d2 = ((X - x0) ** 2 + (Y - y0) ** 2) / r ** 2
            dome = np.maximum(dome, np.clip(1 - d2, 0, None) ** 0.5 * min(r, 1.5))
        h = 25.0 * dome + 3.0 * ps
        modulus = 200.0 + 2800.0 * ps  # MPa
        return {"c_C": np.full_like(X, 0.97), "c_O": 0.03 * (1 - ps) + 0.005,
                "height_nm": h, "modulus_MPa": modulus, "adhesion_nN": 18 - 10 * ps,
                "friction": 0.6 - 0.35 * ps, "phase_ps": ps}

    return Phantom("ps_ldpe", ("C", "O"), props)


def nb3sn_phantom(seed: int = 0) -> Phantom:
    """Internal-tin/bronze-route Nb3Sn wire cross-section centred at (0, 0) µm.

    r > 300: epoxy mount (+ Al2O3/SiO2 polishing residue); 260-300: Cu stabilizer;
    250-260: Ta diffusion barrier; r < 250: Nb3Sn filaments (with unreacted Nb
    cores) in a Cu-Sn bronze matrix.
    """
    rng = np.random.default_rng(seed)
    pitch, rf, rc = 7.0, 2.6, 1.1
    parts = rng.uniform(-340, 340, (40, 2))
    parts = parts[np.hypot(parts[:, 0], parts[:, 1]) > 310]
    part_si = rng.random(len(parts)) < 0.5

    def props(X, Y):
        R = np.hypot(X, Y)
        epoxy, cu_st = R > 300, (R > 260) & (R <= 300)
        ta, core = (R > 250) & (R <= 260), R <= 250
        # hex lattice of filaments
        row = np.round(Y / (pitch * math.sqrt(3) / 2))
        xs = X - (row % 2) * pitch / 2
        col = np.round(xs / pitch)
        dx = xs - col * pitch
        dy = Y - row * pitch * math.sqrt(3) / 2
        d = np.hypot(dx, dy)
        fil = core & (d < rf) & (R < 245)
        nb_core = fil & (d < rc)
        a3 = fil & ~nb_core
        bronze = core & ~fil
        c = {e: np.zeros_like(X) for e in ("C", "N", "O", "Al", "Si", "Cu", "Nb", "Sn", "Ta")}
        c["C"][epoxy], c["O"][epoxy], c["N"][epoxy] = 0.75, 0.20, 0.05
        for (px, py), is_si in zip(parts, part_si):
            m = epoxy & (np.hypot(X - px, Y - py) < 6)
            for e in c:
                c[e][m] = 0
            c["Si" if is_si else "Al"][m], c["O"][m] = 0.4, 0.6
        c["Cu"][cu_st] = 1.0
        c["Ta"][ta] = 1.0
        c["Cu"][bronze], c["Sn"][bronze] = 0.86, 0.14
        c["Nb"][a3], c["Sn"][a3] = 0.75, 0.25
        c["Nb"][nb_core] = 1.0
        h = np.where(epoxy, -90.0, 0.0) + np.where(cu_st | bronze, -18.0, 0.0) \
            + np.where(ta, 35.0, 0.0) + np.where(a3, 25.0, 0.0) + np.where(nb_core, 15.0, 0.0)
        h = ndimage.gaussian_filter(h, 0.8)
        phase = np.where(epoxy, 25.0, 0.0) + np.where(ta, -8.0, 0.0) + np.where(a3, -5.0, 0.0) \
            + np.where(bronze | cu_st, 4.0, 0.0)
        out = {f"c_{e}": v for e, v in c.items()}
        out.update(height_nm=h, afm_phase_deg=phase)
        return out

    return Phantom("nb3sn", ("C", "N", "O", "Al", "Si", "Cu", "Nb", "Sn", "Ta"), props)


# -----------------------------------------------------------------------------
# Modality forward models
# -----------------------------------------------------------------------------

def slopes(height_nm: np.ndarray, win: Window) -> tuple[np.ndarray, np.ndarray]:
    """Dimensionless surface slopes (∂z/∂x, ∂z/∂y) with z in nm, x/y in µm."""
    dx, dy = win.pixel_um
    gy, gx = np.gradient(height_nm * 1e-3, dy, dx)
    return gx, gy


def render_bsd_quadrants(r: dict, win: Window, rng: np.random.Generator, k: float = 6.0,
                         noise: float = 0.01, z_leak_um: float = 0.0) -> dict[int, np.ndarray]:
    """Forward model of the 4 BSD quadrants (see module docstring).

    ``z_leak_um`` adds a Z-dependent asymmetry ``z_leak * ∇ln C · d_i``: a change
    in composition then looks like a slope to the quadrant differences. This is
    the composition bias that :mod:`src.bsd_geometry` has to detect.
    """
    comp = (r["mean_Z"] / 30.0) ** 1.2
    gx, gy = slopes(r["height_nm"], win)
    dx, dy = win.pixel_um
    lcy, lcx = np.gradient(np.log(comp), dy, dx)
    out = {}
    for q, (ux, uy) in QUADRANT_DIRS.items():
        sig = comp * (1 + k * (gx * ux + gy * uy) + z_leak_um * (lcx * ux + lcy * uy))
        out[q] = sig + noise * rng.standard_normal(sig.shape)
    return out


#: detector effects :func:`add_detector_artefacts` can add (all off in the default phantoms)
DETECTOR_ARTEFACTS = ("gain", "vignetting", "channelling", "charging")


def add_detector_artefacts(quads: dict[int, np.ndarray], kinds=DETECTOR_ARTEFACTS,
                           seed: int = 1234) -> dict[int, np.ndarray]:
    """Real-detector effects on rendered BSD quadrants (stress tests, not defaults).

    * ``gain``: quadrant gains differ by up to 8 %.
    * ``vignetting``: each off-axis segment sees its own side of the field 10 % brighter
      (``1 + 0.1·(x·u_x + y·u_y)`` over a field spanning -1..1).
    * ``channelling``: grain-dependent yield, ±5 %, the same in all quadrants.
    * ``charging``: a line-to-line random-walk offset (3 % of the mean) plus a slow
      5 % rise down the frame, added to every quadrant.
    """
    rng = np.random.default_rng(seed)
    ny, nx = next(iter(quads.values())).shape
    y, x = np.mgrid[-1:1:ny * 1j, -1:1:nx * 1j]
    mean = float(np.mean([q.mean() for q in quads.values()]))
    grains = 0.0
    if "channelling" in kinds:
        n = 60
        py, px = rng.uniform(0, ny, n), rng.uniform(0, nx, n)
        val = rng.normal(0, 1, n)
        yy, xx = np.mgrid[0:ny, 0:nx]
        grains = val[np.argmin((yy[..., None] - py) ** 2 + (xx[..., None] - px) ** 2, -1)]
    line = np.cumsum(rng.normal(0, 1, ny))
    line = (line - line.mean()) / max(line.std(), 1e-9)
    gains = (0.08, -0.05, 0.03, -0.06)
    out = {}
    for i, (ux, uy) in QUADRANT_DIRS.items():
        s = np.asarray(quads[i], float)
        if "gain" in kinds:
            s = s * (1 + gains[i - 1])
        if "vignetting" in kinds:
            s = s * (1 + 0.10 * (x * ux + y * uy))
        if "channelling" in kinds:
            s = s * (1 + 0.05 * grains)
        if "charging" in kinds:
            s = s + mean * (0.03 * line[:, None] + 0.05 * (y + 1) / 2)
        out[i] = s
    return out


def render_se(r: dict, win: Window, rng: np.random.Generator) -> np.ndarray:
    gx, gy = slopes(r["height_nm"], win)
    edge = np.hypot(gx, gy)
    se = 0.4 + 0.25 * (r["mean_Z"] / max(r["mean_Z"].max(), 1)) + 4.0 * edge
    return se + 0.02 * rng.standard_normal(se.shape)


def xray_spectra(elements: tuple[str, ...], energy: np.ndarray) -> np.ndarray:
    """(n_elements, nE) unit-concentration characteristic spectra (Gaussian lines)."""
    out = np.zeros((len(elements), len(energy)))
    for i, e in enumerate(elements):
        for e0, w in _LINES[e]:
            fwhm = 1e-3 * math.sqrt(56.0 ** 2 + 2.45 * 3.8 * e0 * 1e3)
            s = fwhm / 2.355
            out[i] += w * np.exp(-0.5 * ((energy - e0) / s) ** 2) / (s * math.sqrt(2 * math.pi))
    return out


def render_si(r: dict, elements: tuple[str, ...], energy: np.ndarray, rng: np.random.Generator,
              counts: float = 400.0, e0_keV: float = 20.0) -> np.ndarray:
    """Poisson EDS spectrum image (ny, nx, nE) with Kramers-like bremsstrahlung."""
    comp = np.stack([r[f"c_{e}"] for e in elements], -1)
    lines = xray_spectra(elements, energy) * (energy[1] - energy[0])
    brems = np.clip((e0_keV - energy) / np.maximum(energy, 0.15), 0, None) \
        * (1 - np.exp(-energy / 0.8))
    brems = brems / brems.sum() * 0.35
    lam = counts * (comp @ lines + r["mean_Z"][..., None] / 30.0 * brems)
    return rng.poisson(np.clip(lam, 0, None)).astype(np.uint16)


def render_eds_map(r: dict, element: str, rng: np.random.Generator, counts: float = 60.0):
    return rng.poisson(counts * r[f"c_{element}"] + 1.0).astype(np.uint16)


# -----------------------------------------------------------------------------
# Writers (deliberately heterogeneous, mimicking real vendor exports)
# -----------------------------------------------------------------------------

def _write_tif(path: Path, arr: np.ndarray) -> None:
    import tifffile
    tifffile.imwrite(str(path), arr, photometric="minisblack")


def _write_json(path: Path, obj: dict) -> None:
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")


def _write_png(path: Path, arr: np.ndarray, color: tuple[int, int, int] | None = None) -> None:
    from PIL import Image
    a = np.asarray(arr, float)
    a = (a - a.min()) / (np.ptp(a) or 1)
    if color is None:
        Image.fromarray((a * 255).astype(np.uint8)).save(path)
    else:
        rgb = (a[..., None] * np.array(color)[None, None, :]).astype(np.uint8)
        Image.fromarray(rgb, "RGB").save(path)


def _write_msa(path: Path, counts: np.ndarray, offset_eV: float, disp_eV: float) -> None:
    lines = ["#FORMAT      : EMSA/MAS Spectral Data File", "#VERSION     : 1.0",
             "#TITLE       : point spectrum", f"#NPOINTS     : {len(counts)}", "#NCOLUMNS    : 1",
             "#XUNITS      : eV", "#YUNITS      : counts", "#DATATYPE    : Y",
             f"#XPERCHAN    : {disp_eV}", f"#OFFSET      : {offset_eV}", "#SPECTRUM    :"]
    lines += [f"{int(c)}," for c in counts]
    lines.append("#ENDOFDATA   :")
    path.write_text("\n".join(lines) + "\n")


def _write_rpl(path: Path, cube: np.ndarray, disp_eV: float, pix_um: float) -> None:
    ny, nx, ne = cube.shape
    hdr = {"key": "value", "width": nx, "height": ny, "depth": ne, "offset": 0,
           "data-length": 2, "data-type": "unsigned", "byte-order": "little-endian",
           "record-by": "vector", "ev-per-chan": disp_eV, "width-scale": pix_um,
           "width-units": "um"}
    path.write_text("\n".join(f"{k}\t{v}" for k, v in hdr.items()) + "\n")
    cube.astype("<u2").tofile(path.with_suffix(".raw"))


def write_brass(out: Path, seed: int = 0, errors: dict | None = None, *,
                phantom: Phantom | None = None, stage_c: tuple[float, float] = (1250.0, -340.0),
                scale: float = 1.0, folder: str = "brass_CuZn") -> Path:
    """Brass export. ``phantom``/``stage_c``/``scale`` render the same layout from another
    surface (``scale`` shrinks every field and offset, pixel counts stay): used by
    :mod:`src.twin_loop` to build a survey on the SPM twin's surface."""
    errors = errors or {}
    rng = np.random.default_rng(seed)
    ph = phantom or brass_phantom(seed)
    root = out / folder
    for d in ("SEM", "AFM", "EDS"):
        (root / d).mkdir(parents=True, exist_ok=True)
    _write_json(root / "sample.json", {"sample": "Cu-Zn brass (alpha/beta)", "operator": "synthetic",
                                       "instrument": "FusionScope-like (synthetic)"})
    S = scale
    sem = Window(stage_c[0] - 20 * S, stage_c[1] - 20 * S, 40 * S, 40 * S, 256, 256)  # µm
    r = ph.render(sem)
    common = {"pixel_size": {"value": 1e3 * sem.w / sem.nx, "unit": "nm"},
              "stage": {"center": {"x": stage_c[0], "y": stage_c[1], "unit": "µm"}},
              "beam": {"voltage_kV": 10.0}}
    _write_tif(root / "SEM" / "Brass_SE.tif", render_se(r, sem, rng).astype(np.float32))
    _write_json(root / "SEM" / "Brass_SE.json", {**common, "detector": "SE (ETD)"})
    _write_png(root / "SEM" / "Brass_SE_preview.png", render_se(r, sem, rng))
    quads = render_bsd_quadrants(r, sem, rng, noise=0.004, z_leak_um=2.5)
    for q, a in quads.items():
        _write_tif(root / "SEM" / f"Brass_BSD_Q{q}.tif", a.astype(np.float32))
    _write_json(root / "SEM" / "bsd_manifest.json", {
        **common, "detector": "4-quadrant BSD",
        "channels": [{"file": f"Brass_BSD_Q{q}.tif", "channel": f"BSD quadrant {q}",
                      "unit": "a.u."} for q in quads]})
    comp = sum(quads.values()) / 4
    np.save(root / "SEM" / "Brass_BSD_composition.npy", comp.astype(np.float32))
    _write_json(root / "SEM" / "Brass_BSD_composition.json",
                {**common, "signal": "BSD composition reconstruction", "unit": "a.u."})
    np.save(root / "SEM" / "Brass_BSD_height.npy", r["height_nm"].astype(np.float32))
    _write_json(root / "SEM" / "Brass_BSD_height.json",
                {**common, "signal": "BSD 3D height reconstruction", "z_unit": "nm"})
    # AFM 20 µm inside the SEM field, exported as Gwyddion-style ASCII in metres
    afm = Window(sem.x + 12.0 * S, sem.y + 8.0 * S, 20 * S, 20 * S, 200, 200)
    ra = ph.render(_shift(afm, errors.get("AFM")))  # metadata says `afm`; truth is shifted
    h_m = (ra["height_nm"] + 0.3 * rng.standard_normal(ra["height_nm"].shape)) * 1e-9
    hdr = (f"# Channel: Height\n# Width: {afm.w:.3f} µm\n# Height: {afm.h:.3f} µm\n"
           "# Value units: m\n")
    with open(root / "AFM" / "Brass_AFM_Height.txt", "w", encoding="utf-8") as fh:
        fh.write(hdr)
        np.savetxt(fh, h_m, fmt="%.6e", delimiter="\t")
    _write_json(root / "AFM" / "Brass_AFM_Height.json",
                {"scan_size": f"{afm.w:g} x {afm.h:g} µm", "x_offset_um": afm.x, "y_offset_um": afm.y,
                 "z_unit": "m", "mode": "AFM topography"})
    # EDS: maps (TIFF, coarser grid), spectrum image (RPL/RAW), point spectrum (EMSA)
    eds = Window(sem.x, sem.y, sem.w, sem.h, 64, 64)
    re_ = ph.render(_shift(eds, errors.get("EDS")))
    eds_meta = {"field_of_view": {"value": int(sem.w) if float(sem.w).is_integer() else sem.w,
                                  "unit": "um"},
                "stage": {"center": {"x": stage_c[0], "y": stage_c[1], "unit": "µm"}},
                "units": "counts"}
    for el, line in (("Cu", "Ka"), ("Zn", "Ka")):
        _write_tif(root / "EDS" / f"Brass_EDS_{el}_{line}.tif", render_eds_map(re_, el, rng))
        _write_json(root / "EDS" / f"Brass_EDS_{el}_{line}.json", eds_meta)
    si = Window(sem.x, sem.y, sem.w, sem.h, 32, 32)
    energy = np.arange(1024) * 0.02
    cube = render_si(ph.render(_shift(si, errors.get("EDS"))), ph.elements, energy, rng)
    _write_rpl(root / "EDS" / "Brass_EDS_SI.rpl", cube, 20.0, si.w / si.nx)
    _write_json(root / "EDS" / "Brass_EDS_SI.json",
                {"stage": {"center": {"x": stage_c[0], "y": stage_c[1], "unit": "µm"}}})
    spot = cube.reshape(-1, cube.shape[-1]).sum(0)
    _write_msa(root / "EDS" / "Brass_point_spectrum_1.msa", spot, 0.0, 20.0)
    return root


def write_ps_ldpe(out: Path, seed: int = 0, errors: dict | None = None) -> Path:
    errors = errors or {}
    rng = np.random.default_rng(seed + 10)
    ph = ps_ldpe_phantom(seed)
    root = out / "PS_LDPE_polymer"
    root.mkdir(parents=True, exist_ok=True)
    win = Window(-15, -15, 30, 30, 192, 192)
    r = ph.render(win)
    files = []
    _write_tif(root / "PS-LDPE_SEM_SE.tif", render_se(r, win, rng).astype(np.float32))
    files.append({"file": "PS-LDPE_SEM_SE.tif", "detector": "SE", "unit": "a.u."})
    quads = render_bsd_quadrants(r, win, rng, noise=0.02)
    _write_tif(root / "PS-LDPE_BSD_4Q_stack.tif",
               np.stack([quads[q] for q in (1, 2, 3, 4)]).astype(np.float32))
    files.append({"file": "PS-LDPE_BSD_4Q_stack.tif", "detector": "BSD", "unit": "a.u."})
    if errors.get("SPM"):  # the SPM scan is offset from the SEM scan it is labelled with
        r = {**r, **{k: v for k, v in ph.render(_shift(win, errors["SPM"])).items()
                     if k in ("height_nm", "friction", "modulus_MPa", "adhesion_nN")}}
    np.save(root / "afm_topography.npy", (r["height_nm"] + 0.5 * rng.standard_normal(
        r["height_nm"].shape)).astype(np.float32))
    files.append({"file": "afm_topography.npy", "channel": "AFM height", "unit": "nm"})
    np.save(root / "contact_mode_friction.npy", (r["friction"] + 0.02 * rng.standard_normal(
        r["friction"].shape)).astype(np.float32))
    files.append({"file": "contact_mode_friction.npy", "unit": "V"})
    np.save(root / "contact_mode_height.npy", r["height_nm"].astype(np.float32))
    files.append({"file": "contact_mode_height.npy", "unit": "nm"})
    np.save(root / "FIRE_modulus.npy", r["modulus_MPa"].astype(np.float32))
    files.append({"file": "FIRE_modulus.npy", "unit": "MPa"})
    np.save(root / "FIRE_adhesion.npy", r["adhesion_nN"].astype(np.float32))
    files.append({"file": "FIRE_adhesion.npy", "unit": "nN"})
    si = Window(win.x, win.y, win.w, win.h, 48, 48)
    energy = np.arange(512) * 0.01  # 0-5.12 keV, 10 eV/ch
    cube = render_si(ph.render(si), ph.elements, energy, rng, counts=150, e0_keV=5.0)
    np.savez_compressed(root / "EDS_spectrum_image.npz", cube=np.moveaxis(cube, -1, 0))
    files.append({"file": "EDS_spectrum_image.npz", "signal": "EDS spectrum image",
                  "dispersion": {"value": 10.0, "unit": "eV"}, "energy_offset_eV": 0.0,
                  "axis_order": "E,Y,X", "unit": "counts"})
    _write_json(root / "metadata.json", {
        "sample": "PS/LDPE phase-separated blend",
        "scan_region": {"x_min": win.x, "y_min": win.y, "width": win.w, "height": win.h,
                        "unit": "µm"},
        "channels": files})
    return root


def write_nb3sn(out: Path, seed: int = 0, errors: dict | None = None) -> Path:
    errors = errors or {}
    rng = np.random.default_rng(seed + 20)
    ph = nb3sn_phantom(seed)
    root = out / "Nb3Sn_wire"
    # 700 µm overview: SE TIFF + coloured RGB element-map PNGs (dir-level JSON, stage in mm)
    ov = Window(-350, -350, 700, 700, 256, 256)
    d = root / "overview_700um"
    d.mkdir(parents=True, exist_ok=True)
    r = ph.render(ov)
    _write_tif(d / "Nb3Sn_overview_SE.tif", render_se(r, ov, rng).astype(np.float32))
    colors = {"C": (255, 80, 80), "N": (80, 80, 255), "O": (0, 200, 255), "Al": (255, 160, 0),
              "Si": (200, 200, 0), "Cu": (255, 100, 0), "Nb": (0, 255, 0), "Sn": (255, 0, 255)}
    for el, col in colors.items():
        _write_png(d / f"Nb3Sn_overview_EDS_{el}.png", render_eds_map(r, el, rng, 30.0), col)
    _write_json(d / "metadata.json", {
        "sample": "Nb3Sn superconducting wire", "field_of_view": "700 x 700 µm",
        "stage": {"center": {"x": 0.0, "y": 0.0, "unit": "mm"}}, "beam_voltage_kV": 20})
    # 60 µm correlated field crossing Cu stabilizer / Ta barrier / filaments
    c60 = Window(-30, -285, 60, 60, 240, 240)
    d = root / "correlated_60um"
    d.mkdir(parents=True, exist_ok=True)
    r = ph.render(c60)
    _write_tif(d / "SE.tif", render_se(r, c60, rng).astype(np.float32))
    np.save(d / "AFM_Height.npy", (r["height_nm"] + 0.4 * rng.standard_normal(
        r["height_nm"].shape)).astype(np.float32))
    _write_json(d / "AFM_Height.json", {"z_unit": "nm"})
    e60 = Window(c60.x, c60.y, c60.w, c60.h, 120, 120)
    re_ = ph.render(e60)
    for el in ("Cu", "Nb", "Sn", "Ta"):
        np.save(d / f"EDS_{el}.npy", render_eds_map(re_, el, rng))
        _write_json(d / f"EDS_{el}.json", {"element": f"{el}", "unit": "counts",
                                           "pixel_size": {"value": 0.5, "unit": "µm"}})
    _write_json(d / "field.json", {"scan": {"size": {"value": 60, "unit": "um"},
                                            "center": {"x": c60.center[0], "y": c60.center[1],
                                                       "unit": "µm"}}})
    # 20 µm nested AFM, position given relative to its parent field
    n20 = Window(c60.x + 22, c60.y + 34, 20, 20, 160, 160)
    d = root / "nested_afm_20um"
    d.mkdir(parents=True, exist_ok=True)
    r = ph.render(_shift(n20, errors.get("nested_afm_20um")))
    np.savetxt(d / "AFM_20um_height.txt", r["height_nm"] + 0.2 * rng.standard_normal(
        r["height_nm"].shape), fmt="%.4f")
    np.savetxt(d / "AFM_20um_phase.txt", r["afm_phase_deg"] + 0.3 * rng.standard_normal(
        r["afm_phase_deg"].shape), fmt="%.4f")
    _write_json(d / "metadata.json", {
        "parent_field": "correlated_60um", "coordinate_frame": "parent",
        "scan_size": {"value": 20, "unit": "µm"},
        "offset": {"x": 22.0, "y": 34.0, "unit": "µm"},
        "channels": {"AFM_20um_height.txt": {"unit": "nm"},
                     "AFM_20um_phase.txt": {"unit": "deg"}}})
    return root


WRITERS = {"brass": write_brass, "ps_ldpe": write_ps_ldpe, "nb3sn": write_nb3sn}

#: Metadata errors injected by ``write_synthetic_dataset(..., inject_errors=True)``:
#: true position = metadata position + error (µm), so a correct registration reports
#: ``correction_um == error`` for the named channel group / field.
INJECTED_ERRORS_UM = {
    "brass": {"AFM": (0.7, -1.1), "EDS": (0.45, 0.3)},
    "ps_ldpe": {"SPM": (0.6, -0.45)},
    "nb3sn": {"nested_afm_20um": (0.5, -0.4)},
}


def _shift(w: Window, e) -> Window:
    if not e:
        return w
    return Window(w.x + e[0], w.y + e[1], w.w, w.h, w.nx, w.ny)


def write_synthetic_dataset(out_dir: str | Path, which=("brass", "ps_ldpe", "nb3sn"),
                            seed: int = 0, inject_errors: bool = False) -> dict[str, Path]:
    """Write the phantoms. With ``inject_errors`` the metadata is wrong by
    :data:`INJECTED_ERRORS_UM` and ``ground_truth.json`` records the truth."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    errs = INJECTED_ERRORS_UM if inject_errors else {}
    paths = {k: WRITERS[k](out, seed, errs.get(k)) for k in which}
    _write_json(out / "ground_truth.json", {
        "generator": "src.synthetic", "seed": seed,
        "injected_registration_errors_um": {k: {g: list(v) for g, v in errs.get(k, {}).items()}
                                            for k in which},
        "convention": "true_position = metadata_position + error; expect correction_um == error"})
    return paths


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default="data/synthetic")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--inject-errors", action="store_true",
                    help="write wrong stage metadata (ground truth in ground_truth.json)")
    ap.add_argument("--only", nargs="*", choices=list(WRITERS), default=list(WRITERS))
    a = ap.parse_args()
    for k, p in write_synthetic_dataset(a.out, a.only, a.seed, a.inject_errors).items():
        print(f"{k:8s} -> {p}")


if __name__ == "__main__":
    main()

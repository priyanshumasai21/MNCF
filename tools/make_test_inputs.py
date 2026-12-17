"""Make test inputs for the browser workbench (site/workbench).

Each scenario is a folder of channel images (SE, BSD quadrants A-D, EDS, AFM)
with a truth.json that says what the workbench should find. All data are
synthetic: nothing here comes from the challenge package.

    python tools/make_test_inputs.py                     # every scenario -> test_inputs/
    python tools/make_test_inputs.py --only brass_shifted noisy
    python tools/make_test_inputs.py --zip site/samples  # also one .zip per scenario
    python tools/make_test_inputs.py --from-image my_height.png --name custom

--from-image turns any picture (a photo, or one made by an image-generation
model from a prompt in docs/TEST_INPUT_PROMPTS.md) into a consistent channel
set: the picture becomes the surface height, its bright areas the heavier
phase, and the BSD quadrants, SE, EDS and a shifted AFM are computed from them.
That keeps the channels physically consistent, which separately generated
images never are.

Conventions match site/workbench/core.js:
  BSD_A/BSD_C are the +x/-x detectors, BSD_B/BSD_D the +y/-y detectors
  (y = image rows, downward); a shift (dx, dy) in truth.json is how far the
  workbench must move that channel to line it up with the reference, in
  pixels of its 256 x 256 grid and in micrometres.
"""
from __future__ import annotations

import argparse
import io
import json
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

GRID = 256  # the workbench's working grid


@dataclass
class Scenario:
    name: str
    about: str
    expect: str
    seed: int = 7
    size: int = 256                    # native pixels of the SE/BSD/EDS images
    field_um: float = 60.0
    zn_fraction: float = 0.38          # share of grains in the heavier phase
    comp_contrast: float = 0.22        # BSD brightness gain of the heavier phase
    relief_nm: float = 30.0            # bump amplitude
    groove_nm: float = 6.0             # grain-boundary groove depth
    slope_gain: float = 0.09           # BSD quadrant response to slope
    noise: float = 0.02                # BSD/SE noise (fraction of signal)
    afm_noise_nm: float = 0.4
    eds_counts: float = 40.0
    eds_element: str = "Cu"            # Cu is darker on the Zn phase, Zn brighter
    afm_shift_um: tuple = (2.18, -1.31)
    eds_shift_um: tuple = (-0.75, 0.56)
    afm_size: int | None = None        # native AFM pixels (None = same as size)
    se_shape: tuple | None = None      # (rows, cols) to test non-square images
    channels: tuple = ("SE", "BSD_A", "BSD_B", "BSD_C", "BSD_D", "EDS", "AFM")
    formats: dict = field(default_factory=dict)  # channel -> png8 | png16 | tif16 | tif32 | npy | csv
    height_from: np.ndarray | None = None


SCENARIOS = [
    Scenario("brass_shifted", "Cu-Zn brass, every channel present, AFM and EDS off by about 2.5 and 0.9 µm.",
             "AFM and EDS offsets recovered within ~0.05 µm; BSD height vs AFM r > 0.9; most pixels 'agree'."),
    Scenario("brass_aligned", "Same brass with no offsets: a control.",
             "Offsets close to (0, 0) µm for every channel.", afm_shift_um=(0, 0), eds_shift_um=(0, 0)),
    Scenario("polymer_low_contrast", "PS/LDPE-like blend: phases almost the same brightness, only ~6 nm of relief.",
             "Registration still works on topography; composition uncertainty high; BSD height weaker (lower r).",
             seed=11, zn_fraction=0.5, comp_contrast=0.03, relief_nm=6, groove_nm=1.5, slope_gain=0.05,
             eds_counts=12, afm_shift_um=(1.4, 0.9), eds_shift_um=(0.4, -0.3)),
    Scenario("noisy", "Brass with five times the detector noise and a noisy AFM.",
             "AFM still found within ~0.05 µm; EDS is the channel that suffers, about 0.15 µm off, "
             "yet its confidence stays near 1 because even noise does not lower the peak-to-sidelobe ratio: "
             "check the EDS wipe view by eye.",
             seed=3, noise=0.10, afm_noise_nm=3.0, eds_counts=8, afm_shift_um=(-1.9, 2.2)),
    Scenario("zn_map_large_shift", "EDS is a Zn map (bright on the heavy phase) and the AFM is 6 µm off.",
             "EDS registers without the 'contrast inverted' note; AFM offset about (+5.2, -3.1) µm.",
             seed=21, eds_element="Zn", afm_shift_um=(5.2, -3.1), eds_shift_um=(1.0, 0.7)),
    Scenario("mixed_formats_sizes", "Mixed formats and sizes: 8-bit PNG, 16-bit TIFF, float32 TIFF, CSV; non-square SE; 300 px AFM.",
             "All files load; the non-square note appears; offsets still recovered.",
             seed=5, size=400, afm_size=300, se_shape=(400, 520),
             formats={"SE": "png8", "BSD_A": "tif16", "BSD_B": "tif16", "BSD_C": "tif16", "BSD_D": "tif16",
                      "EDS": "csv", "AFM": "tif32"}),
    Scenario("no_quadrants", "Only SE, one combined BSD image, EDS and AFM, all as NumPy .npy: no quadrants.",
             "No BSD height; AFM is registered to SE, a weaker match: expect ~0.2 µm error, match r near 0 and a 'check by eye' note "
             "even though the confidence reads high. The planner takes slope from the AFM map, so there is no 'rough topography' warning "
             "(that appears only when there is no AFM either).",
             channels=("SE", "BSD", "EDS", "AFM"), formats={"SE": "npy", "BSD": "npy", "EDS": "npy", "AFM": "npy"}),
]

FORMAT_EXT = {"png8": ".png", "png16": ".png", "tif16": ".tif", "tif32": ".tif", "npy": ".npy", "csv": ".csv"}


def _voronoi(n: int, k: int, rng: np.random.Generator, frac: float):
    pts = rng.uniform(0, n, size=(k, 2))
    heavy = rng.uniform(size=k) < frac
    yy, xx = np.mgrid[0:n, 0:n]
    d = np.sqrt((xx[..., None] - pts[:, 0]) ** 2 + (yy[..., None] - pts[:, 1]) ** 2)
    order = np.argsort(d, axis=-1)
    d1 = np.take_along_axis(d, order[..., :1], -1)[..., 0]
    d2 = np.take_along_axis(d, order[..., 1:2], -1)[..., 0]
    comp = heavy[order[..., 0]].astype(float)
    boundary = np.exp(-((d2 - d1) * GRID / n) ** 2 / 6)
    return comp, boundary


def make_truth_maps(s: Scenario, n: int, rng: np.random.Generator):
    """Composition (0..1), height (nm) and a grain-boundary map on an n x n grid."""
    if s.height_from is not None:
        img = np.asarray(Image.fromarray(s.height_from).resize((n, n), Image.BILINEAR), float)
        img = (img - img.min()) / (np.ptp(img) or 1)
        height = ndimage.gaussian_filter(img, n / 256) * s.relief_nm * 1.5
        comp = ndimage.gaussian_filter((img > np.percentile(img, 100 * (1 - s.zn_fraction))).astype(float), n / 256)
        boundary = np.clip(ndimage.gaussian_gradient_magnitude(comp, n / 256) * n / 64, 0, 1)
        return comp, height, boundary
    comp, boundary = _voronoi(n, 34, rng, s.zn_fraction)
    comp = ndimage.uniform_filter(comp, max(1, n // 128))
    yy, xx = np.mgrid[0:n, 0:n] * (GRID / n)
    height = -s.groove_nm * boundary + 0.1 * s.relief_nm * comp
    for _ in range(22):
        x0, y0 = rng.uniform(0, GRID, 2)
        sig = rng.uniform(10, 38)
        height += s.relief_nm * (rng.uniform() - 0.35) * np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * sig ** 2))
    return comp, height, boundary


def render(s: Scenario) -> tuple[dict, dict]:
    rng = np.random.default_rng(s.seed)
    n = s.size
    comp, height, boundary = make_truth_maps(s, n, rng)
    um_per_px = s.field_um / n
    gy, gx = np.gradient(height)                 # nm per native pixel
    gx, gy = gx * (n / GRID), gy * (n / GRID)    # nm per workbench pixel
    base = 1 + s.comp_contrast * comp
    k = s.slope_gain
    noise = lambda a: a + s.noise * rng.standard_normal(a.shape)
    quads = {"BSD_A": noise(base * (1 + k * gx)), "BSD_B": noise(base * (1 + k * gy)),
             "BSD_C": noise(base * (1 - k * gx)), "BSD_D": noise(base * (1 - k * gy))}
    slope = np.hypot(gx, gy)
    se = 0.4 + 0.9 * slope + 0.5 * boundary + 0.08 * comp
    se = noise(se)
    out = {"SE": se, **quads, "BSD": noise(4 * base)}

    def shifted(a, shift_um):  # out(x) = a(x + d), so the workbench must move it by +d to line up
        d = np.array(shift_um) / um_per_px
        return ndimage.shift(a, (-d[1], -d[0]), order=1, mode="nearest")

    sign = -1 if s.eds_element == "Cu" else 1
    lam = s.eds_counts * (1 + sign * 0.32 * comp - (0.32 * comp.mean() if sign > 0 else 0))
    eds = rng.poisson(np.clip(shifted(lam, s.eds_shift_um), 0.1, None)).astype(float)
    out["EDS"] = eds
    afm = shifted(height, s.afm_shift_um)
    yy, xx = np.mgrid[0:n, 0:n]
    afm = afm + 0.004 * xx * GRID / n - 0.003 * yy * GRID / n + s.afm_noise_nm * rng.standard_normal(afm.shape)
    if s.afm_size and s.afm_size != n:
        afm = np.asarray(Image.fromarray(afm.astype(np.float32)).resize((s.afm_size, s.afm_size), Image.BILINEAR))
    out["AFM"] = afm
    if s.se_shape and tuple(s.se_shape) != (n, n):
        out["SE"] = np.asarray(Image.fromarray(out["SE"].astype(np.float32)).resize(s.se_shape[::-1], Image.BILINEAR))
    out = {k: v for k, v in out.items() if k in s.channels}
    wb_px = s.field_um / GRID
    truth = {
        "scenario": s.name, "about": s.about, "expect": s.expect,
        "field_um": s.field_um, "workbench_pixel_um": wb_px,
        "afm_shift_um": list(s.afm_shift_um) if "AFM" in s.channels else None,
        "afm_shift_workbench_px": [round(v / wb_px, 3) for v in s.afm_shift_um] if "AFM" in s.channels else None,
        "eds_shift_um": list(s.eds_shift_um) if "EDS" in s.channels else None,
        "eds_shift_workbench_px": [round(v / wb_px, 3) for v in s.eds_shift_um] if "EDS" in s.channels else None,
        "eds_element": s.eds_element, "relief_nm": round(float(np.ptp(height)), 2),
        "heavy_phase_fraction": round(float((comp > 0.5).mean()), 3),
        "files": {}, "synthetic": True,
        "_maps": {"truth_height": height, "truth_composition": comp},  # written as .npy by write()
    }
    return out, truth


def encode(a: np.ndarray, fmt: str, rng_: tuple | None = None) -> bytes:
    """rng_: a shared (lo, hi) for integer formats, so the four BSD quadrants keep one scale."""
    a = np.asarray(a, np.float64)
    lo, hi = rng_ if rng_ else np.percentile(a, [0.1, 99.9])
    scaled = np.clip((a - lo) / ((hi - lo) or 1), 0, 1)
    buf = io.BytesIO()
    if fmt == "png8":
        Image.fromarray((scaled * 255).round().astype(np.uint8)).save(buf, "PNG")
    elif fmt == "png16":
        Image.fromarray((scaled * 65535).round().astype(np.uint16)).save(buf, "PNG")
    elif fmt in ("tif16", "tif32"):
        import tifffile
        arr = (scaled * 65535).round().astype(np.uint16) if fmt == "tif16" else a.astype(np.float32)
        tifffile.imwrite(buf, arr)  # uncompressed; the workbench also reads LZW/Deflate/PackBits and tiled TIFFs
    elif fmt == "npy":
        np.save(buf, a.astype(np.float32))
    elif fmt == "csv":
        np.savetxt(buf, a, fmt="%.4g", delimiter=",")
    return buf.getvalue()


def default_format(ch: str) -> str:
    return "tif32" if ch == "AFM" else "tif16"


def write(s: Scenario, out_dir: Path, zip_dir: Path | None):
    chans, truth = render(s)
    folder = out_dir / s.name
    folder.mkdir(parents=True, exist_ok=True)
    files = {}
    quads = [v for k, v in chans.items() if k.startswith("BSD_")]
    quad_rng = (min(np.percentile(q, 0.1) for q in quads), max(np.percentile(q, 99.9) for q in quads)) if quads else None
    for ch, a in chans.items():
        fmt = s.formats.get(ch, default_format(ch))
        name = f"{ch}_{s.eds_element}{FORMAT_EXT[fmt]}" if ch == "EDS" else f"{ch}{FORMAT_EXT[fmt]}"
        data = encode(a, fmt, quad_rng if ch.startswith("BSD_") else None)
        (folder / name).write_bytes(data)
        files[name] = data
        truth["files"][name] = {"role": ch.split("_")[0] if ch == "EDS" else ch, "format": fmt, "shape": list(np.shape(a))}
    # the true surface (nm) and phase (0..1) in the reference frame, so the workbench can score its height and phase maps
    for key, a in truth.pop("_maps").items():
        name = key + ".npy"
        data = encode(a, "npy")
        (folder / name).write_bytes(data)
        files[name] = data
        truth["files"][name] = {"role": "TRUE_HEIGHT" if "height" in key else "TRUE_COMP", "format": "npy", "shape": list(np.shape(a)),
                                "note": "ground truth, unshifted (reference frame); " + ("nm" if "height" in key else "0 = light phase, 1 = heavy phase")}
    (folder / "truth.json").write_text(json.dumps(truth, indent=2))
    readme = f"{s.name}\n\n{s.about}\n\nWhat the workbench should show: {s.expect}\n\nDrop this zip (or all its files, truth.json included) into the workbench: it sets the field width ({s.field_um:g} µm) from truth.json and scores its results against the truth.\nSynthetic data, made by tools/make_test_inputs.py.\n"
    (folder / "README.txt").write_text(readme)
    if zip_dir:
        zip_dir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(zip_dir / f"{s.name}.zip", "w", zipfile.ZIP_DEFLATED) as z:
            for name, data in files.items():
                z.writestr(f"{s.name}/{name}", data)
            z.writestr(f"{s.name}/truth.json", json.dumps(truth, indent=2))
            z.writestr(f"{s.name}/README.txt", readme)
    return folder, truth


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="test_inputs", help="output folder (default test_inputs/)")
    ap.add_argument("--zip", default=None, help="also write one .zip per scenario into this folder")
    ap.add_argument("--only", nargs="*", help="scenario names to make")
    ap.add_argument("--list", action="store_true", help="list scenarios and exit")
    ap.add_argument("--from-image", help="use this picture as the surface height (see module docstring)")
    ap.add_argument("--name", default="from_image", help="scenario name for --from-image")
    ap.add_argument("--field-um", type=float, default=60.0)
    ap.add_argument("--afm-shift-um", type=float, nargs=2, default=(2.18, -1.31))
    ap.add_argument("--eds-shift-um", type=float, nargs=2, default=(-0.75, 0.56))
    ap.add_argument("--relief-nm", type=float, default=30.0)
    ap.add_argument("--heavy-fraction", type=float, default=0.38)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args(argv)
    if a.list:
        for s in SCENARIOS:
            print(f"{s.name:24s} {s.about}")
        return
    if a.from_image:
        img = Image.open(a.from_image).convert("L")
        side = min(img.size)
        img = img.crop(((img.width - side) // 2, (img.height - side) // 2, (img.width + side) // 2, (img.height + side) // 2))
        todo = [Scenario(a.name, f"Channels derived from {Path(a.from_image).name}: the picture is the surface height, its brightest {a.heavy_fraction:.0%} the heavier phase.",
                         "AFM and EDS offsets as in truth.json; BSD height close to the picture.",
                         seed=a.seed, field_um=a.field_um, afm_shift_um=tuple(a.afm_shift_um), eds_shift_um=tuple(a.eds_shift_um),
                         relief_nm=a.relief_nm, zn_fraction=a.heavy_fraction, height_from=np.asarray(img))]
    else:
        todo = [s for s in SCENARIOS if not a.only or s.name in a.only]
        unknown = set(a.only or []) - {s.name for s in SCENARIOS}
        if unknown:
            ap.error("unknown scenario(s): " + ", ".join(sorted(unknown)) + " (see --list)")
    for s in todo:
        folder, truth = write(s, Path(a.out), Path(a.zip) if a.zip else None)
        print(f"{s.name:24s} -> {folder}  ({len(truth['files'])} files)")


if __name__ == "__main__":
    main()

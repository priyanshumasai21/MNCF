#!/usr/bin/env python
"""Place the Nb3Sn 60 µm field inside the 700 µm overview (``src.overview_placement``).

The two come from different sessions (Wire10, Wire11), so the saved stage coordinates
do not relate them. This finds the pose from the images (SE vs SE) and checks it.

    python tools/place_wire_field.py <.../Superconducting_Wire/AFM_SEM_EDS> [--out reports/wire_placement]

Writes ``placement.json`` and ``placement_overlay.png`` (outline of the 60 µm field on
the overview, and the 60 µm SE next to the overview crop rotated into its frame).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.overview_placement import KNOWN, file_sha256, place_field, save_pose  # noqa: E402


def pose_entry(d: Path, s: dict) -> dict:
    """Cache entry for the loader (``src.fusionscope_package``)."""
    return {"sample": "nb3sn", "overview_file": "se_700um_1000px.tif",
            "field_file": "se_60um_4000px.tif",
            "overview_sha256": file_sha256(d / "se_700um_1000px.tif"),
            "field_sha256": file_sha256(d / "se_60um_4000px.tif"),
            "pose": {k: s[k] for k in ("y_px", "x_px", "angle_deg", "mirror", "scale")},
            "overview_pixel_um": 0.7,
            "checks": {k: s[k] for k in ("score", "runner_up", "z", "quarters_agree")},
            "method": "src.overview_placement.place_field (SE filament fingerprint)"}


def _read(d: Path, stem: str):
    import tifffile

    meta = json.loads((d / f"{stem}.json").read_text())
    return tifffile.imread(d / f"{stem}.tif").astype(float), meta


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    ap.add_argument("--out", default=str(ROOT / "reports" / "wire_placement"))
    ap.add_argument("--save", action="store_true",
                    help="record a verified pose in src/known_placements.json for the loader")
    a = ap.parse_args(argv)
    d, out = Path(a.data_dir), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ov, mo = _read(d, "se_700um_1000px")
    fl, mf = _read(d, "se_60um_4000px")
    ov_px = (mo["scan_height_um"] / ov.shape[0], mo["scan_width_um"] / ov.shape[1])
    fl_px = mf["scan_width_um"] / fl.shape[1]
    t0 = time.perf_counter()
    r = place_field(ov, ov_px, fl, fl_px)
    s = r.summary()
    s["runtime_s"] = round(time.perf_counter() - t0, 1)
    s["quarters"] = r.quarters
    s["candidates"] = r.candidates
    # where the saved coordinates would put it (different sessions: for comparison only)
    cx_saved = (mf["region_origin_x_um"] + mf["scan_width_um"] / 2 - mo["region_origin_x_um"])
    s["saved_coordinates_note"] = (
        "saved stage coordinates come from different sessions; the saved x offset of the "
        f"field centre from the overview's left edge is {cx_saved:.1f} µm")
    if r.status == "placed":
        s["x_offset_from_saved_um"] = round(r.x_um - cx_saved, 1)
    (out / "placement.json").write_text(json.dumps(s, indent=1, default=float))
    print(json.dumps({k: s[k] for k in ("status", "x_um", "y_um", "angle_deg", "mirror", "scale",
                                        "score", "runner_up", "z", "quarters_agree", "runtime_s")},
                     default=float))
    if r.status == "placed" and a.save:
        save_pose(pose_entry(d, s))
        print("saved to", KNOWN)
    if r.status == "placed":
        _figure(ov, ov_px, fl, fl_px, r, out / "placement_overlay.png")
    return 0


def _figure(ov, ov_px, fl, fl_px, r, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy import ndimage

    dx = ov_px[1]
    ovs = ndimage.zoom(ov, (ov_px[0] / dx, 1), order=1)
    w = fl.shape[0] * fl_px / (dx / r.scale)
    a = np.deg2rad(r.angle_deg)
    corners = np.array([[-1, -1], [-1, 1], [1, 1], [1, -1], [-1, -1]]) * w / 2
    if r.mirror:
        corners[:, 1] *= -1
    ys = r.y_px + np.cos(a) * corners[:, 0] - np.sin(a) * corners[:, 1]
    xs = r.x_px + np.sin(a) * corners[:, 0] + np.cos(a) * corners[:, 1]
    # overview crop rotated back into the field frame
    half = int(w * 0.75)
    cy, cx = int(round(r.y_px)), int(round(r.x_px))
    crop = ovs[cy - half:cy + half, cx - half:cx + half]
    crop = ndimage.rotate(crop[:, ::-1] if r.mirror else crop, -r.angle_deg if not r.mirror
                          else r.angle_deg, reshape=False, order=1)
    k = int((crop.shape[0] - w) / 2)
    crop = crop[k:k + int(w), k:k + int(w)]
    fig, ax = plt.subplots(1, 3, figsize=(15, 5))
    H, W = ovs.shape
    core = ovs[H // 4:3 * H // 4, W // 4:3 * W // 4]
    ax[0].imshow(ovs, cmap="gray", vmin=np.percentile(core, 1), vmax=np.percentile(core, 99.5))
    ax[0].plot(xs, ys, "r-", lw=1.5)
    ax[0].set_title(f"700 µm overview: 60 µm field placed (z {r.z:.1f})")
    ax[1].imshow(crop, cmap="gray", vmin=np.percentile(crop, 1), vmax=np.percentile(crop, 99.5))
    ax[1].set_title(f"overview crop, rotated {r.angle_deg:.1f}° back")
    from src.overview_placement import _resample

    small = _resample(fl, fl_px, dx / r.scale)
    ax[2].imshow(small, cmap="gray", vmin=np.percentile(small, 1), vmax=np.percentile(small, 99.5))
    ax[2].set_title("60 µm SE field (session Wire10), at overview pixel size")
    for x in ax:
        x.set_axis_off()
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())

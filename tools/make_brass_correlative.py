"""Synthetic correlative-microscopy test set at full size: polished Cu-Zn brass,
60 um field, 512 x 512 px (0.117 um/px), ~35 Voronoi grains, 40 % Zn-rich by count and area.

    python tools/make_brass_correlative.py                          # -> brass_test_out/
    python tools/make_brass_correlative.py --out site/workbench/samples --no-preview

Writes <out>/<name>.zip with SE.tif, BSD_A..D.tif, EDS_Cu.tif (uint16),
AFM_height.tif (float32, nm) and truth.json, plus <out>/<name>_truth.zip with
grain_labels.tif, zn_mask.tif and height_true_nm.tif in the SE/BSD frame.
All TIFFs are uncompressed, strip-based, with no text tags.

Shift convention: an image with shift (dx, dy) shows the surface at (x+dx, y+dy);
move it by (+dx, +dy) to align it with SE/BSD. Check with tools/verify_shifts.py.
"""
import argparse
import json
import os
import zipfile

import numpy as np
import tifffile
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

rng = np.random.default_rng(20261216)

N = 512
FIELD_UM = 60.0
PX_UM = FIELD_UM / N                     # 0.1171875 um/px
PAD = 48                                 # margin so shifted views contain real surface
M = N + 2 * PAD

N_GRAINS = 35
ZN_FRACTION = 0.40
BUMP_NM = 30.0
GROOVE_NM = 6.0
GROOVE_SIGMA_PX = 1.5
ZN_STEP_NM = 3.0

AFM_SHIFT_UM = (2.18, -1.31)
EDS_SHIFT_UM = (-0.75, 0.56)
AFM_TILT = (0.004, -0.003)               # nm/px in x (cols), y (rows)
AFM_NOISE_NM = 0.4

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--out", default="brass_test_out", help="output folder")
ap.add_argument("--name", default="brass_512_correlative", help="base name of the zips")
ap.add_argument("--no-preview", action="store_true", help="skip the preview PNGs")
args = ap.parse_args()
NAME = args.name
OUT = os.path.join(args.out, NAME)
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- grains
# Voronoi seeds over the padded canvas, scaled so ~35 grains fall in the 512 view.
rr, cc = np.mgrid[0:M, 0:M].astype(float)
# domain warp -> irregular, curved boundaries
warp_r = ndi.gaussian_filter(rng.standard_normal((M, M)), 25)
warp_c = ndi.gaussian_filter(rng.standard_normal((M, M)), 25)
warp_r *= 9.0 / warp_r.std()
warp_c *= 9.0 / warp_c.std()
pts = np.c_[(rr + warp_r).ravel(), (cc + warp_c).ravel()]
# pick a seed count so that ~35 grains (including edge-cut ones) appear in the view
n_seeds = int(round(N_GRAINS * (M / N) ** 2))
while True:
    seeds = rng.uniform(0, M, size=(n_seeds, 2))       # (row, col)
    labels = cKDTree(seeds).query(pts)[1].reshape(M, M)
    view = labels[PAD:PAD + N, PAD:PAD + N]
    in_view = np.unique(view)
    if abs(len(in_view) - N_GRAINS) <= 1:
        break
    n_seeds += -1 if len(in_view) > N_GRAINS else 1
n_zn = int(round(ZN_FRACTION * len(in_view)))
# choose which grains are Zn-rich so that BOTH the grain count and the in-view
# area come out at ~40% (a random pick can miss the area badly when grain sizes vary)
areas = np.bincount(view.ravel(), minlength=n_seeds)[in_view] / view.size
best, best_err = None, np.inf
for _ in range(50000):
    idx = rng.choice(len(in_view), size=n_zn, replace=False)
    err = abs(areas[idx].sum() - ZN_FRACTION)
    if err < best_err:
        best, best_err = idx, err
zn_ids = set(in_view[best].tolist())
# grains outside the view get Zn with the same probability
for g in np.setdiff1d(np.arange(n_seeds), in_view):
    if rng.random() < ZN_FRACTION:
        zn_ids.add(int(g))
zn = np.isin(labels, list(zn_ids)).astype(float)      # 1 = Zn-rich (heavier phase)

# ---------------------------------------------------------------- height (nm)
bumps = ndi.gaussian_filter(rng.standard_normal((M, M)), 30)
bumps -= bumps.mean()
bumps -= bumps[PAD:PAD + N, PAD:PAD + N].mean()
bumps *= BUMP_NM / np.abs(bumps[PAD:PAD + N, PAD:PAD + N]).max()   # reaches +-30 nm in view

boundary = np.zeros((M, M), bool)
boundary[:, 1:] |= labels[:, 1:] != labels[:, :-1]
boundary[1:, :] |= labels[1:, :] != labels[:-1, :]
dist = ndi.distance_transform_edt(~boundary)
groove = -GROOVE_NM * np.exp(-dist ** 2 / (2 * GROOVE_SIGMA_PX ** 2))
boundary_soft = np.exp(-dist ** 2 / (2 * GROOVE_SIGMA_PX ** 2))

height = bumps + groove + ZN_STEP_NM * zn               # padded, reference frame


def view_at(field, shift_um=(0.0, 0.0), order=3):
    """Saved image pixel (r, c) shows the surface at (x+dx, y+dy)."""
    dx, dy = shift_um[0] / PX_UM, shift_um[1] / PX_UM
    r, c = np.mgrid[0:N, 0:N].astype(float)
    return ndi.map_coordinates(field, [r + PAD + dy, c + PAD + dx], order=order, mode="nearest")


def to_u16(img, lo=None, hi=None):
    lo = img.min() if lo is None else lo
    hi = img.max() if hi is None else hi
    return np.clip(np.round((img - lo) / (hi - lo) * 65535), 0, 65535).astype(np.uint16)


def save(name, arr):
    # uncompressed, strip-based, no ImageDescription / Software text
    tifffile.imwrite(os.path.join(OUT, name), arr, compression=None, tile=None,
                     metadata=None, software=False, photometric="minisblack")


h0 = height[PAD:PAD + N, PAD:PAD + N]
zn0 = zn[PAD:PAD + N, PAD:PAD + N]
bnd0 = boundary_soft[PAD:PAD + N, PAD:PAD + N]

# ---------------------------------------------------------------- SE
gy_raw, gx_raw = np.gradient(h0)                       # nm/px, rows down = +y
slope = np.hypot(gx_raw, gy_raw)
se = 1.0 + 0.35 * slope + 0.6 * bnd0 + 0.06 * zn0
se += rng.normal(0, 0.02 * se.mean(), se.shape)
save("SE.tif", to_u16(se))

# ---------------------------------------------------------------- BSD quadrants
hs = ndi.gaussian_filter(height, 1.0)[PAD:PAD + N, PAD:PAD + N]
gy, gx = np.gradient(hs)
base = 1.0 + 0.22 * zn0
quads = {
    "A": base * (1 + 0.09 * gx),
    "C": base * (1 - 0.09 * gx),
    "B": base * (1 + 0.09 * gy),
    "D": base * (1 - 0.09 * gy),
}
for k in quads:
    quads[k] = quads[k] + rng.normal(0, 0.02 * quads[k].mean(), (N, N))
lo = min(q.min() for q in quads.values())
hi = max(q.max() for q in quads.values())
for k, q in quads.items():
    save(f"BSD_{k}.tif", to_u16(q, lo, hi))             # one shared min/max

# ---------------------------------------------------------------- EDS Cu
zn_eds = np.clip(view_at(zn, EDS_SHIFT_UM, order=1), 0, 1)
eds = rng.poisson(40.0 * (1 - 0.32 * zn_eds)).astype(np.uint16)
save("EDS_Cu.tif", eds)

# ---------------------------------------------------------------- AFM
r, c = np.mgrid[0:N, 0:N].astype(float)
afm = view_at(height, AFM_SHIFT_UM, order=3)
afm += AFM_TILT[0] * c + AFM_TILT[1] * r
afm += rng.normal(0, AFM_NOISE_NM, afm.shape)
save("AFM_height.tif", afm.astype(np.float32))

# ---------------------------------------------------------------- truth
truth = {
    "field_um": FIELD_UM,
    "pixel_um": PX_UM,
    "image_px": [N, N],
    "afm_shift_um": list(AFM_SHIFT_UM),
    "eds_shift_um": list(EDS_SHIFT_UM),
    "afm_shift_px": [AFM_SHIFT_UM[0] / PX_UM, AFM_SHIFT_UM[1] / PX_UM],
    "eds_shift_px": [EDS_SHIFT_UM[0] / PX_UM, EDS_SHIFT_UM[1] / PX_UM],
    "shift_convention": "shift (dx, dy): saved image shows the surface at (x+dx, y+dy); "
                        "move it by (+dx, +dy) to align with SE/BSD. x = columns, y = rows downward.",
    "relief_nm": {
        "bumps_max_abs": BUMP_NM,
        "groove_depth": GROOVE_NM,
        "groove_sigma_px": GROOVE_SIGMA_PX,
        "zn_step": ZN_STEP_NM,
        "measured_min": float(h0.min()),
        "measured_max": float(h0.max()),
    },
    "afm_tilt_nm_per_px": {"x": AFM_TILT[0], "y": AFM_TILT[1]},
    "afm_noise_nm": AFM_NOISE_NM,
    "n_grains_in_view": int(len(in_view)),
    "zn_fraction": ZN_FRACTION,
    "zn_grain_fraction_in_view": n_zn / len(in_view),
    "zn_area_fraction_in_view": float(zn0.mean()),
    "bsd": {"base": "1 + 0.22*Zn", "slope_gain": 0.09, "noise": 0.02,
            "scaling": "shared min/max over A-D", "shared_min": float(lo), "shared_max": float(hi)},
    "eds": {"mean_counts": "40*(1-0.32*Zn)", "noise": "Poisson"},
    "seed": 20261216,
    "ground_truth_maps": f"{NAME}_truth.zip (separate): grain_labels.tif, zn_mask.tif, "
                         "height_true_nm.tif, all in the SE/BSD frame",
}
with open(os.path.join(OUT, "truth.json"), "w") as f:
    json.dump(truth, f, indent=2)

names = ["SE.tif", "BSD_A.tif", "BSD_B.tif", "BSD_C.tif", "BSD_D.tif",
         "EDS_Cu.tif", "AFM_height.tif", "truth.json"]
with zipfile.ZipFile(os.path.join(args.out, f"{NAME}.zip"), "w", zipfile.ZIP_DEFLATED) as z:
    for n in names:
        z.write(os.path.join(OUT, n), n)

# ---------------------------------------------------------------- ground-truth maps (separate zip)
TRUTH = os.path.join(args.out, f"{NAME}_truth")
os.makedirs(TRUTH, exist_ok=True)
_, lab0 = np.unique(view, return_inverse=True)          # relabel grains 1..n in view
lab0 = (lab0.reshape(N, N) + 1).astype(np.uint16)
tifffile.imwrite(os.path.join(TRUTH, "grain_labels.tif"), lab0, compression=None,
                 metadata=None, software=False, photometric="minisblack")
tifffile.imwrite(os.path.join(TRUTH, "zn_mask.tif"), zn0.astype(np.uint8), compression=None,
                 metadata=None, software=False, photometric="minisblack")
tifffile.imwrite(os.path.join(TRUTH, "height_true_nm.tif"), h0.astype(np.float32),
                 compression=None, metadata=None, software=False, photometric="minisblack")
with zipfile.ZipFile(os.path.join(args.out, f"{NAME}_truth.zip"), "w", zipfile.ZIP_DEFLATED) as z:
    for n in ("grain_labels.tif", "zn_mask.tif", "height_true_nm.tif"):
        z.write(os.path.join(TRUTH, n), n)

# ---------------------------------------------------------------- preview (not in zip)
if args.no_preview:
    import shutil
    shutil.rmtree(OUT)
    shutil.rmtree(TRUTH)
    raise SystemExit(0)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, axes = plt.subplots(2, 4, figsize=(16, 8.4))
panels = names[:7]
for ax, n in zip(axes.flat, panels):
    img = tifffile.imread(os.path.join(OUT, n))
    p1, p99 = np.percentile(img, [0.5, 99.5])
    ax.imshow(img, cmap="viridis" if n.startswith("AFM") else "gray", vmin=p1, vmax=p99)
    ax.set_title(f"{n}  ({img.dtype})")
    ax.axis("off")
ax = axes.flat[7]
ax.imshow(zn0, cmap="copper_r")
ax.set_title("ground truth: Zn-rich grains (not in zip)")
ax.axis("off")
fig.tight_layout()
fig.savefig(os.path.join(args.out, f"{NAME}_preview.png"), dpi=90)
plt.close(fig)

# native-resolution crops (1 image pixel = 1 preview pixel), same window in every file
R0, C0, S = 202, 274, 96
crops = []
for n in panels:
    img = tifffile.imread(os.path.join(OUT, n)).astype(float)
    p1, p99 = np.percentile(img, [0.5, 99.5])
    crop = np.clip((img[R0:R0 + S, C0:C0 + S] - p1) / (p99 - p1), 0, 1)
    rgb = plt.cm.viridis(crop)[..., :3] if n.startswith("AFM") else np.repeat(crop[..., None], 3, 2)
    crops.append(rgb)
crops.append(np.repeat(zn0[R0:R0 + S, C0:C0 + S, None], 3, 2) * np.array([1.0, 0.78, 0.5]))
gap = np.ones((S, 4, 3))
rows = [np.concatenate(sum([[c, gap] for c in crops[i:i + 4]], [])[:-1], 1) for i in (0, 4)]
grid = np.concatenate([rows[0], np.ones((4, rows[0].shape[1], 3)), rows[1]], 0)
plt.imsave(os.path.join(args.out, f"{NAME}_crops.png"), grid)
print(json.dumps({k: truth[k] for k in ("n_grains_in_view", "zn_grain_fraction_in_view",
                                        "zn_area_fraction_in_view", "relief_nm")}, indent=1))

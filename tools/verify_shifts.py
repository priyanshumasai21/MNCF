"""Check the EDS and AFM shifts in a brass_test folder to sub-pixel precision.

Uses only the saved images (not the ground truth) and upsampled-DFT phase
correlation (Guizar-Sicairos et al., Opt. Lett. 33, 156, 2008), then compares
the result with truth.json.

Usage:  python tools/verify_shifts.py <unzipped brass_512_correlative folder>
"""
import json
import os
import sys

import numpy as np
import tifffile
from scipy import ndimage as ndi

UPSAMPLE = 100          # 1/100 px resolution


def _dft_ups(data, n_out, ups, off):
    """Matrix-multiply DFT of `data` on an n_out x n_out grid at 1/ups px spacing around `off`."""
    nr, nc = data.shape
    kc = np.fft.ifftshift(np.arange(nc)) - nc // 2
    kr = np.fft.ifftshift(np.arange(nr)) - nr // 2
    oc = np.arange(n_out) - off[1]
    orr = np.arange(n_out) - off[0]
    ker_c = np.exp(-2j * np.pi / (nc * ups) * np.outer(kc, oc))
    ker_r = np.exp(-2j * np.pi / (nr * ups) * np.outer(orr, kr))
    return ker_r @ data @ ker_c


def shift_of(moving, ref, ups=UPSAMPLE):
    """Return (dx, dy) in px such that moving(x, y) ~= ref(x + dx, y + dy),
    i.e. the shift that, applied to `moving`, lines it up with `ref`."""
    win = np.outer(np.hanning(ref.shape[0]), np.hanning(ref.shape[1]))
    a = np.fft.fft2((ref - ref.mean()) * win)
    b = np.fft.fft2((moving - moving.mean()) * win)
    prod = a * b.conj()
    prod /= np.abs(prod) + 1e-12                      # phase correlation
    cc = np.fft.ifft2(prod)
    n = np.array(cc.shape)
    pk = np.array(np.unravel_index(np.abs(cc).argmax(), cc.shape), float)
    pk[pk > n // 2] -= n[pk > n // 2]
    # refine in a 1.5 px window at 1/ups px steps
    n_out = int(np.ceil(ups * 1.5))
    centre = n_out // 2
    up = _dft_ups(prod.conj(), n_out, ups, centre - pk * ups).conj()
    r, c = np.unravel_index(np.abs(up).argmax(), up.shape)
    dy, dx = pk + (np.array([r, c]) - centre) / ups
    return dx, dy


def main(folder):
    rd = lambda n: tifffile.imread(os.path.join(folder, n)).astype(float)
    truth = json.load(open(os.path.join(folder, "truth.json")))
    px = truth["pixel_um"]

    bsd = sum(rd(f"BSD_{k}.tif") for k in "ABCD")             # Zn contrast, slope cancels
    se = rd("SE.tif")
    eds = ndi.gaussian_filter(rd("EDS_Cu.tif"), 1.5)
    afm = rd("AFM_height.tif")
    yy, xx = np.mgrid[0:afm.shape[0], 0:afm.shape[1]]
    A = np.c_[xx.ravel(), yy.ravel(), np.ones(xx.size)]
    afm -= (A @ np.linalg.lstsq(A, afm.ravel(), rcond=None)[0]).reshape(afm.shape)  # remove tilt
    afm_slope = np.hypot(*np.gradient(ndi.gaussian_filter(afm, 1.0)))  # SE is bright where steep

    checks = {
        "EDS_Cu vs BSD sum": (shift_of(-eds, bsd), truth["eds_shift_um"]),
        "AFM slope vs SE": (shift_of(afm_slope, se), truth["afm_shift_um"]),
    }
    ok = True
    for name, ((dx, dy), (tx, ty)) in checks.items():
        ex, ey = dx * px - tx, dy * px - ty
        err_px = np.hypot(ex, ey) / px
        ok &= err_px < 0.25
        print(f"{name:30s} measured ({dx:+7.2f}, {dy:+7.2f}) px = ({dx*px:+.3f}, {dy*px:+.3f}) um"
              f" | truth ({tx:+.3f}, {ty:+.3f}) um | error {err_px:.2f} px")
    print("PASS" if ok else "FAIL (error >= 0.25 px)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "brass_test_out/brass_512_correlative"))

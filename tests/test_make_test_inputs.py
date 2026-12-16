"""The workbench test-input generator writes consistent, readable sets."""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import make_test_inputs as mti  # noqa: E402


def _shift(ref, mov):
    """Integer shift d with mov(x - d) ~ ref(x), by phase correlation."""
    F = np.fft.fft2(ref - ref.mean()) * np.conj(np.fft.fft2(mov - mov.mean()))
    c = np.abs(np.fft.ifft2(F / (np.abs(F) + 1e-12)))
    y, x = np.unravel_index(np.argmax(c), c.shape)
    n = c.shape[0]
    return (x - n if x > n // 2 else x), (y - n if y > n // 2 else y)


def test_brass_shifted_set_is_consistent(tmp_path):
    mti.main(["--only", "brass_shifted", "--out", str(tmp_path), "--zip", str(tmp_path / "zips")])
    folder = tmp_path / "brass_shifted"
    truth = json.loads((folder / "truth.json").read_text())
    assert set(truth["files"]) == {"SE.tif", "BSD_A.tif", "BSD_B.tif", "BSD_C.tif", "BSD_D.tif", "EDS_Cu.tif", "AFM.tif",
                                   "truth_height.npy", "truth_composition.npy"}
    assert (tmp_path / "zips" / "brass_shifted.zip").stat().st_size > 0
    q = {k: tifffile.imread(folder / f"BSD_{k}.tif").astype(float) for k in "ABCD"}
    assert all(a.dtype == np.float64 and a.shape == (256, 256) for a in q.values())
    # the AFM shift recorded in truth.json is what registration recovers (to a pixel)
    ref = sum(q.values())
    gx = (q["A"] - q["C"]) / (q["A"] + q["C"])
    afm = tifffile.imread(folder / "AFM.tif").astype(float)
    afm_gx = np.gradient(afm, axis=1)
    dx, dy = _shift(gx, afm_gx)
    tx, ty = truth["afm_shift_um"]
    px = truth["field_um"] / 256
    assert abs(dx - tx / px) <= 1.0 and abs(dy - ty / px) <= 1.0
    assert ref.std() > 0
    # the truth maps are in the reference frame and match the quadrants' composition contrast
    th = np.load(folder / "truth_height.npy")
    tc = np.load(folder / "truth_composition.npy")
    assert th.shape == tc.shape == (256, 256)
    assert np.corrcoef(tc.ravel(), ref.ravel())[0, 1] > 0.8


def test_quadrants_share_one_scale(tmp_path):
    mti.main(["--only", "brass_shifted", "--out", str(tmp_path)])
    q = [tifffile.imread(tmp_path / "brass_shifted" / f"BSD_{k}.tif") for k in "ABCD"]
    # one shared range: the four quadrant means stay close, as on a real detector
    means = [a.mean() for a in q]
    assert max(means) / min(means) < 1.1


def test_from_image(tmp_path):
    from PIL import Image
    y, x = np.mgrid[0:300, 0:400]
    Image.fromarray((127 + 100 * np.sin(x / 20) * np.cos(y / 25)).astype(np.uint8)).save(tmp_path / "p.png")
    mti.main(["--from-image", str(tmp_path / "p.png"), "--name", "pic", "--out", str(tmp_path), "--afm-shift-um", "3", "-2"])
    truth = json.loads((tmp_path / "pic" / "truth.json").read_text())
    assert truth["afm_shift_um"] == [3.0, -2.0] and len(truth["files"]) == 9

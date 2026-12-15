"""The full-size brass set is written as specified and its shifts can be recovered."""
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import tifffile

TOOLS = Path(__file__).resolve().parents[1] / "tools"


def test_brass_512_set(tmp_path):
    subprocess.run([sys.executable, str(TOOLS / "make_brass_correlative.py"),
                    "--out", str(tmp_path), "--no-preview"], check=True, capture_output=True)
    zpath = tmp_path / "brass_512_correlative.zip"
    names = ["SE.tif", "BSD_A.tif", "BSD_B.tif", "BSD_C.tif", "BSD_D.tif",
             "EDS_Cu.tif", "AFM_height.tif", "truth.json"]
    assert sorted(zipfile.ZipFile(zpath).namelist()) == sorted(names)
    assert sorted(zipfile.ZipFile(tmp_path / "brass_512_correlative_truth.zip").namelist()) == \
        ["grain_labels.tif", "height_true_nm.tif", "zn_mask.tif"]

    folder = tmp_path / "set"
    zipfile.ZipFile(zpath).extractall(folder)
    for n in names[:-1]:
        with tifffile.TiffFile(folder / n) as t:
            p = t.pages[0]
            assert p.shape == (512, 512)
            assert p.compression == 1 and not p.is_tiled
            assert "ImageDescription" not in p.tags and "Software" not in p.tags
            assert p.dtype == (np.float32 if n == "AFM_height.tif" else np.uint16)

    truth = json.loads((folder / "truth.json").read_text())
    assert truth["field_um"] == 60 and abs(truth["pixel_um"] - 60 / 512) < 1e-12
    assert abs(truth["zn_area_fraction_in_view"] - 0.40) < 0.02
    assert abs(truth["zn_grain_fraction_in_view"] - 0.40) < 0.05

    # the checker finds both shifts from the images alone
    out = subprocess.run([sys.executable, str(TOOLS / "verify_shifts.py"), str(folder)],
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stdout
    assert "PASS" in out.stdout

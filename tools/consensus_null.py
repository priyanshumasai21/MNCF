#!/usr/bin/env python
"""Where do failed registrations land? The null behind ``consensus_confidence``.

Each map that is placed against SE (AFM height, FIRE stiffness / adhesion, BSD height)
is registered again after a flip or rotation (7 dihedral transforms), so every result is
a known failure. The script reports how many failures fall back to the saved stage
position (zero correction) and how often two failures away from zero agree within
0.5 and 1 µm, next to the a contrario model pi r^2 / (0.7 W x 0.7 H).

    python tools/consensus_null.py <package_dir> [<package_dir> ...] [--out null.json]
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import warnings
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.data_loader import load_all_samples  # noqa: E402
from src.registration import SEARCH_FRACTION, Raster, Warp, register  # noqa: E402

MOVERS = ("AFM_height", "FIRE_stiffness", "FIRE_adhesion", "BSD_height")


def _wrong(a: np.ndarray, t: int) -> np.ndarray:
    b = a.T if t & 4 else a
    b = b[:, ::-1] if t & 1 else b
    b = b[::-1] if t & 2 else b
    return np.ascontiguousarray(b if b.shape == a.shape else np.rot90(a, 2 + t))


def failures(package: str) -> dict:
    out = {}
    for k, s in load_all_samples(package).items():
        for fid, f in s.fields.items():
            se = f.channels.get("SE")
            if se is None or se.region is None:
                continue
            fixed = Raster.from_channel(se)
            for n in MOVERS:
                c = f.channels.get(n)
                if c is None or c.region is None:
                    continue
                base, reg = Raster.from_channel(c), c.region
                at = (reg.x_um + reg.width_um / 2, reg.y_um + reg.height_um / 2)
                pts = []
                for t in range(1, 8):
                    r = register(fixed, Raster(_wrong(base.data, t), reg, f"{n}_t{t}"),
                                 fixed_warp=Warp(), init=Warp(), model="translation")
                    pts.append([round(float(v), 4) for v in r.warp.correction_at(*at)])
                out[f"{k}/{fid}/{n}"] = {"w_um": reg.width_um, "h_um": reg.height_um,
                                         "corrections_um": pts}
    return out


def summarize(fails: dict) -> dict:
    by_field: dict[str, list] = {}
    for key, v in fails.items():
        by_field.setdefault(key.rsplit("/", 1)[0], []).append(v)
    rows, n_all, n_zero = [], 0, 0
    for f, vs in by_field.items():
        pts = [p for v in vs for p in v["corrections_um"]]
        nz = [p for p in pts if math.hypot(*p) >= 0.05]
        n_all, n_zero = n_all + len(pts), n_zero + len(pts) - len(nz)
        area = (SEARCH_FRACTION * vs[0]["w_um"]) * (SEARCH_FRACTION * vs[0]["h_um"])
        pairs = list(itertools.combinations(nz, 2))
        for r in (0.5, 1.0):
            hit = sum(math.dist(a, b) <= r for a, b in pairs)
            rows.append({"field": f, "r_um": r, "pairs": len(pairs), "agree": hit,
                         "model": round(math.pi * r * r / area, 5)})
    return {"failed_routes": n_all, "at_saved_position": n_zero, "pairs": rows}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("packages", nargs="+")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    fails = {}
    for p in a.packages:
        fails.update(failures(p))
    summ = summarize(fails)
    for r in summ["pairs"]:
        print(f"{r['field']:22s} r {r['r_um']:.1f} µm: {r['agree']}/{r['pairs']} pairs agree "
              f"(model {r['model']:.4f})")
    print(f"{summ['at_saved_position']} of {summ['failed_routes']} failed routes stayed at "
          "the saved position")
    if a.out:
        Path(a.out).write_text(json.dumps({"failures": fails, "summary": summ}, indent=1))


if __name__ == "__main__":
    main()

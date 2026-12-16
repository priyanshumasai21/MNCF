#!/usr/bin/env python
"""Compare BSD height reconstruction methods against AFM on held-out pixels.

For every field with 4-quadrant BSD and AFM it runs all methods in
``src.bsd_geometry.HEIGHT_METHODS`` under the same spatial protocol (two 2-fold
splits, left/right and top/bottom; every parameter fitted on the calibration half)
and prints held-out Pearson r, RMSE, AFM rms and runtime per megapixel.

    python tools/benchmark_bsd_height.py --data data/real --samples brass ps_ldpe
    python tools/benchmark_bsd_height.py --synthetic --seed 0

Only numbers are printed / written (JSON); no images.
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.bsd_geometry import (HEIGHT_METHODS, _afm_layer, _quads, _to_nm,  # noqa: E402
                              decompose, heldout_benchmark)
from src.data_loader import load_all_samples  # noqa: E402
from src.registration import align_sample, build_stack  # noqa: E402
from src.synthetic import write_synthetic_dataset  # noqa: E402


def bench_sample(sample, methods) -> dict:
    al = align_sample(sample, tps_spm=True)
    out = {}
    for fid, f in sample.fields.items():
        if f.region is None:
            continue
        try:
            st = build_stack(al, fid)
        except Exception:
            continue
        q, a = _quads(st), _afm_layer(st)
        if q is None or a is None:
            out[fid] = {"status": "no 4-quadrant BSD" if q is None else "no AFM"}
            continue
        qs = [st.layers[n] for n in q]
        dec = decompose(*qs)
        z = _to_nm(st, a)
        mask = np.isfinite(dec.a_x) & np.isfinite(dec.a_y) & np.isfinite(z)
        res, _ = heldout_benchmark(dec, qs, np.where(mask, z, np.nan), mask,
                                   st.grid.dx * 1e3, st.grid.dy * 1e3, methods=methods)
        out[fid] = {m: {k: v for k, v in r.items() if k in
                        ("pearson_r", "rmse_nm", "afm_rms_nm", "runtime_ms_per_mpx")}
                    | {"r_left_right": r["left_right"]["pearson_r"],
                       "r_top_bottom": r["top_bottom"]["pearson_r"]}
                    for m, r in res.items() if m != "default"}
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="data/real")
    ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--methods", nargs="*", default=list(HEIGHT_METHODS))
    ap.add_argument("--json", help="write the table as JSON here")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    if a.synthetic:
        root = Path(tempfile.mkdtemp()) / "synthetic"
        write_synthetic_dataset(root, seed=a.seed, inject_errors=True)
        samples = load_all_samples(root)
    else:
        samples = load_all_samples(a.data)
    if a.samples:
        samples = {k: v for k, v in samples.items() if k in a.samples}
    table = {}
    for st, s in samples.items():
        table[st] = bench_sample(s, a.methods)
        for fid, rows in table[st].items():
            if "status" in rows:
                print(f"{st:8s} {fid:14s} {rows['status']}")
                continue
            for m, r in rows.items():
                print(f"{st:8s} {fid:14s} {m:12s} r {r['pearson_r']:.3f} "
                      f"(LR {r['r_left_right']:.3f}, TB {r['r_top_bottom']:.3f})  "
                      f"RMSE {r['rmse_nm']:.2f} / AFM rms {r['afm_rms_nm']:.2f} nm  "
                      f"{r['runtime_ms_per_mpx']:.0f} ms/Mpx")
    if a.json:
        Path(a.json).write_text(json.dumps(table, indent=2, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())

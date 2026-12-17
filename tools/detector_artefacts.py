#!/usr/bin/env python
"""BSD height and AFM placement on phantoms with real-detector effects.

The default phantoms have ideal BSD detectors. Here every rendered quadrant set goes
through :func:`src.synthetic.add_detector_artefacts` (quadrant gain, vignetting,
channelling, charging, alone or together), then the whole pipeline runs and the BSD
height is scored against AFM (Pearson r, 2-fold cross-validated RMSE), with the
flat-field degree the benchmark chose.

    python tools/detector_artefacts.py --seeds 0 1 2 --out reports/detector_artefacts.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
import warnings
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import src.synthetic as syn  # noqa: E402
from src.data_loader import load_all_samples  # noqa: E402
from src.pipeline import run_sample  # noqa: E402

CASES = {"none": (), "gain": ("gain",), "vignetting": ("vignetting",),
         "channelling": ("channelling",), "charging": ("charging",),
         "all": syn.DETECTOR_ARTEFACTS}


def run_case(kinds, seed: int, root: Path) -> dict:
    orig = syn.render_bsd_quadrants

    def render(*a, **k):
        return syn.add_detector_artefacts(orig(*a, **k), kinds)
    syn.render_bsd_quadrants = render
    try:
        syn.write_synthetic_dataset(root, seed=seed, inject_errors=True)
    finally:
        syn.render_bsd_quadrants = orig
    out = {}
    for name, s in load_all_samples(root).items():
        if name not in ("brass", "ps_ldpe"):
            continue
        res = run_sample(s)
        for fid, bm in res.benchmarks.items():
            m = bm.metrics
            out[f"{name}/{fid}"] = {
                "r": (m.get("frankot_chellappa") or {}).get("pearson_r"),
                "cv_rmse_nm": (m.get("cross_validated") or {}).get("rmse_nm"),
                "flat_field_degree": (m.get("flat_field") or {}).get("degree")}
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--cases", nargs="+", default=list(CASES), choices=list(CASES))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    per = {}
    with tempfile.TemporaryDirectory() as tmp:
        for c in a.cases:
            for sd in a.seeds:
                per[f"{c}/{sd}"] = run_case(CASES[c], sd, Path(tmp) / f"{c}_{sd}")
    fields = sorted({f for v in per.values() for f in v})
    summary = {}
    for c in a.cases:
        for f in fields:
            rs = [per[f"{c}/{s}"].get(f, {}).get("r") for s in a.seeds]
            rs = [v for v in rs if v is not None]
            summary[f"{c} {f}"] = round(float(np.mean(rs)), 3) if rs else None
            print(f"{c:12s} {f:22s} mean r {summary[f'{c} {f}']}  "
                  f"(scored on {len(rs)}/{len(a.seeds)} seeds)")
    if a.out:
        Path(a.out).write_text(json.dumps({"per_seed": per, "mean_r": summary}, indent=1))


if __name__ == "__main__":
    main()

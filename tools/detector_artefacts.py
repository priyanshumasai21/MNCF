#!/usr/bin/env python
"""BSD height and AFM placement on phantoms with real-detector effects.

The default phantoms have ideal BSD detectors. Here every rendered quadrant set goes
through :func:`src.synthetic.add_detector_artefacts` (quadrant gain, vignetting,
channelling, charging, alone or together), then the whole pipeline runs and the BSD
height is scored against AFM (Pearson r, 2-fold cross-validated RMSE), with the
flat-field degree the benchmark chose. For fields with AFM it also prints the held-out
r of the AFM-referenced shading test (``bsd_geometry.afm_bowl_correction``) and how
often it was kept.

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


def _mean_split(m: dict, key: str):
    ho = (m.get("afm_referenced_shading") or {}).get("held_out")
    if not ho:
        return None
    v = np.array([sp[key] for sp in ho.values()], float)
    return [round(float(x), 4) for x in v.mean(0)]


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
                "flat_field_degree": (m.get("flat_field") or {}).get("degree"),
                "shading_kept": (m.get("afm_referenced_shading") or {}).get("kept"),
                # held-out [before, after] of the AFM-referenced shading test, mean of
                # the left/right and top/bottom splits (fitted on the other half)
                "shading_heldout_rmse_nm": _mean_split(m, "rmse_nm"),
                "shading_heldout_r": _mean_split(m, "pearson_r")}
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
            ho = [per[f"{c}/{s}"].get(f, {}).get("shading_heldout_r") for s in a.seeds]
            ho = [v for v in ho if v]
            kept = sum(bool(per[f"{c}/{s}"].get(f, {}).get("shading_kept")) for s in a.seeds)
            extra = (f"  held-out r {np.mean([v[0] for v in ho]):.3f} -> "
                     f"{np.mean([v[1] for v in ho]):.3f} with AFM-referenced shading "
                     f"(kept on {kept}/{len(a.seeds)})") if ho else ""
            print(f"{c:12s} {f:22s} mean r {summary[f'{c} {f}']}  "
                  f"(scored on {len(rs)}/{len(a.seeds)} seeds){extra}")
    if a.out:
        Path(a.out).write_text(json.dumps({"per_seed": per, "mean_r": summary}, indent=1))


if __name__ == "__main__":
    main()

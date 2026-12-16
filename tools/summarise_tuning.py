"""Summarise tools/tune_height_model.py output: mean ± sd over the 4 held-out folds.

    python tools/summarise_tuning.py <tuning_results.json> [<more.json> ...]
"""

from __future__ import annotations

import json
import sys

import numpy as np

KEYS = ("r", "rmse", "p95", "worst5_mean", "rmse_boundary", "rmse_steep")


def summarise(results: dict) -> dict:
    out = {}
    for field, cases in results.items():
        for case, per in cases.items():
            models = [k for k in per[0] if k not in ("fold",) and "test" in per[0][k]]
            for m in models:
                rows = [f[m] for f in per if "test" in f.get(m, {})]
                t = {k: [r["test"][k] for r in rows] for k in KEYS}
                tr = [r["train"]["r"] for r in rows]
                out[(field, case, m)] = {
                    **{k: (float(np.mean(v)), float(np.std(v))) for k, v in t.items()},
                    "train_r": float(np.mean(tr)),
                    "alpha": [r.get("info", {}).get("alpha") for r in rows],
                    "fold_r": [round(x, 3) for x in t["r"]],
                }
    return out


def main(paths: list[str]) -> None:
    res = {}
    for p in paths:
        for f, cases in json.load(open(p)).items():
            res.setdefault(f, {}).update(cases)
    s = summarise(res)
    hdr = (f"{'field':20s} {'case':16s} {'model':9s} {'train r':>7s} {'test r':>13s} "
           f"{'RMSE':>12s} {'P95':>12s} {'worst5%':>12s} {'boundary':>12s} {'steep':>12s}"
           f"  alpha / fold r")
    print(hdr)
    for (f, c, m), v in s.items():
        cell = lambda k: f"{v[k][0]:6.2f}±{v[k][1]:5.2f}"  # noqa: E731
        print(f"{f:20s} {c:16s} {m:9s} {v['train_r']:7.3f} {v['r'][0]:6.3f}±{v['r'][1]:5.3f} "
              f"{cell('rmse')} {cell('p95')} {cell('worst5_mean')} {cell('rmse_boundary')} "
              f"{cell('rmse_steep')}  {v['alpha']} {v['fold_r']}")


if __name__ == "__main__":
    main(sys.argv[1:])

#!/usr/bin/env python
"""Held-out check of the BSD-height σ on real fields (spatial halves).

For each field (``<npz_dir>/*.npz`` from ``tools/extract_height_fields.py``) and each of
the four folds (train left / score right, right / left, top / bottom, bottom / top),
:func:`src.uncertainty.predict_from_arrays` sees AFM on the training half only. σ is
then scored against the BSD − AFM error on the other half:

* coverage of the ±k68·σ and ±k95·σ bands (target 0.68 / 0.95);
* ENCE (binned |RMSE − RMS σ| / RMS σ, lower is better);
* Spearman ρ(σ, |e|): does σ rank the errors;
* trusted vs flagged: RMSE in the third of pixels with the lowest σ against the rest;
* extrapolated: share of test pixels outside the calibrated relief range, and the RMSE
  there against the rest (the applicability-domain flag of :class:`LocalErrorModel`).

Both calibrations are scored: ``local`` (default, :class:`LocalErrorModel`) and
``prior`` (the synthetic prior map with the field scale refitted, the old default).

    python tools/sigma_heldout.py <npz_dir> [--fields ps_ldpe_broad_area ...] [--shift-um 0.25]
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

from src.uncertainty import (_err_against_afm, calibration_metrics,  # noqa: E402
                             predict_from_arrays)
from tune_height_model import folds, load_field, shift_afm  # noqa: E402

KEYS = ("coverage_68", "coverage_95", "ence", "spearman")


def score(unc, z, test) -> dict:
    e = _err_against_afm(unc.z_nm, z, test)
    m = test & np.isfinite(e) & np.isfinite(unc.sigma_nm)
    s, ee = unc.sigma_nm[m], e[m]
    cm = calibration_metrics(s, ee, k68=unc.k68, k95=unc.k95)
    out = {k: round(float(cm[k]), 3) for k in KEYS}
    t = s <= np.quantile(s, 1 / 3)
    out["rmse_trusted_nm"] = round(float(np.sqrt(np.mean(ee[t] ** 2))), 2)
    out["rmse_flagged_nm"] = round(float(np.sqrt(np.mean(ee[~t] ** 2))), 2)
    out["half68_trusted_nm"] = round(float(np.median(unc.k68 * s[t])), 2)
    if unc.extrapolated is not None:
        x = unc.extrapolated[m]
        out["extrapolated"] = round(float(x.mean()), 3)
        out["rmse_extrap_nm"] = round(float(np.sqrt(np.mean(ee[x] ** 2))), 2) if x.any() else None
        out["rmse_inside_nm"] = round(float(np.sqrt(np.mean(ee[~x] ** 2))), 2) if (~x).any() else None
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("npz_dir")
    ap.add_argument("--fields", nargs="*", default=["ps_ldpe_broad_area", "ps_ldpe_fine_area"])
    ap.add_argument("--shift-um", type=float, default=0.0)
    ap.add_argument("--members", type=int, default=6)
    ap.add_argument("--out", default=str(ROOT / "reports" / "sigma_heldout.json"))
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    results = {}
    for name in a.fields:
        f = load_field(Path(a.npz_dir) / f"{name}.npz")
        if a.shift_um:
            f = shift_afm(f, a.shift_um)
        z = f["afm"]
        fl = folds(f["mask"])
        per = {"local": [], "prior": []}
        for i, (fname, train, _) in enumerate(fl):
            test = fl[i ^ 1][1]
            for how in per:
                unc = predict_from_arrays(list(f["quads"]), f["dx"], f["dy"],
                                          np.where(train, z, np.nan), n_members=a.members,
                                          reg_sigma_px=1.0, self_calibrate=how)
                r = score(unc, z, test)
                per[how].append({"fold": fname, **r})
                print(f"{name} {fname} {how:5s} {r}", flush=True)
        results[name] = {how: {"folds": rs, "mean": {
            k: round(float(np.mean([r[k] for r in rs if r.get(k) is not None])), 3)
            for k in rs[0] if k != "fold" and any(r.get(k) is not None for r in rs)}}
            for how, rs in per.items()}
        for how in per:
            print(f"== {name} {how}: {results[name][how]['mean']}", flush=True)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(results, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())

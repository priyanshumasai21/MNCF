"""Closed loop scored against the SPM digital twin's surface.

:mod:`src.closed_loop` scores every policy against a phantom it generated itself.
Here the hidden ground truth is the surface of an independent instrument: the UTK
SPM twin (DTMicroscope) and its stored AFM scan.

1. The twin's artefact-free height scan (``HeightRetrace``) is read once and becomes
   the true topography of the field (5 x 5 µm for ``dset_spm1.h5``).
2. A brass-like composition (two-phase Cu/Zn, from :func:`src.synthetic.brass_phantom`,
   spatially scaled to the field) is laid on it, because the twin has no chemistry.
3. :func:`src.synthetic.write_brass` renders the survey on that surface: SE,
   4-quadrant BSD (with the same composition leak as the brass phantom), EDS maps and
   a partial AFM survey, at the brass layout scaled to the twin's field.
4. The pipeline registers it, the planner picks ROIs, and the loop runs. Every
   ``afm`` action is a *live scan of the twin* with a real-instrument artefact switched
   on (feedback lag ``real_PID`` by default, or tip convolution ``real_tip``); the
   other actions come from :class:`src.closed_loop.PhantomInstrument` on the same
   surface. Errors are scored against the artefact-free surface.

So the planner never sees the truth it is scored on, and its AFM data carry the
twin's own artefacts, not our noise model.

Run (with the twin's server running, see ``docs/MANUAL_STEPS.md`` section 2)::

    python -m src.twin_loop --pyro PYRO:microscope.server@localhost:9092 \\
        --data-path dset_spm1.h5 --data-source Compound_Dataset_1

It writes ``reports/closed_loop_twin.{json,png}``.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from .closed_loop import (LoopSetup, FAMILIES, PhantomInstrument, compare_policies, plot,
                          summarize)
from .feature_planner import plan_field
from .synthetic import Phantom, brass_phantom, write_brass
from .twin_adapter import DTMicroscopeAFM, FrameMap, RoutedInstrument

__all__ = ["twin_surface_phantom", "setup_twin", "run_twin_loop", "ARTEFACTS"]

#: the twin's artefacts (only one is applied per scan by DTMicroscope)
ARTEFACTS = {
    "pid": [{"effect": "real_PID", "kwargs": {}}],
    "tip": [{"effect": "real_tip", "kwargs": {"r_tip": 0.1}}],
    "none": None,
}
STAGE_C = (1250.0, -340.0)  # µm, where the twin's field sits on our stage


def twin_surface_phantom(xs_um: np.ndarray, ys_um: np.ndarray, h_nm: np.ndarray,
                         centre_um: tuple[float, float], *, comp_seed: int = 0,
                         comp_scale: float = 6.0) -> Phantom:
    """Phantom whose height is the twin's surface (``h_nm[x, y]`` on ``xs_um, ys_um``,
    relative to the twin field centre) placed at ``centre_um``, with brass composition.

    ``comp_scale`` stretches the brass phase pattern so a few grains fit the field.
    """
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((xs_um, ys_um), h_nm, bounds_error=False, fill_value=None)
    brass = brass_phantom(comp_seed)
    cx, cy = centre_um
    lo = np.array([xs_um.min(), ys_um.min()])
    hi = np.array([xs_um.max(), ys_um.max()])

    def props(X, Y):
        u, v = np.asarray(X, float) - cx, np.asarray(Y, float) - cy
        pts = np.clip(np.stack([np.ravel(u), np.ravel(v)], -1), lo, hi)
        h = f(pts).reshape(np.shape(u))
        b = brass.props(u * comp_scale, v * comp_scale)
        return {"c_Cu": b["c_Cu"], "c_Zn": b["c_Zn"], "phase_beta": b["phase_beta"],
                "height_nm": h}

    return Phantom("brass", ("Cu", "Zn"), props)


def setup_twin(afm: DTMicroscopeAFM, data: Path, *, n_rois: int = 8,
               artefact: str = "pid", seed: int = 0) -> tuple[LoopSetup, Phantom, dict]:
    """Survey on the twin's surface, planned; returns (setup, true phantom, info)."""
    from .data_loader import load_sample
    from .pipeline import run_sample
    xs_m, ys_m, h = afm.scan_height_nm(None)           # artefact-free: the truth
    xs_um = (xs_m - xs_m.mean()) * 1e6
    ys_um = (ys_m - ys_m.mean()) * 1e6
    field_um = float(max(np.ptp(xs_um), np.ptp(ys_um)))
    ph = twin_surface_phantom(xs_um, ys_um, h, STAGE_C, comp_seed=seed)
    root = write_brass(data, seed, phantom=ph, stage_c=STAGE_C, scale=field_um / 40.0,
                       folder="twin_surface")
    res = run_sample(load_sample(root))
    fid = "SEM+EDS"
    stack = res.stacks[fid]
    has = {m.value for st in res.stacks.values() for m in st.modality.values()}
    rois = plan_field(stack, res.benchmarks.get(fid), max_rois=n_rois, sample_has=has,
                      sample_type="brass")["rois"]
    for i, r in enumerate(rois, 1):
        r["roi_id"] = f"twin-{i:02d}"
    # the twin's AFM scans land on the same frame as the truth
    afm.frame = FrameMap(STAGE_C[0], STAGE_C[1], float(xs_m.mean()), float(ys_m.mean()))
    afm.modification = ARTEFACTS[artefact]
    _, _, hm = afm.scan_height_nm(afm.modification)
    d = (hm - np.nanmean(hm)) - (h - h.mean())
    info = {"twin_field_um": round(field_um, 3), "twin_pixels": list(h.shape),
            "height_range_nm": round(float(np.ptp(h)), 2), "artefact": artefact,
            "artefact_rmse_nm": round(float(np.sqrt(np.nanmean(d ** 2))), 3)}
    return LoopSetup(FAMILIES["brass"], stack, rois, has, seed, None), ph, info


def run_twin_loop(afm: DTMicroscopeAFM, *, data: Path, out: Path, budget: float = 90.0,
                  n_rois: int = 8, artefact: str = "pid", verbose: bool = True) -> dict:
    su, truth_ph, info = setup_twin(afm, data, n_rois=n_rois, artefact=artefact)
    scans0 = afm.scans

    def inst():
        return RoutedInstrument(PhantomInstrument(truth_ph, su.seed), {"afm": afm})

    cmp_ = compare_policies(su.stack, su.rois, inst, budget_min=budget, sample_has=su.has,
                            sample_type="brass")
    summ = summarize(cmp_, budget)
    info["twin_afm_scans_in_loop"] = afm.scans - scans0
    out.mkdir(parents=True, exist_ok=True)
    payload = {"sample": "SPM twin surface (DTMicroscope) + brass composition",
               "truth": "artefact-free twin scan (HeightRetrace)",
               "instrument": "afm -> live DTMicroscope twin with artefact; others -> phantom "
                             "on the twin surface",
               "budget_min": budget, "n_rois": len(su.rois), "twin": info, "summary": summ,
               "runs": {k: ([x.to_dict() for x in v] if isinstance(v, list) else v.to_dict())
                        for k, v in cmp_.items()}}
    (out / "closed_loop_twin.json").write_text(json.dumps(payload, indent=1))
    plot(cmp_, budget, out / "closed_loop_twin.png")
    if verbose:
        print(f"twin field {info['twin_field_um']} µm, {info['twin_pixels']} px, height range "
              f"{info['height_range_nm']} nm; artefact {artefact}: "
              f"{info['artefact_rmse_nm']} nm RMSE vs the clean surface")
        print(f"{'policy':16s} overall  height nm  Zn map  Zn peak  min")
        for k, v in summ.items():
            print(f"{k:16s} {v['mean_truth_error_overall']:7.3f}  {v['final_height_rmse_nm']:9.3f}"
                  f"  {v['final_zn_mae']:6.4f}  {v['final_zn_peak_err']:7.4f}  "
                  f"{v['minutes_used']:5.1f}")
        print(f"live twin AFM scans during the loop: {info['twin_afm_scans_in_loop']}")
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pyro", default="PYRO:microscope.server@localhost:9092")
    ap.add_argument("--data-path", default="dset_spm1.h5", help="twin dataset (on the server)")
    ap.add_argument("--data-source", default="Compound_Dataset_1")
    ap.add_argument("--artefact", default="pid", choices=list(ARTEFACTS))
    ap.add_argument("--budget", type=float, default=90.0)
    ap.add_argument("--rois", type=int, default=8)
    ap.add_argument("--data", default="data/twin", help="where the rendered survey is written")
    ap.add_argument("--out", default="reports")
    a = ap.parse_args(argv)
    afm = DTMicroscopeAFM.from_pyro(a.pyro, data_path=a.data_path, data_source=a.data_source)
    run_twin_loop(afm, data=Path(a.data), out=Path(a.out), budget=a.budget, n_rois=a.rois,
                  artefact=a.artefact)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

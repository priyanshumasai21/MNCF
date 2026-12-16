"""Learn action values from closed-loop runs instead of hand-setting them.

The planner ranks actions by an *expected* information gain built from hand-set
priors (:data:`src.feature_planner.ACQUISITIONS` and ``UNCERTAINTY_WEIGHTS``).
The closed loop (:mod:`src.closed_loop`) measures what each action *actually* did:
the drop in the overall error against the phantom's hidden ground truth.

This module collects (action, expected gain, realised drop) records from closed-loop
runs on training phantoms and fits one multiplier per action:

    k_a = sum(expected * realised) / sum(expected**2)       (least squares through 0)
    scale_a = k_a / k_all                                   (relative to all actions)

``scale_a > 1`` means the priors undervalue action ``a`` relative to the others. The
scales are shrunk towards 1 for actions with few records and clipped to [0.25, 4].
They multiply the expected gain in :func:`src.feature_planner._score_roi` through
``feature_planner.LEARNED_ACTION_SCALE``; ranking changes, the overall size of the
gains (and so the ``MIN_GAIN`` and cost-penalty thresholds) does not.

The test is whether the budget-aware planner with learned scales does better than
with hand-set priors on phantoms that were *not* used to fit them.

Run ``python -m src.learn_values`` (train on seeds 0-3, test on 4-7) to write
``reports/learned_action_values.json``; ``--fit <that file>`` re-tests a saved fit
without refitting.

Several phantom families
------------------------
``--families brass ps_ldpe nb3sn`` trains one set of scales on all three families
(seeds 0-3 of each) and tests on held-out seeds 4-7 of each; ``--leave-one-family-out``
also fits on two families and tests on the third, which asks whether the values
transfer to a material the fit has never seen. Results go to
``reports/learned_action_values_families.json``.

Result (README): the learned values help the *budget-aware* planner, which ranks by
gain per minute, and hurt the stop-early planner, whose fixed cost penalty per
minute was tuned to the hand-set gain sizes. They are therefore opt-in.

Re-tuning that penalty does not rescue the stop-early planner (closed-loop error,
lower is better; scales from the fit on seeds 0-3):

==========================  ==================  ====================
penalty per minute          training seeds 0-3  held-out seeds 4-7
==========================  ==================  ====================
hand-set values, 0.012      0.811               0.796
learned values, 0.012       0.906               0.904
learned values, 0.06 (best  0.799               0.871
on training)
==========================  ==================  ====================

The training optimum is a knife edge (0.045 gives 0.874, 0.07 stops after 21 min) and
does not transfer, so the stop-early planner keeps hand-set values.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from . import feature_planner as fp
from .closed_loop import FAMILIES, run_loop, setup_family, summarize

__all__ = ["collect_records", "fit_action_scales", "load_action_scales", "evaluate"]

#: policies whose steps are used as training data; random runs cover states the
#: planner never visits, so the fit is not just the planner grading itself
TRAIN_POLICIES = ("random", "afm_all", "eds_map_all", "point_eds_all", "planner_budget")
SHRINK_N = 5      # records worth of prior weight on scale = 1
CLIP = (0.25, 4.0)


def collect_records(data: Path, seeds, *, budget: float = 90.0, n_rois: int = 8,
                    random_runs: int = 8, verbose: bool = True,
                    families=("brass",)) -> list[dict]:
    """Closed-loop step records on each training phantom (hand-set priors only)."""
    recs: list[dict] = []
    saved = dict(fp.LEARNED_ACTION_SCALE)
    fp.LEARNED_ACTION_SCALE.clear()
    try:
        for fam in families:
            for seed in seeds:
                su = setup_family(data, fam, seed, n_rois)
                ps = su.seed
                for pol in TRAIN_POLICIES:
                    for r in range(random_runs if pol == "random" else 1):
                        tr: list[dict] = []
                        run_loop(su.stack, su.rois, su.instrument(), policy=pol,
                                 budget_min=budget, sample_has=su.has, sample_type=fam,
                                 seed=1000 * ps + r, trace=tr)
                        for t in tr:
                            t["phantom_seed"], t["family"] = ps, fam
                        recs += tr
                if verbose:
                    print(f"{fam} phantom {ps}: {len(recs)} records so far")
    finally:
        fp.LEARNED_ACTION_SCALE.clear()
        fp.LEARNED_ACTION_SCALE.update(saved)
    return recs


def fit_action_scales(records: list[dict]) -> dict:
    """Per-action multipliers on the expected gain (see module docstring)."""
    ok = [r for r in records if r["predicted_gain"] is not None and r["predicted_gain"] > 0]
    if not ok:
        raise ValueError("no records with a positive expected gain")
    p = np.array([r["predicted_gain"] for r in ok])
    d = np.array([r["realised_drop"] for r in ok])
    k_all = float(p @ d / (p @ p))
    if k_all <= 0:
        raise ValueError("expected gains do not predict realised drops at all (k <= 0)")
    out = {}
    for aid in sorted({r["action_id"] for r in ok}):
        m = np.array([r["action_id"] == aid for r in ok])
        pa, da = p[m], d[m]
        n = int(m.sum())
        k = float(pa @ da / (pa @ pa))
        raw = k / k_all
        shrunk = (n * raw + SHRINK_N * 1.0) / (n + SHRINK_N)
        out[aid] = {"n": n, "k": round(k, 5), "raw_scale": round(raw, 3),
                    "scale": round(float(np.clip(shrunk, *CLIP)), 3),
                    "mean_expected_gain": round(float(pa.mean()), 4),
                    "mean_realised_drop": round(float(da.mean()), 5)}
    r = np.corrcoef(p, d)[0, 1] if len(p) > 2 else float("nan")
    return {"k_all": round(k_all, 5), "pearson_r_expected_vs_realised": round(float(r), 3),
            "n_records": len(ok), "actions": out}


def load_action_scales(path: Path | str) -> dict[str, float]:
    """Load fitted scales into the planner; returns them."""
    fit = json.loads(Path(path).read_text())
    scales = {a: v["scale"] for a, v in fit["fit"]["actions"].items()}
    fp.LEARNED_ACTION_SCALE.clear()
    fp.LEARNED_ACTION_SCALE.update(scales)
    return scales


def evaluate(data: Path, seeds, scales: dict[str, float], *, budget: float = 90.0,
             n_rois: int = 8, families=("brass",)) -> dict:
    """Overall error of the planners with hand-set vs learned values, per phantom.

    Keys are phantom seeds for one family, ``"<family>:<seed>"`` for several."""
    out = {}
    saved = dict(fp.LEARNED_ACTION_SCALE)
    try:
        for fam, seed in [(f, s) for f in families for s in seeds]:
            su = setup_family(data, fam, seed, n_rois)
            stack, rois, has, ps = su.stack, su.rois, su.has, su.seed
            row = {}
            for tag, sc in (("hand_set", {}), ("learned", scales)):
                fp.LEARNED_ACTION_SCALE.clear()
                fp.LEARNED_ACTION_SCALE.update(sc)
                res = {}
                for pol in ("planner", "planner_budget"):
                    res[pol] = run_loop(stack, rois, su.instrument(), policy=pol,
                                        budget_min=budget, sample_has=has, sample_type=fam)
                summ = summarize(res, budget)
                for pol, r in res.items():
                    row[f"{pol}:{tag}"] = {
                        "overall": summ[pol]["mean_truth_error_overall"],
                        "minutes_used": summ[pol]["minutes_used"],
                        "actions": [s.action_id for s in r.steps[1:]]}
            fp.LEARNED_ACTION_SCALE.clear()
            fp.LEARNED_ACTION_SCALE.update(saved)
            # point EDS on every ROI is the strongest fixed policy: keep it as the yardstick
            r = run_loop(stack, rois, su.instrument(), policy="point_eds_all",
                         budget_min=budget, sample_has=has, sample_type=fam)
            row["point_eds_all"] = {"overall": summarize({"p": r}, budget)["p"]
                                    ["mean_truth_error_overall"]}
            out[ps if len(families) == 1 else f"{fam}:{ps}"] = row
    finally:
        fp.LEARNED_ACTION_SCALE.clear()
        fp.LEARNED_ACTION_SCALE.update(saved)
    return out


def _means(ev: dict) -> dict:
    keys = list(next(iter(ev.values())).keys())
    return {k: round(float(np.mean([row[k]["overall"] for row in ev.values()])), 4) for k in keys}


def _print_eval(ev: dict, title: str) -> dict:
    print(title)
    for ps, row in ev.items():
        print(f"  {str(ps):10s} " + "  ".join(f"{k} {v['overall']:.3f}" for k, v in row.items()))
    means = _means(ev)
    print(f"  {'mean':10s} " + "  ".join(f"{k} {v:.3f}" for k, v in means.items()))
    return means


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="data/synthetic")
    ap.add_argument("--train", type=int, nargs="+", default=[0, 1, 2, 3])
    ap.add_argument("--test", type=int, nargs="+", default=[4, 5, 6, 7])
    ap.add_argument("--fit", default=None, help="re-test this saved fit (skip training)")
    ap.add_argument("--budget", type=float, default=90.0)
    ap.add_argument("--rois", type=int, default=8)
    ap.add_argument("--random-runs", type=int, default=8)
    ap.add_argument("--families", nargs="+", default=["brass"], choices=list(FAMILIES),
                    help="phantom families to train and test on (default: brass)")
    ap.add_argument("--leave-one-family-out", action="store_true",
                    help="also fit on all but one family and test on the one left out")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    data, fams = Path(a.data), tuple(a.families)
    multi = len(fams) > 1
    out_path = Path(a.out or ("reports/learned_action_values_families.json" if multi
                              else "reports/learned_action_values.json"))
    recs = None
    if a.fit:
        saved = json.loads(Path(a.fit).read_text())
        fit, a.train = saved["fit"], saved["train_seeds"]
    else:
        recs = collect_records(data, a.train, budget=a.budget, n_rois=a.rois,
                               random_runs=a.random_runs, families=fams)
        fit = fit_action_scales(recs)
    scales = {k: v["scale"] for k, v in fit["actions"].items()}
    print(f"fit on {', '.join(fams)} phantoms {a.train}: {fit['n_records']} records, "
          f"r(expected, realised) = {fit['pearson_r_expected_vs_realised']}")
    for k, v in fit["actions"].items():
        print(f"  {k:10s} n={v['n']:3d}  raw {v['raw_scale']:6.3f}  scale {v['scale']:5.2f}")
    ev = evaluate(data, a.test, scales, budget=a.budget, n_rois=a.rois, families=fams)
    means = _print_eval(ev, "held-out phantoms (overall error, lower is better):")
    payload = {"families": list(fams), "train_seeds": a.train, "test_seeds": a.test,
               "budget_min": a.budget, "train_policies": list(TRAIN_POLICIES),
               "random_runs": a.random_runs, "fit": fit,
               "test": {str(k): v for k, v in ev.items()}, "test_mean": means}
    if multi:
        payload["test_mean_by_family"] = {
            f: _means({k: v for k, v in ev.items() if str(k).startswith(f + ":")}) for f in fams}
    if a.leave_one_family_out and multi:
        if recs is None:
            raise SystemExit("--leave-one-family-out needs training records: drop --fit")
        lofo = {}
        for held in fams:
            sub = fit_action_scales([r for r in recs if r["family"] != held])
            sc = {k: v["scale"] for k, v in sub["actions"].items()}
            ev_h = evaluate(data, a.test, sc, budget=a.budget, n_rois=a.rois, families=(held,))
            m = _print_eval(ev_h, f"fit without {held}, tested on {held}:")
            lofo[held] = {"scales": sc, "test": {str(k): v for k, v in ev_h.items()},
                          "test_mean": m}
        payload["leave_one_family_out"] = lofo
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if not multi:  # keep the brass-only file in its original layout
        payload.pop("families")
    out_path.write_text(json.dumps(payload, indent=1))
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()

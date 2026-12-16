#!/usr/bin/env python
"""Headless end-to-end evaluation over all samples.

    python evaluate.py                      # data/ if present, else synthetic phantoms
    python evaluate.py --data data/ --out reports/
    python evaluate.py --synthetic --offline

For each sample:
  1. run the pipeline (registration, resampling, BSD benchmark, planner);
  2. write ``<sample>_report.md`` and ``<sample>_metrics.json``;
  3. save figures (overlay with ROIs, registration residual, BSD vs AFM);
  4. verify the outputs (schema, units, ROI boxes inside the field, confidence ranges);
  5. on synthetic data, also score against ground truth (injected registration errors).

Everything goes into ``benchmark_summary.json``. The exit code is 1 if any check fails.
"""

from __future__ import annotations

import os

# The registration's matrix products are small (61 x N); a multi-threaded BLAS spends
# more time synchronising threads than computing them (50x slower on a 4-vCPU
# container). Must be set before numpy is imported; an explicit setting wins.
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import math
import sys
import time
import warnings
from pathlib import Path

from src.agent_copilot import Copilot
from src.data_loader import load_all_samples
from src.pipeline import SampleResult, jsonable, run_sample
from src.registration import GROUP_OF
from src.synthetic import write_synthetic_dataset

REQUIRED_ROI_KEYS = {"roi_id", "rank", "field_id", "type", "box_um", "channel_evidence",
                     "uncertainty", "recommended_next_step"}
REQUIRED_STEP_KEYS = {"action_id", "modality", "box_um", "justification",
                      "estimated_cost_min", "information_gain"}
#: thresholds for the synthetic ground-truth benchmark
REG_TOL_UM = 0.25           # absolute
REG_TOL_PX = 0.5            # or half a pixel of the coarser image, whichever is larger
BSD_MIN_PEARSON = 0.9
BSD_MAX_RMSE_REL = 0.5


class Checks:
    def __init__(self):
        self.items: list[dict] = []

    def add(self, name: str, ok: bool, detail: str = "", critical: bool = True) -> bool:
        self.items.append({"check": name, "passed": bool(ok), "critical": critical,
                           "detail": detail})
        return bool(ok)

    @property
    def passed(self) -> bool:
        return all(i["passed"] for i in self.items if i["critical"])


def _inside(box: dict, region, tol: float) -> bool:
    return (box["x"] >= region.x_um - tol and box["y"] >= region.y_um - tol and
            box["x"] + box["width"] <= region.x_um + region.width_um + tol and
            box["y"] + box["height"] <= region.y_um + region.height_um + tol)


def verify(res: SampleResult, metrics: dict, files: dict, ck: Checks) -> None:
    s = res.sample
    ck.add("report written", Path(files["report"]).stat().st_size > 500, files["report"])
    try:
        m = json.loads(Path(files["metrics"]).read_text())
        ck.add("metrics.json parses", True, files["metrics"])
    except Exception as e:  # pragma: no cover
        ck.add("metrics.json parses", False, str(e))
        return
    ck.add("metrics has input hash + versions",
           len(m.get("input_sha256", "")) == 64 and "numpy" in m.get("versions", {}))
    ck.add("every field resampled", set(res.stacks) == {f for f, v in s.fields.items()
                                                        if v.region is not None},
           f"stacks={sorted(res.stacks)}")
    confs = [r["confidence"] for r in m["registration"]]
    ck.add("registration confidences in [0, 1]", all(0 <= c <= 1 for c in confs),
           f"n={len(confs)}")
    rois = m["rois"]
    ck.add("planner returned ROIs", len(rois) > 0, f"{len(rois)} ROIs")
    bad = [r.get("roi_id") for r in rois if not REQUIRED_ROI_KEYS <= set(r) or
           not REQUIRED_STEP_KEYS <= set(r["recommended_next_step"])]
    ck.add("ROI JSON schema", not bad, f"bad={bad}")
    out = []
    for r in rois:
        # boxes are in the registered (corrected) frame, i.e. the stack grid
        reg = res.stacks[r["field_id"]].grid.region
        tol = 0.02 * reg.width_um
        if not _inside(r["box_um"], reg, tol):
            out.append(r["roi_id"])
        nb = r["recommended_next_step"]["box_um"]
        if r["recommended_next_step"]["action_id"] != "survey_sufficient" and \
                not _inside(nb, reg, max(tol, nb["width"])):
            out.append(r["roi_id"] + ":next")
    ck.add("ROI boxes inside their field (µm)", not out, f"outside={out}")
    ranks = [r["rank"] for r in rois]
    ck.add("ROI ranks contiguous", ranks == list(range(1, len(ranks) + 1)))
    unc = [r["uncertainty"]["total"] for r in rois]
    ck.add("uncertainties in [0, 1]", all(0 <= u <= 1 for u in unc))
    ck.add("every ROI justified", all(len(r["recommended_next_step"]["justification"]) > 40
                                      for r in rois))
    ck.add("literature attached to ROIs", all(r.get("literature") for r in rois),
           critical=False)
    ck.add("no pipeline errors", not res.errors, "; ".join(res.errors))


def ground_truth(res: SampleResult, gt: dict, ck: Checks) -> dict:
    """Compare recovered corrections with injected metadata errors; BSD accuracy."""
    out = {"registration": {}, "bsd": {}}
    al = res.alignment
    for grp, err in gt.get("injected_registration_errors_um", {}).get(res.sample_type,
                                                                      {}).items():
        cand = []
        if grp in al.field_results:
            cand.append((grp, al.field_results[grp]))
        for (fid, name), r in al.channel_results.items():
            ch = res.sample.fields[fid].channels.get(name)
            if ch is not None and (GROUP_OF.get(ch.modality) == grp or ch.modality.value == grp):
                cand.append((f"{fid}:{name}", r))
        if not cand:
            ck.add(f"GT registration {grp}", False, "no registration result for this group")
            continue
        key, r = max(cand, key=lambda kr: kr[1].confidence)
        sm = r.summary()
        got = sm["correction_um"]
        e = math.hypot(got[0] - err[0], got[1] - err[1])
        px = max(r.grid.dx, r.grid.dy)
        tol = max(REG_TOL_UM, REG_TOL_PX * px)
        out["registration"][grp] = {"result": key, "injected_um": err, "recovered_um": got,
                                    "error_um": round(e, 4), "tolerance_um": round(tol, 4),
                                    "grid_pixel_um": round(px, 4), "method": sm["method"],
                                    "confidence": sm["confidence"]}
        ck.add(f"GT registration {grp} recovered", e <= tol,
               f"injected {err}, recovered {got}, error {e:.3f} µm (tol {tol:.3f})")
    for fid, bm in res.benchmarks.items():
        fc = bm.metrics.get("frankot_chellappa")
        if not fc:
            continue
        out["bsd"][fid] = fc
        ck.add(f"GT BSD height {fid}: Pearson r ≥ {BSD_MIN_PEARSON}",
               fc["pearson_r"] >= BSD_MIN_PEARSON, f"r={fc['pearson_r']:.3f}")
        ck.add(f"GT BSD height {fid}: RMSE/AFM rms ≤ {BSD_MAX_RMSE_REL}",
               fc["rmse_rel"] <= BSD_MAX_RMSE_REL, f"{fc['rmse_rel']:.3f}")
        o = bm.metrics.get("quadrant_orientation", {})
        ck.add(f"GT BSD quadrant orientation {fid}",
               not o.get("swap_xy") and o.get("sign_x", 1) == 1 and o.get("sign_y", 1) == 1,
               str(o))
    return out


def figures(res: SampleResult, out: Path) -> list[str]:
    from src import viz
    paths = []
    st = res.sample_type
    for fid in res.stacks:
        tag = fid.replace("+", "_").replace(" ", "_")
        paths.append(viz.fig_overlay(res, fid, out / f"{st}_{tag}_overlay.png"))
        paths.append(viz.fig_registration_residual(res, fid, out / f"{st}_{tag}_residual.png"))
        p = viz.fig_bsd_vs_afm(res.benchmarks.get(fid), out / f"{st}_{tag}_bsd_vs_afm.png",
                               res.stacks[fid].grid)
        if p:
            paths.append(p)
    return [str(p) for p in paths]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="data", help="dataset root (default: data/)")
    ap.add_argument("--synthetic", action="store_true",
                    help="generate and evaluate synthetic phantoms (ground-truth benchmark)")
    ap.add_argument("--synthetic-dir", default="data/synthetic")
    ap.add_argument("--out", default="reports")
    ap.add_argument("--offline", action="store_true", help="no LLM / MCP calls")
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--samples", nargs="*", help="restrict to these sample types")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    samples, gt, source = {}, {}, "data"
    if not a.synthetic and Path(a.data).is_dir():
        try:
            samples = {k: v for k, v in load_all_samples(a.data).items()
                       if "synthetic" not in str(v.root)}
        except Exception as e:
            print(f"[warn] could not load {a.data}: {e}")
    if not samples:
        source = "synthetic"
        print(f"[info] {'--synthetic' if a.synthetic else 'no datasets under ' + a.data}: "
              f"writing phantoms with injected registration errors to {a.synthetic_dir}")
        write_synthetic_dataset(a.synthetic_dir, seed=a.seed, inject_errors=True)
        gt = json.loads((Path(a.synthetic_dir) / "ground_truth.json").read_text())
        samples = load_all_samples(a.synthetic_dir)
    if a.samples:
        samples = {k: v for k, v in samples.items() if k in a.samples}

    copilot = Copilot(offline=a.offline)
    print(f"[info] co-pilot mode: {copilot.mode}; literature: {copilot.provider.name}")
    summary = {"source": source, "copilot_mode": copilot.mode, "samples": {}}
    all_ok = True
    for st, sample in samples.items():
        t0 = time.perf_counter()
        ck = Checks()
        try:
            res = run_sample(sample)
            files = copilot.write_report(res, out, synthetic=(source == "synthetic"))
            verify(res, files["metrics_dict"], files, ck)
            gt_res = ground_truth(res, gt, ck) if gt else None
            figs = [] if a.no_plots else figures(res, out)
            ck.add("figures written", a.no_plots or len(figs) >= 2 * len(res.stacks),
                   f"{len(figs)} figures")
        except Exception as e:  # a crash is a failed check, not a crashed evaluation
            import traceback
            traceback.print_exc()
            ck.add("pipeline ran", False, f"{type(e).__name__}: {e}")
            summary["samples"][st] = {"passed": False, "checks": ck.items}
            all_ok = False
            continue
        top = res.plan["rois"][:3]
        summary["samples"][st] = {
            "passed": ck.passed, "runtime_s": round(time.perf_counter() - t0, 2),
            "timings_s": res.timings_s, "report": files["report"],
            "metrics": files["metrics"], "figures": figs, "ground_truth": gt_res,
            "bsd": {fid: bm.metrics.get("frankot_chellappa") for fid, bm in
                    res.benchmarks.items() if "frankot_chellappa" in bm.metrics},
            "bsd_held_out": {fid: bm.metrics["held_out_default"] for fid, bm in
                             res.benchmarks.items() if "held_out_default" in bm.metrics},
            "top_recommendations": [
                {"roi_id": r["roi_id"], "type": r["type"],
                 "next": r["recommended_next_step"]["modality"],
                 "box_um": r["recommended_next_step"]["box_um"]} for r in top],
            "checks": ck.items}
        all_ok &= ck.passed
        n_fail = sum(not i["passed"] for i in ck.items)
        print(f"[{'PASS' if ck.passed else 'FAIL'}] {st:8s} {len(ck.items)} checks, "
              f"{n_fail} failed, {summary['samples'][st]['runtime_s']} s -> {files['report']}")
        for i in ck.items:
            if not i["passed"]:
                print(f"        ✗ {i['check']}: {i['detail']}")
        if gt_res:
            for g, v in gt_res["registration"].items():
                print(f"        registration {g}: injected {v['injected_um']} µm, recovered "
                      f"{v['recovered_um']} µm (error {v['error_um']} µm)")
        for fid, v in summary["samples"][st]["bsd"].items():
            print(f"        BSD vs AFM [{fid}]: RMSE {v['rmse_nm']:.2f} nm "
                  f"(AFM rms {v['afm_rms_nm']:.2f}), r {v['pearson_r']:.3f}, "
                  f"SSIM {v['ssim']:.3f}")
        for fid, v in summary["samples"][st]["bsd_held_out"].items():
            if v.get("pearson_r") is not None:
                print(f"        BSD vs AFM [{fid}] held out ({v['method']}, spatial 2-fold, "
                      f"LR/TB mean): RMSE {v['rmse_nm']:.2f} nm (AFM rms "
                      f"{v['afm_rms_nm']:.2f}), r {v['pearson_r']:.3f} "
                      f"(LR {v['r_left_right']:.3f}, TB {v['r_top_bottom']:.3f})")
        for fid, bm in res.benchmarks.items():
            v = bm.metrics.get("z_leak_corrected_cv")
            if v and "z_leak" in bm.metrics:
                print(f"        BSD vs AFM [{fid}] after Z-leak correction (cross-validated): "
                      f"RMSE {v['rmse_nm']:.2f} nm, r {v['pearson_r']:.3f}")
            rg = bm.metrics.get("ridge")
            if rg:
                c = rg["cv_4fold"]
                print(f"        BSD vs AFM [{fid}] ridge residual "
                      f"{'kept' if rg['kept'] else 'not kept'} (4-fold held-out): r "
                      f"{c['base_r']:.3f} -> {c['ridge_r']:.3f}, RMSE {c['base_rmse_nm']:.2f} -> "
                      f"{c['ridge_rmse_nm']:.2f} nm")
    summary["passed"] = all_ok and bool(samples)
    (out / "benchmark_summary.json").write_text(json.dumps(jsonable(summary), indent=2))
    print(f"[{'PASS' if summary['passed'] else 'FAIL'}] summary -> {out / 'benchmark_summary.json'}")
    return 0 if summary["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())

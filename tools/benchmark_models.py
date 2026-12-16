#!/usr/bin/env python
"""Multi-seed accuracy and speed benchmark for the MNCF models.

Writes the synthetic phantoms (brass, PS/LDPE, Nb3Sn) with injected registration
errors for several seeds, runs the full pipeline and scores it against ground truth:

* registration error per modality group (µm), mean and worst case over seeds;
* BSD height vs AFM: Pearson r, RMSE / AFM rms, both in-sample and cross-validated;
* runtime per stage.

    python tools/benchmark_models.py --seeds 0 1 2 3 4 --out bench.json

Use it before and after a model change; compare the two JSON files.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from evaluate import Checks, ground_truth  # noqa: E402
from src.data_loader import load_all_samples  # noqa: E402
from src.pipeline import run_sample  # noqa: E402
from src.synthetic import write_synthetic_dataset  # noqa: E402


def run_seed(seed: int, root: Path, samples: list[str] | None) -> dict:
    d = root / f"seed{seed}"
    write_synthetic_dataset(d, seed=seed, inject_errors=True)
    gt = json.loads((d / "ground_truth.json").read_text())
    out = {}
    for st, sample in load_all_samples(d).items():
        if samples and st not in samples:
            continue
        t0 = time.perf_counter()
        res = run_sample(sample)
        rt = time.perf_counter() - t0
        g = ground_truth(res, gt, Checks())
        bsd = {}
        for fid, bm in res.benchmarks.items():
            if "frankot_chellappa" not in bm.metrics:
                continue
            m = bm.metrics
            bsd[fid] = {k: m[k] for k in ("frankot_chellappa", "poisson", "cross_validated",
                                          "z_leak_corrected", "z_leak_corrected_cv")
                        if k in m}
        out[st] = {"runtime_s": rt, "timings_s": res.timings_s,
                   "registration": {k: v["error_um"] for k, v in g["registration"].items()},
                   "bsd": bsd}
    return out


def aggregate(per_seed: dict) -> dict:
    agg: dict = {}
    for seed, samples in per_seed.items():
        for st, r in samples.items():
            a = agg.setdefault(st, {"registration": {}, "bsd": {}, "runtime_s": []})
            a["runtime_s"].append(r["runtime_s"])
            for g, e in r["registration"].items():
                a["registration"].setdefault(g, []).append(e)
            for fid, b in r["bsd"].items():
                for kind, met in b.items():
                    for key in ("pearson_r", "rmse_rel", "rmse_nm"):
                        if met.get(key) is not None:
                            a["bsd"].setdefault(f"{kind}.{key}", []).append(met[key])
    summ = {}
    for st, a in agg.items():
        s = {"runtime_s_mean": round(float(np.mean(a["runtime_s"])), 2), "registration_um": {},
             "bsd": {}}
        for g, es in a["registration"].items():
            s["registration_um"][g] = {"mean": round(float(np.mean(es)), 4),
                                       "max": round(float(np.max(es)), 4)}
        for k, vs in a["bsd"].items():
            s["bsd"][k] = {"mean": round(float(np.mean(vs)), 4),
                           "worst": round(float(np.min(vs) if "pearson" in k else np.max(vs)), 4)}
        summ[st] = s
    return summ


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2, 3, 4])
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--out", default="benchmark_models.json")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    per_seed = {}
    with tempfile.TemporaryDirectory() as tmp:
        for s in a.seeds:
            per_seed[s] = run_seed(s, Path(tmp), a.samples)
            print(f"seed {s}: " + ", ".join(
                f"{st} reg " + " ".join(f"{g}={e:.3f}" for g, e in r["registration"].items())
                for st, r in per_seed[s].items()), flush=True)
    summ = aggregate(per_seed)
    Path(a.out).write_text(json.dumps({"summary": summ, "per_seed": per_seed}, indent=2,
                                      default=float))
    print(json.dumps(summ, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())

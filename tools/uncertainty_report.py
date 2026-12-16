#!/usr/bin/env python
"""Calibration report for the BSD-height uncertainty (:mod:`src.uncertainty`).

For every field with 4-quadrant BSD and AFM (synthetic phantoms with ground truth, and
the real brass / polymer fields when the data are present) the AFM footprint is split
into two spatial halves. The gain is fitted on half A, the BSD height is predicted on
half B and compared with AFM there. The predicted σ on half B is scored by:

* ``raw``        – ensemble spread σ_ens taken as a Gaussian 1-σ (before calibration);
* ``isotonic``   – σ_ens mapped by a monotone fit on this field's half A (1 feature);
* ``within``     – log-linear map cross-fitted on this field's half A only;
* ``lofo``       – map fitted on every *other* field (leave-one-field-out);
* ``lofamo``     – map fitted on fields of *other* material families only;
* ``prior``      – map fitted on synthetic phantoms only (what ships as DEFAULT_PRIOR);
* ``*+scale``    – the pooled map with its intercept refitted on this field's half A
  (pooled shape, field scale: the default of ``predict_height_uncertainty``).

Outputs (git-ignored): ``reports/uncertainty/summary.json`` and reliability PNGs.
``--docs-figure`` also writes the synthetic-only reliability plot to docs/figures/.

    python tools/uncertainty_report.py                     # synthetic + real
    python tools/uncertainty_report.py --no-real --seeds 0 1 2 --docs-figure
    python tools/uncertainty_report.py --fit-prior         # print DEFAULT_PRIOR
"""

from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.uncertainty import (FEATURES, FIELD_LEVEL, OFFSET,  # noqa: E402
                             HeightUncertaintyCalibrator,
                             _err_against_afm, bsd_height_ensemble, calibration_metrics,
                             cross_fit_samples, isotonic_fit, split_mask, synthetic_case)

FAMILIES = ("brass", "ps_ldpe", "nb3sn")
PROTOCOLS = ("raw", "isotonic", "within", "lofo", "lofo+scale", "lofamo", "prior",
             "prior+scale")


# -----------------------------------------------------------------------------
# cases
# -----------------------------------------------------------------------------

def synthetic_cases(seeds, n):
    for fam in FAMILIES:
        for s in seeds:
            c = synthetic_case(fam, s, n)
            c.update(name=f"syn/{fam}/s{s}", family=fam, real=False, reg_sigma_px=0.6)
            yield c


def real_cases(data_root: Path, cache: Path | None):
    if cache is not None and cache.exists():
        yield from pickle.loads(cache.read_bytes())
        return
    from src.bsd_geometry import _afm_layer, _quads, _to_nm
    from src.data_loader import load_all_samples
    from src.registration import align_sample, build_stack
    from src.uncertainty import _reg_sigma_px

    out = []
    for key, s in load_all_samples(data_root).items():
        al = None
        for fid, f in s.fields.items():
            if f.region is None:
                continue
            al = al or align_sample(s)
            try:
                st = build_stack(al, fid)
            except Exception:  # one bad field must not stop the report
                continue
            q, a = _quads(st), _afm_layer(st)
            if q is None or a is None:
                continue
            z = _to_nm(st, a)
            if np.isfinite(z).sum() < 5000:
                continue
            out.append({"quads": [st.layers[n].astype(np.float32) for n in q],
                        "z_afm": z.astype(float), "dx_nm": st.grid.dx * 1e3,
                        "dy_nm": st.grid.dy * 1e3, "reg_sigma_px": _reg_sigma_px(st, a),
                        "name": f"real/{key}/{fid}", "family": s.sample_type, "real": True})
    if cache is not None:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_bytes(pickle.dumps(out))
    yield from out


# -----------------------------------------------------------------------------
# per-field work
# -----------------------------------------------------------------------------

def process(c, members, n_samples, seed):
    """Half-A ensemble + test errors on half B, and half-A cross-fit samples."""
    z = np.asarray(c["z_afm"], float)
    mask = np.isfinite(z)
    A, B = split_mask(mask)
    kw = dict(n_members=members, reg_sigma_px=c["reg_sigma_px"])
    t0 = time.perf_counter()
    ens = bsd_height_ensemble(c["quads"], c["dx_nm"], c["dy_nm"], z, A, seed=seed, **kw)
    t_ens = time.perf_counter() - t0
    e = _err_against_afm(ens.z_ref_nm, z, B)
    cf = cross_fit_samples(c["quads"], c["dx_nm"], c["dy_nm"], z, A, n_samples=n_samples,
                           seed=seed, group=c["name"], **kw)
    ys, xs = np.nonzero(B)
    box = (slice(ys.min(), ys.max() + 1), slice(xs.min(), xs.max() + 1))
    feats = {k: v[box] for k, v in ens.features.items()}
    keep = B[box] & np.isfinite(e[box])
    zt = np.where(keep, ens.z_ref_nm[box], np.nan)
    za = np.where(keep, z[box], np.nan)
    ok = np.isfinite(zt) & np.isfinite(za)
    r = float(np.corrcoef(zt[ok], za[ok])[0, 1]) if ok.sum() > 10 else None
    return {"name": c["name"], "family": c["family"], "real": c["real"],
            "shape": list(np.shape(z)), "e": np.where(keep, e[box], np.nan),
            "sig_ens": np.where(keep, ens.sigma_ens_nm[box], np.nan), "feats": feats,
            "keep": keep, "cf": cf, "meta": ens.meta, "t_ens_s": t_ens,
            "test_rmse_nm": float(np.sqrt(np.nanmean(e[box][keep] ** 2))),
            "test_afm_rms_nm": float(np.nanstd(z[box][keep])), "test_pearson_r": r}


def _fit(cfs, source, drop=()):
    X = np.concatenate([c["X"] for c in cfs])
    e = np.concatenate([c["e"] for c in cfs])
    off = np.concatenate([c["offset"] for c in cfs])
    # equal total weight per field
    w = np.concatenate([np.full(len(c["e"]), 1.0 / max(len(c["e"]), 1)) for c in cfs])
    return HeightUncertaintyCalibrator(source=source).fit(X, e, off, w, drop=drop)


def evaluate(res, prior_cal, roi_frac=8):
    out = {}
    by_name = {r["name"]: r for r in res}
    for r in res:
        roi_px = max(8, min(r["e"].shape) // roi_frac)
        preds = {}
        preds["raw"] = (r["sig_ens"], 0.9945, 1.96)
        cf = r["cf"]
        # isotonic: E[e^2 | σ_ens] monotone, from half-A cross-fit (σ_ens in field units)
        sig_cf = np.exp(cf["X"][:, FEATURES.index("log_sig_ens")] + cf["offset"])
        iso = isotonic_fit(sig_cf, cf["e"] ** 2)
        s_iso_cf = np.sqrt(np.maximum(iso(sig_cf), 1e-12))
        zc = np.abs(cf["e"]) / s_iso_cf
        preds["isotonic"] = (np.sqrt(np.maximum(iso(r["sig_ens"]), 1e-12)),
                             float(np.quantile(zc, 0.6827)), float(np.quantile(zc, 0.9545)))
        cals = {"within": _fit([cf], "within", drop=FIELD_LEVEL),
                "lofo": _fit([o["cf"] for o in res if o["name"] != r["name"]], "lofo"),
                "lofamo": _fit([o["cf"] for o in res if o["family"] != r["family"]], "lofamo")}
        if prior_cal is not None and r["real"]:
            cals["prior"] = prior_cal
        elif not r["real"]:
            syn_other = [o["cf"] for o in res if not o["real"] and o["name"] != r["name"]]
            cals["prior"] = _fit(syn_other, "prior (synthetic, other seeds)")
        for k in ("lofo", "prior"):
            if k in cals:
                cals[k + "+scale"] = cals[k].rescaled(cf["X"], cf["e"], cf["offset"])
        for k, cal in cals.items():
            preds[k] = (cal.predict_maps(r["feats"]), cal.k68, cal.k95)
        rec = {}
        for k, (s, k68, k95) in preds.items():
            s = np.where(r["keep"], s, np.nan)
            rec[k] = calibration_metrics(s, r["e"], k68=k68, k95=k95, roi_px=roi_px)
            rec[k]["k68"], rec[k]["k95"] = k68, k95
            r.setdefault("pred", {})[k] = s
        out[r["name"]] = rec
    return out, by_name


# -----------------------------------------------------------------------------
# plotting
# -----------------------------------------------------------------------------

def plot(res, metrics, names, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    protos = [p for p in PROTOCOLS if any(p in metrics[n] for n in names)]
    colors = dict(zip(PROTOCOLS, ["#9e9e9e", "#8c6d31", "#3366cc", "#dc3912", "#ff9900",
                                  "#109618", "#990099", "#0099c6"]))
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
    ax = axs[0]
    for p in protos:
        P, O = [], []
        for n in names:
            b = metrics[n].get(p, {}).get("bins")
            sc = next(r["test_rmse_nm"] for r in res if r["name"] == n) or 1.0
            if b:
                P += list(np.array(b["pred_rms"]) / sc)
                O += list(np.array(b["obs_rms"]) / sc)
        if P:
            ax.scatter(P, O, s=12, alpha=0.6, color=colors[p], label=p)
    ax.set_xscale("log")
    ax.set_yscale("log")
    lo = 1e-2
    ax.plot([lo, 1e2], [lo, 1e2], "k--", lw=0.8)
    ax.set_xlabel("predicted RMS error (σ bin) / field RMSE")
    ax.set_ylabel("observed RMS |BSD − AFM| / field RMSE")
    ax.set_title("reliability (10 σ-quantile bins per field)")
    ax.legend(fontsize=8)
    ax = axs[1]
    x = np.arange(len(protos))
    for j, (lvl, key) in enumerate(((0.6827, "coverage_68"), (0.9545, "coverage_95"))):
        vals = [np.mean([metrics[n][p][key] for n in names if p in metrics[n]]) for p in protos]
        ax.bar(x + (j - 0.5) * 0.38, vals, 0.38, color=[colors[p] for p in protos],
               alpha=0.55 + 0.4 * j, edgecolor="k")
        ax.axhline(lvl, color="k", ls="--", lw=0.8)
    ax.set_xticks(x, protos, rotation=20)
    ax.set_ylim(0, 1.05)
    ax.set_title("interval coverage (68 % light, 95 % dark; dashed = target)")
    ax = axs[2]
    for key, mk in (("spearman", "o"), ("ence", "s")):
        vals = [np.mean([metrics[n][p][key] for n in names if p in metrics[n]]) for p in protos]
        ax.plot(x, vals, mk + "-", label={"spearman": "Spearman ρ(σ, |e|) pixel",
                                          "ence": "ENCE (0 = calibrated)"}[key])
    rv = [np.mean([metrics[n][p]["roi"]["spearman"] for n in names
                   if p in metrics[n] and "roi" in metrics[n][p]] or [np.nan]) for p in protos]
    ax.plot(x, rv, "^-", label="Spearman ρ per ROI tile")
    ax.set_xticks(x, protos, rotation=20)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_ylim(-0.2, max(1.2, np.nanmax(rv) + 0.1) if np.isfinite(rv).any() else 1.2)
    ax.legend(fontsize=8)
    ax.set_title("ranking and calibration error (mean over fields)")
    fig.suptitle(title)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)


# -----------------------------------------------------------------------------

def _agg(metrics, names, p):
    keys = ("rmse_over_rms_sigma", "ence", "coverage_68", "coverage_95", "spearman")
    rows = [metrics[n][p] for n in names if p in metrics[n]]
    if not rows:
        return None
    d = {k: round(float(np.mean([r[k] for r in rows])), 4) for k in keys}
    roi = [r["roi"] for r in rows if "roi" in r]
    if roi:
        d["roi_spearman"] = round(float(np.mean([x["spearman"] for x in roi])), 4)
        d["roi_ence"] = round(float(np.mean([x["ence"] for x in roi])), 4)
        d["roi_within_factor_2"] = round(float(np.mean([x["within_factor_2"] for x in roi])), 4)
    d["n_fields"] = len(rows)
    return d


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2, 3])
    ap.add_argument("--n", type=int, default=192, help="synthetic field size (px)")
    ap.add_argument("--members", type=int, default=12)
    ap.add_argument("--samples", type=int, default=20000, help="cross-fit pixels per field")
    ap.add_argument("--data", default=None, help="real data root (default: data/real)")
    ap.add_argument("--no-real", action="store_true")
    ap.add_argument("--cache", default="reports/uncertainty/real_cache.pkl",
                    help="git-ignored cache of the aligned real fields ('' to disable)")
    ap.add_argument("--out", default="reports/uncertainty")
    ap.add_argument("--docs-figure", action="store_true",
                    help="also write the synthetic-only plot to docs/figures/")
    ap.add_argument("--fit-prior", action="store_true",
                    help="print the synthetic prior map (DEFAULT_PRIOR) and exit")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    res = []
    for c in synthetic_cases(args.seeds, args.n):
        res.append(process(c, args.members, args.samples, seed=0))
        print(f"{c['name']:24s} r={res[-1]['test_pearson_r']:.3f} "
              f"ens {res[-1]['t_ens_s']:.2f} s", flush=True)
    if args.fit_prior:
        cal = _fit([r["cf"] for r in res], "synthetic phantoms, seeds "
                   + ",".join(map(str, args.seeds)))
        print(json.dumps(cal.to_dict(), indent=1))
        return 0
    prior_cal = _fit([r["cf"] for r in res], "synthetic prior")
    if not args.no_real:
        root = Path(args.data) if args.data else next(
            (p for p in (ROOT / "data/real", ROOT / "data/data/real") if p.exists()), None)
        if root is None or not root.exists():
            print("no real data found: synthetic only")
        else:
            cache = (ROOT / args.cache) if args.cache else None
            for c in real_cases(root, cache):
                res.append(process(c, args.members, args.samples, seed=0))
                print(f"{c['name']:36s} r={res[-1]['test_pearson_r']:.3f} "
                      f"ens {res[-1]['t_ens_s']:.2f} s  ({c['quads'][0].shape})", flush=True)
    metrics, _ = evaluate(res, prior_cal)

    syn = [r["name"] for r in res if not r["real"]]
    real = [r["name"] for r in res if r["real"]]
    summary = {"protocol": __doc__.split("\n\n")[1], "members": args.members,
               "synthetic_seeds": args.seeds, "synthetic_px": args.n,
               "aggregate": {"synthetic": {p: _agg(metrics, syn, p) for p in PROTOCOLS},
                             "real": {p: _agg(metrics, real, p) for p in PROTOCOLS}},
               "per_family_synthetic": {f: {p: _agg(metrics, [n for n in syn if f"/{f}/" in n],
                                                    p) for p in PROTOCOLS} for f in FAMILIES},
               "fields": {r["name"]: {"test_pearson_r": r["test_pearson_r"],
                                      "test_rmse_nm": r["test_rmse_nm"],
                                      "test_afm_rms_nm": r["test_afm_rms_nm"],
                                      "ensemble_runtime_s": round(r["t_ens_s"], 3),
                                      "shape": r["shape"],
                                      "ensemble": {k: v for k, v in r["meta"].items()
                                                   if k != "quadrant_noise"},
                                      "metrics": metrics[r["name"]]} for r in res},
               "prior_calibrator": prior_cal.to_dict(),
               "runtime_total_s": round(time.perf_counter() - t0, 1)}
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    plot(res, metrics, syn, out / "reliability_synthetic.png",
         "BSD height σ, synthetic phantoms (test = held-out AFM half)")
    if real:
        plot(res, metrics, real, out / "reliability_real.png",
             "BSD height σ, real fields (test = held-out AFM half)")
    if args.docs_figure:
        plot(res, metrics, syn, ROOT / "docs/figures/uncertainty_reliability_synthetic.png",
             "BSD height σ, synthetic phantoms (test = held-out AFM half)")
    for grp, names in (("synthetic", syn), ("real", real)):
        if not names:
            continue
        print(f"\n{grp}: {len(names)} fields   (cov68/cov95 target 0.68/0.95, ratio target 1)")
        print(f"{'protocol':10s} {'RMSE/RMSσ':>9s} {'ENCE':>6s} {'cov68':>6s} {'cov95':>6s} "
              f"{'ρ_pix':>6s} {'ρ_roi':>6s}")
        for p in PROTOCOLS:
            a = summary["aggregate"][grp][p]
            if a:
                print(f"{p:10s} {a['rmse_over_rms_sigma']:9.3f} {a['ence']:6.3f} "
                      f"{a['coverage_68']:6.3f} {a['coverage_95']:6.3f} {a['spearman']:6.3f} "
                      f"{a.get('roi_spearman', float('nan')):6.3f}")
    for n in real:
        print(n, {p: {k: round(metrics[n][p][k], 3) for k in
                      ("rmse_over_rms_sigma", "coverage_68", "coverage_95", "spearman")}
                  for p in metrics[n]})
    print(f"\nwrote {out / 'summary.json'} ({summary['runtime_total_s']} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

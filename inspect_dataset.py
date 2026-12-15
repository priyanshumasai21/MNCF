#!/usr/bin/env python
"""Inspect correlative microscopy datasets before running the pipeline.

Prints, per sample: the field hierarchy (e.g. 700 µm overview -> 60 µm correlated
-> 20 µm nested AFM), every channel with shape / dtype / units / pixel size /
physical bounding box, EDS energy calibration, expected-but-missing and optional
channels, and every assumption the loader had to make.

Examples
--------
    python inspect_dataset.py data/                      # all samples found under data/
    python inspect_dataset.py data/Nb3Sn --sample nb3sn  # one sample, forced type
    python inspect_dataset.py data/ --stats --json reports/inspection.json
    python inspect_dataset.py --demo                     # synthetic demo datasets
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

from src.data_loader import (SAMPLE_SPECS, CorrelativeSample, discover_samples, load_sample)
from src.fusionscope_package import (discover_package_samples, is_package_sample,
                                     load_package_sample)


def _fmt_shape(c) -> str:
    return "x".join(str(s) for s in c.shape) if c.shape else "?"


def _fmt_px(c) -> str:
    if not c.pixel_size_um:
        return "-"
    dx, dy = c.pixel_size_um
    if max(dx, dy) < 1:
        return f"{dx * 1e3:.4g}x{dy * 1e3:.4g} nm" if abs(dx - dy) > 1e-9 * dx \
            else f"{dx * 1e3:.4g} nm"
    return f"{dx:.4g}x{dy:.4g} µm" if abs(dx - dy) > 1e-9 * dx else f"{dx:.4g} µm"


def _fmt_box(c) -> str:
    r = c.region
    if r is None:
        return "-" if c.kind == "spectrum" else "NO CALIBRATION"
    tag = "" if r.absolute else " (local)"
    return f"x[{r.x_um:.6g}, {r.x_max_um:.6g}] y[{r.y_um:.6g}, {r.y_max_um:.6g}]{tag}"


def _table(rows: list[list[str]], header: list[str]) -> str:
    widths = [max(len(str(x)) for x in col) for col in zip(header, *rows)]
    line = "  ".join(h.ljust(w) for h, w in zip(header, widths))
    out = [line, "  ".join("-" * w for w in widths)]
    out += ["  ".join(str(x).ljust(w) for x, w in zip(r, widths)) for r in rows]
    return "\n".join(out)


def print_sample(s: CorrelativeSample, stats: bool = False, verbose: bool = False) -> None:
    bar = "=" * 100
    print(bar)
    print(f"SAMPLE  {s.display_name}   [type={s.sample_type}, id={s.sample_id}]")
    print(f"root    {s.root}")
    print(f"        {len(s.fields)} field(s), {len(s.channels())} channel(s)")
    print(bar)
    print("\nField hierarchy:")
    for line in s.hierarchy_lines():
        print("  " + line)

    for fid in sorted(s.fields, key=lambda k: -(s.fields[k].size_um or 0)):
        f = s.fields[fid]
        print(f"\n[{fid}]  role={f.role or '-'}", end="")
        if f.region:
            r = f.region
            print(f"  region x[{r.x_um:.6g}, {r.x_max_um:.6g}] y[{r.y_um:.6g}, {r.y_max_um:.6g}] µm"
                  f" ({r.width_um:.4g} x {r.height_um:.4g} µm, frame={r.frame}, from {r.source})",
                  end="")
            if f.region_spread_um:
                print(f"  channel spread ≤ {f.region_spread_um:.3g} µm", end="")
        print()
        rows = []
        for name in sorted(f.channels):
            c = f.channels[name]
            extra = ""
            if c.energy_axis_keV is not None:
                e = c.energy_axis_keV
                extra = f"E {e[0]:.3g}-{e[-1]:.4g} keV ({(e[1] - e[0]) * 1e3:.3g} eV/ch)"
            elif c.element:
                extra = f"{c.element} {c.xray_line or ''}".strip()
            if c.preview_path:
                extra += (" | " if extra else "") + "preview"
            if c.is_preview:
                extra += (" | " if extra else "") + "PREVIEW-ONLY"
            row = [name, c.modality.value, c.kind, _fmt_shape(c), c.dtype or "?",
                   c.units or "??", _fmt_px(c), _fmt_box(c), extra]
            if stats:
                d = c.describe(stats=True)["stats"]
                if d["min"] is None:
                    row.append("all non-finite")
                else:
                    row.append(f"[{d['min']:.4g}, {d['max']:.4g}] μ={d['mean']:.4g}"
                               + (f" nan={d['nonfinite_fraction']:.1%}"
                                  if d["nonfinite_fraction"] else ""))
                c.unload()
            rows.append(row)
        header = ["channel", "mod", "kind", "shape", "dtype", "units", "pixel", "bbox (µm)", "info"]
        if stats:
            header.append("range")
        print(_table(rows, header))
        if verbose:
            for name in sorted(f.channels):
                c = f.channels[name]
                src = c.source.relative_to(s.root) if c.source.is_relative_to(s.root) else c.source
                print(f"    {name}: {src}{'::' + c.member if c.member else ''}")
                for n in c.notes:
                    print(f"        - {n}")

    comp = s.check_completeness()
    if comp:
        print("\nCompleteness vs. challenge description:")
        for role, rep in comp.items():
            if role == "_unassigned_fields":
                print(f"  ! fields not matched to any expected role: {rep['fields']}")
                continue
            ok = "OK " if not rep["missing_expected"] else "!! "
            print(f"  {ok}{role:18s} fields={rep['fields'] or 'NONE FOUND'}")
            if rep["missing_expected"]:
                print(f"       missing expected: {rep['missing_expected']}")
            if rep["derivable_from_EDS_SI"]:
                print(f"       (derivable from EDS_SI: {rep['derivable_from_EDS_SI']})")
            if rep["missing_optional"]:
                print(f"       optional, absent: {rep['missing_optional']}")

    notes = sorted({n for c in s.channels() for n in c.notes})
    if notes and not verbose:
        print("\nLoader assumptions (use --verbose for per-channel detail):")
        for n in notes:
            print(f"  - {n}")
    if s.warnings:
        print("\nWarnings:")
        for w in s.warnings:
            print(f"  ! {w}")
    if s.unsupported_files:
        print("\nUnsupported / unreadable files:")
        for p in s.unsupported_files:
            print(f"  ? {p}")
    print()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Inspect correlative microscopy datasets.")
    ap.add_argument("path", nargs="?", help="dataset root or a single sample folder")
    ap.add_argument("--sample", choices=sorted(SAMPLE_SPECS), help="force sample type "
                    "(path is then treated as one sample folder)")
    ap.add_argument("--stats", action="store_true", help="load arrays and print value ranges")
    ap.add_argument("--json", type=Path, help="write machine-readable summary to this file")
    ap.add_argument("--verbose", "-v", action="store_true", help="per-channel source + notes")
    ap.add_argument("--demo", action="store_true", help="generate and inspect synthetic data")
    a = ap.parse_args(argv)

    if a.demo:
        from src.synthetic import write_synthetic_dataset
        root = Path(tempfile.mkdtemp(prefix="mncf_demo_"))
        write_synthetic_dataset(root)
        a.path = str(root)
        print(f"(synthetic demo data written to {root})\n")
    if not a.path:
        ap.error("path is required (or use --demo)")

    root = Path(a.path)
    if a.sample:
        targets = {a.sample: root}
    else:
        targets = {**discover_samples(root), **discover_package_samples(root)}
        if not targets:
            print(f"No recognised sample folders under {root}. Loading it as one sample of "
                  "unknown type; pass --sample brass|ps_ldpe|nb3sn to enable checks.\n")
            targets = {"unknown": root}

    summaries = {}
    for st, p in targets.items():
        if is_package_sample(p):
            s = load_package_sample(p)
        else:
            s = load_sample(p, sample_type=None if st == "unknown" else st)
        print_sample(s, stats=a.stats, verbose=a.verbose)
        summaries[s.sample_id] = s.summary(stats=a.stats)
    if a.json:
        a.json.parent.mkdir(parents=True, exist_ok=True)
        a.json.write_text(json.dumps(summaries, indent=2, default=str, ensure_ascii=False),
                          encoding="utf-8")
        print(f"summary written to {a.json}")
    missing = any(rep.get("missing_expected") for s in summaries.values()
                  for rep in s["completeness"].values())
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())

"""Export the aligned BSD-quadrant / AFM fields of the real package to .npz.

Each correlated field with four BSD quadrants and AFM overlap is registered with the
repository pipeline (``align_sample`` + ``build_stack``) and written as one .npz with
the four quadrants, the AFM height in nm, the validity mask and the pixel size.

    python tools/extract_height_fields.py <package_root> <out_dir>
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.bsd_geometry import _afm_layer, _quads, _to_nm  # noqa: E402
from src.fusionscope_package import discover_package_samples, load_package_sample  # noqa: E402
from src.registration import align_sample, build_stack  # noqa: E402


def main(root: str, out: str) -> None:
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    out_dir = Path(out)
    out_dir.mkdir(parents=True, exist_ok=True)
    for st, d in discover_package_samples(root).items():
        sample = load_package_sample(d)
        al = align_sample(sample)
        for fid, f in sample.fields.items():
            if f.region is None:
                continue
            try:
                stack = build_stack(al, fid)
            except Exception as e:  # report and keep going
                print(f"[skip] {st}/{fid}: {e}")
                continue
            q, afm = _quads(stack), _afm_layer(stack)
            if q is None or afm is None:
                print(f"[skip] {st}/{fid}: quadrants {q is not None}, AFM {afm is not None}")
                continue
            quads = np.stack([stack.layers[n] for n in q]).astype(np.float32)
            z = _to_nm(stack, afm).astype(np.float32)
            mask = np.isfinite(z) & np.all(np.isfinite(quads), 0)
            p = out_dir / f"{st}_{fid}.npz"
            np.savez_compressed(p, quads=quads, afm_nm=z, mask=mask,
                                dx_nm=stack.grid.dx * 1e3, dy_nm=stack.grid.dy * 1e3)
            print(f"[ok] {p.name}: {quads.shape[1:]} px, {stack.grid.dx * 1e3:.1f} nm/px, "
                  f"AFM overlap {mask.mean():.0%}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

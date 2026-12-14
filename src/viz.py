"""Shared colours and static (matplotlib) figures for ``evaluate.py``.

The palette is the validated reference instance from the dataviz guidelines:
* a one-hue blue ramp for magnitudes,
* blue↔red with a gray midpoint for signed residuals,
* categorical slots in fixed order, at most 3 per plot.

Micrographs (SE, BSD) keep the conventional gray ramp.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

SURFACE = "#ffffff"
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e5e5e5"
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SEQ = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
       "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
DIV = ["#0e3d7e", "#1b64be", "#338ced", "#84b9f3", "#efefef", "#f7a3a3", "#f07374", "#ec4647",
       "#b02a2b"]
#: class map: agree / Z-biased / AFM needed (3 categorical slots), no data = surface
CLASS_COLORS = {0: CAT[0], 1: CAT[1], 2: CAT[2], -1: SURFACE}
CLASS_SHORT = {0: "agree", 1: "Z-biased", 2: "AFM needed", -1: "no data"}
ACTION_COLORS = {"zoom_bsd": CAT[0], "point_eds": CAT[1], "eds_map": CAT[2], "afm": CAT[3],
                 "fire": CAT[6], "survey_sufficient": TEXT_2}


def plotly_scale(colors: list[str]) -> list[list]:
    n = len(colors) - 1
    return [[i / n, c] for i, c in enumerate(colors)]


def _mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, ListedColormap
    plt.rcParams.update({"figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                         "axes.edgecolor": "#bdbdbd", "axes.labelcolor": TEXT,
                         "xtick.color": TEXT_2, "ytick.color": TEXT_2, "text.color": TEXT,
                         "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold"})
    seq = LinearSegmentedColormap.from_list("mncf_seq", SEQ)
    div = LinearSegmentedColormap.from_list("mncf_div", DIV)
    cls = ListedColormap([CLASS_COLORS[k] for k in (-1, 0, 1, 2)])
    return plt, seq, div, cls


def _extent(grid):
    r = grid.region
    return (r.x_um, r.x_um + r.width_um, r.y_um + r.height_um, r.y_um)  # y down the rows


def _reference_layer(stack) -> str | None:
    for n in ("SE", "BSD_sum", "BSD_composition", "AFM_height", "contact_height"):
        if n in stack.layers:
            return n
    return next(iter(stack.layers), None)


def _bsd_sum(stack):
    q = [stack.layers.get(f"BSD_Q{i}") for i in range(1, 5)]
    if all(a is not None for a in q):
        return sum(q)
    return None


def _robust(a):
    v = a[np.isfinite(a)]
    if v.size == 0:
        return 0.0, 1.0
    return float(np.percentile(v, 1)), float(np.percentile(v, 99))


def fig_overlay(res, field_id: str, path: str | Path, overlay: str | None = None) -> Path:
    """Reference micrograph + one co-registered overlay + ranked ROI boxes (µm axes)."""
    plt, seq, _, _ = _mpl()
    from matplotlib.patches import Rectangle
    st = res.stacks[field_id]
    ref = _reference_layer(st)
    ext = _extent(st.grid)
    fig, ax = plt.subplots(figsize=(6.4, 5.6), dpi=150)
    if ref:
        lo, hi = _robust(st.layers[ref])
        ax.imshow(st.layers[ref], cmap="gray", vmin=lo, vmax=hi, extent=ext,
                  interpolation="nearest")
    if overlay is None:
        overlay = next((n for n in sorted(st.layers) if n.startswith("EDS_")
                        and n != "EDS_total" and "@" not in n), None) or \
            next((n for n in ("AFM_height", "FIRE_modulus") if n in st.layers and n != ref), None)
    if overlay:
        lo, hi = _robust(st.layers[overlay])
        im = ax.imshow(st.layers[overlay], cmap=seq, vmin=lo, vmax=hi, alpha=0.45, extent=ext,
                       interpolation="nearest")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        cb.set_label(f"{overlay} ({st.units.get(overlay) or 'a.u.'})", color=TEXT_2)
    used = set()
    for r in res.plan["rois"]:
        if r["field_id"] != field_id:
            continue
        b = r["box_um"]
        aid = r["recommended_next_step"]["action_id"]
        col = ACTION_COLORS.get(aid, TEXT_2)
        ax.add_patch(Rectangle((b["x"], b["y"]), b["width"], b["height"], fill=False, lw=2,
                               ec=col, label=None if aid in used else
                               r["recommended_next_step"]["modality"].split(" (")[0]))
        used.add(aid)
        nb = r["recommended_next_step"]["box_um"]
        ax.plot(nb["x"] + nb["width"] / 2, nb["y"] + nb["height"] / 2, marker="+", ms=8,
                mew=2, color=col)
        ax.text(b["x"], b["y"], f" {r['rank']}", color=TEXT, fontsize=8, va="bottom",
                bbox={"fc": SURFACE, "ec": "none", "alpha": 0.8, "pad": 1})
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_xlabel("x (µm, stage frame)")
    ax.set_ylabel("y (µm, rows downward)")
    ax.set_title(f"{res.sample_type} · {field_id}: {ref} + {overlay or 'no overlay'}, ranked ROIs",
                 loc="left")
    if used:
        ax.legend(loc="upper right", fontsize=7, frameon=True, framealpha=0.9,
                  title="next measurement", title_fontsize=7)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return Path(path)


def fig_registration_residual(res, field_id: str, path: str | Path) -> Path:
    plt, seq, _, _ = _mpl()
    st = res.stacks[field_id]
    fig, ax = plt.subplots(figsize=(5.6, 4.6), dpi=150)
    r = st.residual_um
    hi = float(np.nanpercentile(r, 99)) if np.isfinite(r).any() else 1.0
    im = ax.imshow(r, cmap=seq, vmin=0, vmax=max(hi, 1e-3), extent=_extent(st.grid),
                   interpolation="nearest")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("registration residual (µm)", color=TEXT_2)
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    med = float(np.nanmedian(r)) if np.isfinite(r).any() else float("nan")
    ax.set_title(f"{res.sample_type} · {field_id}: residual map (median {med:.3g} µm)", loc="left")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return Path(path)


def fig_bsd_vs_afm(bm, path: str | Path, grid=None) -> Path | None:
    if bm is None or bm.z_afm_nm is None or bm.z_bsd_nm is None:
        return None
    plt, seq, div, cls = _mpl()
    ext = _extent(grid) if grid is not None else None
    from .bsd_geometry import plane_level
    m = np.isfinite(bm.z_afm_nm) & np.isfinite(bm.z_bsd_nm)
    za, zb = plane_level(bm.z_afm_nm, m), plane_level(bm.z_bsd_nm, m)
    za[~m], zb[~m] = np.nan, np.nan
    lo, hi = _robust(za)
    fig, axs = plt.subplots(1, 4, figsize=(15, 4.0), dpi=150)
    for ax, z, t in ((axs[0], za, "AFM height"), (axs[1], zb, "BSD height (Frankot-Chellappa)")):
        im = ax.imshow(z, cmap=seq, vmin=lo, vmax=hi, extent=ext, interpolation="nearest")
        ax.set_title(t, loc="left")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02).set_label("nm", color=TEXT_2)
    r = bm.residual.get("residual_nm")
    if r is not None:
        v = float(np.nanpercentile(np.abs(r), 99)) or 1.0
        im = axs[2].imshow(r, cmap=div, vmin=-v, vmax=v, extent=ext, interpolation="nearest")
        axs[2].set_title("residual z_BSD − z_AFM", loc="left")
        fig.colorbar(im, ax=axs[2], fraction=0.046, pad=0.02).set_label("nm", color=TEXT_2)
        c = bm.residual["class_map"].astype(float)
        axs[3].imshow(c, cmap=cls, vmin=-1.5, vmax=2.5, extent=ext, interpolation="nearest")
        axs[3].set_title("geometry vs composition", loc="left")
        from matplotlib.patches import Patch
        fr = bm.residual.get("fractions", {})
        from .bsd_geometry import CLASS_LABELS
        axs[3].legend(handles=[Patch(fc=CLASS_COLORS[k], ec="#bdbdbd",
                                     label=f"{CLASS_SHORT[k]} {fr.get(CLASS_LABELS[k], 0):.0%}")
                               for k in (0, 1, 2)], loc="lower left", fontsize=7, framealpha=0.9)
    for ax in axs:
        ax.set_xlabel("x (µm)")
    axs[0].set_ylabel("y (µm)")
    fc = bm.metrics.get("frankot_chellappa", {})
    fig.suptitle(f"{bm.field_id}: RMSE {fc.get('rmse_nm', float('nan')):.2f} nm "
                 f"(AFM rms {fc.get('afm_rms_nm', float('nan')):.2f} nm) · Pearson r "
                 f"{fc.get('pearson_r', float('nan')):.3f} · SSIM {fc.get('ssim', float('nan')):.3f}",
                 x=0.01, ha="left", fontsize=10, color=TEXT)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return Path(path)

"""Find It, Measure It: interactive dashboard (Streamlit + Plotly).

    streamlit run app.py                 # uses data/ if present, else synthetic phantoms

Tabs: Correlative Layer Explorer · BSD vs AFM Benchmark · AI Measurement Planner · Report
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from src.agent_copilot import Copilot
from src.bsd_geometry import CLASS_LABELS, plane_level
from src.data_loader import load_all_samples
from src.pipeline import jsonable, run_sample
from src.synthetic import write_synthetic_dataset
from src.viz import (ACTION_COLORS, CAT, CLASS_COLORS, CLASS_SHORT, DIV, SEQ, TEXT, TEXT_2,
                     plotly_scale)

warnings.filterwarnings("ignore", category=RuntimeWarning)
st.set_page_config(page_title="Find It, Measure It · correlative microscopy", layout="wide")

SYN_DIR = Path("data/synthetic")
GRAY = [[0, "#000000"], [1, "#ffffff"]]
LAYOUT = dict(template="plotly_white", font=dict(color=TEXT, size=12),
              margin=dict(l=10, r=10, t=40, b=10), hoverlabel=dict(bgcolor="white"))


# --------------------------------------------------------------------------- data
@st.cache_resource(show_spinner="Loading data and running the pipeline …")
def load_results(root: str, synthetic: bool) -> dict:
    if synthetic:
        write_synthetic_dataset(root, inject_errors=True)
    samples = load_all_samples(root)
    if not synthetic:
        samples = {k: v for k, v in samples.items() if "synthetic" not in str(v.root)}
    return {k: run_sample(s) for k, s in samples.items()}


def _cmap_for(name: str, units: str | None):
    if name.startswith("EDS") or name.startswith("FIRE") or "height" in name:
        return plotly_scale(SEQ)
    return GRAY


def _robust(a):
    v = a[np.isfinite(a)]
    return (float(np.percentile(v, 1)), float(np.percentile(v, 99))) if v.size else (0.0, 1.0)


def _axes(fig, grid, row=None, col=None):
    kw = {} if row is None else {"row": row, "col": col}
    fig.update_xaxes(title_text="x (µm)", constrain="domain", **kw)
    fig.update_yaxes(title_text="y (µm)", autorange="reversed", scaleanchor="x" if row is None
                     else None, **kw)


def heat(a, grid, name, cs, zmin=None, zmax=None, opacity=1.0, units="", showscale=True,
         colorbar_x=None):
    lo, hi = _robust(a)
    return go.Heatmap(z=a, x=grid.xs, y=grid.ys, colorscale=cs, opacity=opacity, name=name,
                      zmin=lo if zmin is None else zmin, zmax=hi if zmax is None else zmax,
                      showscale=showscale,
                      colorbar=dict(title=dict(text=f"{name}<br>{units or 'a.u.'}", side="top",
                                               font=dict(size=11)),
                                    x=colorbar_x, len=0.75, thickness=10),
                      hovertemplate=f"x %{{x:.3f}} µm<br>y %{{y:.3f}} µm<br>{name} %{{z:.4g}} "
                                    f"{units or ''}<extra></extra>")


def roi_shapes(rois, field_id, highlight=None):
    shapes = []
    for r in rois:
        if r["field_id"] != field_id:
            continue
        b = r["box_um"]
        col = ACTION_COLORS.get(r["recommended_next_step"]["action_id"], TEXT_2)
        shapes.append(dict(type="rect", x0=b["x"], y0=b["y"], x1=b["x"] + b["width"],
                           y1=b["y"] + b["height"], line=dict(color=col,
                           width=4 if r["roi_id"] == highlight else 2)))
    return shapes


# --------------------------------------------------------------------------- sidebar
st.sidebar.title("Find It, Measure It")
st.sidebar.caption("AI-guided correlative microscopy · Challenge 1.22")
data_root = st.sidebar.text_input("Dataset root", "data")
have_real = Path(data_root).is_dir() and any(
    p.is_dir() and p.name != "synthetic" for p in Path(data_root).iterdir())
use_syn = st.sidebar.toggle("Synthetic demo data", value=not have_real,
                            help="Phantoms with known ground truth and injected stage errors")
results = load_results(str(SYN_DIR) if use_syn else data_root, use_syn)
if not results:
    st.error(f"No recognised samples under `{data_root}`. Enable the synthetic demo or see "
             "data/README.md.")
    st.stop()
names = {"brass": "Cu-Zn brass", "ps_ldpe": "PS/LDPE polymer blend", "nb3sn": "Nb3Sn wire"}
order = [k for k in names if k in results] + [k for k in results if k not in names]
sample_key = st.sidebar.radio("Sample", order, format_func=lambda k: names.get(k, k))
res = results[sample_key]
fields = list(res.stacks)
field_id = st.sidebar.selectbox("Field of view", fields,
                                format_func=lambda f: f"{f} ({res.stacks[f].grid.region.width_um:.0f} µm)")
stack = res.stacks[field_id]
st.sidebar.markdown("**Hierarchy**")
st.sidebar.code("\n".join(res.sample.hierarchy_lines()), language=None)
st.sidebar.caption(f"Runtime: " + ", ".join(f"{k} {v:.2f} s" for k, v in res.timings_s.items()))

st.title(f"{names.get(sample_key, sample_key)}")
if use_syn:
    st.caption("Synthetic phantoms. The numbers show the method works, not how the instrument "
               "performs.")

tab_ex, tab_bsd, tab_plan, tab_rep = st.tabs(
    ["Correlative Layer Explorer", "BSD vs AFM Benchmark", "AI Measurement Planner", "Report"])

# --------------------------------------------------------------------------- explorer
with tab_ex:
    layers = sorted(stack.layers)
    base_default = next((n for n in ("SE", "BSD_composition", "AFM_height") if n in layers),
                        layers[0])
    c1, c2 = st.columns([1, 3])
    with c1:
        base = st.selectbox("Base layer", layers, index=layers.index(base_default))
        overlay_opts = [n for n in layers if n != base]
        eds_ov = sorted((n for n in overlay_opts if n.startswith("EDS_") and n != "EDS_total"),
                        key=lambda n: stack.layer_pixel_um.get(n, 1e9))  # finest first
        default_ov = eds_ov[:1] or overlay_opts[:1]
        overlays = st.multiselect("Overlays (max 3)", overlay_opts, default=default_ov,
                                  max_selections=3)
        opac = {n: st.slider(f"Opacity · {n}", 0.0, 1.0, 0.5, 0.05, key=f"op_{n}")
                for n in overlays}
        show_rois = st.checkbox("Show planned ROIs", True)
        show_res = st.checkbox("Registration residual instead of base", False)
    with c2:
        fig = go.Figure()
        g = stack.grid
        if show_res:
            fig.add_trace(heat(stack.residual_um, g, "residual", plotly_scale(SEQ), zmin=0,
                               units="µm", colorbar_x=1.0))
        else:
            fig.add_trace(heat(stack.layers[base], g, base, _cmap_for(base, None),
                               units=stack.units.get(base), colorbar_x=1.0))
        for i, n in enumerate(overlays):
            fig.add_trace(heat(stack.layers[n], g, n, _cmap_for(n, None), opacity=opac[n],
                               units=stack.units.get(n), colorbar_x=1.0 + 0.13 * (i + 1)))
        if show_rois:
            fig.update_layout(shapes=roi_shapes(res.plan["rois"], field_id))
        fig.update_layout(height=640, title=f"{field_id}: registered layers on a "
                          f"{g.dx:.3g} µm grid", **LAYOUT)
        _axes(fig, g)
        st.plotly_chart(fig, width="stretch")
    st.subheader("Registration quality")
    rows = []
    for (fid, name), r in sorted(res.alignment.channel_results.items()):
        sm = r.summary()
        rows.append({"field": fid, "channel": name, "fixed": sm["fixed"], "method": sm["method"],
                     "Δx (µm)": sm["correction_um"][0], "Δy (µm)": sm["correction_um"][1],
                     "rotation (°)": sm["rotation_deg"], "residual (µm)": sm["residual_rms_um"],
                     "PSR": sm.get("psr"), "confidence": sm["confidence"]})
    for fid, r in sorted(res.alignment.field_results.items()):
        sm = r.summary()
        rows.append({"field": fid, "channel": "field → parent", "fixed": sm["fixed"],
                     "method": sm["method"], "Δx (µm)": sm["correction_um"][0],
                     "Δy (µm)": sm["correction_um"][1], "rotation (°)": sm["rotation_deg"],
                     "residual (µm)": sm["residual_rms_um"], "PSR": sm.get("psr"),
                     "confidence": sm["confidence"]})
    st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True,
                 column_config={"confidence": st.column_config.ProgressColumn(
                     "confidence", min_value=0.0, max_value=1.0, format="%.2f")})
    gt_path = SYN_DIR / "ground_truth.json"
    if use_syn and gt_path.exists():
        gt = json.loads(gt_path.read_text())["injected_registration_errors_um"].get(sample_key)
        if gt:
            st.caption("Injected stage-metadata errors (ground truth): " +
                       ", ".join(f"{k}: ({v[0]:+.2f}, {v[1]:+.2f}) µm" for k, v in gt.items()))

# --------------------------------------------------------------------------- BSD vs AFM
with tab_bsd:
    bm_fields = [f for f, b in res.benchmarks.items() if b.z_afm_nm is not None
                 and b.z_bsd_nm is not None]
    if not bm_fields:
        st.info("No field in this sample has both 4-quadrant BSD and AFM. "
                + " ".join(f"`{f}`: {b.status}." for f, b in res.benchmarks.items()))
    else:
        bf = st.selectbox("Benchmark field", bm_fields,
                          index=bm_fields.index(field_id) if field_id in bm_fields else 0)
        bm = res.benchmarks[bf]
        g = res.stacks[bf].grid
        integ = st.radio("Integrator", ["Frankot-Chellappa", "Poisson (DCT)"], horizontal=True)
        zb_raw = bm.z_bsd_nm if integ.startswith("Frankot") else bm.z_bsd_poisson_nm
        key = "frankot_chellappa" if integ.startswith("Frankot") else "poisson"
        mt = bm.metrics[key]
        m = np.isfinite(bm.z_afm_nm) & np.isfinite(zb_raw)
        za, zb = plane_level(bm.z_afm_nm, m), plane_level(zb_raw, m)
        za[~m], zb[~m] = np.nan, np.nan
        fr = bm.residual.get("fractions", {})
        k = st.columns(5)
        k[0].metric("Height RMSE", f"{mt['rmse_nm']:.2f} nm",
                    help=f"AFM rms {mt['afm_rms_nm']:.2f} nm; plane-levelled")
        k[1].metric("RMSE / AFM rms", f"{mt['rmse_rel']:.2f}")
        k[2].metric("Pearson r", f"{mt['pearson_r']:.3f}")
        k[3].metric("SSIM", f"{mt['ssim']:.3f}")
        k[4].metric("Z-biased pixels", f"{fr.get(CLASS_LABELS[1], 0):.0%}",
                    help="Residual explained by composition leaking into the BSD slopes")
        view = st.radio("View", ["2D maps", "3D surfaces"], horizontal=True)
        lo, hi = _robust(za)
        if view == "2D maps":
            f2 = make_subplots(1, 4, subplot_titles=("AFM height", f"BSD height ({integ})",
                                                     "residual z_BSD − z_AFM",
                                                     "geometry vs composition"),
                               horizontal_spacing=0.08, shared_yaxes=True)
            f2.add_trace(heat(za, g, "AFM", plotly_scale(SEQ), lo, hi, units="nm",
                              showscale=False), 1, 1)
            f2.add_trace(heat(zb, g, "height", plotly_scale(SEQ), lo, hi, units="nm",
                              colorbar_x=0.465), 1, 2)
            # FC: the benchmark's own residual (plane and Z-bias fitted jointly), so the
            # map matches the class map and the report; Poisson: levelled difference
            r = bm.residual["residual_nm"] if key == "frankot_chellappa" else zb - za
            v = float(np.nanpercentile(np.abs(r), 99)) or 1.0
            f2.add_trace(heat(r, g, "residual", plotly_scale(DIV), -v, v, units="nm",
                              colorbar_x=0.735), 1, 3)
            cls = bm.residual["class_map"].astype(float)
            cs = [[0, CLASS_COLORS[-1]], [0.25, CLASS_COLORS[-1]], [0.25, CLASS_COLORS[0]],
                  [0.5, CLASS_COLORS[0]], [0.5, CLASS_COLORS[1]], [0.75, CLASS_COLORS[1]],
                  [0.75, CLASS_COLORS[2]], [1, CLASS_COLORS[2]]]
            lab = np.vectorize(lambda c: CLASS_SHORT[int(c)])(cls)
            f2.add_trace(go.Heatmap(z=cls, x=g.xs, y=g.ys, colorscale=cs, zmin=-1.5, zmax=2.5,
                                    customdata=lab, showscale=False,
                                    hovertemplate="x %{x:.2f} µm<br>y %{y:.2f} µm<br>"
                                                  "%{customdata}<extra></extra>"), 1, 4)
            for c in range(1, 5):
                f2.update_yaxes(autorange="reversed", row=1, col=c, showticklabels=c == 1)
                f2.update_xaxes(title_text="x (µm)", row=1, col=c)
            f2.update_layout(height=420, **LAYOUT)
            st.plotly_chart(f2, width="stretch")
            st.caption(" · ".join(f"**{CLASS_SHORT[c]}** {fr.get(CLASS_LABELS[c], 0):.1%}"
                                  f" ({['blue', 'orange', 'aqua'][c]})" for c in (0, 1, 2)))
        else:
            step = max(1, int(max(za.shape) / 120))
            f3 = make_subplots(1, 2, specs=[[{"type": "surface"}, {"type": "surface"}]],
                               subplot_titles=("AFM height", f"BSD height ({integ})"))
            for i, (z, nm) in enumerate(((za, "AFM"), (zb, "BSD")), 1):
                f3.add_trace(go.Surface(z=z[::step, ::step], x=g.xs[::step], y=g.ys[::step],
                                        colorscale=plotly_scale(SEQ), cmin=lo, cmax=hi,
                                        showscale=i == 1, name=nm,
                                        colorbar=dict(title="nm", len=0.7)), 1, i)
            sc = dict(xaxis_title="x (µm)", yaxis_title="y (µm)", zaxis_title="z (nm)",
                      yaxis=dict(autorange="reversed"), aspectmode="manual",
                      aspectratio=dict(x=1, y=1, z=0.35))
            f3.update_layout(height=520, scene=sc, scene2=sc, **LAYOUT)
            st.plotly_chart(f3, width="stretch")
        rows = [{"integrator": k2, **{kk: bm.metrics[k2][kk] for kk in
                                      ("rmse_nm", "rmse_rel", "pearson_r", "ssim", "bias_nm")}}
                for k2 in ("frankot_chellappa", "poisson", "saved_bsd_height_reconstruction")
                if k2 in bm.metrics]
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
        o = bm.metrics.get("quadrant_orientation", {})
        st.caption(f"Gain {bm.metrics.get('gain'):.4g} ({bm.metrics.get('gain_mode')}), CV fold "
                   f"spread {bm.metrics.get('gain_fold_spread')} · quadrant orientation {o} · "
                   f"composition vs EDS {bm.metrics.get('composition_vs_eds_pearson')}")
        for n in bm.notes:
            st.caption(f"• {n}")

# --------------------------------------------------------------------------- planner
with tab_plan:
    rois = res.plan["rois"]
    if not rois:
        st.info("The planner found no ROI worth measuring.")
    else:
        sel_key = f"roi_{sample_key}"
        if sel_key not in st.session_state:
            st.session_state[sel_key] = rois[0]["roi_id"]
        left, right = st.columns([3, 2])
        with left:
            pf = st.selectbox("Field", fields, index=fields.index(
                next(r["field_id"] for r in rois if r["roi_id"] == st.session_state[sel_key])
                if any(r["roi_id"] == st.session_state[sel_key] for r in rois) else field_id),
                key=f"pf_{sample_key}")
            sg = res.stacks[pf]
            base = next((n for n in ("SE", "BSD_composition", "AFM_height") if n in sg.layers),
                        sorted(sg.layers)[0])
            fig = go.Figure(heat(sg.layers[base], sg.grid, base, GRAY, showscale=False))
            fr_ = [r for r in rois if r["field_id"] == pf]
            for aid in dict.fromkeys(r["recommended_next_step"]["action_id"] for r in fr_):
                rr = [r for r in fr_ if r["recommended_next_step"]["action_id"] == aid]
                fig.add_trace(go.Scatter(
                    x=[r["center_um"][0] for r in rr], y=[r["center_um"][1] for r in rr],
                    mode="markers+text", text=[str(r["rank"]) for r in rr],
                    textposition="middle center", textfont=dict(color="white", size=11),
                    marker=dict(size=22, color=ACTION_COLORS.get(aid, TEXT_2),
                                line=dict(color="white", width=2)),
                    customdata=[r["roi_id"] for r in rr],
                    name=rr[0]["recommended_next_step"]["modality"].split(" (")[0],
                    hovertemplate="%{customdata}<br>x %{x:.2f} µm, y %{y:.2f} µm<extra></extra>"))
            fig.update_layout(shapes=roi_shapes(rois, pf, st.session_state[sel_key]),
                              height=600, legend=dict(orientation="h", y=-0.12,
                                                      title="next measurement"),
                              title="Click an ROI marker", **LAYOUT)
            _axes(fig, sg.grid)
            ev = st.plotly_chart(fig, width="stretch", on_select="rerun",
                                 selection_mode=("points",), key=f"plan_{sample_key}_{pf}")
            try:
                pts = ev.selection.points if ev else []
                if pts and pts[0].get("customdata"):
                    st.session_state[sel_key] = pts[0]["customdata"]
            except AttributeError:
                pass
            table = pd.DataFrame([{
                "rank": r["rank"], "ROI": r["roi_id"], "field": r["field_id"],
                "feature": r["type"], "uncertainty": r["uncertainty"]["total"],
                "next": r["recommended_next_step"]["modality"],
                "gain": r["recommended_next_step"].get("information_gain"),
                "cost (min)": r["recommended_next_step"]["estimated_cost_min"]} for r in rois])
            st.dataframe(table, hide_index=True, width="stretch",
                         column_config={"uncertainty": st.column_config.ProgressColumn(
                             "uncertainty", min_value=0.0, max_value=1.0, format="%.2f")})
        with right:
            ids = [r["roi_id"] for r in rois]
            cur = st.selectbox("ROI", ids, index=ids.index(st.session_state[sel_key])
                               if st.session_state[sel_key] in ids else 0)
            st.session_state[sel_key] = cur
            roi = next(r for r in rois if r["roi_id"] == cur)
            nx_ = roi["recommended_next_step"]
            st.markdown(f"#### {roi['roi_id']} · {roi['type']}")
            st.caption(f"field `{roi['field_id']}` · interest {roi['interest']:.2f} · Z-bias risk "
                       f"{roi['z_bias_risk']['value']:.2f} ({roi['z_bias_risk']['source']})")
            b = nx_["box_um"]
            st.success(f"**Next measurement: {nx_['modality']}**  \n"
                       f"x = {b['x']:.3f} µm, y = {b['y']:.3f} µm, "
                       f"{b['width']:.3f} × {b['height']:.3f} µm · ~{nx_['estimated_cost_min']:g} "
                       f"min · expected gain {nx_.get('information_gain', 0):.2f}  \n"
                       f"{nx_['justification']}")
            evd = sorted(roi["channel_evidence"].items(), key=lambda kv: kv[1]["strength"])
            fe = go.Figure(go.Bar(x=[v["strength"] for _, v in evd], y=[k for k, _ in evd],
                                  orientation="h", marker=dict(color=CAT[0], cornerradius=4),
                                  hovertemplate="%{y}: %{x:.3f}<extra></extra>"))
            fe.update_layout(title="Channel evidence", height=230, xaxis_range=[0, 1],
                             **LAYOUT)
            st.plotly_chart(fe, width="stretch")
            uc = sorted(roi["uncertainty"]["components"].items(), key=lambda kv: kv[1])
            fu = go.Figure(go.Bar(x=[v for _, v in uc], y=[k.replace("_", " ") for k, _ in uc],
                                  orientation="h", marker=dict(color=CAT[1], cornerradius=4),
                                  hovertemplate="%{y}: %{x:.3f}<extra></extra>"))
            fu.update_layout(title=f"Uncertainty breakdown (total "
                             f"{roi['uncertainty']['total']:.2f})", height=260,
                             xaxis_range=[0, 1], **LAYOUT)
            st.plotly_chart(fu, width="stretch")
            for n in roi["uncertainty"]["notes"]:
                st.caption(f"• {n}")
            alts = nx_.get("alternatives", [])
            if alts:
                st.caption("Alternatives: " + "; ".join(
                    f"{a['modality'].split(' (')[0]} (gain {a['information_gain']:.2f})"
                    for a in alts))
            st.markdown("**Literature rationale**")
            cp = Copilot(offline=True)
            for lit in cp.ground_roi(roi, sample_key):
                st.markdown(f"- {lit['claim']}  \n  <small>{lit['citation']} "
                            f"{'' if lit['verified'] else '· curated offline, verify'}</small>",
                            unsafe_allow_html=True)
            st.download_button("Download ROI JSON", json.dumps(jsonable(roi), indent=2),
                               file_name=f"{roi['roi_id']}.json", mime="application/json")

# --------------------------------------------------------------------------- report
with tab_rep:
    c1, c2 = st.columns([1, 3])
    with c1:
        offline = st.toggle("Offline mode (no LLM / MCP)", value=True,
                            help="Online mode uses Claude and a Valency MCP server when "
                                 "credentials are configured")
        out_dir = st.text_input("Output folder", "reports")
        go_btn = st.button("Generate report", type="primary")
    if go_btn:
        with st.spinner("Writing report …"):
            cp = Copilot(offline=offline)
            files = cp.write_report(res, out_dir, synthetic=use_syn)
        st.session_state[f"rep_{sample_key}"] = files
    files = st.session_state.get(f"rep_{sample_key}")
    with c2:
        if files:
            md = Path(files["report"]).read_text()
            st.download_button("Download report.md", md, file_name=Path(files["report"]).name)
            st.download_button("Download metrics.json", Path(files["metrics"]).read_text(),
                               file_name=Path(files["metrics"]).name)
            st.markdown(md)
        else:
            st.info("Generate a timestamped report and a metrics JSON for this sample.")

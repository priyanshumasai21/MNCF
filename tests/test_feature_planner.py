"""Planner: JSON schema, physical boxes, ranking, policy behaviour."""

import json

import numpy as np
import pytest

from src.feature_planner import (ACQUISITIONS, SURVEY_SUFFICIENT_BELOW, UNCERTAINTY_WEIGHTS,
                                 compute_feature_maps, plan_field)

ROI_KEYS = {"roi_id", "rank", "field_id", "type", "box_um", "center_um", "interest",
            "channel_evidence", "uncertainty", "recommended_next_step", "z_bias_risk",
            "priority"}
STEP_KEYS = {"action_id", "modality", "box_um", "estimated_cost_min", "information_gain",
             "value_per_min", "tier", "justification"}
BOX_KEYS = {"x", "y", "width", "height"}


def _inside(b, reg, tol):
    return (b["x"] >= reg.x_um - tol and b["y"] >= reg.y_um - tol
            and b["x"] + b["width"] <= reg.x_um + reg.width_um + tol
            and b["y"] + b["height"] <= reg.y_um + reg.height_um + tol)


@pytest.mark.parametrize("sample", ["brass", "ps_ldpe", "nb3sn"])
def test_plan_schema_and_json(results, sample):
    res = results[sample]
    plan = res.plan_json()
    json.dumps(plan)  # must be JSON-serialisable
    rois = plan["rois"]
    assert 1 <= len(rois) <= 12
    assert [r["rank"] for r in rois] == list(range(1, len(rois) + 1))
    assert len({r["roi_id"] for r in rois}) == len(rois)
    for r in rois:
        assert ROI_KEYS <= set(r), set(r) ^ ROI_KEYS
        step = r["recommended_next_step"]
        assert STEP_KEYS <= set(step)
        assert BOX_KEYS == set(r["box_um"]) and BOX_KEYS == set(step["box_um"])
        assert step["action_id"] in set(ACQUISITIONS) | {"survey_sufficient"}
        assert 0.0 <= r["uncertainty"]["total"] <= 1.0
        assert set(r["uncertainty"]["components"]) <= set(UNCERTAINTY_WEIGHTS)
        assert all(0.0 <= v <= 1.0 for v in r["uncertainty"]["components"].values())
        assert r["channel_evidence"] and all(0 <= v["strength"] <= 1
                                             for v in r["channel_evidence"].values())
        assert len(step["justification"]) > 40


@pytest.mark.parametrize("sample", ["brass", "ps_ldpe", "nb3sn"])
def test_boxes_inside_registered_field(results, sample):
    res = results[sample]
    for r in res.plan["rois"]:
        reg = res.stacks[r["field_id"]].grid.region
        assert _inside(r["box_um"], reg, 1e-6)
        nb = r["recommended_next_step"]["box_um"]
        assert _inside(nb, reg, nb["width"])  # point boxes may straddle the edge
        a = ACQUISITIONS.get(r["recommended_next_step"]["action_id"])
        if a and a.box_scale == 0.0:
            assert nb["width"] == pytest.approx(max(a.min_box_um,
                                                    2 * res.stacks[r["field_id"]].grid.dx),
                                                abs=1e-3)


def test_priority_sorted_and_recommendations_diverse(results):
    actions = set()
    for res in results.values():
        pr = [r["priority"] for r in res.plan["rois"]]
        assert pr == sorted(pr, reverse=True)
        for r in res.plan["rois"]:
            # first and runner-up choice: what a session books next, and what it books once
            # the first answer is in (the closed loop re-plans after every step)
            top = sorted(r["action_values"], key=lambda v: -v["net_utility"])[:2]
            actions |= {v["action_id"] for v in top}
    # the policy must not collapse onto a single modality
    assert len(actions) >= 3, actions


def test_bsd_afm_discrepancy_only_where_afm(results):
    res = results["brass"]
    fm = compute_feature_maps(res.stacks["SEM+EDS"], res.benchmarks["SEM+EDS"])
    if "bsd_afm_discrepancy" in fm.maps:
        afm = res.stacks["SEM+EDS"].layers.get("AFM_height")
        assert afm is not None
        outside = ~np.isfinite(afm)
        assert np.nanmax(np.where(outside, fm.maps["bsd_afm_discrepancy"], 0)) == 0


def test_no_afm_recommended_inside_existing_afm_scan(results):
    """Where AFM already covers the ROI, the policy should ask for chemistry, not AFM."""
    res = results["brass"]
    for r in res.plan["rois"]:
        if r["field_id"] == "AFM":
            assert r["recommended_next_step"]["action_id"] != "afm"


def test_featureless_field_is_survey_sufficient(results):
    st = results["brass"].stacks["AFM"]
    import copy
    flat = copy.copy(st)
    rng = np.random.default_rng(0)
    flat.layers = {n: 1.0 + 1e-3 * rng.standard_normal(a.shape)
                   for n, a in st.layers.items() if n in ("SE", "AFM_height")}
    flat.units = {n: st.units[n] for n in flat.layers}
    flat.modality = {n: st.modality[n] for n in flat.layers}
    flat.confidence = {n: 1.0 for n in flat.layers}
    flat.residual_um = np.zeros_like(st.residual_um)
    p = plan_field(flat, None, sample_type="brass")
    for r in p["rois"]:
        tot = r["uncertainty"]["total"]
        if tot < SURVEY_SUFFICIENT_BELOW:
            assert r["recommended_next_step"]["action_id"] == "survey_sufficient"


def test_calibrated_bsd_height_lowers_afm_need(results):
    """Where a cross-validated BSD height covers an ROI, height is not 'unknown'."""
    res = results["brass"]
    rel = res.benchmarks["SEM+EDS"].metrics["cross_validated"]["rmse_rel"]
    for r in res.plan["rois"]:
        if r["field_id"] != "SEM+EDS":
            continue
        topo = r["uncertainty"]["components"]["topography_unknown"]
        assert topo <= 1 - (1 - rel) * (1 - r["z_bias_risk"]["value"]) + 1e-6


def test_eds_relevance_follows_data(results):
    from src.feature_planner import _eds_relevance
    assert _eds_relevance(results["brass"].benchmarks["SEM+EDS"]) > 0.7   # Cu/Zn: EDS separates
    assert _eds_relevance(results["ps_ldpe"].benchmarks["field_30um"]) < 0.2  # C only
    # the survey map does not detect O at all (below Currie's L_D), so its weak correlation
    # says nothing; a point spectrum (~400x the counts) can, and in the closed loop booking
    # it first beats every fixed policy on held-out polymer phantoms
    pr = results["ps_ldpe"]
    assert _eds_relevance(pr.benchmarks["field_30um"], pr.stacks["field_30um"]) == 1.0


def test_point_and_map_chemistry_are_separate_questions(results):
    r = results["brass"].plan["rois"][0]
    comps = r["uncertainty"]["components"]
    assert {"eds_snr", "eds_peak"} <= set(comps)
    assert ACQUISITIONS["point_eds"].resolves["eds_peak"] > ACQUISITIONS["point_eds"].resolves["eds_snr"]
    assert ACQUISITIONS["eds_map"].resolves["eds_snr"] > ACQUISITIONS["eds_map"].resolves["eds_peak"]
    ids = {v["action_id"] for v in r["action_values"]}
    assert {"point_eds", "eds_map", "afm"} <= ids


def test_eds_below_detection_limit_is_not_evidence_against_eds(results):
    """Currie's L_D: a survey map that does not detect O (PS/LDPE) must not mark EDS as
    uninformative; detected Cu/Zn maps (brass) keep their measured relevance."""
    from src.feature_planner import _eds_relevance, eds_below_detection
    poly, brass = results["ps_ldpe"], results["brass"]
    ps, bs = poly.stacks["field_30um"], brass.stacks["SEM+EDS"]
    assert "EDS_O" in eds_below_detection(ps)
    assert eds_below_detection(bs) == []
    assert _eds_relevance(poly.benchmarks["field_30um"], ps) == 1.0
    assert _eds_relevance(brass.benchmarks["SEM+EDS"], bs) == \
        _eds_relevance(brass.benchmarks["SEM+EDS"])

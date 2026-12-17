"""Closed loop: plan -> acquire on a simulated instrument -> ingest -> re-plan."""
import numpy as np
import pytest

from src.closed_loop import (PhantomInstrument, _box_slices, _coords, _ingest, _prepare,
                             run_loop, summarize)
from src.feature_planner import ACQUISITIONS, plan_field
from src.synthetic import brass_phantom


@pytest.fixture(scope="module")
def brass_setup(results):
    res = results["brass"]
    st = res.stacks["SEM+EDS"]
    has = {m.value for s in res.stacks.values() for m in s.modality.values()}
    rois = plan_field(st, res.benchmarks["SEM+EDS"], max_rois=4, sample_has=has,
                      sample_type="brass")["rois"]
    for i, r in enumerate(rois, 1):
        r["roi_id"] = f"brass-{i:02d}"
    return st, rois, has


def _inst():
    return PhantomInstrument(brass_phantom(0), 0)


def test_instrument_layers_and_scale():
    inst = _inst()
    X, Y = np.meshgrid(1240 + np.arange(8) * 0.15625, -340 + np.arange(8) * 0.15625)
    afm = inst.acquire("afm", X, Y)
    assert set(afm) == {"AFM_height"} and afm["AFM_height"].shape == X.shape
    truth = inst.truth(X, Y)["height_nm"]
    assert np.sqrt(np.mean((afm["AFM_height"] - truth) ** 2)) < 1.0  # 0.3 nm noise
    eds = inst.acquire("point_eds", X, Y)
    assert {"EDS_Cu", "EDS_Zn", "_eds_counts"} <= set(eds)
    # maps stay in survey units (≈ 60·c + 1), counts grow with dwell
    assert 20 < float(np.mean(eds["EDS_Cu"])) < 60
    assert float(np.mean(eds["_eds_counts"])) > 100 * float(np.mean(eds["EDS_Cu"]))
    q = inst.acquire("zoom_bsd", X, Y)
    assert set(q) == {"BSD_Q1", "BSD_Q2", "BSD_Q3", "BSD_Q4"}


def test_ingest_writes_only_inside_box(brass_setup):
    import copy
    st = copy.deepcopy(brass_setup[0])
    _prepare(st)
    before = st.layers["AFM_height"].copy()
    box = {"x": st.grid.x0 + 1.0, "y": st.grid.y0 + 1.0, "width": 2.0, "height": 2.0}
    sl = _box_slices(st, box)
    X, Y = _coords(st, sl)
    _ingest(st, sl, _inst().acquire("afm", X, Y))
    after = st.layers["AFM_height"]
    assert np.isfinite(after[sl]).all()
    mask = np.ones(after.shape, bool)
    mask[sl] = False
    assert np.array_equal(np.isfinite(after[mask]), np.isfinite(before[mask]))


def test_planner_loop_respects_budget_and_never_repeats(brass_setup):
    st, rois, has = brass_setup
    r = run_loop(st, rois, _inst(), policy="planner", budget_min=30, sample_has=has,
                 sample_type="brass")
    acts = [(s.roi_id, s.action_id) for s in r.steps[1:]]
    assert acts, "the planner should act at least once"
    assert len(acts) == len(set(acts))
    assert r.steps[-1].cum_minutes <= 30
    assert sum(ACQUISITIONS[a].cost_min for _, a in acts) == pytest.approx(r.steps[-1].cum_minutes)
    assert r.steps[0].truth_error == pytest.approx(1.0) and r.steps[0].truth_error_peak == \
        pytest.approx(1.0)


def test_afm_on_every_roi_reduces_height_error(brass_setup):
    st, rois, has = brass_setup
    r = run_loop(st, rois, _inst(), policy="afm_all", budget_min=200, sample_has=has,
                 sample_type="brass")
    assert r.stop_reason == "every ROI measured"
    assert r.steps[-1].height_rmse_nm < r.steps[0].height_rmse_nm
    s = summarize({"afm_all": r}, 200)["afm_all"]
    assert 0 < s["mean_truth_error_overall"] <= 1.0


def test_budget_planner_uses_booked_time_without_repeats(brass_setup):
    st, rois, has = brass_setup
    r = run_loop(st, rois, _inst(), policy="planner_budget", budget_min=40, sample_has=has,
                 sample_type="brass")
    acts = [(s.roi_id, s.action_id) for s in r.steps[1:]]
    assert len(acts) == len(set(acts))
    assert r.steps[-1].cum_minutes <= 40
    # cheap point spectra come first: best expected gain per minute
    assert acts[0][1] == "point_eds"


def test_stop_early_planner_takes_best_gain_per_minute_with_learned_values(brass_setup):
    """Cost-benefit greedy: with AFM gains scaled up 4x (as the learned values do), the
    stop-early planner must still start with the action of best gain per minute among
    those worth their time, not book the slowest, largest-gain action first."""
    import src.feature_planner as fp
    st, rois, has = brass_setup
    saved = dict(fp.LEARNED_ACTION_SCALE)
    try:
        fp.LEARNED_ACTION_SCALE.clear()
        fp.LEARNED_ACTION_SCALE.update({"afm": 4.0})
        trace = []
        r = run_loop(st, rois, _inst(), policy="planner", budget_min=60, sample_has=has,
                     sample_type="brass", trace=trace)
        b = run_loop(st, rois, _inst(), policy="planner_budget", budget_min=60,
                     sample_has=has, sample_type="brass")
    finally:
        fp.LEARNED_ACTION_SCALE.clear()
        fp.LEARNED_ACTION_SCALE.update(saved)
    first = r.steps[1].action_id
    assert ACQUISITIONS[first].cost_min < ACQUISITIONS["afm"].cost_min
    # while both run, the two planners take the same, best-per-minute steps
    n = min(len(r.steps), len(b.steps))
    assert [s.action_id for s in r.steps[:n]] == [s.action_id for s in b.steps[:n]]

import json

import pytest

from src import feature_planner as fp
from src.learn_values import fit_action_scales, load_action_scales


def _recs(aid, pairs):
    return [{"action_id": aid, "predicted_gain": p, "realised_drop": d} for p, d in pairs]


def test_fit_finds_undervalued_action_and_shrinks():
    # point_eds delivers 3x more per unit of expected gain than afm
    recs = (_recs("point_eds", [(0.5, 0.03), (0.4, 0.024)] * 10)
            + _recs("afm", [(0.6, 0.012), (0.5, 0.01)] * 10)
            + _recs("eds_map", [(0.5, 0.02)]))  # one record: shrunk towards 1
    fit = fit_action_scales(recs + [{"action_id": "afm", "predicted_gain": None,
                                     "realised_drop": 0.1}])
    a = fit["actions"]
    assert a["point_eds"]["scale"] > 1 > a["afm"]["scale"]
    assert a["point_eds"]["raw_scale"] / a["afm"]["raw_scale"] == pytest.approx(3, rel=1e-6)
    assert abs(a["eds_map"]["scale"] - 1) < abs(a["eds_map"]["raw_scale"] - 1)
    assert fit["n_records"] == 41


def test_scales_change_planner_gain(tmp_path):
    p = tmp_path / "v.json"
    p.write_text(json.dumps({"fit": {"actions": {"afm": {"scale": 0.5}}}}))
    saved = dict(fp.LEARNED_ACTION_SCALE)
    try:
        assert load_action_scales(p) == {"afm": 0.5}
        assert fp.LEARNED_ACTION_SCALE == {"afm": 0.5}
    finally:
        fp.LEARNED_ACTION_SCALE.clear()
        fp.LEARNED_ACTION_SCALE.update(saved)


def test_no_signal_raises():
    with pytest.raises(ValueError):
        fit_action_scales(_recs("afm", [(0.5, -0.01), (0.4, -0.02)]))

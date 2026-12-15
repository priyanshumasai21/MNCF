"""Acquisition times read from instrument metadata, and their use by the planner."""
from src.acquisition_costs import (afm_frame_minutes, eds_map_minutes, point_eds_minutes)
from src.feature_planner import ACQUISITIONS, catalogue


def test_afm_frame_time_from_line_frequency():
    meta = {"frame_info": {"actual_num_lines": 500,
                           "meta_data_raw_0": {"afm_actualNumLines": 500,
                                               "afm_lineFrequency": 0.5}}}
    assert abs(afm_frame_minutes(meta) - 500 / 0.5 / 60) < 1e-9
    assert afm_frame_minutes({"frame_info": {"num_lines": 500}}) is None


def test_eds_map_time_prefers_cumulative_then_per_pixel_then_dwell():
    assert eds_map_minutes({"cumulative_spectrum_metadata": {"realTime": 4050}}, None) == 67.5
    per_px = {"per_pixel_metadata": {"realTime": [[0.5, 0.5], [0.5, 0.5]]}}
    assert abs(eds_map_minutes(per_px, 8100) - 67.5) < 1e-9
    assert abs(eds_map_minutes({"static_metadata": {"dwellTime": 500000}}, 8100) - 67.5) < 1e-9
    assert eds_map_minutes({}, 8100) is None


def test_point_eds_time():
    meta = {"per_spectrum_metadata": {"realTime": [[25.04111]]}}
    assert abs(point_eds_minutes(meta) - 25.04111 / 60) < 1e-9


def test_catalogue_swaps_only_measured_actions():
    cat = catalogue({"afm": 16.667, "eds_map": 67.5})
    assert cat["afm"].cost_min == 16.667 and cat["eds_map"].cost_min == 67.5
    assert cat["zoom_bsd"].cost_min == ACQUISITIONS["zoom_bsd"].cost_min
    assert ACQUISITIONS["afm"].cost_min == 20.0  # the shared catalogue is untouched
    assert catalogue(None) is ACQUISITIONS

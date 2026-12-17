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


def _ch(name, mod, stamp, lines=1000, avg=16):
    from pathlib import Path
    from src.data_loader import Channel
    meta = {"frame_info": {"num_lines": lines, "samplesPerLine": lines,
                           "meta_data_raw_0": {"timeStamp": str(stamp), "pixelAverages": avg}}}
    return Channel(name, mod, "image", Path("x"), metadata=meta)


def _sample(chans_by_field):
    from pathlib import Path
    from src.data_loader import CorrelativeSample, Field
    return CorrelativeSample("s", "brass", "s", Path("."), fields={
        fid: Field(fid, {c.name: c for c in chs}) for fid, chs in chans_by_field.items()})


def test_sem_frame_bound_from_completion_gaps():
    """AFM done at t=1000, SEM frame (1000x1000, 16 avg) done at t=1480: the SEM frame
    took at most 480 s, i.e. 30 µs per sample. Channels of one scan stamped 1 s apart
    count as one frame; a frame with no earlier event gives no bound."""
    from src.acquisition_costs import bounded_sem_minutes, sem_frame_bounds
    from src.data_loader import Modality
    s = _sample({"a": [_ch("SE", Modality.SE, 500), _ch("BSD_Q1", Modality.BSD, 501),
                       _ch("AFM_height", Modality.AFM, 1000, lines=500)],
                 "b": [_ch("SE", Modality.SE, 1480), _ch("BSD_Q1", Modality.BSD, 1481)]})
    b = sem_frame_bounds(s)
    assert len(b["bounding_gaps"]) == 1                  # field a's frame has nothing before it
    g = b["bounding_gaps"][0]
    assert g["field"] == "b" and g["gap_s"] == 480.0
    assert abs(b["us_per_sample_max"] - 30.0) < 1e-6
    assert all(abs(f["frame_minutes_max"] - 8.0) < 1e-6 for f in b["frames"])
    assert bounded_sem_minutes(1.0, b) == (1.0, "catalogue (within the timestamp bound of 8 min)")
    assert bounded_sem_minutes(12.0, b)[0] == 8.0       # a catalogue above the bound is capped
    assert bounded_sem_minutes(1.0, None) == (1.0, "catalogue")


def test_sem_frame_bound_on_real_brass_timestamps():
    """The brass package: AFM completed 499 s before the correlated SEM frame."""
    from src.acquisition_costs import sem_frame_bounds
    from src.data_loader import Modality
    s = _sample({"correlated": [_ch("AFM_height", Modality.AFM, 1796108287, lines=500),
                                _ch("SE", Modality.SE, 1796108786, avg=32)]})
    b = sem_frame_bounds(s)
    assert abs(b["us_per_sample_max"] - 499 / 32e6 * 1e6) < 1e-3
    assert abs(b["frames"][0]["frame_minutes_max"] - 8.32) < 0.01

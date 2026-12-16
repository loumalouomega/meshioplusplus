"""Limit episodes, hysteresis, gaps, combined rules and the occurrence table."""

import csv

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui")
ev = pytest.importorskip("meshioplusplus_gui.events")


def test_noisy_pulse_is_one_episode_under_hysteresis():
    t = np.arange(10.0)
    v = np.array([0, 11, 9.5, 11, 9.5, 12, 3, 0, 0, 0])
    plain, _ = ev.detect_episodes(t, v, ev.Limit(upper=10))
    held, _ = ev.detect_episodes(t, v, ev.Limit(upper=10, hysteresis=2))
    assert len(plain) == 3
    assert len(held) == 1
    ep = held[0]
    assert ep.peak_value == 12 and ep.peak_time == 5
    assert 0.9 < ep.entry < 1.0  # interpolated crossing of the limit
    assert 5 < ep.exit < 6  # interpolated crossing of limit - hysteresis
    assert ep.recovery_time == pytest.approx(ep.exit - 5)
    assert not ep.unresolved


def test_hold_uses_sample_times():
    t = np.arange(5.0)
    v = np.array([0, 0, 20, 20, 0])
    (ep,), _ = ev.detect_episodes(t, v, ev.Limit(upper=10, interpolation="hold"))
    assert (ep.entry, ep.exit) == (2.0, 4.0)


def test_initial_and_end_are_marked_unresolved():
    t = np.arange(4.0)
    (a,), _ = ev.detect_episodes(t, [20, 20, 0, 0], ev.Limit(upper=10))
    assert a.entry_kind == "initial" and a.entry == 0.0 and a.unresolved
    (b,), _ = ev.detect_episodes(t, [0, 0, 20, 20], ev.Limit(upper=10))
    assert b.exit_kind == "end" and b.exit == 3.0 and b.recovery_time is None


def test_missing_interval_splits_the_event():
    t = np.arange(8.0)
    v = np.array([0, 20, 20, np.nan, np.nan, 20, 20, 0])
    eps, gaps = ev.detect_episodes(t, v, ev.Limit(upper=10))
    assert len(eps) == 2
    assert eps[0].exit_kind == "gap" and eps[0].exit == 2.0
    assert eps[1].entry_kind == "gap" and eps[1].entry == 5.0
    assert gaps == [(2.0, 5.0)]
    spaced, gaps = ev.detect_episodes(
        [0, 1, 2, 10, 11], [20, 20, 20, 20, 0], ev.Limit(upper=10, max_gap=3)
    )
    assert [e.exit_kind for e in spaced] == ["gap", "crossing"]
    assert gaps == [(2.0, 10.0)]


def test_min_duration_keeps_cut_episodes():
    t = np.arange(6.0)
    v = [0, 20, 0, 0, 0, 20]
    eps, _ = ev.detect_episodes(t, v, ev.Limit(upper=10, min_duration=1.5))
    assert len(eps) == 1 and eps[0].exit_kind == "end"


def test_lower_and_band_limits():
    t = np.arange(5.0)
    (low,), _ = ev.detect_episodes(t, [5, 1, 1, 5, 5], ev.Limit("lower", lower=2))
    assert low.peak_value == 1 and low.severity == 1
    eps, _ = ev.detect_episodes(
        t, [5, 0, 5, 12, 5], ev.Limit("band", lower=2, upper=10)
    )
    assert [e.peak_value for e in eps] == [0, 12]
    with pytest.raises(ValueError):
        ev.Limit("band", lower=5, upper=1)
    with pytest.raises(ValueError):
        ev.Limit("upper")


def test_limit_round_trip_and_bad_times():
    lim = ev.Limit("band", upper=3, lower=1, hysteresis=0.5, max_gap=2)
    assert ev.Limit.from_dict(lim.to_dict()) == lim
    with pytest.raises(ValueError):
        ev.detect_episodes([0, 0], [1, 1], ev.Limit(upper=0))


def test_entities_sorted_with_sources():
    t = np.arange(4.0)
    m = np.array([[0, 0], [0, 20], [20, 20], [0, 0]], dtype=float)
    eps, _ = ev.detect_entities(t, m, [7, 9], ev.Limit(upper=10), "node ")
    assert [e.source for e in eps] == ["node 9", "node 7"]


def _channels():
    t = np.arange(10.0)
    lim = ev.Limit(upper=10, interpolation="hold")
    a, _ = ev.detect_episodes(t, [0, 0, 20, 30, 20, 0, 0, 0, 0, 0], lim, "A")
    b, _ = ev.detect_episodes(t, [0, 0, 0, 20, 20, 20, 0, 0, 0, 0], lim, "B")
    return {"A": a, "B": b}


def test_combine_rules():
    ch = _channels()
    (anyo,) = ev.combine(ch, "any")
    assert (anyo.entry, anyo.exit) == (2.0, 6.0)
    assert anyo.earliest.source == "A" and anyo.governing.source == "A"
    (all_of,) = ev.combine(ch, "all")
    assert (all_of.entry, all_of.exit) == (3.0, 5.0)
    (seq,) = ev.combine(ch, "sequence", within=1.0)
    assert [e.source for e in seq.contributors] == ["A", "B"]
    assert ev.combine({"B": ch["B"], "A": ch["A"]}, "sequence", within=1.0) == []
    (win,) = ev.combine(ch, "any", window=(0.0, 4.0))
    assert win.exit == 4.0
    with pytest.raises(ValueError):
        ev.combine(ch, "sequence")


def test_navigation_and_playback_window():
    t = np.arange(12.0)
    v = [0, 20, 0, 0, 20, 0, 0, 0, 20, 0, 0, 0]
    eps, _ = ev.detect_episodes(t, v, ev.Limit(upper=10, interpolation="hold"))
    occ = ev.combine({"c": eps})
    assert len(occ) == 3
    assert ev.next_occurrence(occ, 1.0).entry == 4.0
    assert ev.next_occurrence(occ, 8.0) is None
    assert ev.next_occurrence(occ, 8.0, loop=True).entry == 1.0
    assert ev.previous_occurrence(occ, 1.0) is None
    assert ev.previous_occurrence(occ, 1.0, loop=True).entry == 8.0
    assert ev.playback_window(occ[0], 2, 1, (0.0, 11.0)) == (0.0, 3.0)


def test_occurrence_table_and_csv(tmp_path):
    ch = _channels()
    ch["A"].append(  # a gap on A, reported as an unresolved interval
        ev.detect_episodes([0, 1, 2], [0, 20, 20], ev.Limit(upper=10))[0][0]
    )
    occ = ev.combine(ch, "any")
    lim = ev.Limit(upper=10)
    rows = ev.occurrence_table(occ, lim, {"A": [(6.0, 8.0)]})
    assert rows[0]["limit"] == "<= 10"
    assert rows[0]["unresolved"] is True
    assert rows[-1]["occurrence"] == "unresolved interval"
    assert rows[-1]["sources"] == "A" and rows[-1]["duration"] == 2.0
    path = tmp_path / "events.csv"
    assert ev.write_occurrences(path, occ, lim, {"A": [(6.0, 8.0)]}) == len(rows)
    with open(path, newline="") as fh:
        assert next(csv.reader(fh)) == list(ev.COLUMNS)


def test_session_history_events(tmp_path):
    from meshioplusplus_gui import Session

    session = Session()
    doc = session.add(__import__("meshioplusplus").Mesh(np.zeros((1, 3)), []), "m")
    doc.histories.extend(
        [
            dict(label="a", times=[0, 1, 2, 3], values=[0, 20, 20, 0]),
            dict(label="b", times=[0, 1, 2, 3], values=[0, 0, 30, 0]),
            dict(label="m", times=[0, 1], values=[99, 99], observed=True),
        ]
    )
    out = session.history_events(
        {"kind": "upper", "upper": 10}, path=tmp_path / "e.csv"
    )
    assert set(out["episodes"]) == {"a", "b"}
    assert len(out["occurrences"]) == 1
    assert out["occurrences"][0].governing.source == "b"
    assert (tmp_path / "e.csv").exists()

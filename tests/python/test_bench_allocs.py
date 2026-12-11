"""The pure comparison of tools/bench_allocs.py (roadmap 5.37): the slacks and
tolerances that make the allocation check a required gate."""

import importlib.util
import pathlib

_spec = importlib.util.spec_from_file_location(
    "bench_allocs",
    pathlib.Path(__file__).resolve().parents[2] / "tools" / "bench_allocs.py",
)
bench_allocs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bench_allocs)

# (cells, allocs, total_bytes, peak_live_bytes)
BASE = {"op": (100, 10_000, 5_000_000, 1_000_000)}


def _compare(now, **kw):
    kw = {"alloc_slack": 32, "peak_slack": 16384, **kw}
    return bench_allocs.compare(BASE, {"op": now}, 0.03, 0.02, **kw)


def test_identical_row_passes():
    report, failed = _compare(BASE["op"])
    assert not failed and report[0][-1] == ""


def test_within_both_slacks_passes():
    # +2% allocs (200 calls) and +3% peak (30,000 B) are the relative bounds.
    report, failed = _compare((100, 10_200, 5_000_000, 1_030_000))
    assert not failed


def test_alloc_increase_over_bound_fails():
    report, failed = _compare((100, 10_201, 5_000_000, 1_000_000))
    assert failed and "ALLOCS" in report[0][-1]


def test_peak_increase_over_bound_fails():
    report, failed = _compare((100, 10_000, 5_000_000, 1_030_001))
    assert failed and "PEAK" in report[0][-1]


def test_absolute_slack_protects_tiny_rows():
    base = {"tiny": (1, 100, 1000, 2000)}
    # +30 calls is +30% but inside the 32-call slack; +40 is not.
    _, failed = bench_allocs.compare(
        base, {"tiny": (1, 130, 1000, 2000)}, 0.03, 0.02, 32, 16384
    )
    assert not failed
    _, failed = bench_allocs.compare(
        base, {"tiny": (1, 141, 1000, 2000)}, 0.03, 0.02, 32, 16384
    )
    assert failed


def test_decrease_asks_for_a_re_record():
    report, failed = _compare((100, 5_000, 5_000_000, 1_000_000))
    assert not failed and "re-record" in report[0][-1]


def test_missing_row_and_changed_cells_fail():
    _, failed = bench_allocs.compare(BASE, {}, 0.03, 0.02, 32, 16384)
    assert failed
    _, failed = _compare((101, 10_000, 5_000_000, 1_000_000))
    assert failed

import numpy as np
import pytest
from meshioplusplus_gui import signal_analysis as sa


def test_weighted_metrics_censor_and_weight():
    m = np.array([1.0, 2.0, 3.0, 100.0])
    p = np.array([1.0, 2.0, 4.0, 0.0])
    r = sa.weighted_fit_metrics(m, p, censored=[0, 0, 0, 1])
    assert r["used"] == [0, 1, 2]
    assert r["bias"] == pytest.approx(1 / 3)
    heavy = sa.weighted_fit_metrics(m, p, sigma=[1, 1, 100, 1], censored=[0, 0, 0, 1])
    assert heavy["rmse"] < r["rmse"]
    with pytest.raises(ValueError):
        sa.weighted_fit_metrics(m, p, censored=[1, 1, 1, 1])
    with pytest.raises(ValueError):
        sa.weighted_fit_metrics(m, p, sigma=0)


def test_band_and_sampling_report():
    lo, hi = sa.uncertainty_band([1, 2], 0.5, k=2)
    assert list(lo) == [0, 1] and list(hi) == [2, 3]
    t = np.arange(0, 1, 0.1)
    assert sa.sampling_report(t)["fft_ready"]
    t2 = np.delete(t, 4)
    rep = sa.sampling_report(t2)
    assert not rep["fft_ready"] and rep["gaps"] == [3]
    with pytest.raises(ValueError):
        sa.sampling_report([0, 1, 1])


def test_synchronise_several_observations():
    t = np.arange(0, 10, 0.1)
    f = lambda x: np.exp(-((x - 5) ** 2))  # noqa: E731
    res = sa.synchronise(
        (t, f(t)), [(t, f(t - 0.5)), (t + 0.3, f(t))], window=(0.0, 9.0)
    )
    assert res[0]["offset"] == pytest.approx(-0.5, abs=0.11)
    assert res[1]["offset"] == pytest.approx(-0.3, abs=0.11)
    assert np.allclose(res[0]["times"], t)
    with pytest.raises(ValueError):
        sa.synchronise((t, f(t)), [], window=(2, 1))

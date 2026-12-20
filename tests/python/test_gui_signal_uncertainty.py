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


@pytest.mark.parametrize("window", ["hann", "rectangular"])
def test_peak_amplitude_and_psd_scaling(window):
    times = np.arange(1024) / 256
    values = 7 + 3 * np.sin(2 * np.pi * 24 * times)
    f, amplitude = sa.spectrum(times, values, window)
    assert f[amplitude.argmax()] == pytest.approx(24)
    assert amplitude.max() == pytest.approx(3)
    result = sa.spectral_estimate(times, values, "psd", window=window, segment=128)
    assert result["rate"] == 256
    assert result["overlap"] == 64 and len(result["centres"]) == 15
    assert result["values"].sum() * result["frequency"][1] == pytest.approx(4.5)
    _, amplitude = sa.spectrum(times, (-1.0) ** np.arange(1024), window)
    assert amplitude[-1] == pytest.approx(1)


def test_spectrogram_tracks_changing_frequency_and_frame_times():
    times = np.arange(265) / 128
    values = np.sin(2 * np.pi * np.where(times < 1, 8, 24) * times)
    spec = sa.spectral_estimate(times + 3, values, "spectrogram", segment=64, overlap=0)
    assert spec["unused"] == 9
    assert spec["centres"] == pytest.approx(3 + (31.5 + 64 * np.arange(4)) / 128)
    assert spec["frequency"][spec["values"].argmax(axis=1)] == pytest.approx(
        [8, 8, 24, 24]
    )
    density = sa.spectral_estimate(times, values, "psd", segment=64, overlap=0)
    np.testing.assert_allclose(density["values"], spec["values"].mean(axis=0))


def test_spectral_estimate_checks_clock_and_parameters():
    times = np.arange(7) * 1e-10
    values = np.arange(7)
    for params in ({"overlap": 100}, {"segment": 8}, {"segment": 1}, {"window": "bad"}):
        with pytest.raises(ValueError):
            sa.spectral_estimate(times, values, "psd", **params)
    with pytest.raises(ValueError, match="Irregular"):
        sa.spectrum(np.delete(times, 3), np.delete(values, 3))
    with pytest.raises(ValueError, match="finite"):
        sa.spectrum(times, np.full_like(times, np.nan))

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


def test_transfer_masks_weak_bins_and_recovers_phase():
    times = np.arange(256) / 64
    drive = np.sin(2 * np.pi * 8 * times)
    response = 3 * np.sin(2 * np.pi * 8 * times - np.pi / 2)
    result = sa.spectral_estimate(
        times,
        response,
        "transfer",
        segment=64,
        window="rectangular",
        excitation=(times, drive),
    )
    assert result["bands"] == [(8, 8)]
    assert result["transfer"][8] == pytest.approx(-3j)
    assert result["coherence"][8] == pytest.approx(1)
    assert np.isnan(result["transfer"][7]) and np.isnan(result["coherence"][7])
    assert result["samples"] == 256 and result["coverage"] == (0, 255 / 64)
    with pytest.raises(ValueError, match="matching timestamps"):
        sa.spectral_estimate(times, response, "transfer", excitation=(times + 1, drive))
    with pytest.raises(ValueError, match="two complete"):
        sa.spectral_estimate(
            times, response, "transfer", segment=256, excitation=(times, drive)
        )


def test_transfer_zero_excitation_and_delay_sign():
    t = np.arange(128) * 0.1
    pulse = np.zeros(128)
    pulse[30] = 1
    delayed = np.roll(pulse, 7)
    result = sa.spectral_estimate(t, delayed, "transfer", excitation=(t, pulse))
    assert result["delays"][result["correlation"].argmax()] == pytest.approx(0.7)
    result = sa.spectral_estimate(t, delayed, "transfer", excitation=(t, t * 0))
    assert not result["bands"]
    for key in ("correlation", "coherence", "transfer"):
        assert np.isnan(result[key]).all()


def test_transform_history_uses_clock_and_gap_policy():
    source = dict(label="raw", times=[0, 1, 2, 6, 7], values=[1, 3, 5, 13, 15])
    flat = sa.transform_history(source, "detrend")
    assert flat["values"] == pytest.approx(np.zeros(5), abs=1e-12)
    with pytest.raises(ValueError, match="gaps"):
        sa.transform_history(source, "resample", step=1)
    with pytest.raises(ValueError, match="gaps"):
        sa.transform_history(source, "smooth", width=3)
    sampled = sa.transform_history(source, "resample", step=2, bridge=True)
    assert sampled["times"] == [0, 2, 4, 6]
    assert sampled["values"] == [1, 5, 9, 13]
    smooth = sa.transform_history(
        source, "smooth", width=3, edge="reflect", bridge=True
    )
    assert smooth["values"][0] == pytest.approx(7 / 3)
    assert source["times"] == [0, 1, 2, 6, 7]
    assert source["values"] == [1, 3, 5, 13, 15]


def test_calibration_matches_sensor_clock_and_omits_censored_rows():
    sensor = dict(label="sensor", times=[-1, 0, 1, 2], values=[7, 0, 90, 1])
    target = dict(label="prediction", times=[0, 2], values=[1, 5])
    sigma = dict(label="sigma", times=sensor["times"], values=[1, 1, 1, 2])
    flags = dict(label="flags", times=sensor["times"], values=[0, 0, 1, 0])
    result = sa.calibrate_history(sensor, target, 2, 1, sigma, flags)
    recipe = result["transform"]
    assert recipe["sigma"] == [2, 2, 2, 4]
    assert recipe["metrics"]["used"] == [1, 3]
    assert recipe["metrics"]["rmse"] == pytest.approx(np.sqrt(0.8))
    assert sensor["values"] == [7, 0, 90, 1]
    with pytest.raises(ValueError, match="timestamps"):
        sa.calibrate_history(sensor, target, 1, 0, dict(sigma, times=[1, 2, 3, 4]))
    with pytest.raises(ValueError, match="flags"):
        sa.calibrate_history(
            sensor, target, 1, 0, sigma, dict(flags, values=[1, 2, 3, 4])
        )

"""Signal processing for time histories (no Qt)."""

from __future__ import annotations

import numpy as np


def resample(times, values, dt):
    t = np.asarray(times, float)
    grid = np.arange(t[0], t[-1] + dt * 0.5, dt)
    return grid, np.interp(grid, t, values)


def detrend(values, order=1):
    v = np.asarray(values, float)
    x = np.arange(len(v))
    return v - np.polyval(np.polyfit(x, v, order), x)


def moving_average(values, width):
    if width < 1 or width % 2 == 0:
        raise ValueError("width must be a positive odd integer")
    v = np.asarray(values, float)
    pad = np.pad(v, width // 2, mode="edge")
    return np.convolve(pad, np.ones(width) / width, mode="valid")


def spectrum(times, values, window="hann"):
    """One-sided amplitude spectrum of uniformly sampled data."""
    t = np.asarray(times, float)
    dt = np.diff(t)
    if not np.allclose(dt, dt[0], rtol=1e-6):
        raise ValueError("Resample to a uniform step first")
    v = np.asarray(values, float)
    v = v - v.mean()
    w = np.hanning(len(v)) if window == "hann" else np.ones(len(v))
    amp = np.abs(np.fft.rfft(v * w)) * 2 / w.sum()
    return np.fft.rfftfreq(len(v), dt[0]), amp


def dominant_frequency(times, values):
    f, a = spectrum(times, values)
    return float(f[1:][np.argmax(a[1:])])


def lag(a, b, dt=1.0):
    """Delay of ``b`` relative to ``a`` (positive: b lags) from the peak of
    their cross-correlation."""
    a = np.asarray(a, float) - np.mean(a)
    b = np.asarray(b, float) - np.mean(b)
    c = np.correlate(b, a, mode="full")
    return (int(np.argmax(c)) - (len(a) - 1)) * dt


def fit_metrics(measured, predicted):
    m, p = np.asarray(measured, float), np.asarray(predicted, float)
    r = p - m
    ss = np.sum((m - m.mean()) ** 2)
    return dict(
        rmse=float(np.sqrt(np.mean(r**2))),
        bias=float(r.mean()),
        r2=float(1 - np.sum(r**2) / ss) if ss else float("nan"),
    )

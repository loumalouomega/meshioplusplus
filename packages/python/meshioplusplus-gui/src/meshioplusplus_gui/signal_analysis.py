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


def weighted_fit_metrics(measured, predicted, sigma=None, censored=None):
    """Fit metrics weighted by ``1/sigma**2`` that skip censored samples.

    ``sigma`` is the per-sample standard uncertainty of the measurement (a
    scalar or an array); ``censored`` flags samples to leave out. Returns the
    metrics plus ``used`` (the indices that contributed) and ``chi2``, the
    mean squared residual in units of ``sigma``."""
    m, p = np.asarray(measured, float), np.asarray(predicted, float)
    if m.shape != p.shape:
        raise ValueError("measured and predicted need the same length")
    s = np.ones_like(m) if sigma is None else np.broadcast_to(sigma, m.shape)
    if np.any(np.asarray(s) <= 0):
        raise ValueError("uncertainties must be positive")
    keep = np.ones(m.shape, bool)
    if censored is not None:
        keep = ~np.asarray(censored, bool)
    keep &= np.isfinite(m) & np.isfinite(p)
    if not keep.any():
        raise ValueError("no samples left after censoring")
    w = 1.0 / np.asarray(s, float)[keep] ** 2
    r = (p - m)[keep]
    return dict(
        rmse=float(np.sqrt(np.sum(w * r**2) / w.sum())),
        bias=float(np.sum(w * r) / w.sum()),
        chi2=float(np.mean(w * r**2)),
        used=[int(i) for i in np.flatnonzero(keep)],
    )


def uncertainty_band(values, sigma, k=1.0):
    """Lower and upper curves ``values -/+ k*sigma``."""
    v = np.asarray(values, float)
    s = np.broadcast_to(np.asarray(sigma, float), v.shape)
    return v - k * s, v + k * s


def sampling_report(times, tolerance=1e-6):
    """Describe the sampling of ``times``: step range, gaps and whether an
    FFT can be used without resampling."""
    t = np.asarray(times, float)
    if len(t) < 2:
        raise ValueError("need at least two samples")
    dt = np.diff(t)
    if np.any(dt <= 0):
        raise ValueError("times must increase")
    median = float(np.median(dt))
    gaps = [int(i) for i in np.flatnonzero(dt > 1.5 * median)]
    uniform = bool(np.allclose(dt, dt[0], rtol=tolerance))
    return dict(
        samples=len(t),
        step_min=float(dt.min()),
        step_max=float(dt.max()),
        step_median=median,
        gaps=gaps,
        uniform=uniform,
        fft_ready=uniform,
        nyquist=0.5 / median,
    )


def synchronise(reference, observations, window=None):
    """Clock offsets that align several observations to ``reference``.

    ``reference`` and every entry of ``observations`` are ``(times, values)``
    pairs. Each is resampled to the reference's smallest step and its lag is
    estimated inside ``window`` (``(start, end)`` in reference time, default
    the whole record). Returns one dict per observation with ``offset`` (add
    it to the observation's times to align it), ``shifted_times`` and the
    unchanged original ``times``, so the approved transform stays separate
    from the original clock."""
    rt = np.asarray(reference[0], float)
    step = float(np.min(np.diff(rt)))
    lo, hi = (rt[0], rt[-1]) if window is None else window
    if hi <= lo:
        raise ValueError("window end must be after its start")
    grid = np.arange(lo, hi + step * 0.5, step)
    ref = np.interp(grid, rt, reference[1])
    out = []
    for times, values in observations:
        t = np.asarray(times, float)
        obs = np.interp(grid, t, values)
        offset = -lag(ref, obs, step)
        out.append(dict(offset=offset, times=t, shifted_times=t + offset))
    return out

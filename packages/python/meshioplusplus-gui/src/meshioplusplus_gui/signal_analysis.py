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


def spectral_estimate(
    times, values, kind="amplitude", *, window="hann", segment=0, overlap=50
):
    """One-sided peak amplitude, Welch PSD or time-resolved PSD.

    Timestamps are seconds. Subtract the mean of each complete frame. Use
    coherent gain for amplitude and window energy for density. The amplitude
    estimate always takes the whole record. Overlap is a percentage.
    """
    report = sampling_report(times)
    if not report["fft_ready"]:
        raise ValueError(
            f"Irregular sampling, gaps after {report['gaps']}. Check the clock before FFT."
        )
    t = np.asarray(times, float)
    v = np.asarray(values)
    if v.shape != t.shape or np.iscomplexobj(v) or not np.isfinite(v).all():
        raise ValueError("supply one finite real value per sample")
    if kind not in ("amplitude", "psd", "spectrogram"):
        raise ValueError("choose amplitude, psd or spectrogram")
    if not 0 <= overlap < 100:
        raise ValueError("overlap must be at least 0 and below 100 percent")
    size = len(t) if kind == "amplitude" else segment or min(256, max(2, len(t) // 4))
    if not isinstance(size, (int, np.integer)) or not 2 <= size <= len(t):
        raise ValueError("segment must fit the record and contain at least two samples")
    shared = 0 if kind == "amplitude" else int(size * overlap / 100)
    hop = size - shared
    rate = 1 / report["step_median"]
    if window == "hann":
        w = np.hanning(size + 1)[:-1]
    elif window == "rectangular":
        w = np.ones(size)
    else:
        raise ValueError("choose hann or rectangular")
    bins = np.fft.rfftfreq(size, 1 / rate)
    scale = np.full(len(bins), 2.0)
    scale[0] = 1
    if size % 2 == 0:
        scale[-1] = 1
    if kind == "amplitude":
        scale /= w.sum()
    else:
        scale /= rate * np.dot(w, w)
    starts = np.arange(0, len(t) - size + 1, hop)
    centres = (t[starts] + t[starts + size - 1]) / 2
    result = np.zeros((len(starts), len(bins)) if kind == "spectrogram" else len(bins))
    for i, start in enumerate(starts):
        frame = np.asarray(v[start : start + size], float)
        magnitude = np.abs(np.fft.rfft((frame - frame.mean()) * w))
        if kind == "spectrogram":
            result[i] = magnitude**2 * scale
        elif kind == "psd":
            result += magnitude**2 * scale / len(starts)
        else:
            result = magnitude * scale
    return dict(
        frequency=bins,
        values=result,
        centres=centres,
        rate=rate,
        segment=size,
        overlap=shared,
        window=window,
        unused=int(len(t) - starts[-1] - size),
        kind=kind,
    )


def spectrum(times, values, window="hann"):
    """One-sided amplitude spectrum of uniformly sampled data."""
    estimate = spectral_estimate(times, values, window=window)
    return estimate["frequency"], estimate["values"]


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
    if t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all():
        raise ValueError("need at least two finite sample times")
    dt = np.diff(t)
    if np.any(dt <= 0):
        raise ValueError("times must increase")
    median = float(np.median(dt))
    gaps = [int(i) for i in np.flatnonzero(dt > 1.5 * median)]
    uniform = bool(np.allclose(dt, median, rtol=tolerance, atol=0))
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

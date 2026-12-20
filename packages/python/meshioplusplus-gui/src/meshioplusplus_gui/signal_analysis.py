"""Signal processing for time histories (no Qt)."""

from __future__ import annotations

import numpy as np


def resample(times, values, dt):
    t = np.asarray(times, float)
    grid = np.arange(t[0], t[-1] + dt * 0.5, dt)
    return grid, np.interp(grid, t, values)


def detrend(values, order=1, *, times=None):
    v = np.asarray(values, float)
    x = np.arange(len(v)) if times is None else np.asarray(times, float) - times[0]
    return v - np.polyval(np.polyfit(x, v, order), x)


def moving_average(values, width, edge="edge"):
    if width < 1 or width % 2 == 0:
        raise ValueError("width must be a positive odd integer")
    v = np.asarray(values, float)
    if edge not in ("edge", "reflect"):
        raise ValueError("choose edge or reflect padding")
    pad = np.pad(v, width // 2, mode=edge)
    return np.convolve(pad, np.ones(width) / width, mode="valid")


def _frame_fft(signal, start, weights):
    frame = np.asarray(signal[start : start + len(weights)], float)
    return np.fft.rfft((frame - frame.mean()) * weights)


def _channel(times, values):
    values = np.asarray(values)
    if (
        values.shape != times.shape
        or np.iscomplexobj(values)
        or not np.isfinite(values).all()
    ):
        raise ValueError("supply one finite real value per sample")
    return values


def spectral_estimate(
    times,
    values,
    kind="amplitude",
    *,
    window="hann",
    segment=0,
    overlap=50,
    excitation=None,
    power_floor=1e-8,
):
    """Single-channel spectra or a Welch H1 transfer from excitation to values.

    Timestamps are seconds. Subtract the mean of each complete frame. Use
    coherent gain for amplitude and window energy for density. The amplitude
    estimate always takes the whole record. Overlap is a percentage. Supply
    excitation as (times, values) on the same clock for a transfer estimate.
    """
    report = sampling_report(times)
    if not report["fft_ready"]:
        raise ValueError(
            f"Irregular sampling, gaps after {report['gaps']}. Check the clock before FFT."
        )
    t = np.asarray(times, float)
    v = _channel(t, values)
    if kind == "transfer":
        if excitation is None or not np.array_equal(t, excitation[0]):
            raise ValueError("choose an excitation with matching timestamps")
        drive = _channel(t, excitation[1])
        if not 0 <= power_floor < 1:
            raise ValueError("relative excitation power floor must be in [0, 1)")
    elif kind not in ("amplitude", "psd", "spectrogram"):
        raise ValueError("choose amplitude, psd, spectrogram or transfer")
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
    if kind == "transfer":
        if len(starts) < 2:
            raise ValueError("coherence needs at least two complete segments")
        drive_power = np.zeros_like(bins)
        cross = np.zeros_like(bins, dtype=complex)
    for i, start in enumerate(starts):
        output = _frame_fft(v, start, w)
        if kind == "transfer":
            source = _frame_fft(drive, start, w)
            drive_power += np.abs(source) ** 2 * scale / len(starts)
            cross += source.conj() * output * scale / len(starts)
        magnitude = np.abs(output)
        if kind == "spectrogram":
            result[i] = magnitude**2 * scale
        elif kind in ("psd", "transfer"):
            result += magnitude**2 * scale / len(starts)
        else:
            result = magnitude * scale
    estimate = dict(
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
    if kind == "transfer":
        used = len(t) - estimate["unused"]
        valid = drive_power > power_floor * drive_power.max()
        transfer = np.full(len(bins), np.nan + 1j * np.nan)
        coherence = np.full(len(bins), np.nan)
        transfer[valid] = cross[valid] / drive_power[valid]
        supported = valid & (result > 0)
        coherence[supported] = np.clip(
            np.abs(cross[supported]) ** 2
            / (drive_power[supported] * result[supported]),
            0,
            1,
        )
        edges = np.flatnonzero(np.diff(np.r_[False, valid, False]))
        bands = [(float(bins[a]), float(bins[b - 1])) for a, b in edges.reshape(-1, 2)]
        delays, correlation = cross_correlation(drive[:used], v[:used], 1 / rate)
        estimate.update(
            transfer=transfer,
            coherence=coherence,
            excitation_psd=drive_power,
            valid=valid,
            bands=bands,
            samples=used,
            coverage=(float(t[0]), float(t[used - 1])),
            delays=delays,
            correlation=correlation,
        )
    return estimate


def spectrum(times, values, window="hann"):
    """One-sided amplitude spectrum of uniformly sampled data."""
    estimate = spectral_estimate(times, values, window=window)
    return estimate["frequency"], estimate["values"]


def dominant_frequency(times, values):
    f, a = spectrum(times, values)
    return float(f[1:][np.argmax(a[1:])])


def cross_correlation(a, b, dt=1.0):
    """Mean-centred, energy-normalised linear correlation, positive when b lags."""
    a = np.asarray(a, float) - np.mean(a)
    b = np.asarray(b, float) - np.mean(b)
    delays = np.arange(1 - len(a), len(b)) * dt
    energy = np.linalg.norm(a) * np.linalg.norm(b)
    if not energy:
        return delays, np.full(len(delays), np.nan)
    n = 1 << (len(delays) - 1).bit_length()
    product = np.fft.rfft(b, n) * np.fft.rfft(a[::-1], n)
    return delays, np.fft.irfft(product, n)[: len(delays)] / energy


def lag(a, b, dt=1.0):
    """Delay of ``b`` relative to ``a`` from the peak of their cross-correlation."""
    delays, correlation = cross_correlation(a, b, dt)
    if not np.isfinite(correlation).any():
        raise ValueError("lag requires two varying signals")
    return float(delays[np.argmax(correlation)])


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
    if not np.isfinite(s).all() or np.any(np.asarray(s) <= 0):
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
    pairs. Each is resampled to the reference's median step and its lag is
    estimated inside ``window`` (``(start, end)`` in reference time, default
    the whole record). Returns one dict per observation with ``offset`` (add
    it to the observation's times to align it), ``shifted_times`` and the
    unchanged original ``times``, so the approved transform stays separate
    from the original clock."""
    rt = np.asarray(reference[0], float)
    step = sampling_report(rt)["step_median"]
    lo, hi = (rt[0], rt[-1]) if window is None else window
    if not np.isfinite([lo, hi]).all() or hi <= lo:
        raise ValueError("window end must be after its start")
    out = []
    for times, values in observations:
        t = np.asarray(times, float)
        sampling_report(t)
        start, stop = max(rt[0], t[0], lo), min(rt[-1], t[-1], hi)
        if stop - start < step:
            raise ValueError("not enough overlapping samples inside the window")
        grid = np.arange(start, stop + step * 0.5, step)
        grid = grid[grid <= stop + step * 1e-8]
        ref = np.interp(grid, rt, reference[1])
        obs = np.interp(grid, t, values)
        offset = -lag(ref, obs, step)
        out.append(
            dict(
                offset=offset,
                times=t,
                shifted_times=t + offset,
                window=[float(start), float(stop)],
            )
        )
    return out


def transform_history(
    source,
    kind,
    *,
    width=5,
    edge="edge",
    step=None,
    bridge=False,
    target=None,
    triggers=None,
    window=None,
):
    """Prepare a separate, serialisable history without touching its source."""
    t = np.asarray(source["times"], float)
    report = sampling_report(t)
    v = _channel(t, source["values"])
    recipe = dict(kind=kind, source=source["label"])
    if kind == "align":
        if target is None or target is source:
            raise ValueError("choose a second history to compare with")
        if triggers is None:
            (result,) = synchronise(
                (target["times"], target["values"]), [(t, v)], window
            )
            offset = result["offset"]
            recipe["window"] = result["window"]
        else:
            anchor, observed = triggers
            if not (
                target["times"][0] <= anchor <= target["times"][-1]
                and t[0] <= observed <= t[-1]
            ):
                raise ValueError("place each trigger inside its history")
            offset = anchor - observed
            recipe["triggers"] = list(triggers)
        recipe.update(
            offset=float(offset), target=target["label"], original_times=t.tolist()
        )
        t = t + offset
        suffix = f"aligned by {offset:g}"
    elif kind == "detrend":
        v = detrend(v, times=t)
        suffix = "detrended"
    elif kind in ("smooth", "resample"):
        if report["gaps"] and not bridge:
            raise ValueError(
                f"gaps after {report['gaps']}. Choose whether to bridge gaps."
            )
        recipe["bridge"] = bridge
        if kind == "smooth":
            if width > len(v):
                raise ValueError(f"the history has fewer than {width} samples")
            v = moving_average(v, width, edge)
            recipe.update(width=width, edge=edge)
            suffix = f"smoothed {width}" + (" reflected" if edge == "reflect" else "")
        else:
            if step is None or not np.isfinite(step) or not 0 < step <= t[-1] - t[0]:
                raise ValueError("choose a positive time step within the record")
            t, v = resample(t, v, step)
            inside = t <= source["times"][-1] + step * 1e-9
            t, v = t[inside], v[inside]
            recipe["step"] = step
            suffix = f"resampled {step:g} s"
    else:
        raise ValueError("unknown history transformation")
    return dict(
        label=f"{source['label']} ({suffix})",
        times=t.tolist(),
        values=v.tolist(),
        transform=recipe,
    )


def calibrate_history(sensor, prediction, gain, offset, uncertainty, censor=None):
    """Apply a linear calibration and weight only observations with a valid match."""
    from .observations import compare_histories

    if not np.isfinite([gain, offset]).all() or gain == 0:
        raise ValueError("choose finite calibration coefficients and a nonzero gain")
    t = np.asarray(sensor["times"], float)
    sampling_report(t)
    for column in (uncertainty, censor):
        if column is not None and not np.array_equal(column["times"], t):
            raise ValueError(
                "uncertainty and censor columns must match sensor timestamps"
            )
    sigma = _channel(t, uncertainty["values"]) * abs(gain)
    flags = np.zeros(len(t)) if censor is None else _channel(t, censor["values"])
    if not np.isin(flags, (0, 1)).all():
        raise ValueError("censor flags must be zero or one")
    values = np.asarray(sensor["values"], float) * gain + offset
    calibrated = dict(times=t.tolist(), values=values.tolist())
    matched = compare_histories(prediction, calibrated)
    metrics = weighted_fit_metrics(
        values, matched["prediction"], sigma, flags.astype(bool)
    )
    calibrated["transform"] = dict(
        kind="calibrate",
        source=sensor["label"],
        target=prediction["label"],
        gain=gain,
        offset=offset,
        uncertainty=uncertainty["label"],
        censor=None if censor is None else censor["label"],
        sigma=sigma.tolist(),
        censored=flags.astype(bool).tolist(),
        metrics=metrics,
    )
    return calibrated

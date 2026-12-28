"""Modal decompositions of a sequence, out of core (roadmap 15.8).

``sequence_pod(source, "U")`` returns the orthonormal modes that hold the most
energy of a field over time and ``sequence_dmd(source, "U")`` those that grow,
decay or oscillate at one rate each. See ``doc/modal_decomposition.md``.

**C++-core only, with no numpy fallback** (the ``laplacian_eigenmodes``
precedent). The core reads one step at a time and holds at most
``max_snapshots`` of them.
"""

from __future__ import annotations

__all__ = ["sequence_pod", "sequence_dmd"]


def _steps(source, field, file_format, times, time_from, sort, need_times):
    """``(times, read)``: the time of every step and a function that reads one,
    from files or from meshes in memory."""
    from ._sequence import TimeSeries, _entry_time

    if not isinstance(source, TimeSeries) and hasattr(source, "__iter__"):
        items = source if isinstance(source, str) else list(source)
        if not isinstance(items, str) and items:
            pairs = [i if isinstance(i, tuple) else (None, i) for i in items]
            if all(hasattr(mesh, "points") for _, mesh in pairs):
                meshes = [mesh for _, mesh in pairs]
                if times is None:
                    times = [k if t is None else t for k, (t, _) in enumerate(pairs)]
                if len(times) != len(meshes):
                    raise ValueError(
                        f"meshio++: sequence: {len(times)} time(s) for "
                        f"{len(meshes)} step(s)"
                    )
                return [float(t) for t in times], meshes.__getitem__
        source = items
    if not isinstance(source, TimeSeries):
        source = TimeSeries(
            source,
            file_format=file_format,
            times=times,
            time_from=time_from,
            sort=sort,
            arrays=[field],
        )
    elif times is not None:
        raise ValueError(
            "meshio++: sequence: a TimeSeries brings its own times; pass them when "
            "building it"
        )
    if need_times:
        resolved = [
            _entry_time(e, source._file_format, source._time_from, source._read_kwargs)
            for e in source.entries()
        ]
    else:
        resolved = [float(t) for t in source.times]
    return resolved, lambda index: source[index][1]


def sequence_pod(
    source,
    field: str,
    *,
    location: str = "point",
    num_modes: int = 10,
    subtract_mean: bool = True,
    mass_weighted: bool = True,
    method: str = "auto",
    oversampling: int = 10,
    power_iterations: int = 1,
    seed: int = 0,
    max_snapshots: int = 64,
    file_format: str | None = None,
    times=None,
    time_from: str = "auto",
    sort: bool = False,
    return_report: bool = False,
):
    """The proper orthogonal decomposition of one field over a sequence.

    :param source: a glob, a list of paths, a ``TimeSeries``, or meshes in memory
        (a list of them, or of ``(time, mesh)`` pairs).
    :param field: the numeric array, of any number of components.
    :param location: ``"point"`` or ``"cell"``.
    :param num_modes: modes to return at most.
    :param subtract_mean: decompose the fluctuation about the temporal mean.
    :param mass_weighted: weigh by the lumped mass (each cell's measure shared
        among its points), so the modes do not depend on the mesh's density.
    :param method: ``"snapshots"`` (the eigenvectors of the steps' inner
        products, exact), ``"randomized"`` (a Gaussian sketch, for thousands of
        steps) or ``"auto"``.
    :param oversampling, power_iterations, seed: the sketch's extra directions,
        the passes that refine it and its seed.
    :param max_snapshots: the most steps held in memory at once.
    :param file_format, times, time_from, sort: as ``read_sequence``.
    :param return_report: also return ``{"num_steps", "num_modes", "num_reads",
        "total_energy", "captured_energy", "method"}``.
    :returns: the first step's mesh with ``pod:mean`` and ``pod:mode_<k>`` at the
        location, and in ``field_data`` ``pod:singular_values``,
        ``pod:energy_fraction``, ``pod:time_coefficients`` (steps x modes) and
        ``pod:times``; or ``(mesh, report)``.
    :raises ValueError: on a missing array, fewer than two steps, a step of
        another shape, a value that is not finite, or a field that never varies.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op

    op = _core_op("sequence_pod")
    step_times, read = _steps(source, field, file_format, times, time_from, sort, True)
    res = op(
        step_times,
        read,
        str(field),
        location=str(location),
        num_modes=int(num_modes),
        method=str(method),
        oversampling=int(oversampling),
        power_iterations=int(power_iterations),
        seed=int(seed),
        max_snapshots=int(max_snapshots),
        subtract_mean=bool(subtract_mean),
        mass_weighted=bool(mass_weighted),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out


def sequence_dmd(
    source,
    field: str,
    *,
    location: str = "point",
    rank: int = 0,
    tolerance: float = 1e-10,
    delays: int = 1,
    sparsity: float = 0.0,
    time_step: float = 0.0,
    subtract_mean: bool = False,
    mass_weighted: bool = True,
    method: str = "auto",
    oversampling: int = 10,
    power_iterations: int = 1,
    seed: int = 0,
    max_snapshots: int = 64,
    max_directions: int = 64,
    file_format: str | None = None,
    times=None,
    time_from: str = "auto",
    sort: bool = False,
    return_report: bool = False,
):
    """The dynamic mode decomposition of one field over a sequence.

    Fits the linear map that takes each step to the next and returns its
    eigenvectors: modes that evolve as ``exp((growth + 2 pi i frequency) t)``.

    :param source, field, location: as ``sequence_pod``. The steps must be evenly
        spaced in time.
    :param rank: the rank of the map; 0 keeps every direction above
        ``tolerance`` times the strongest.
    :param tolerance: see ``rank``.
    :param delays: consecutive steps stacked into one state. A standing
        oscillation (one spatial shape whose amplitude oscillates) has no
        frequency in a single step and needs 2.
    :param sparsity: 0 keeps every mode; towards 1 keeps fewer, the ones that
        explain the most (Jovanovic, Schmid and Nichols 2014).
    :param time_step: the spacing of the steps; 0 takes it from their times.
    :param subtract_mean: fit the fluctuation about the mean, returned as
        ``dmd:mean``.
    :param mass_weighted, method, oversampling, power_iterations, seed,
        max_snapshots: as ``sequence_pod``.
    :param max_directions: the largest subspace kept when ``rank`` is 0.
    :param file_format, times, time_from, sort: as ``read_sequence``.
    :param return_report: also return ``{"num_steps", "rank", "num_modes",
        "num_reads", "time_step", "residual"}``.
    :returns: the first step's mesh with ``dmd:mode_<k>_real`` and ``_imag`` at the
        location, by descending amplitude, and in ``field_data``
        ``dmd:eigenvalues_real`` and ``_imag``, ``dmd:growth_rates``,
        ``dmd:frequencies`` and ``dmd:amplitudes``; or ``(mesh, report)``.
    :raises ValueError: as ``sequence_pod``, and when the steps are not evenly
        spaced or fewer than ``delays + 2``.
    :raises NotImplementedError: when the compiled C++ core is unavailable.
    """
    from ._hull import _core_op

    op = _core_op("sequence_dmd")
    step_times, read = _steps(
        source, field, file_format, times, time_from, sort, time_step == 0.0
    )
    res = op(
        step_times,
        read,
        str(field),
        location=str(location),
        rank=int(rank),
        tolerance=float(tolerance),
        delays=int(delays),
        sparsity=float(sparsity),
        time_step=float(time_step),
        method=str(method),
        oversampling=int(oversampling),
        power_iterations=int(power_iterations),
        seed=int(seed),
        max_snapshots=int(max_snapshots),
        max_directions=int(max_directions),
        subtract_mean=bool(subtract_mean),
        mass_weighted=bool(mass_weighted),
    )
    out = res.pop("mesh")
    return (out, res) if return_report else out

"""Delimited time series and simulation error at observed times. No GUI dependencies."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np


def read_table(path, delimiter=None, header=True, limit=None):
    """Read a UTF-8 table, optionally stopping after a preview of the data."""
    with open(path, encoding="utf-8-sig", newline="") as stream:
        if delimiter is None:
            sample = stream.read(8192)
            stream.seek(0)
            try:
                delimiter = csv.Sniffer().sniff(sample, delimiters=",\t;|").delimiter
            except csv.Error:
                delimiter = "\t" if Path(path).suffix.lower() == ".tsv" else ","
        reader = csv.reader(stream, delimiter=delimiter, strict=True)
        names, rows = [], []
        for record in reader:
            if not record:
                continue
            if not names:
                if len(record) < 2:
                    raise ValueError(
                        "Choose a delimiter that separates at least two columns."
                    )
                names = [
                    (title.strip() if header else "") or f"Column {i + 1}"
                    for i, title in enumerate(record)
                ]
                if header:
                    continue
            if len(record) != len(names):
                raise ValueError(
                    f"Line {reader.line_num} has {len(record)} columns, expected {len(names)}."
                )
            rows.append(record)
            if limit is not None and len(rows) >= limit:
                break
    if not rows:
        raise ValueError("No data rows found.")
    return names, rows, delimiter


def import_curves(
    path,
    time_column,
    value_columns,
    *,
    delimiter=None,
    header=True,
    time_scale=1.0,
    time_offset=0.0,
    value_scale=1.0,
    value_offset=0.0,
):
    """Validate all columns before returning any curves. Indices start at zero."""
    names, rows, _ = read_table(path, delimiter, header)
    columns = list(dict.fromkeys(value_columns))
    if (
        not columns
        or time_column in columns
        or any(i < 0 or i >= len(names) for i in [time_column, *columns])
    ):
        raise ValueError("Choose a time column and at least one separate value column.")
    if (
        not np.isfinite([time_scale, time_offset, value_scale, value_offset]).all()
        or time_scale <= 0
    ):
        raise ValueError("Use finite conversion factors and a positive time scale.")

    def convert(index, scale, offset):
        result = []
        for row, record in enumerate(rows, 1):
            token = record[index].strip()
            try:
                raw = (
                    float("nan")
                    if token.lower() in ("", "na", "n/a", "null")
                    else float(token)
                )
            except ValueError as exc:
                raise ValueError(
                    f"Data row {row}, column {index + 1} ({names[index]}) needs a number."
                ) from exc
            value = raw * scale + offset
            result.append(value if np.isfinite(value) else float("nan"))
        return result

    times = convert(time_column, time_scale, time_offset)
    if not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError("Times must be finite and strictly increasing.")
    curves = []
    for col in columns:
        values = convert(col, value_scale, value_offset)
        if not np.isfinite(values).any():
            raise ValueError(f"No finite observations in column {col + 1}.")
        title = (
            names[col] if names.count(names[col]) == 1 else f"{names[col]} [{col + 1}]"
        )
        curves.append(
            dict(
                source=Path(path).name,
                observed=True,
                label=f"Observed · {Path(path).stem} · {title}",
                times=times,
                values=values,
                time_column=time_column,
                value_column=col,
                time_scale=time_scale,
                time_offset=time_offset,
                value_scale=value_scale,
                value_offset=value_offset,
            )
        )
    return curves


def compare_histories(prediction, reference):
    """Interpolate predictions at reference times without extrapolating or filling gaps."""
    t = np.asarray(prediction["times"], dtype=float)
    y = np.asarray(prediction["values"], dtype=float)
    x = np.asarray(reference["times"], dtype=float)
    measured = np.asarray(reference["values"], dtype=float)
    if not len(t) or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
        raise ValueError("Prediction times must be finite and strictly increasing.")
    fitted = np.interp(
        x, t, np.where(np.isfinite(y), y, np.nan), left=np.nan, right=np.nan
    )
    residual = fitted - measured
    valid = np.isfinite(residual)
    if not valid.any():
        raise ValueError("No overlapping finite samples. Check time units and offsets.")
    errors = residual[valid]
    peak = np.flatnonzero(valid)[np.abs(errors).argmax()]
    scale = np.abs(errors).max()
    return dict(
        times=x,
        reference=measured,
        prediction=fitted,
        residual=residual,
        count=int(valid.sum()),
        bias=float(errors.mean()),
        mae=float(np.abs(errors).mean()),
        rmse=float(scale * np.sqrt(np.mean((errors / scale) ** 2))) if scale else 0.0,
        peak=int(peak),
    )


def export_errors(path, result):
    """Keep unmatched observations in the output with empty numeric cells."""
    with open(path, "w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        keys = ("times", "reference", "prediction", "residual")
        writer.writerow(("time", *keys[1:]))
        for row in zip(*(result[key] for key in keys)):
            writer.writerow([value if np.isfinite(value) else "" for value in row])

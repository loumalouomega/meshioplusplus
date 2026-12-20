"""Portable evidence for field samples and transient limit occurrences."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import re
import zipfile
from dataclasses import asdict
from html import escape
from pathlib import Path

import numpy as np

from . import diagnostics_bundle
from . import results_display as rd
from . import scenes
from .project import sha256_file
from .workflow import result_digest

DISPOSITIONS = ("Open", "Approved", "Rejected")
_PATH = re.compile(r"""(?<![\w/])(?:[A-Za-z]:[\\/]|\\\\|/)[^\s"'<>]+""")


def _redact(value):
    if isinstance(value, str):
        return _PATH.sub("<path>", diagnostics_bundle.redact(value))
    if isinstance(value, dict):
        return {_redact(k): _redact(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_redact(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def _json(data):
    return json.dumps(data, sort_keys=True, allow_nan=False, indent=2).encode()


def _hash(data):
    return hashlib.sha256(data).hexdigest()


def _frame(doc, step):
    if doc.series is None:
        if step != 0:
            raise ValueError("Missing result frame")
        return None, doc.mesh
    if not 0 <= step < len(doc.series):
        raise ValueError("Missing result frame")
    if step == doc.step:
        return float(doc.time), doc.mesh
    time, mesh = doc.series[step]
    return float(time), mesh


def _sample(doc, pin):
    time, mesh = _frame(doc, pin["frame"])
    source = dict(time=time, result=result_digest(mesh))
    if isinstance(doc.source, (str, Path)) and Path(doc.source).is_file():
        source["input"] = sha256_file(Path(doc.source))
    if pin["event"]:
        curve = _curve(doc, pin["event"]["governing"])
        index = pin["event"]["sample"]
        if float(curve["times"][index]) != pin["event"]["peak_time"]:
            raise ValueError("Missing event sample time")
        value = curve["values"][index]
        if "source_ids" in curve and curve["source_ids"][index] != pin["id"]:
            raise ValueError("Governing entity changed")
        for role in pin["event"]["sources"]:
            history = _curve(doc, role)
            source.setdefault("entities", []).append(
                _redact(history.get("source_ids", []))
            )
            for column in ("times", "values"):
                source.setdefault("curves", []).append(
                    _hash(np.asarray(history[column], float).tobytes())
                )
        if pin["id"] is not None:
            rd.index_of_id(mesh, pin["entity"], pin["id"])
    else:
        assoc, values = rd.field_values(mesh, pin["field"], pin["component"])
        if assoc != ("point" if pin["entity"] == "node" else "cell"):
            raise ValueError("Field and entity have different associations")
        value = values[rd.index_of_id(mesh, pin["entity"], pin["id"])]
    if not np.isfinite(value):
        raise ValueError("No finite sample")
    return dict(value=float(value), time=time, digest=_hash(_json(source)))


def _curve(doc, role):
    matches = [
        h
        for h in doc.histories
        if all(_redact(h.get(key)) == value for key, value in role.items())
    ]
    if len(matches) != 1:
        raise ValueError("History missing or ambiguous")
    return matches[0]


def pin(
    doc,
    field,
    entity,
    item,
    lower=None,
    upper=None,
    unit="",
    note="",
    camera=None,
    component=None,
    frame=None,
    event=None,
):
    """Freeze a sample and its bounds before any rerun."""
    limits = [v for v in (lower, upper) if v is not None]
    if (
        not limits
        or not np.isfinite(limits).all()
        or (len(limits) == 2 and lower > upper)
    ):
        raise ValueError("Supply finite ordered bounds")
    if not event and entity not in ("node", "cell"):
        raise ValueError("Choose a node or cell")
    row = dict(
        document=doc.name,
        field=field,
        component=component,
        entity=entity,
        id=item,
        frame=doc.step if frame is None else frame,
        camera=scenes.camera_state(camera),
        lower=lower,
        upper=upper,
        unit=unit,
        note=note,
        disposition="Open",
        event=event,
    )
    row["original"] = _sample(doc, row)
    return _redact(row)


def event_pin(doc, result, occurrence, limit, camera=None, note=""):
    """Keep contributing histories, displayed IDs and missing-data intervals."""
    peak = occurrence.governing

    def role(name):
        curve = doc.histories[result["sources"][name]]
        return _redact(
            {
                k: curve[k]
                for k in (
                    "entity",
                    "id",
                    "field",
                    "component",
                    "label",
                    "statistic",
                    "unit",
                )
                if k in curve
            }
        )

    history = doc.histories[result["sources"][peak.source]]
    item = history.get("id")
    if "source_ids" in history:
        item = history["source_ids"][peak.peak_index]
    names = list(dict.fromkeys(e.source for e in occurrence.contributors))
    anchors = []
    for part in occurrence.contributors:
        curve = doc.histories[result["sources"][part.source]]
        identifier = (
            curve["source_ids"][part.peak_index]
            if "source_ids" in curve
            else curve.get("id")
        )
        anchors.append(
            dict(
                source=part.source,
                entity=curve.get("entity"),
                id=identifier,
                frame=part.peak_index,
            )
        )
    event = dict(
        anchors=anchors,
        governing=role(peak.source),
        sources=[role(name) for name in names],
        occurrence=asdict(occurrence),
        sample=peak.peak_index,
        peak_time=peak.peak_time,
        unresolved=occurrence.unresolved,
        gaps=[
            dict(source=name, intervals=result["gaps"].get(name, [])) for name in names
        ],
        limit=asdict(limit),
    )
    frame = doc.step
    if doc.series is not None:
        frame = int(np.argmin(np.abs(np.asarray(doc.series.times) - peak.peak_time)))
    return pin(
        doc,
        history.get("field", peak.source),
        history.get("entity", "history"),
        item,
        limit.lower,
        limit.upper,
        history.get("unit", ""),
        note,
        camera,
        history.get("component"),
        frame,
        event,
    )


def outside(row, value):
    return (row["lower"] is not None and value < row["lower"]) or (
        row["upper"] is not None and value > row["upper"]
    )


def evaluate(row, doc):
    """Compare with the frozen sample and invalidate stale sign-off."""
    old = row["original"]
    try:
        if doc is None:
            raise ValueError("No document")
        current = _sample(doc, row)
        if current["time"] != old["time"]:
            raise ValueError("Missing physical time")
    except (ValueError, TypeError, KeyError, IndexError, OSError) as exc:
        current = dict(reason=str(exc))
        status = "Missing reference"
    else:
        if current == old:
            status = "Unchanged"
        elif outside(row, old["value"]) and not outside(row, current["value"]):
            status = "Resolved"
        else:
            status = "Changed evidence"
    if status != "Unchanged":
        row["disposition"] = "Open"
    row["comparison"] = _redact(dict(status=status, **current))
    return status


def _csv(rows):
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(
        (
            "Pin",
            "Frame",
            "Time",
            "Entity",
            "ID",
            "Field",
            "Lower",
            "Upper",
            "Value",
            "Unit",
            "Disposition",
            "Comparison",
            "New value",
        )
    )
    for i, r in enumerate(rows, 1):
        comparison = r.get("comparison", {})
        values = [
            i,
            r["frame"],
            r["original"]["time"],
            r["entity"],
            r["id"],
            r["field"],
            r["lower"],
            r["upper"],
            r["original"]["value"],
            r["unit"],
            r["disposition"],
            comparison.get("status"),
            comparison.get("value"),
        ]
        writer.writerow(
            [
                (
                    "'" + v
                    if isinstance(v, str)
                    and v.lstrip().startswith(("=", "+", "-", "@"))
                    else v
                )
                for v in values
            ]
        )
    return buf.getvalue().encode()


def save(path, rows, images):
    """Self-contained ZIP with a browser-readable static index and original evidence."""
    if not rows or len(rows) != len(images):
        raise ValueError("Each review pin needs evidence")
    rows = _redact(rows)
    files = {"review.json": _json(rows), "samples.csv": _csv(rows)}
    html = [
        '<!doctype html><meta charset="utf-8"><title>Study review</title><h1>Study review</h1><a href="samples.csv">Sample values (CSV)</a>'
    ]
    for i, (r, image) in enumerate(zip(rows, images), 1):
        name = f"frame-{i}.png"
        files[name] = image
        heading = f"{i}. {r['document']} · frame {r['frame']} · {r['field']} = {r['original']['value']} {r['unit']} · {r['disposition']}"
        html.append(
            f'<h2>{escape(heading)}</h2><a href="{name}"><img width="320" alt="Evidence {i}" src="{name}"></a><p>{escape(r["note"])}</p>'
        )
        if r.get("comparison"):
            result = r["comparison"]
            summary = (
                f"{result['status']} · {result.get('value', result.get('reason', ''))}"
            )
            html.append(f"<p>{escape(summary)}</p>")
        if r.get("event"):
            html.append(
                "<details><summary>Occurrence and gaps</summary><pre>"
                + escape(_json(r["event"]).decode())
                + "</pre></details>"
            )
    files["index.html"] = "\n".join(html).encode()
    files["manifest.json"] = _json({key: _hash(data) for key, data in files.items()})
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, data in files.items():
            archive.writestr(name, data)
    return Path(path)


def load(path):
    """Read without extracting any archive paths or running embedded code."""
    try:
        with zipfile.ZipFile(path) as archive:
            hashes = json.loads(archive.read("manifest.json"))
            rows = json.loads(archive.read("review.json"))
            names = [f"frame-{i + 1}.png" for i in range(len(rows))]
            expected = {"review.json", "index.html", "samples.csv", *names}
            if (
                set(hashes) != expected
                or len(archive.namelist()) != len(expected) + 1
                or any(_hash(archive.read(n)) != hashes[n] for n in expected)
            ):
                raise ValueError("Review checksum mismatch")
            if not isinstance(rows, list) or not rows:
                raise ValueError("Review has no pins")
            for row in rows:
                if (
                    not all(
                        isinstance(row[k], str)
                        for k in ("document", "field", "entity", "unit", "note")
                    )
                    or not isinstance(row["frame"], int)
                    or row["frame"] < 0
                ):
                    raise ValueError("Invalid review pin")
                if not np.isfinite(row["original"]["value"]):
                    raise ValueError("Invalid sample value")
                scenes.camera_state(row["camera"])
                if row["disposition"] not in DISPOSITIONS:
                    raise ValueError("Invalid disposition")
            return rows, [archive.read(n) for n in names]
    except (zipfile.BadZipFile, KeyError, TypeError, AttributeError) as exc:
        raise ValueError("Invalid review archive") from exc


def evidence(session, row):
    """Render the recorded frame in isolation, leaving live steps and cameras intact."""
    from copy import copy
    from dataclasses import replace
    from tempfile import TemporaryDirectory

    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    from .render import Scene, capture_png

    doc = session.document()
    _, mesh = _frame(doc, row["frame"])
    view = replace(doc.view, visible=True)
    if row["field"].startswith(("point:", "cell:")):
        view.color_by = row["field"]
        view.component = row["component"]
    isolated = copy(session)
    isolated.documents = {
        doc.name: replace(doc, mesh=mesh, step=row["frame"], view=view)
    }
    isolated.namespace = dict(session.namespace, mesh=mesh)
    isolated._listeners = []
    scene = Scene(isolated)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.SetSize(640, 420)
    window.AddRenderer(scene.renderer)
    try:
        if row["camera"]:
            scene.apply_camera_state(row["camera"])
        else:
            scene.reset_camera()
            row["camera"] = scene.camera_state()
        if row["id"] is not None:
            scene.mark_found(isolated.find(row["entity"], row["id"]))
        with TemporaryDirectory() as folder:
            path = Path(folder) / "evidence.png"
            capture_png(window, scene.renderer, str(path))
            return path.read_bytes()
    finally:
        window.Finalize()

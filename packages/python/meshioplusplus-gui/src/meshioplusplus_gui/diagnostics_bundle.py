"""User-previewed diagnostic bundles with redaction (no Qt)."""

from __future__ import annotations

import json
import os
import re
import zipfile

MODEL_SUFFIXES = (
    ".msh",
    ".vtk",
    ".vtu",
    ".stl",
    ".step",
    ".stp",
    ".inp",
    ".mesh",
    ".exo",
    ".mphtxt",
    ".mio",
    ".mioproj",
)


def redact(text, home=None, user=None):
    """Replace home directories and user names with placeholders."""
    home = home or os.path.expanduser("~")
    if home and home != "/":
        text = text.replace(home, "<home>")
    text = re.sub(r"(/home/|/Users/)[^/\s]+", r"\1<user>", text)
    text = re.sub(r"([A-Za-z]:\\Users\\)[^\\\s]+", r"\1<user>", text)
    if user:
        text = text.replace(user, "<user>")
    return text


def strip_literals(text):
    """Replace quoted strings (file and document names) with a placeholder, so
    a step keeps its command but not what it was applied to."""
    return re.sub(r"""(['"]).*?\1""", '"…"', text)


def collect(versions, backend, steps, log="", include_log=False, **extra):
    """The bundle's contents, ready to preview before anything is written."""
    bundle = dict(versions=dict(versions), rendering_backend=backend, steps=list(steps))
    bundle.update(extra)
    if include_log:
        bundle["log"] = redact(log)
    return bundle


def preview(bundle):
    return json.dumps(bundle, indent=2, sort_keys=True)


def write(path, bundle, files=()):
    """Write the bundle; model files are refused so project data never leaves."""
    for f in files:
        if f.lower().endswith(MODEL_SUFFIXES):
            raise ValueError(f"{os.path.basename(f)} looks like model data")
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("bundle.json", preview(bundle))
        for f in files:
            z.write(f, os.path.basename(f))
    return path

"""Validate generated doc/public/pipeline.schema.json (roadmap 4.23)."""

from __future__ import annotations

import json
import pathlib
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
SCHEMA_PATH = ROOT / "doc" / "public" / "pipeline.schema.json"
GEN_TOOL = ROOT / "tools" / "gen_pipeline_table.py"


def _load_schema():
    return json.loads(SCHEMA_PATH.read_text(encoding="utf-8"))


def test_pipeline_schema_is_up_to_date():
    proc = subprocess.run(
        [sys.executable, str(GEN_TOOL), "--check"],
        capture_output=True,
        text=True,
        cwd=str(ROOT),
    )
    assert proc.returncode == 0, proc.stderr


def test_pipeline_schema_validates_doc_example_and_rejects_typos():
    jsonschema = pytest.importorskip("jsonschema")
    schema = _load_schema()
    validator = jsonschema.Draft202012Validator(schema)

    example = {
        "Version": 1,
        "Input": {"Path": "bracket.msh", "Format": "gmsh"},
        "Operations": [
            {"Op": "Transform", "RotateAxis": [0, 0, 1], "RotateDegrees": 45},
            {"Op": "Gradient", "Array": "temperature", "Operator": "gradient"},
            {"Op": "ConvertCells", "Mode": "simplexify"},
            {
                "Op": "Refine",
                "Array": "temperature:gradient",
                "Compare": ">",
                "Value": 0.5,
                "Closure": "redgreen",
            },
            {"Op": "Clean"},
            {"Op": "Quality"},
        ],
        "Output": {"Path": "out.vtu", "Encoding": "binary", "Codec": "zlib"},
    }
    validator.validate(example)

    # Unknown step name must fail.
    bad_op = {"Operations": [{"Op": "DoesNotExist"}]}
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(bad_op)

    # Misspelled key on a valid step must fail.
    bad_key = {"Operations": [{"Op": "Clean", "WeldTypo": True}]}
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(bad_key)

    # Wrong value type must fail.
    bad_type = {"Operations": [{"Op": "Clean", "Weld": "yes"}]}
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(bad_type)

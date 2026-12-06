"""Provenance as the standard documents: W3C PROV-JSON and RO-Crate (roadmap 12.1).

meshio++ records what produced a file in its own block (``doc/provenance.md``):
the source, the target format, the operation chain and the conversion
assumptions, rendered into the file's header and read back by
:func:`~meshioplusplus.read_metadata`. A reviewer or a data repository wants
the standard forms instead, so this module turns that record into them:

- :func:`provenance_to_prov` -- a PROV-JSON document: an entity per file (the
  input and the output, with their SHA-256 when the file is at hand), an
  activity per recorded operation, chained by ``wasInformedBy``, one write
  activity, and meshio++ as the software agent with its version.
- :func:`write_ro_crate` -- an ``ro-crate-metadata.json`` (RO-Crate 1.1)
  describing a directory's output files with their formats, sizes and
  digests, and, when their provenance is known, one ``CreateAction`` per
  output naming its input and meshio++ as the instrument (the Process Run
  Crate profile's shape).

A ``Mesh`` carries no history (``doc/provenance.md``, *Sourcing the operation
chain*), so the record comes from where meshio++ keeps it: a live
:class:`~meshioplusplus._provenance.Record` (``scope.get()``), or the block a
written file carries. Python-only, and pure: nothing here reaches the core.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import os
import re

from .__about__ import __version__

#: The namespace of the ``mio:`` attributes in a PROV-JSON document.
PROV_NAMESPACE = "https://loumalouomega.github.io/meshioplusplus/prov#"

_TAG_RE = re.compile(r"^Written by meshio\+\+ v(?P<version>\S+)$")
_SOURCE_RE = re.compile(r"^Converted from (?P<path>.+?)(?: \((?P<fmt>[^()]+)\))?$")
_TARGET_RE = re.compile(r"^Written as (?P<fmt>\S+)(?: \((?P<extras>.*)\))?$")
_NOTE_RE = re.compile(r"^Note \[(?P<cat>[^\]]*)\]: (?P<detail>.*)$")


def _sha256(path):
    if not os.path.isfile(path):
        return None
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _record_from_lines(lines):
    """A provenance block's lines (as ``read_metadata`` returns them) -> a
    :class:`~meshioplusplus._provenance.Record` plus the writing version."""
    from ._provenance import Note, Record

    rec = Record()
    version = None
    for line in lines:
        m = _TAG_RE.match(line)
        if m:
            version = m.group("version")
            continue
        m = _SOURCE_RE.match(line)
        if m:
            path = m.group("path")
            rec.source_path = "" if path == "(in-memory)" else path
            rec.source_format = m.group("fmt") or ""
            continue
        m = _TARGET_RE.match(line)
        if m:
            rec.target_format = m.group("fmt")
            for extra in (m.group("extras") or "").split(", "):
                if extra.startswith("codec="):
                    rec.codec = extra[len("codec=") :]
                elif extra.startswith("float_format="):
                    rec.float_format = extra[len("float_format=") :]
                elif extra:
                    rec.encoding = extra
            continue
        if line.startswith("Operation: "):
            rec.operations.append(line[len("Operation: ") :])
            continue
        m = _NOTE_RE.match(line)
        if m:
            rec.notes.append(Note(m.group("cat"), m.group("detail")))
            continue
        if line.startswith("Timestamp: "):
            rec.timestamp = line[len("Timestamp: ") :]
    return rec, version


def _resolve_record(source):
    """``source`` -> ``(Record, output path or None, writing version)``."""
    from ._provenance import Record

    if isinstance(source, Record):
        return source, None, __version__
    if isinstance(source, (str, os.PathLike)):
        from ._helpers import read_metadata

        path = os.fspath(source)
        meta = read_metadata(path)
        rec, version = _record_from_lines(meta.get("provenance", []))
        if not rec.target_format:
            rec.target_format = meta.get("format", "") or ""
        return rec, path, version
    raise TypeError(
        "meshio++: provenance_to_prov: expected a provenance Record or the path "
        f"of a written file, got {type(source).__name__}"
    )


def _qualified(prefix, text):
    """A PROV qualified name: ``prefix:`` plus ``text`` with the characters a
    QName's local part cannot hold replaced."""
    return prefix + ":" + re.sub(r"[^A-Za-z0-9_.\-]", "_", text)


def provenance_to_prov(source, *, output=None):
    """The provenance of a file, as a W3C PROV-JSON document (a ``dict``).

    ``source`` is a live :class:`~meshioplusplus._provenance.Record` (what
    ``_provenance.scope(...).get()`` returns) or the path of a file meshio++
    wrote, whose block is read back with
    :func:`~meshioplusplus.read_metadata` (``Mode.OFF``, the default, writes
    only the credit line, so a file written without a scope yields the agent
    and the output alone). ``output`` names the written file when ``source``
    is a ``Record``; a path ``source`` is its own output.

    The document has: ``mio:input`` (the ``Converted from`` file, with its
    SHA-256 when it exists here) and ``mio:output`` entities, one activity per
    recorded operation in order (``wasInformedBy`` its predecessor), a
    ``mio:write`` activity that ``used`` the input and generated the output,
    the ``mio:meshioplusplus`` software agent (``prov:SoftwareAgent`` with its
    version) every activity ``wasAssociatedWith``, and the output
    ``wasDerivedFrom`` the input. Conversion notes and the timestamp are
    attributes of the write activity. Serialize it with ``json.dumps``.
    """
    rec, path, version = _resolve_record(source)
    if output is not None:
        path = os.fspath(output)

    doc = {
        "prefix": {"mio": PROV_NAMESPACE},
        "entity": {},
        "activity": {},
        "agent": {},
        "used": {},
        "wasGeneratedBy": {},
        "wasAssociatedWith": {},
        "wasInformedBy": {},
        "wasDerivedFrom": {},
    }
    agent = "mio:meshioplusplus"
    doc["agent"][agent] = {
        "prov:type": {"$": "prov:SoftwareAgent", "type": "prov:QUALIFIED_NAME"},
        "prov:label": "meshio++",
        "mio:version": version or __version__,
    }

    write = "mio:write"
    write_attrs = {"prov:label": f"write {rec.target_format or 'file'}"}
    if rec.timestamp:
        write_attrs["prov:endTime"] = rec.timestamp
    for key, value in (
        ("mio:targetFormat", rec.target_format),
        ("mio:encoding", rec.encoding),
        ("mio:codec", rec.codec),
        ("mio:floatFormat", rec.float_format),
    ):
        if value:
            write_attrs[key] = value
    if rec.notes:
        write_attrs["mio:notes"] = [f"[{n.category}] {n.detail}" for n in rec.notes]

    # The operation chain, then the write, each informed by the one before.
    chain = []
    for i, op in enumerate(rec.operations):
        name = f"mio:operation{i + 1}"
        doc["activity"][name] = {"prov:label": op, "mio:operation": op}
        chain.append(name)
    doc["activity"][write] = write_attrs
    chain.append(write)
    for i in range(1, len(chain)):
        doc["wasInformedBy"][f"_:informed{i}"] = {
            "prov:informed": chain[i],
            "prov:informant": chain[i - 1],
        }
    for i, act in enumerate(chain):
        doc["wasAssociatedWith"][f"_:assoc{i + 1}"] = {
            "prov:activity": act,
            "prov:agent": agent,
        }

    input_entity = None
    if rec.source_path or rec.source_format:
        input_entity = "mio:input"
        attrs = {"prov:label": rec.source_path or "(in-memory)"}
        if rec.source_path:
            attrs["mio:path"] = rec.source_path
            digest = _sha256(rec.source_path)
            if digest:
                attrs["mio:sha256"] = digest
        if rec.source_format:
            attrs["mio:format"] = rec.source_format
        doc["entity"][input_entity] = attrs
        doc["used"]["_:used1"] = {
            "prov:activity": chain[0],
            "prov:entity": input_entity,
        }

    output_entity = "mio:output"
    attrs = {"prov:label": path or "(not named)"}
    if path:
        attrs["mio:path"] = path
        digest = _sha256(path)
        if digest:
            attrs["mio:sha256"] = digest
    if rec.target_format:
        attrs["mio:format"] = rec.target_format
    doc["entity"][output_entity] = attrs
    doc["wasGeneratedBy"]["_:gen1"] = {
        "prov:entity": output_entity,
        "prov:activity": write,
    }
    if input_entity is not None:
        doc["wasDerivedFrom"]["_:derived1"] = {
            "prov:generatedEntity": output_entity,
            "prov:usedEntity": input_entity,
        }
    # PROV-JSON omits empty relation maps.
    return {k: v for k, v in doc.items() if v}


def _crate_file_id(path, directory):
    rel = os.path.relpath(os.path.abspath(path), os.path.abspath(directory))
    if rel.startswith(".."):
        raise ValueError(
            f"meshio++: write_ro_crate: '{path}' is not inside the crate directory "
            f"'{directory}'"
        )
    return rel.replace(os.sep, "/")


def write_ro_crate(
    directory,
    outputs,
    *,
    name=None,
    description=None,
    license=None,
    provenance=True,
    date_published=None,
):
    """Describe ``outputs`` as an RO-Crate: write ``ro-crate-metadata.json``.

    ``directory`` is the crate's root (created if absent); ``outputs`` are the
    files to list, inside it (a path relative to ``directory`` is taken as
    such). Each becomes a ``File`` with its ``encodingFormat`` (the meshio++
    format name, from :func:`~meshioplusplus.read_metadata`), ``contentSize``
    and ``sha256``. With ``provenance=True`` (the default), each output whose
    provenance block names a source gets a ``CreateAction`` (``object`` the
    source, ``result`` the output, ``instrument`` meshio++ as a
    ``SoftwareApplication`` with its version), and its PROV-JSON document is
    written beside it as ``<output>.prov.json`` and listed too. ``name``,
    ``description``, ``license`` (a URL or SPDX id) and ``date_published``
    (default: today, UTC) describe the root dataset.

    Returns the path of the metadata file written.
    """
    from ._helpers import read_metadata

    directory = os.fspath(directory)
    os.makedirs(directory, exist_ok=True)
    if isinstance(outputs, (str, os.PathLike)):
        outputs = [outputs]
    paths = []
    for out in outputs:
        out = os.fspath(out)
        if not os.path.isabs(out) and not os.path.exists(out):
            out = os.path.join(directory, out)
        if not os.path.isfile(out):
            raise FileNotFoundError(f"meshio++: write_ro_crate: no file '{out}'")
        paths.append(out)
    if not paths:
        raise ValueError("meshio++: write_ro_crate: no outputs to describe")

    software = "#meshioplusplus"
    graph = [
        {
            "@id": "ro-crate-metadata.json",
            "@type": "CreativeWork",
            "conformsTo": {"@id": "https://w3id.org/ro/crate/1.1"},
            "about": {"@id": "./"},
        },
    ]
    root = {
        "@id": "./",
        "@type": "Dataset",
        "name": name or os.path.basename(os.path.abspath(directory)),
        "description": description
        or "Meshes written by meshio++, described as an RO-Crate.",
        "datePublished": date_published
        or datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
        "hasPart": [],
    }
    if license:
        root["license"] = {"@id": license} if "://" in license else license
    graph.append(root)
    entities = []
    actions = []
    for i, path in enumerate(paths):
        file_id = _crate_file_id(path, directory)
        meta = read_metadata(path)
        entity = {
            "@id": file_id,
            "@type": "File",
            "name": os.path.basename(path),
            "contentSize": str(os.path.getsize(path)),
            "sha256": _sha256(path),
        }
        if meta.get("format"):
            entity["encodingFormat"] = meta["format"]
        root["hasPart"].append({"@id": file_id})
        entities.append(entity)
        if not provenance:
            continue
        rec, version = _record_from_lines(meta.get("provenance", []))
        if not (rec.source_path or rec.source_format or rec.operations):
            continue
        prov_path = path + ".prov.json"
        prov = provenance_to_prov(path)
        with open(prov_path, "w", encoding="utf-8") as f:
            json.dump(prov, f, indent=2, sort_keys=True)
            f.write("\n")
        prov_id = _crate_file_id(prov_path, directory)
        root["hasPart"].append({"@id": prov_id})
        entities.append(
            {
                "@id": prov_id,
                "@type": "File",
                "name": os.path.basename(prov_path),
                "encodingFormat": "application/json",
                "description": f"W3C PROV-JSON provenance of {file_id}",
                "about": {"@id": file_id},
            }
        )
        action = {
            "@id": f"#write-{i + 1}",
            "@type": "CreateAction",
            "name": f"meshio++ wrote {file_id}",
            "instrument": {"@id": software},
            "result": {"@id": file_id},
        }
        if rec.timestamp:
            action["endTime"] = rec.timestamp
        if rec.operations:
            action["description"] = "; ".join(rec.operations)
        if rec.source_path:
            source = {"@type": "File", "name": rec.source_path}
            try:
                # Inside the crate: a data entity, part of the root dataset.
                source["@id"] = _crate_file_id(rec.source_path, directory)
                contained = os.path.isfile(
                    os.path.join(directory, *source["@id"].split("/"))
                )
            except ValueError:
                contained = False
            if not contained:
                # Not in the crate: a contextual entity naming where it was.
                source["@id"] = f"#source-{i + 1}"
                source["@type"] = "CreativeWork"
            if rec.source_format:
                source["encodingFormat"] = rec.source_format
            action["object"] = {"@id": source["@id"]}
            if not any(e["@id"] == source["@id"] for e in entities):
                entities.append(source)
                if contained and {"@id": source["@id"]} not in root["hasPart"]:
                    root["hasPart"].append({"@id": source["@id"]})
        actions.append(action)
    if actions:
        entities.append(
            {
                "@id": software,
                "@type": "SoftwareApplication",
                "name": "meshio++",
                "url": "https://github.com/loumalouomega/meshioplusplus",
                "version": __version__,
            }
        )
        root["mentions"] = [{"@id": a["@id"]} for a in actions]
    graph.extend(entities)
    graph.extend(actions)
    document = {"@context": "https://w3id.org/ro/crate/1.1/context", "@graph": graph}
    out = os.path.join(directory, "ro-crate-metadata.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(document, f, indent=2)
        f.write("\n")
    return out

"""Reading meshes from URLs (roadmap 7.1.2).

``read("https://example.org/cube.vtu")``, ``s3://bucket/run/step_010.vtu``,
``gs://...`` and every other protocol `fsspec <https://filesystem-spec.readthedocs.io>`_
knows: the file is fetched into a private temporary directory under its own
name and read as a local path, so format inference, the compressed-file
handling (``cube.msh.gz``) and every reader work unchanged. ``fsspec`` is an
optional dependency (the ``remote`` extra); the object stores need their own
filesystem package (``s3fs``, ``gcsfs``, ``adlfs``). A chained URL such as
``simplecache::https://...`` keeps a local copy between reads, keyed on the URL
alone; ``read(url, cache=directory)`` keeps one keyed on the bytes, checked on
every read and refetched when the server says the file changed.

Multi-file formats (one whose data lives in files beside the one named) are
refused by name, as they are for buffers. ``file://`` URLs are read too, which
is mostly useful in tests.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import tempfile
from contextlib import contextmanager
from pathlib import PurePosixPath
from typing import Mapping, Union
from urllib.parse import unquote, urlparse, urlunparse

from . import _provenance
from ._exceptions import ReadError

# A URL scheme: a letter, then letters, digits, `+`, `-` or `.`, then `://`.
# Needs two characters at least, so a Windows drive (`C:\`, `C://x`) never
# matches; chained fsspec URLs (`simplecache::https://`) start with one too.
_SCHEME = re.compile(r"^[A-Za-z][A-Za-z0-9+.-]+://")


def is_url(source) -> bool:
    """Whether ``source`` is a URL rather than a local path."""
    if isinstance(source, os.PathLike):
        return False
    return isinstance(source, str) and bool(_SCHEME.match(source.split("::")[-1]))


def _fsspec():
    try:
        import fsspec
    except ImportError:
        raise ReadError(
            "meshio++: reading a URL needs the optional 'fsspec' package "
            "(pip install fsspec, or meshioplusplus[remote])"
        ) from None
    return fsspec


def url_name(url: str) -> str:
    """The file name a URL's path ends in (query and fragment dropped)."""
    path = urlparse(url.split("::")[-1]).path
    name = PurePosixPath(unquote(path)).name.replace("\\", "_")
    return "download" if name in ("", ".", "..") else name


def refuse_multi_file(url: str, file_format) -> None:
    """Refuse a multi-file format by name: a fetched copy has no siblings."""
    from pathlib import Path

    from ._compressed import compression_of, decompressed_name
    from ._helpers import _MULTIFILE_FORMATS, _filetypes_from_path

    def multi(fmt):
        return fmt in _MULTIFILE_FORMATS or fmt == "openfoam"

    if file_format:
        candidates = [file_format]
    else:
        name = Path(url_name(url))
        suffix = compression_of(name)
        if suffix:
            try:
                name = decompressed_name(name, suffix)
            except OSError:
                pass  # a zip named by its member; inferred after the fetch
        try:
            candidates = _filetypes_from_path(name)
        except ReadError:
            candidates = []
    if candidates and all(multi(f) for f in candidates):
        raise ReadError(
            f"meshio++: '{url}' is a {candidates[0]} file, whose data spans several "
            "files; a URL is fetched as one file, so download the whole case first"
        )


def file_sha256(path) -> str:
    """The SHA-256 of a file's bytes, in lower-case hexadecimal."""
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def expected_sha256(
    sha256: Union[str, Mapping[str, str], None], source: str
) -> Union[str, None]:
    """The digest ``source`` must have, from the ``sha256`` argument of ``read``:
    a hexadecimal string, or a mapping of sources to them (``None`` for one it
    does not name)."""
    if sha256 is not None and not isinstance(sha256, str):
        sha256 = sha256.get(source)
    if sha256 is None:
        return None
    if not _SHA256.match(sha256.lower()):
        raise ValueError(f"meshio++: {sha256!r} is not a SHA-256 in hexadecimal")
    return sha256.lower()


def check_sha256(source, actual, expected) -> None:
    """Raise a ``ReadError`` naming ``source`` when the two digests differ."""
    if expected is not None and actual != expected:
        raise ReadError(
            f"meshio++: '{_public_url(source)}' has SHA-256 {actual}, not the "
            f"expected {expected}: it changed, or its download was damaged"
        )


@contextmanager
def fetched(url: str, file_format=None, cache=None, sha256=None):
    """The file at ``url`` as a local file under its own name: downloaded into a
    temporary directory and removed on exit, or kept in the directory ``cache``
    (:func:`_cached`). ``sha256`` is what its bytes must hash to, if known. The
    digest goes on the active provenance record."""
    refuse_multi_file(url, file_format)
    if cache is not None:
        local, digest = _cached(url, os.fspath(cache), sha256)
        _note_digest(url, digest)
        yield local
        return
    fsspec = _fsspec()
    with tempfile.TemporaryDirectory(prefix="meshioplusplus-") as tmp:
        local = os.path.join(tmp, url_name(url))
        with (
            _download_errors(url),
            fsspec.open(url, "rb") as src,
            open(local, "wb") as dst,
        ):
            shutil.copyfileobj(src, dst, 1 << 20)
        digest = file_sha256(local)
        check_sha256(url, digest, sha256)
        _note_digest(url, digest)
        yield local


# ---- the cache ------------------------------------------------------------ #
#
# <cache>/<SHA-256 of the bytes>/<file name>   the files
# <cache>/urls/<SHA-256 of the URL>.json       what each URL gave last time
#
# The bytes are named by their digest, so a copy is checked before it is used and
# two URLs of one file share it. What a URL gives is asked again on every read,
# with a conditional request over HTTP(S) and from the filesystem's own record
# (size, ETag, modification time) over any other protocol.

_SHA256 = re.compile(r"^[0-9a-f]{64}$")

#: The entries of an fsspec ``info`` that change when a file does.
_VERSION_KEYS = ("size", "ETag", "etag", "LastModified", "mtime", "updated", "created")


@contextmanager
def _download_errors(url):
    """What a download can raise, as a ``ReadError`` naming the URL."""
    try:
        yield
    except FileNotFoundError as exc:
        raise ReadError(f"meshio++: '{url}' not found") from exc
    except (ImportError, ValueError) as exc:
        # fsspec names the filesystem package a protocol needs (s3fs...),
        # or says it does not know the protocol at all.
        raise ReadError(f"meshio++: cannot read '{url}': {exc}") from exc


def _public_url(url):
    """``url`` without what may be a secret: user, password, query, fragment."""
    if not is_url(url):
        return url
    parts = urlparse(url.split("::")[-1])
    host = parts.netloc.rpartition("@")[2]
    return urlunparse((parts.scheme, host, parts.path, "", "", ""))


def _note_digest(url, digest):
    _provenance.note("source", f"{_public_url(url)} has SHA-256 {digest}")


def _stored(cache, digest, name):
    """The cached file with this digest, or ``None``; one whose bytes no longer
    match its name is not used."""
    if not _SHA256.match(digest or ""):
        return None
    path = os.path.join(cache, digest, name)
    return path if os.path.isfile(path) and file_sha256(path) == digest else None


def _cached(url, cache, sha256):
    """``(path, digest)`` of ``url``'s file in ``cache``, downloaded if needed."""
    name = url_name(url)
    if sha256 is not None:
        # Asking for given bytes: a copy of them needs no request at all.
        path = _stored(cache, sha256, name)
        if path is not None:
            return path, sha256
    key = hashlib.sha256(url.encode("utf-8")).hexdigest()
    sidecar = os.path.join(cache, "urls", f"{key}.json")
    try:
        with open(sidecar, encoding="utf-8") as f:
            known = json.load(f)
        path = _stored(cache, known.get("Sha256"), name)
    except (OSError, ValueError, AttributeError):
        path = None
    if path is None:
        known = {}

    os.makedirs(os.path.dirname(sidecar), exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="fetch-", dir=cache) as tmp:
        local = os.path.join(tmp, name)
        parts = urlparse(url)
        plain_http = parts.scheme in ("http", "https") and "@" not in parts.netloc
        fetch = _fetch_http if plain_http and "::" not in url else _fetch_fsspec
        record = fetch(url, local, known)
        if record is None:  # not modified
            check_sha256(url, known["Sha256"], sha256)
            return path, known["Sha256"]
        digest = file_sha256(local)
        check_sha256(url, digest, sha256)
        path = os.path.join(cache, digest, name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        os.replace(local, path)
        record = {
            "Url": _public_url(url),
            **record,
            "Bytes": os.path.getsize(path),
            "Sha256": digest,
        }
        pending = os.path.join(tmp, "sidecar.json")
        with open(pending, "w", encoding="utf-8") as f:
            json.dump(record, f, indent=2)
        os.replace(pending, sidecar)
    return path, digest


def _check_length(url, received, announced):
    if announced is not None and received != int(announced):
        raise ReadError(
            f"meshio++: '{_public_url(url)}' was cut short: {received} of "
            f"{int(announced)} bytes arrived"
        )


def _fetch_http(url, local, known):
    """Download ``url`` unless the server says it is still what ``known``
    describes (``None`` then); its validators otherwise."""
    from http.client import HTTPException
    from urllib.error import HTTPError
    from urllib.request import Request, urlopen

    # `identity`: the bytes on the server, not a compressed rendering of them.
    request = Request(url, headers={"Accept-Encoding": "identity"})
    if known.get("ETag"):
        request.add_header("If-None-Match", known["ETag"])
    if known.get("LastModified"):
        request.add_header("If-Modified-Since", known["LastModified"])
    try:
        with urlopen(request) as response, open(local, "wb") as out:
            shutil.copyfileobj(response, out, 1 << 20)
            headers = response.headers
            _check_length(url, out.tell(), headers.get("Content-Length"))
        return {
            "ETag": headers.get("ETag"),
            "LastModified": headers.get("Last-Modified"),
        }
    except HTTPError as exc:
        with exc:
            if exc.code == 304 and known:
                return None
        if exc.code in (404, 410):
            raise ReadError(f"meshio++: '{_public_url(url)}' not found") from exc
        raise ReadError(f"meshio++: cannot read '{_public_url(url)}': {exc}") from exc
    except (OSError, HTTPException) as exc:
        raise ReadError(f"meshio++: cannot read '{_public_url(url)}': {exc}") from exc


def _fetch_fsspec(url, local, known):
    """:func:`_fetch_http` through fsspec, comparing the filesystem's record of
    the file with the one the cached copy was made from."""
    fsspec = _fsspec()
    with _download_errors(url):
        fs, path = fsspec.core.url_to_fs(url)
        info = fs.info(path)
        version = {k: str(info[k]) for k in _VERSION_KEYS if info.get(k) is not None}
        # A size alone does not tell two versions of a file apart.
        if set(version) - {"size"} and known.get("Version") == version:
            return None
        with fs.open(path, "rb") as src, open(local, "wb") as out:
            shutil.copyfileobj(src, out, 1 << 20)
            _check_length(url, out.tell(), info.get("size"))
    return {"Version": version}


def exists(url: str) -> bool:
    """Whether ``url`` names an existing file."""
    fs, path = _fsspec().core.url_to_fs(url)
    return fs.exists(path)


def glob(pattern: str) -> list:
    """The URLs a ``*``/``?`` pattern matches, as full URLs, sorted."""
    fs, path = _fsspec().core.url_to_fs(pattern)
    return sorted(fs.unstrip_protocol(p) for p in fs.glob(path))

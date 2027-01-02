"""A file of another kind under a known extension is a ``ReadError``, whatever its
bytes, so that a caller trying formats can go on."""

import pytest

import meshioplusplus

CONTENT = {
    "binary": bytes(range(256)) * 8,
    "text": b"this is not a mesh\n" * 20,
    "xml": b'<?xml version="1.0"?><html><head/><body>x</body></html>',
}


@pytest.mark.parametrize("content", CONTENT)
@pytest.mark.parametrize(
    "extension", ["xyz", "dat", "xml", "g", "e", "vtk", "ply", "obj", "stl", "off"]
)
def test_foreign_file(extension, content, tmp_path):
    path = tmp_path / f"a.{extension}"
    path.write_bytes(CONTENT[content])
    with pytest.raises(meshioplusplus.ReadError):
        meshioplusplus.read(path)


def test_vtk_text_arrays_are_refused_by_name(tmp_path):
    path = tmp_path / "a.vtk"
    path.write_text(
        "# vtk DataFile Version 3.0\nt\nASCII\nDATASET POLYDATA\nPOINTS 1 float\n"
        "0 0 0\nVERTICES 1 2\n1 0\nPOINT_DATA 1\nFIELD f 1\nnames 1 1 string\nabc\n"
    )
    with pytest.raises(meshioplusplus.ReadError, match="string"):
        meshioplusplus.read(path)

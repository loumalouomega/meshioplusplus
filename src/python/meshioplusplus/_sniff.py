"""Content-based mesh-format detection (conservative magic-byte sniffing).

:func:`sniff_format` reads the leading bytes of a file and returns a meshio++
format name on a confident signature match, or ``""`` otherwise. It is used as
a fallback by :func:`meshioplusplus.read` when the format cannot be inferred
from the extension. Mirrors ``src/cpp/src/operations/sniff.cpp``. A directory
is sniffed by the files it holds (Elmer, OpenFOAM).
"""

from __future__ import annotations

import re
import struct
from pathlib import Path

from ._exceptions import ReadError
from ._fallback import core_declined
from ._files import is_d3plot_filename, is_z88_filename

# Dataset numbers that open an I-DEAS universal file (see sniff.cpp's kUnvIds).
_UNV_IDS = {
    "15",
    "18",
    "55",
    "56",
    "57",
    "58",
    "82",
    "151",
    "164",
    "780",
    "781",
    "2400",
    "2411",
    "2412",
    "2414",
    "2417",
    "2420",
    "2429",
    "2430",
    "2432",
    "2435",
    "2452",
    "2467",
    "2477",
}


def _is_mphbin(head: bytes) -> bool:
    """COMSOL binary: int32 0 1 (version), a tag count, then the first tag's
    length and first character, one int32 each; see sniff.cpp."""
    if len(head) < 20:
        return False
    v = struct.unpack_from("<5i", head)
    return (
        v[0] == 0
        and v[1] == 1
        and 1 <= v[2] <= 4096
        and 1 <= v[3] <= 1024
        and 32 < v[4] < 127
    )


def _is_mphtxt(head: bytes) -> bool:
    """COMSOL text: the same values as tokens, ``#`` comments skipped."""
    text = re.sub(rb"#[^\n]*", b" ", head)
    tokens = text.split()[:5]

    def count(t):
        return t.isdigit() and len(t) < 6 and t != b"0"

    return (
        len(tokens) == 5
        and tokens[0] == b"0"
        and tokens[1] == b"1"
        and count(tokens[2])
        and count(tokens[3])
        and tokens[4][:1].isalpha()
    )


def _is_femap(head: bytes) -> bool:
    """Femap neutral: a lone ``-1`` line (first or second line -- MYSTRAN writes a
    number before it), then the header block's id, 100; see sniff.cpp."""
    parts = head.split(b"\n")[:-1][:3]
    lines = [p.strip(b" \t\r") for p in parts]
    return any(
        lines[k] == b"-1" and lines[k + 1] == b"100"
        for k in range(min(2, len(lines) - 1))
    )


def _is_patran(head: bytes) -> bool:
    """Patran 2 neutral: a 25/26 packet header in the fixed ``(I2,8I8)`` columns,
    every field right-justified digits, announcing a data card; see sniff.cpp."""
    if len(head) < 26 or head[:1] != b"2" or head[1:2] not in (b"5", b"6"):
        return False
    line = head.split(b"\n", 1)[0]
    if line.endswith(b"\r"):
        line = line[:-1]
    if not 26 <= len(line) <= 80:
        return False
    kc = 0
    for f in range(8):
        start = 2 + 8 * f
        if start >= len(line):
            break
        field = line[start : start + 8].lstrip(b" ")
        digits = field[1:] if field[:1] == b"-" else field
        if not digits or not digits.isdigit():
            return False
        if f == 2:
            kc = int(field)
    return kc >= 1


_FIL_KEYS = (1921, 1922, 1900, 1901, 2000)


def _is_op2(head):
    """Nastran OP2 written with PARAM,POST,-1: Fortran blocks (4-byte markers,
    either byte order) holding a one-word 3, a 3-word date, a one-word 7 and the
    7-word tape code, in 4- or 8-byte words. With PARAM,POST,-2 there is no such
    header: the first table's name follows at once, as a one-word 2, the
    8-character name (two words) and a one-word -1."""
    for order in ("<", ">"):
        blocks = []
        pos = 0
        while len(blocks) < 4:
            if pos + 4 > len(head):
                break
            n = struct.unpack(order + "i", head[pos : pos + 4])[0]
            end = pos + 4 + n
            if (
                n <= 0
                or end + 4 > len(head)
                or struct.unpack(order + "i", head[end : end + 4])[0] != n
            ):
                break
            blocks.append((pos + 4, n))
            pos = end + 4
        if len(blocks) < 4:
            continue
        ws = blocks[0][1]
        if ws not in (4, 8):
            continue
        fmt = order + ("i" if ws == 4 else "q")

        def word(b):
            return struct.unpack(fmt, head[blocks[b][0] : blocks[b][0] + ws])[0]

        if (
            word(0) == 3
            and blocks[1][1] == 3 * ws
            and blocks[2][1] == ws
            and word(2) == 7
            and blocks[3][1] == 7 * ws
        ):
            return True
        if (
            word(0) == 2
            and blocks[1][1] == 2 * ws
            and blocks[2][1] == ws
            and word(2) == -1
        ):
            # An upper-case table name, blank- (or, in 8-byte words, space-) padded.
            name = head[blocks[1][0] : blocks[1][0] + 8]
            if name[:1].isupper() and all(
                c in b"ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789 _" for c in name
            ):
                return True
    return False


def _is_radioss_th(head):
    from .radioss_th._th import is_radioss_th

    return is_radioss_th(head)


def _is_binout(head):
    from .lsdyna_binout._binout import is_binout

    return len(head) >= 16 and is_binout(head)


def _is_d3plot(head):
    from .lsdyna_d3plot._d3plot import is_d3plot

    return is_d3plot(head)


def _is_abaqus_fil_binary(head: bytes) -> bool:
    """Abaqus results, binary: a 4096-byte Fortran record whose first words are a
    record length and a key Abaqus writes first; see sniff.cpp."""
    if len(head) < 20:
        return False
    for order in ("<", ">"):
        if struct.unpack(order + "I", head[:4])[0] != 4096:
            continue
        for lo in (0, 4) if order == ">" else (0,):
            length = struct.unpack(order + "I", head[4 + lo : 8 + lo])[0]
            key = struct.unpack(order + "I", head[12 + lo : 16 + lo])[0]
            if 2 <= length <= 512 and key in _FIL_KEYS:
                return True
    return False


def _is_abaqus_fil_ascii(stripped: bytes) -> bool:
    """Abaqus results, ASCII: ``*`` then the record length and key as ``I`` items
    (``I`` + two-digit digit count + the digits); see sniff.cpp."""
    if len(stripped) < 12 or stripped[:1] != b"*":
        return False
    pos = 1
    items = []
    for _ in range(2):
        if stripped[pos : pos + 1] != b"I":
            return False
        width = stripped[pos + 1 : pos + 3].strip(b" ")
        if not width.isdigit():
            return False
        n = int(width)
        digits = stripped[pos + 3 : pos + 3 + n]
        if not 1 <= n <= 18 or len(digits) != n or not digits.isdigit():
            return False
        items.append(int(digits))
        pos += 3 + n
    return items[0] >= 2 and items[1] in _FIL_KEYS


def _is_radioss(stripped: bytes) -> bool:
    """OpenRadioss starter: ``#RADIOSS STARTER``, or ``/BEGIN`` as the first line
    that is not a ``#``/``$`` comment."""
    for line in stripped.split(b"\n"):
        if line.startswith(b"#RADIOSS STARTER"):
            return True
        if not line or line[:1] in (b"#", b"$", b"\r"):
            continue
        return line.startswith(b"/BEGIN")
    return False


def _has_polymesh(poly: Path) -> bool:
    return (poly / "owner").is_file() and (poly / "faces").is_file()


def _is_amrex_header(path: Path) -> bool:
    """Whether ``path`` is the header of an AMReX plotfile: its first line is the
    version (``HyperCLaw-V1.1``, or a code's own name before the ``-V1.1``)."""
    if path.name != "Header":
        return False
    try:
        with open(path, "rb") as f:
            return b"-V1.1" in f.read(128).split(b"\n")[0]
    except OSError:
        return False


def _sniff_directory(path: Path) -> str:
    """A DOLFINx VTX ``.bp`` (an ADIOS2 index and data file), an AMReX plotfile, a Zarr
    store, PhysicsNeMo's ``.pmsh``, an Elmer mesh directory or an OpenFOAM case, by the files the readers look for; a
    directory that looks like both of the last two, or like none, is ``""``."""
    if (path / "md.idx").is_file() and (path / "data.0").is_file():
        return "vtx"
    if _is_amrex_header(path / "Header"):
        return "amrex"
    if (path / "zarr.json").is_file() or (path / ".zgroup").is_file():
        return "zarr"
    if (path / "meta.json").is_file() and (path / "_tensordict").is_dir():
        return "pmsh"

    def is_partitioning(p):
        return p.name.startswith("partitioning.") and (p / "part.1.header").is_file()

    elmer = (path / "mesh.header").is_file() or is_partitioning(path)
    if not elmer:
        try:
            elmer = any(is_partitioning(child) for child in path.iterdir())
        except OSError:
            pass
    openfoam = (
        (path.name == "polyMesh" and _has_polymesh(path))
        or _has_polymesh(path / "constant" / "polyMesh")
        or _has_polymesh(path / "polyMesh")
        or (path / "processor0" / "constant" / "polyMesh").is_dir()
        or (path / "constant" / "regionProperties").is_file()
    )
    if elmer == openfoam:
        return ""
    return "elmer" if elmer else "openfoam"


def _sniff_format_py(path) -> str:
    path = Path(path)
    if path.is_dir():
        return _sniff_directory(path)
    # The header of an Elmer mesh directory stands for the directory.
    if path.name == "mesh.header" and path.is_file():
        return "elmer"
    if _is_amrex_header(path):
        return "amrex"
    # Z88's input and output files have fixed names.
    if is_z88_filename(path) and path.is_file():
        return "z88"
    if is_d3plot_filename(path) and path.is_file():
        return "lsdyna_d3plot"
    try:
        with open(path, "rb") as f:
            head = f.read(512)
    except OSError:
        return ""
    if not head:
        return ""
    stripped = head.lstrip()
    if _is_mphbin(head):
        return "mphbin"
    # Tecplot binary (.plt): "#!TDV" and a three-character version.
    if head[:5] == b"#!TDV":
        return "tecplot"
    # Nek5000: a field file (#std) or a binary mesh.
    if head[:5] in (b"#std ", b"#v002", b"#v004"):
        return "nek5000"
    # Tecplot SZL (.szplt): "#!SZPLT", read through TecIO.
    if head[:7] == b"#!SZPLT":
        return "szplt"
    # OpenRadioss animation file: the big-endian magic 0x542C.
    if head[:4] == b"\x00\x00T,":
        return "radioss_anim"
    # OpenRadioss time history: an 84-byte big-endian title record.
    if _is_radioss_th(head):
        return "radioss_th"
    # FEBio plot file: the magic 0x00464542, in either byte order.
    if head[:4] in (b"BEF\x00", b"\x00FEB"):
        return "xplt"
    # Ansys MAPDL results: a 100-word integer record (length 100, flags
    # 0x80000000) whose first value is the file number, 12.
    if head[:12] == b"d\x00\x00\x00\x00\x00\x00\x80\x0c\x00\x00\x00":
        return "ansys_rst"
    # libMesh XDR mesh: the version string, a big-endian length then "libMesh-".
    if head[:2] == b"\x00\x00" and head[4:12] == b"libMesh-":
        return "libmesh"
    if _is_abaqus_fil_binary(head):
        return "abaqus_fil"
    # Nastran OP2 (PARAM,POST,-1): a one-word record 3, a 3-word date, a
    # one-word record 7 and the 7-word tape code, any word size and order.
    if _is_op2(head):
        return "nastran_op2"
    # LS-DYNA d3plot: a plausible 64-word control block, any word size and order.
    if _is_d3plot(head):
        return "lsdyna_d3plot"
    # LS-DYNA binout: the LSDA header and its symbol-table offset command.
    if _is_binout(head):
        return "lsdyna_binout"
    # FEBio input: XML whose root is <febio_spec>.
    if b"<febio_spec" in head:
        return "febio"

    if b"VTKFile" in head:
        # The parallel indices and the collection come first, and match the
        # quoted `type=` value: `PUnstructuredGrid` contains `UnstructuredGrid`
        # and `PPolyData` contains `PolyData`, so the loose substring checks
        # below would call an index a piece; and a bare `Collection` would also
        # match `vtkPartitionedDataSetCollection`. A parallel image, structured
        # or rectilinear index is refused outright rather than mistaken for its
        # serial twin.
        for quote in (b'"', b"'"):
            for value, name in (
                (b"Collection", "pvd"),
                (b"PUnstructuredGrid", "pvtu"),
                (b"PPolyData", "pvtp"),
                (b"PImageData", "pvti"),
                (b"PStructuredGrid", "pvts"),
                (b"PRectilinearGrid", "pvtr"),
            ):
                if b"type=" + quote + value + quote in head:
                    return name
        if b"UnstructuredGrid" in head:
            return "vtu"
        if b"PolyData" in head:
            return "vtp"
        # Checked last of the four, matching the C++ twin -- see sniff.cpp.
        if b"ImageData" in head:
            return "vti"
        if b"StructuredGrid" in head:  # v11.6.0, roadmap §1 tier B4
            return "vts"
        if b"RectilinearGrid" in head:
            return "vtr"
        # The longer name first: it contains the other.
        if b"vtkPartitionedDataSetCollection" in head:
            return "vtpc"
        if b"vtkPartitionedDataSet" in head:
            return "vtpd"
        if b"MultiBlockDataSet" in head:
            return "vtm"
    if b"<Xdmf" in head:
        return "xdmf"
    if stripped.startswith(b"# vtk DataFile"):
        return "vtk"
    if stripped.startswith(b"$MeshFormat"):
        return "gmsh"
    # GiD postprocess -- see the C++ twin for why the geometry match includes
    # the opening quote and why .post.bin/.post.h5 are deliberately absent.
    if stripped.startswith(b"GiD Post Results File"):
        return "gid"
    if stripped.startswith(b'MESH "'):
        return "gid"
    if _is_mphtxt(head):
        return "mphtxt"
    if stripped.startswith((b"ply\n", b"ply\r")) or stripped == b"ply":
        return "ply"
    if stripped.startswith((b"OFF", b"COFF", b"NOFF", b"STOFF")):
        return "off"
    if stripped.startswith(b"# .PCD") or (
        stripped.startswith(b"VERSION") and b"\nFIELDS" in head
    ):
        return "pcd"
    # CalculiX results: a lone "    1C" record, then the "1U" user header (or the "2C"
    # node block of a file without one); see the C++ twin.
    if head.startswith(b"    1C"):
        rest = head[6:].lstrip(b" \r")
        if rest.startswith(b"\n") and rest[1:7] in (b"    1U", b"    2C"):
            return "frd"
    # I-DEAS universal file: a lone "-1" line, then a known dataset number (a trailing
    # "b" marks a binary dataset such as 58b); see the C++ twin.
    if stripped.startswith(b"-1"):
        rest = stripped[2:].lstrip(b" \r")
        if rest.startswith(b"\n"):
            first = rest[1:].split(None, 1)[:1]
            if first and first[0].rstrip(b"bB").decode("latin-1") in _UNV_IDS:
                return "unv"
    if stripped.startswith(
        (b"MFEM mesh v1.", b"MFEM NC mesh", b"MFEM NURBS mesh", b"MFEM INLINE mesh")
    ):
        return "mfem"
    # Kratos CAD JSON: an object with a "breps" list (CadJsonInput), or the
    # "Surfaces"/"Lines" lists of control points ImportNurbsSbmModeler reads.
    if stripped.startswith(b"{") and (
        b'"breps"' in head
        or (
            (b'"Surfaces"' in head or b'"Lines"' in head) and b'"CPCoordinates"' in head
        )
    ):
        return "cad_json"
    if stripped.startswith(b"libMesh-"):
        return "libmesh"
    if _is_abaqus_fil_ascii(stripped):
        return "abaqus_fil"
    if _is_radioss(stripped):
        return "radioss"
    # MSC Marc formatted post file: the analysis title block opens it.
    if stripped.startswith(b"=beg=50100"):
        return "marc_t19"
    # MSC Marc input deck: a Marc parameter opens it and an END, CONNECTIVITY or
    # COORDINATES line follows -- which can be past 512 bytes, so read on.
    if stripped[:1].isalpha() and b"=" not in stripped.split(b"\n", 1)[0]:
        from .marc._marc import is_marc_deck

        with open(path, "rb") as f:
            text = f.read(65536).decode("latin-1")
        if is_marc_deck(text):
            return "marc"
    if _is_femap(head):
        return "femap"
    if _is_patran(head):
        return "patran"
    if stripped.startswith(b"solid "):
        return "stl"
    # Code_Aster .mail meshes open, after any `%` comment lines, with a TITRE or
    # COOR_1D/2D/3D block keyword; see the C++ twin.
    for line in stripped.split(b"\n"):
        line = line.lstrip(b" \t\r")
        if not line or line[:1] == b"%":
            continue
        word = re.split(rb"[ \t\r,%]", line.upper(), maxsplit=1)[0]
        if word in (b"TITRE", b"COOR_1D", b"COOR_2D", b"COOR_3D"):
            return "code_aster"
        break
    # LS-DYNA decks open with "*KEYWORD" after any `$` comment lines; checked before
    # the Abaqus rule, as in the C++ twin.
    for line in stripped.split(b"\n"):
        if not line or line[:1] in (b"$", b"\r"):
            continue
        if line[:8].upper().startswith(b"*KEYWORD"):
            return "lsdyna"
        break
    upper = stripped[:8].upper()
    if upper.startswith((b"*HEADING", b"*NODE")):
        return "abaqus"
    return ""


def sniff_format(path) -> str:
    """Guess a mesh file's format from its contents (``""`` if unsure)."""
    try:
        from . import _core
    except ImportError:
        return _sniff_format_py(Path(path))
    try:
        return _core.sniff_format(str(path))
    except Exception as exc:
        # Sniffing is a read: an unrecognised file is the core's ReadError, a
        # decline like any reader's, not an operation's bad argument.
        if not core_declined(exc, "sniff", "read", path):
            raise
    return _sniff_format_py(Path(path))


#: The confidence levels of a detection report, best first.
DETECT_CONFIDENCES = ("certain", "likely", "guess")


def is_netcdf(path) -> bool:
    """Whether ``path`` is a netCDF container, classic or HDF5-based. The magic
    numbers of the core's ``registry_is_netcdf``."""
    try:
        with open(path, "rb") as f:
            return f.read(4) in (b"CDF\x01", b"CDF\x02", b"CDF\x05", b"\x89HDF")
    except OSError:
        return False


def detect(path) -> list:
    """Every format ``path`` could be, ranked: ``[(format, confidence, reason)]``.

    ``certain`` means a content signature matched (``sniff_format``), ``likely`` that
    the extension names the format and its metadata reads as it, ``guess`` that the
    extension alone names it. Two ``likely`` entries and no ``certain`` one is an
    ambiguous file. Empty when nothing matches. The twin of the core's
    ``detect_format`` (roadmap 2.4.9), over the Python registry, so a Python-only
    format is a candidate too.
    """
    from ._helpers import _filetypes_from_path, read_metadata

    path = Path(path)
    sniffed = sniff_format(path)
    out = []
    if sniffed:
        out.append((sniffed, "certain", "content signature"))
    try:
        candidates = _filetypes_from_path(path)
    except ReadError:
        candidates = []
    suffix = _matched_suffix(path) or path.name.lower()
    for fmt in dict.fromkeys(candidates):
        if fmt == sniffed:
            continue
        try:
            read_metadata(path, fmt)
            reads = True
        except Exception:  # noqa: BLE001 -- any failure means "does not read as fmt"
            reads = False
        if reads:
            out.append(
                (fmt, "likely", f"extension {suffix} and the file reads as {fmt}")
            )
        else:
            out.append((fmt, "guess", f"extension {suffix} only"))
    out.sort(key=lambda entry: DETECT_CONFIDENCES.index(entry[1]))
    return out


def _matched_suffix(path):
    """The longest registered suffix of ``path``'s name, as the registry resolves it."""
    from ._helpers import _ensure_extension, extension_to_filetypes

    name = path.name.lower()
    pos = name.find(".")
    while pos != -1:
        suffix = name[pos:]
        _ensure_extension(suffix)
        if dict.__contains__(extension_to_filetypes, suffix):
            return suffix
        pos = name.find(".", pos + 1)
    return ""

"""
MFEM NURBS meshes (``MFEM NURBS mesh v1.0``/``v1.1``, twin of ``mf_nurbs_*``
in ``mfem.cpp``): the patch topology, its knot vectors and control points,
numbered the way MFEM's ``NURBSExtension`` numbers them (``mesh/nurbs.cpp``,
BSD-3-Clause), so the knot-span elements, their vertices and the control
points of every patch are MFEM's.

The global form keeps every control point once, in MFEM's order: the
topological vertices, then the interior points of every edge, face and patch.
Each patch reaches its own through ``NURBSPatchMap``: the patch's vertices,
its edges and faces with their orientations, and its interior block. The
``patches`` form lists every patch's control points itself (homogeneous
``x w, y w, w`` or ``controlpoints_cartesian``), merged into the same
numbering so grid functions index them alike.
"""

import numpy as np

from .._exceptions import ReadError, WriteError

# MFEM's local edges and faces (fem/geom.cpp)
QUAD_EDGES = [(0, 1), (1, 2), (2, 3), (3, 0)]
HEX_EDGES = [
    (0, 1),
    (1, 2),
    (3, 2),
    (0, 3),
    (4, 5),
    (5, 6),
    (7, 6),
    (4, 7),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
]
HEX_FACES = [
    (3, 2, 1, 0),
    (0, 1, 5, 4),
    (1, 2, 6, 5),
    (2, 3, 7, 6),
    (3, 0, 4, 7),
    (4, 5, 6, 7),
]
# geometry of a patch / of its knot-span elements by dimension
GEOM_OF_DIM = {1: 1, 2: 3, 3: 5}
BDR_GEOM_OF_DIM = {1: 0, 2: 1, 3: 3}


def _flip_sign(k):
    return -1 - k


def _unsign(k):
    return k if k >= 0 else -1 - k


class KnotVector:
    def __init__(self, order, knots):
        self.order = order
        self.knots = np.asarray(knots, dtype=np.float64)
        self.ncp = len(self.knots) - order - 1
        # the knot spans of nonzero length: the elements
        self.spans = [
            s for s in range(order, self.ncp) if self.knots[s + 1] > self.knots[s]
        ]

    @property
    def ne(self):
        return len(self.spans)

    def flipped(self):
        k = self.knots
        return KnotVector(self.order, (k[0] + k[-1]) - k[::-1])

    def basis(self, span, r):
        """The ``order + 1`` B-spline values at reference ``r`` in [0, 1] of
        knot span ``span`` (Cox-de Boor), for control points span-order..span."""
        k, p = self.knots, self.order
        u = k[span] + r * (k[span + 1] - k[span])
        n = [1.0] + [0.0] * p
        left = [0.0] * (p + 1)
        right = [0.0] * (p + 1)
        for j in range(1, p + 1):
            left[j] = u - k[span + 1 - j]
            right[j] = k[span + j] - u
            saved = 0.0
            for q in range(j):
                t = n[q] / (right[q + 1] + left[j - q])
                n[q] = saved + right[q + 1] * t
                saved = left[j - q] * t
            n[j] = saved
        return n


def _read_knot(lex):
    line = lex.line()
    order = lex.int("a knot vector order")
    ncp = lex.int("a control point count")
    if order < 0 or ncp < order + 1:
        lex.fail(f"knot vector of order {order} with {ncp} control points", line)
    knots = [lex.real("a knot") for _ in range(ncp + order + 1)]
    if any(b < a for a, b in zip(knots, knots[1:])):
        lex.fail("knots out of order", line)
    return KnotVector(order, knots)


def _quad_orientation(base, test):
    """``Mesh::GetQuadOrientation``."""
    i = next((i for i in range(4) if test[i] == base[0]), 3)
    return 2 * i if test[(i + 1) % 4] == base[1] else 2 * i + 1


def _or1d(n, big_n, o):
    return n if o > 0 else big_n - 1 - n


def _or2d(n1, n2, big_n1, big_n2, o):
    return [
        n1 + n2 * big_n1,
        n2 + n1 * big_n2,
        n2 + (big_n1 - 1 - n1) * big_n2,
        (big_n1 - 1 - n1) + n2 * big_n1,
        (big_n1 - 1 - n1) + (big_n2 - 1 - n2) * big_n1,
        (big_n2 - 1 - n2) + (big_n1 - 1 - n1) * big_n2,
        (big_n2 - 1 - n2) + n1 * big_n2,
        n1 + (big_n2 - 1 - n2) * big_n1,
    ][o]


def _f(n, big_n):
    return 0 if n < 0 else (2 if n >= big_n else 1)


class _PatchMap:
    """``NURBSPatchMap``: patch lattice index -> global number, for the mesh
    vertices (``space=False``) or the control points (``space=True``)."""

    def __init__(
        self,
        verts,
        edges,
        oedge,
        faces,
        oface,
        poff,
        counts,
        opatch=0,
        edge_maps=None,
        face_maps=None,
        patch_map=None,
    ):
        self.verts, self.edges, self.oedge = verts, edges, oedge
        self.faces, self.oface = faces, oface
        self.poff, self.opatch = poff, opatch
        self.n = counts  # interior counts per direction
        self.edge_maps = edge_maps or []
        self.face_maps = face_maps or []
        self.patch_map = patch_map

    def ec(self, e, n, big_n, s=1):
        pos = _or1d(n, big_n, s * self.oedge[e])
        if e < len(self.edge_maps) and self.edge_maps[e] is not None:
            return self.edge_maps[e][pos]
        return self.edges[e] + pos

    def fc(self, f, m, n, big_m, big_n):
        pos = _or2d(m, n, big_m, big_n, self.oface[f])
        if f < len(self.face_maps) and self.face_maps[f] is not None:
            return self.face_maps[f][pos]
        return self.faces[f] + pos

    def __call__(self, *ijk):
        if len(ijk) == 1:
            i1 = ijk[0] - 1
            c = _f(i1, self.n[0])
            if c == 0:
                return self.verts[0]
            if c == 2:
                return self.verts[1]
            pos = _or1d(i1, self.n[0], self.opatch)
            if self.patch_map is not None:
                return self.patch_map[pos]
            return self.poff + pos
        if len(ijk) == 2:
            i1, j1 = ijk[0] - 1, ijk[1] - 1
            big_i, big_j = self.n[0], self.n[1]
            c = 3 * _f(j1, big_j) + _f(i1, big_i)

            def _center():
                pos = _or2d(i1, j1, big_i, big_j, self.opatch)
                if self.patch_map is not None:
                    return self.patch_map[pos]
                return self.poff + pos

            return [
                lambda: self.verts[0],
                lambda: self.ec(0, i1, big_i),
                lambda: self.verts[1],
                lambda: self.ec(3, j1, big_j, -1),
                _center,
                lambda: self.ec(1, j1, big_j),
                lambda: self.verts[3],
                lambda: self.ec(2, i1, big_i, -1),
                lambda: self.verts[2],
            ][c]()
        i1, j1, k1 = ijk[0] - 1, ijk[1] - 1, ijk[2] - 1
        big_i, big_j, big_k = self.n
        c = 3 * (3 * _f(k1, big_k) + _f(j1, big_j)) + _f(i1, big_i)
        return [
            lambda: self.verts[0],
            lambda: self.ec(0, i1, big_i),
            lambda: self.verts[1],
            lambda: self.ec(3, j1, big_j),
            lambda: self.fc(0, i1, big_j - 1 - j1, big_i, big_j),
            lambda: self.ec(1, j1, big_j),
            lambda: self.verts[3],
            lambda: self.ec(2, i1, big_i),
            lambda: self.verts[2],
            lambda: self.ec(8, k1, big_k),
            lambda: self.fc(1, i1, k1, big_i, big_k),
            lambda: self.ec(9, k1, big_k),
            lambda: self.fc(4, big_j - 1 - j1, k1, big_j, big_k),
            lambda: self.poff + big_i * (big_j * k1 + j1) + i1,
            lambda: self.fc(2, j1, k1, big_j, big_k),
            lambda: self.ec(11, k1, big_k),
            lambda: self.fc(3, big_i - 1 - i1, k1, big_i, big_k),
            lambda: self.ec(10, k1, big_k),
            lambda: self.verts[4],
            lambda: self.ec(4, i1, big_i),
            lambda: self.verts[5],
            lambda: self.ec(7, j1, big_j),
            lambda: self.fc(5, i1, j1, big_i, big_j),
            lambda: self.ec(5, j1, big_j),
            lambda: self.verts[7],
            lambda: self.ec(6, i1, big_i),
            lambda: self.verts[6],
        ][c]()


class Nurbs:
    """A parsed NURBS mesh: topology, knot vectors, control points."""

    def __init__(self, lex, filename, header):
        self.filename = filename
        self.dim = -1
        self.patches = []  # (attr, geom, verts, line)
        self.bpatches = []
        self.edge_rows = []  # (kv, v0, v1) as the file gives them
        self.nv = 0
        self.kvs = None
        self.patch_data = None  # the patches form: [(kvs, sdim, homogeneous cps)]
        self.weights = None
        self.space = None
        self.nodes = None
        self.nc_patch = header == "MFEM NURBS NC-patch mesh v1.0"
        self.vertex_to_knotspan = []
        self.nc_coords = None
        self.master_edges = set()
        self.master_faces = set()
        self.master_edge_verts = {}
        self.master_face_verts = {}
        self.master_edge_slots = {"mesh": {}, "space": {}}
        self.master_face_slots = {"mesh": {}, "space": {}}
        self.hanging_vertices = set()
        self._parse(lex, header)
        self._topology()
        self._build_nc_masters()
        self._offsets()
        self._build_nc_slots()
        self._parse_tail(lex)

    # --- parsing -----------------------------------------------------------------
    def _parse(self, lex, header):
        from ._mfem import _read_elements

        def section(name):
            text, line, _ = lex.next(f"'{name}'")
            if text != name:
                lex.fail(f"expected '{name}', found '{text}'", line)
            return line

        section("dimension")
        self.dim = lex.int("a dimension")
        if self.dim < 1 or self.dim > 3:
            lex.fail(f"dimension {self.dim} (1, 2 or 3)", lex.line())
        section("elements")
        if self.nc_patch:
            nel = lex.int("a patch count")
            if nel < 0:
                lex.fail("negative patch count", lex.line())
            nvert = 1 << self.dim
            self.patches = []
            for _ in range(nel):
                line = lex.line()
                _ = lex.int("a patch rank")
                attr = lex.int("a patch attribute")
                geom = lex.int("a patch geometry")
                ref_type = lex.int("a refinement type")
                if ref_type != 0:
                    lex.fail(
                        f"refined NC-patch element trees (ref_type={ref_type}) "
                        "are not supported",
                        line,
                    )
                verts = [lex.int("a vertex") for _ in range(nvert)]
                self.patches.append((attr, geom, verts, line))
        else:
            self.patches = _read_elements(lex, "patch")
        section("boundary")
        self.bpatches = _read_elements(lex, "boundary patch")
        for attr, geom, verts, line in self.patches:
            if geom != GEOM_OF_DIM[self.dim]:
                lex.fail(f"a patch of geometry {geom} in a {self.dim}-D mesh", line)
        for attr, geom, verts, line in self.bpatches:
            if geom != BDR_GEOM_OF_DIM[self.dim]:
                lex.fail(f"a boundary patch of geometry {geom}", line)
        if self.nc_patch:
            if not lex.at_end() and lex.peek() == "vertex_to_knotspan":
                lex.next("vertex_to_knotspan")
                nvk = lex.int("a vertex_to_knotspan count")
                if nvk < 0:
                    lex.fail("negative vertex_to_knotspan count", lex.line())
                cols = 7 if self.dim == 3 else 4
                self.vertex_to_knotspan = [
                    [lex.int("a vertex_to_knotspan entry") for _ in range(cols)]
                    for _ in range(nvk)
                ]
            vt, vtline, _ = lex.next("'coordinates' or 'vertices'")
            if vt == "coordinates":
                self.nv = lex.int("a vertex count")
                sdim = lex.int("a space dimension")
                if self.nv < 0 or sdim < 1 or sdim > 3:
                    lex.fail("bad coordinates header", vtline)
                self.nc_coords = np.array(
                    [lex.real("a coordinate") for _ in range(self.nv * sdim)],
                    dtype=np.float64,
                ).reshape(self.nv, sdim)
            elif vt == "vertices":
                self.nv = lex.int("a vertex count")
            else:
                lex.fail(f"expected 'coordinates' or 'vertices', found '{vt}'", vtline)
            section("edges")
            for _ in range(lex.int("an edge count")):
                self.edge_rows.append(
                    (lex.int("a knot vector"), lex.int("a vertex"), lex.int("a vertex"))
                )
        else:
            section("edges")
            for _ in range(lex.int("an edge count")):
                self.edge_rows.append(
                    (lex.int("a knot vector"), lex.int("a vertex"), lex.int("a vertex"))
                )
            section("vertices")
            self.nv = lex.int("a vertex count")
        for group in (self.patches, self.bpatches):
            for _, _, verts, line in group:
                if any(v < 0 or v >= self.nv for v in verts):
                    lex.fail(f"vertex out of range ({self.nv} vertices)", line)
        if not self.edge_rows and self.dim > 1:
            raise ReadError(
                f"MFEM NURBS mesh: {self.filename} has no edges section (edges "
                "MFEM derives itself are not supported)"
            )
        text, line, _ = lex.next("'knotvectors' or 'patches'")
        if text == "knotvectors":
            self.kvs = [_read_knot(lex) for _ in range(lex.int("a count"))]
            if header.endswith("v1.1") or self.nc_patch:
                self._skip_spacing(lex)
        elif text == "patches":
            self.patch_data = []
            for _ in self.patches:
                section("knotvectors")
                kvs = [_read_knot(lex) for _ in range(lex.int("a count"))]
                if len(kvs) != self.dim:
                    lex.fail(f"a patch with {len(kvs)} knot vectors", line)
                section("dimension")
                sdim = lex.int("a space dimension")
                t, tline, _ = lex.next("control points")
                if t not in (
                    "controlpoints",
                    "controlpoints_homogeneous",
                    "controlpoints_cartesian",
                ):
                    lex.fail(f"expected control points, found '{t}'", tline)
                n = int(np.prod([kv.ncp for kv in kvs]))
                cps = np.array(
                    [lex.real("a coordinate") for _ in range(n * (sdim + 1))]
                ).reshape(n, sdim + 1)
                if t == "controlpoints_cartesian":
                    cps[:, :sdim] *= cps[:, sdim : sdim + 1]
                self.patch_data.append((kvs, sdim, cps))
        else:
            lex.fail(f"expected 'knotvectors' or 'patches', found '{text}'", line)

    def _parse_tail(self, lex):
        """What follows the knot vectors or patches, once the control points
        are counted: the weights and the nodes."""
        while not lex.at_end():
            text, line, _ = lex.next("a section")
            if text in ("mesh_elements", "periodic"):
                raise ReadError(
                    f"MFEM NURBS mesh: the '{text}' section of {self.filename} is not "
                    "supported"
                )
            if text == "weights":
                if self.patch_data is not None:
                    lex.fail("weights in a mesh whose patches carry their own", line)
                self.weights = np.array(
                    [lex.real("a weight") for _ in range(self.num_dofs)]
                )
            elif text in ("unitweights", "autoweights"):
                self.weights = np.ones(self.num_dofs)
            elif text == "FiniteElementSpace":
                self._nodes(lex, line, False)
            elif text == "MFEM" and lex.peek() == "FiniteElementSpace":
                lex.next("FiniteElementSpace")
                version, vline, _ = lex.next("a version")
                if version != "v1.0":
                    lex.fail(f"FiniteElementSpace version '{version}'", vline)
                self._nodes(lex, line, True)
            elif text == "mfem_mesh_end":
                return
            else:
                lex.fail(f"unexpected '{text}'", line)

    def _nodes(self, lex, line, versioned):
        from ._mfem import _read_space_body, _read_space_end

        space = _read_space_body(lex, line)
        if space is None or space.kind != "nurbs":
            lex.fail("NURBS mesh nodes outside a NURBS space", line)
        if versioned:
            _read_space_end(lex)
        self.space = space
        self.nodes = np.asarray(lex.reals(), dtype=np.float64)

    @staticmethod
    def _skip_spacing(lex):
        text = lex.peek()
        if text == "refinements":
            lex.next("refinements")
            lex.reals()
            text = lex.peek()
        if text == "knotvector_refinements":
            lex.next("knotvector_refinements")
            lex.reals()
            text = lex.peek()
        if text != "spacing":
            return
        lex.next("spacing")
        for _ in range(lex.int("a spacing count")):
            lex.int("a knot vector")
            lex.int("a spacing type")
            ni = lex.int("a parameter count")
            nr = lex.int("a parameter count")
            for _ in range(ni):
                lex.int("a parameter")
            for _ in range(nr):
                lex.real("a parameter")

    # --- topology (patchTopo) ----------------------------------------------------
    def _topology(self):
        dim = self.dim
        np_ = len(self.patches)
        if dim == 1:
            if len(self.edge_rows) != np_:
                raise ReadError(
                    f"MFEM NURBS mesh: {len(self.edge_rows)} edges for {np_} patches"
                )
            self.edge_to_ukv = [
                kv if a <= b else _flip_sign(kv) for kv, a, b in self.edge_rows
            ]
        else:
            self.edge_of = {}
            self.edge_to_ukv = []
            for e, (kv, a, b) in enumerate(self.edge_rows):
                self.edge_of[(min(a, b), max(a, b))] = e
                self.edge_to_ukv.append(kv if a <= b else _flip_sign(kv))
        self.pedges = []  # per patch: (edges, orientations)
        for _, _, v, line in self.patches:
            if dim == 1:
                self.pedges.append(None)
                continue
            local = QUAD_EDGES if dim == 2 else HEX_EDGES
            es, os_ = [], []
            for a, b in local:
                key = (min(v[a], v[b]), max(v[a], v[b]))
                if key not in self.edge_of:
                    raise ReadError(
                        f"MFEM NURBS mesh: the edge {v[a]}-{v[b]} of the patch on line "
                        f"{line} is not in the edges section"
                    )
                es.append(self.edge_of[key])
                os_.append(1 if v[a] < v[b] else -1)
            self.pedges.append((es, os_))
        self.pfaces = [None] * np_
        self.face_verts = []
        if dim == 3:
            index = {}
            for p, (_, _, v, _) in enumerate(self.patches):
                fs, os_ = [], []
                for fv in HEX_FACES:
                    verts = tuple(v[c] for c in fv)
                    key = tuple(sorted(verts))
                    if key not in index:
                        index[key] = len(self.face_verts)
                        self.face_verts.append(verts)
                        fs.append(index[key])
                        os_.append(0)
                    else:
                        f = index[key]
                        fs.append(f)
                        os_.append(_quad_orientation(self.face_verts[f], verts))
                self.pfaces[p] = (fs, os_)
            self.face_index = index
        self._boundary_patches()
        self._knot_vectors()

    def _boundary_patches(self):
        """``FinalizeTopology`` and ``CheckBdrElementOrientation``: without a
        boundary section, the faces of one patch become the boundary
        (attribute 1); a boundary patch is turned to run as the face does in
        the first patch holding it."""
        dim = self.dim
        # every face (a vertex, an edge, a quadrilateral): its vertices as the
        # first patch holding it has them, and how many patches hold it
        stored, count = {}, {}
        order = []
        for _, _, v, _ in self.patches:
            if dim == 1:
                faces = [(v[0],), (v[1],)]
            elif dim == 2:
                faces = [(v[a], v[b]) for a, b in QUAD_EDGES]
            else:
                faces = [tuple(v[c] for c in fv) for fv in HEX_FACES]
            for fv in faces:
                key = tuple(sorted(fv))
                if key not in stored:
                    stored[key] = fv
                    count[key] = 0
                    order.append(key)
                count[key] += 1
        if not self.bpatches:
            if dim == 1:
                order.sort()  # 1-D faces are the vertices, numbered as they are
            elif dim == 2:
                order.sort(key=lambda k: self.edge_of[k])
            geom = BDR_GEOM_OF_DIM[dim]
            self.bpatches = [
                (1, geom, list(stored[k]), 0) for k in order if count[k] == 1
            ]
            return
        fixed = []
        for attr, geom, verts, line in self.bpatches:
            key = tuple(sorted(verts))
            fv = stored.get(key)
            verts = list(verts)
            if fv is not None and count[key] == 1:
                if dim == 2 and verts[0] != fv[0]:
                    verts[0], verts[1] = verts[1], verts[0]
                elif dim == 3 and _quad_orientation(fv, verts) % 2:
                    verts[0], verts[2] = verts[2], verts[0]
            fixed.append((attr, geom, verts, line))
        self.bpatches = fixed

    def _kv_sign(self, e):
        return 1 if self.edge_to_ukv[e] >= 0 else -1

    def _kv_of_edge(self, e):
        return self.kvs[_unsign(self.edge_to_ukv[e])]

    def _dir_edges(self, p):
        if self.dim == 1:
            return [p]
        es = self.pedges[p][0]
        return [es[0], es[1]] if self.dim == 2 else [es[0], es[3], es[8]]

    def _kv_dir(self, p):
        """``NURBSExtension::CheckKVDirection``."""
        if self.dim == 1:
            return [self._kv_sign(p)]
        pv = self.patches[p][2]
        pairs = [(pv[0], pv[1]), (pv[0], pv[3])]
        if self.dim == 3:
            pairs.append((pv[0], pv[4]))
        kvdir = [0] * self.dim
        for e in self.pedges[p][0]:
            _, a, b = self.edge_rows[e]
            ks = self._kv_sign(e)
            for d, (x, y) in enumerate(pairs):
                if (a, b) == (x, y):
                    kvdir[d] = ks
                elif (a, b) == (y, x):
                    kvdir[d] = -ks
        return kvdir

    def _knot_vectors(self):
        np_ = len(self.patches)
        if self.patch_data is not None:
            nkv = 1 + max(_unsign(k) for k in self.edge_to_ukv)
            self.kvs = [None] * nkv
            for p in range(np_):
                kvdir = self._kv_dir(p)
                for d, e in enumerate(self._dir_edges(p)):
                    k = _unsign(self.edge_to_ukv[e])
                    if self.kvs[k] is None:
                        kv = self.patch_data[p][0][d]
                        self.kvs[k] = kv.flipped() if kvdir[d] == -1 else kv
            if any(kv is None for kv in self.kvs):
                raise ReadError("MFEM NURBS mesh: a knot vector no patch defines")
        for k in self.edge_to_ukv:
            if _unsign(k) >= len(self.kvs):
                raise ReadError(
                    f"MFEM NURBS mesh: knot vector {_unsign(k)} is not defined"
                )
        self.compr = []
        for p in range(np_):
            kvdir = self._kv_dir(p)
            row = []
            for d, e in enumerate(self._dir_edges(p)):
                kv = self._kv_of_edge(e)
                row.append(kv.flipped() if kvdir[d] == -1 else kv)
            self.compr.append(row)

    # --- non-conforming patch topology -------------------------------------------
    def _build_nc_masters(self):
        if not self.nc_patch or not self.vertex_to_knotspan:
            return

        def add_edge_vert(a, b, ks, vert):
            e = self.edge_of.get((min(a, b), max(a, b)))
            if e is None:
                raise ReadError(
                    f"MFEM NURBS mesh: vertex_to_knotspan edge {a}-{b} is not in edges"
                )
            ne = self._kv_of_edge(e).ne
            ks_canon = ks if a < b else ne - ks
            if ks_canon <= 0 or ks_canon >= ne:
                raise ReadError(
                    f"MFEM NURBS mesh: vertex_to_knotspan knot span {ks} out of range "
                    f"for edge {a}-{b}"
                )
            self.master_edges.add(e)
            self.master_edge_verts.setdefault(e, []).append((ks_canon, vert))
            self.hanging_vertices.add(vert)

        if self.dim == 2:
            for row in self.vertex_to_knotspan:
                add_edge_vert(row[2], row[3], row[1], row[0])
        elif self.dim == 3:
            for row in self.vertex_to_knotspan:
                vert, ks0, ks1 = row[0], row[1], row[2]
                pv = row[3:7]
                f = self.face_index.get(tuple(sorted(pv)))
                if f is None:
                    raise ReadError(
                        "MFEM NURBS mesh: vertex_to_knotspan parent face is not a face"
                    )
                fv = self.face_verts[f]
                e0 = self.edge_of[(min(fv[0], fv[1]), max(fv[0], fv[1]))]
                e1 = self.edge_of[(min(fv[1], fv[2]), max(fv[1], fv[2]))]
                ne0 = self._kv_of_edge(e0).ne
                ne1 = self._kv_of_edge(e1).ne
                corner_uv = [(0, 0), (ne0, 0), (ne0, ne1), (0, ne1)]
                c0, c1, c3 = fv.index(pv[0]), fv.index(pv[1]), fv.index(pv[3])
                ne_pv0 = self._kv_of_edge(
                    self.edge_of[(min(pv[0], pv[1]), max(pv[0], pv[1]))]
                ).ne
                ne_pv1 = self._kv_of_edge(
                    self.edge_of[(min(pv[0], pv[3]), max(pv[0], pv[3]))]
                ).ne
                du0 = (corner_uv[c1][0] - corner_uv[c0][0]) // ne_pv0
                dw0 = (corner_uv[c1][1] - corner_uv[c0][1]) // ne_pv0
                du1 = (corner_uv[c3][0] - corner_uv[c0][0]) // ne_pv1
                dw1 = (corner_uv[c3][1] - corner_uv[c0][1]) // ne_pv1
                u = corner_uv[c0][0] + ks0 * du0 + ks1 * du1
                w = corner_uv[c0][1] + ks0 * dw0 + ks1 * dw1
                if u < 0 or u > ne0 or w < 0 or w > ne1:
                    raise ReadError(
                        "MFEM NURBS mesh: vertex_to_knotspan 3D knot span out of range"
                    )
                self.master_faces.add(f)
                self.master_face_verts.setdefault(f, {})[(u, w)] = vert
                self.hanging_vertices.add(vert)
                if w == 0 and 0 < u < ne0:
                    add_edge_vert(fv[0], fv[1], u, vert)
                elif w == ne1 and 0 < u < ne0:
                    add_edge_vert(fv[3], fv[2], u, vert)
                elif u == 0 and 0 < w < ne1:
                    add_edge_vert(fv[0], fv[3], w, vert)
                elif u == ne0 and 0 < w < ne1:
                    add_edge_vert(fv[1], fv[2], w, vert)

        for e, vec in self.master_edge_verts.items():
            self.master_edge_verts[e] = sorted(set(vec))

    # --- numbering (GenerateOffsets) ---------------------------------------------
    def _offsets(self):
        dim = self.dim
        for kind in ("mesh", "space"):
            count = (
                (lambda kv: kv.ne - 1) if kind == "mesh" else (lambda kv: kv.ncp - 2)
            )
            n = self.nv
            eoff = []
            if dim > 1:
                for e in range(len(self.edge_rows)):
                    eoff.append(n)
                    if e not in self.master_edges:
                        n += count(self._kv_of_edge(e))
            foff = []
            for f, fv in enumerate(self.face_verts):
                foff.append(n)
                if f not in self.master_faces:
                    e0 = self.edge_of[(min(fv[0], fv[1]), max(fv[0], fv[1]))]
                    e1 = self.edge_of[(min(fv[1], fv[2]), max(fv[1], fv[2]))]
                    n += count(self._kv_of_edge(e0)) * count(self._kv_of_edge(e1))
            poff = []
            for p in range(len(self.patches)):
                poff.append(n)
                size = 1
                for e in self._dir_edges(p):
                    size *= count(self._kv_of_edge(e))
                n += size
            setattr(self, f"{kind}_offsets", (eoff, foff, poff, n))
        self.num_vertices = self.mesh_offsets[3]
        self.num_dofs = self.space_offsets[3]

    def _build_nc_slots(self):
        if not self.nc_patch or (not self.master_edges and not self.master_faces):
            return
        for kind in ("mesh", "space"):
            count = (
                (lambda kv: kv.ne - 1) if kind == "mesh" else (lambda kv: kv.ncp - 2)
            )
            eoff, foff, _, _ = (
                self.mesh_offsets if kind == "mesh" else self.space_offsets
            )
            self.master_edge_slots[kind] = {}
            self.master_face_slots[kind] = {}
            for e in sorted(self.master_edges):
                ev0 = min(self.edge_rows[e][1], self.edge_rows[e][2])
                ev1 = max(self.edge_rows[e][1], self.edge_rows[e][2])
                ne = self._kv_of_edge(e).ne
                expected = count(self._kv_of_edge(e))
                chain = [(0, ev0)] + list(self.master_edge_verts[e]) + [(ne, ev1)]
                slots = []
                for s in range(len(chain) - 1):
                    u, w = chain[s][1], chain[s + 1][1]
                    se = self.edge_of.get((min(u, w), max(u, w)))
                    if se is None:
                        raise ReadError(
                            f"MFEM NURBS mesh: missing slave edge {u}-{w} on master "
                            f"edge {ev0}-{ev1}"
                        )
                    orient = 1 if u < w else -1
                    sc = count(self._kv_of_edge(se))
                    for i in range(sc):
                        vid = eoff[se] + _or1d(i, sc, orient)
                        slots.append(vid)
                        if kind == "mesh":
                            self.hanging_vertices.add(vid)
                    if s + 2 < len(chain):
                        slots.append(w)
                if len(slots) != expected:
                    raise ReadError(
                        f"MFEM NURBS mesh: master edge {ev0}-{ev1} slot count mismatch "
                        f"({len(slots)} vs {expected})"
                    )
                self.master_edge_slots[kind][e] = slots
            for f in sorted(self.master_faces):
                fv = self.face_verts[f]
                e0 = self.edge_of[(min(fv[0], fv[1]), max(fv[0], fv[1]))]
                e1 = self.edge_of[(min(fv[1], fv[2]), max(fv[1], fv[2]))]
                ne0 = self._kv_of_edge(e0).ne
                ne1 = self._kv_of_edge(e1).ne
                b1 = count(self._kv_of_edge(e0))
                b2 = count(self._kv_of_edge(e1))
                slots = [-1] * (b1 * b2)
                grid = dict(self.master_face_verts[f])
                grid[(0, 0)] = fv[0]
                grid[(ne0, 0)] = fv[1]
                grid[(ne0, ne1)] = fv[2]
                grid[(0, ne1)] = fv[3]
                step0 = (b1 + 1) // ne0
                step1 = (b2 + 1) // ne1
                us = sorted({u for u, _ in grid})
                ws = sorted({w for _, w in grid})
                for (u, w), v in grid.items():
                    if 0 < u < ne0 and 0 < w < ne1:
                        slots[(u * step0 - 1) + (w * step1 - 1) * b1] = v
                for w in ws:
                    if not (0 < w < ne1):
                        continue
                    sj = w * step1 - 1
                    row = [(u, grid[(u, w)]) for u in us if (u, w) in grid]
                    for s in range(len(row) - 1):
                        va, vb = row[s][1], row[s + 1][1]
                        se = self.edge_of.get((min(va, vb), max(va, vb)))
                        if se is None or se in self.master_edges:
                            continue
                        orient = 1 if va < vb else -1
                        sc = count(self._kv_of_edge(se))
                        s0 = row[s][0] * step0
                        for i in range(sc):
                            vid = eoff[se] + _or1d(i, sc, orient)
                            slots[(s0 + i) + sj * b1] = vid
                            if kind == "mesh":
                                self.hanging_vertices.add(vid)
                for u in us:
                    if not (0 < u < ne0):
                        continue
                    si = u * step0 - 1
                    col = [(w, grid[(u, w)]) for w in ws if (u, w) in grid]
                    for s in range(len(col) - 1):
                        va, vb = col[s][1], col[s + 1][1]
                        se = self.edge_of.get((min(va, vb), max(va, vb)))
                        if se is None or se in self.master_edges:
                            continue
                        orient = 1 if va < vb else -1
                        sc = count(self._kv_of_edge(se))
                        s0 = col[s][0] * step1
                        for j in range(sc):
                            vid = eoff[se] + _or1d(j, sc, orient)
                            slots[si + (s0 + j) * b1] = vid
                            if kind == "mesh":
                                self.hanging_vertices.add(vid)
                for i0 in range(len(us) - 1):
                    for j0 in range(len(ws) - 1):
                        u0, u1 = us[i0], us[i0 + 1]
                        w0, w1 = ws[j0], ws[j0 + 1]
                        corners = [(u0, w0), (u1, w0), (u1, w1), (u0, w1)]
                        if not all(c in grid for c in corners):
                            continue
                        sv = [grid[c] for c in corners]
                        sf = self.face_index.get(tuple(sorted(sv)))
                        if sf is None or sf in self.master_faces:
                            continue
                        ori = _quad_orientation(self.face_verts[sf], sv)
                        sb1 = count(
                            self._kv_of_edge(
                                self.edge_of[(min(sv[0], sv[1]), max(sv[0], sv[1]))]
                            )
                        )
                        sb2 = count(
                            self._kv_of_edge(
                                self.edge_of[(min(sv[1], sv[2]), max(sv[1], sv[2]))]
                            )
                        )
                        s0, t0 = u0 * step0, w0 * step1
                        for jj in range(sb2):
                            for ii in range(sb1):
                                vid = foff[sf] + _or2d(ii, jj, sb1, sb2, ori)
                                slots[(s0 + ii) + (t0 + jj) * b1] = vid
                                if kind == "mesh":
                                    self.hanging_vertices.add(vid)
                if any(v < 0 for v in slots):
                    raise ReadError(
                        f"MFEM NURBS mesh: unresolved slot on 3D master face {f}"
                    )
                self.master_face_slots[kind][f] = slots

    def patch_map(self, p, space):
        kind = "space" if space else "mesh"
        eoff, foff, poff, _ = self.space_offsets if space else self.mesh_offsets
        kvs = self.compr[p]
        counts = [(kv.ncp - 2) if space else (kv.ne - 1) for kv in kvs]
        verts = list(self.patches[p][2])
        edges, oedge, faces, oface = [], [], [], []
        edge_maps, face_maps = [], []
        if self.dim > 1:
            edges = [eoff[e] for e in self.pedges[p][0]]
            oedge = self.pedges[p][1]
            edge_maps = [self.master_edge_slots[kind].get(e) for e in self.pedges[p][0]]
        if self.dim == 3:
            faces = [foff[f] for f in self.pfaces[p][0]]
            oface = self.pfaces[p][1]
            face_maps = [self.master_face_slots[kind].get(f) for f in self.pfaces[p][0]]
        return _PatchMap(
            verts, edges, oedge, faces, oface, poff[p], counts, 0, edge_maps, face_maps
        )

    def bdr_patch_map(self, b):
        """``SetBdrPatchVertexMap``: the map and the knot-vector orientations."""
        eoff, foff, _, _ = self.mesh_offsets
        verts = list(self.bpatches[b][2])
        dim = self.dim
        if dim == 1:
            return _PatchMap(verts, [], [], [], [], 0, [0], 0), [1], []
        if dim == 2:
            a, c = verts
            e = self.edge_of.get((min(a, c), max(a, c)))
            if e is None:
                raise ReadError(
                    f"MFEM NURBS mesh: boundary patch {a}-{c} is not an edge of the mesh"
                )
            o = 1 if a < c else -1
            kv = self._kv_of_edge(e)
            okv = o if self.edge_to_ukv[e] >= 0 else -o
            m = _PatchMap(
                verts,
                [],
                [],
                [],
                [],
                eoff[e],
                [kv.ne - 1],
                o,
                patch_map=self.master_edge_slots["mesh"].get(e),
            )
            return m, [okv], [kv]
        es, os_, kvs, okvs = [], [], [], []
        for x, y in QUAD_EDGES:
            a, c = verts[x], verts[y]
            e = self.edge_of.get((min(a, c), max(a, c)))
            if e is None:
                raise ReadError(
                    "MFEM NURBS mesh: a boundary patch edge is not an edge of the mesh"
                )
            es.append(e)
            os_.append(1 if a < c else -1)
        for d in range(2):
            kvs.append(self._kv_of_edge(es[d]))
            okvs.append(os_[d] if self.edge_to_ukv[es[d]] >= 0 else -os_[d])
        f = self.face_index.get(tuple(sorted(verts)))
        if f is None:
            raise ReadError(
                "MFEM NURBS mesh: a boundary patch is not a face of the mesh"
            )
        opatch = _quad_orientation(self.face_verts[f], verts)
        m = _PatchMap(
            verts,
            [eoff[e] for e in es],
            os_,
            [],
            [],
            foff[f],
            [kvs[0].ne - 1, kvs[1].ne - 1],
            opatch,
            edge_maps=[self.master_edge_slots["mesh"].get(e) for e in es],
            patch_map=self.master_face_slots["mesh"].get(f),
        )
        return m, okvs, kvs

    # --- the knot-span mesh -------------------------------------------------------
    def elements(self):
        """(attr, geom, verts, line, patch, spans) per knot-span element, in
        MFEM's order."""
        out = []
        geom = GEOM_OF_DIM[self.dim]
        for p, (attr, _, _, line) in enumerate(self.patches):
            m = self.patch_map(p, False)
            kvs = self.compr[p]
            if self.dim == 1:
                for i in range(kvs[0].ne):
                    out.append((attr, geom, [m(i), m(i + 1)], line, p, (i,)))
            elif self.dim == 2:
                for j in range(kvs[1].ne):
                    for i in range(kvs[0].ne):
                        v = [m(i, j), m(i + 1, j), m(i + 1, j + 1), m(i, j + 1)]
                        out.append((attr, geom, v, line, p, (i, j)))
            else:
                for k in range(kvs[2].ne):
                    for j in range(kvs[1].ne):
                        for i in range(kvs[0].ne):
                            v = [
                                m(i, j, k),
                                m(i + 1, j, k),
                                m(i + 1, j + 1, k),
                                m(i, j + 1, k),
                                m(i, j, k + 1),
                                m(i + 1, j, k + 1),
                                m(i + 1, j + 1, k + 1),
                                m(i, j + 1, k + 1),
                            ]
                            out.append((attr, geom, v, line, p, (i, j, k)))
        return out

    def boundary(self, patch_of=None):
        """The boundary elements; ``patch_of``, a list, gets each one's
        boundary patch."""
        out = []
        geom = BDR_GEOM_OF_DIM[self.dim]
        for b, (attr, _, _, line) in enumerate(self.bpatches):
            m, okv, kvs = self.bdr_patch_map(b)
            first = len(out)
            if self.dim == 1:
                out.append((attr, geom, [m(0)], line))
            elif self.dim == 2:
                nx = kvs[0].ne
                for i in range(nx):
                    i_ = i if okv[0] >= 0 else nx - 1 - i
                    out.append((attr, geom, [m(i_), m(i_ + 1)], line))
            else:
                nx, ny = kvs[0].ne, kvs[1].ne
                for j in range(ny):
                    j_ = j if okv[1] >= 0 else ny - 1 - j
                    for i in range(nx):
                        i_ = i if okv[0] >= 0 else nx - 1 - i
                        v = [m(i_, j_), m(i_ + 1, j_), m(i_ + 1, j_ + 1), m(i_, j_ + 1)]
                        out.append((attr, geom, v, line))
            if patch_of is not None:
                patch_of.extend([b] * (len(out) - first))
        return out

    # --- the side channel (NurbsInfo) --------------------------------------------
    def gather(self, table):
        """Per patch, the rows of ``table`` (one per control point, MFEM's
        global numbering) over the patch's own control lattice, direction 0
        fastest: what the ``patches`` form would list."""
        table = np.asarray(table)
        out = []
        for p, kvs in enumerate(self.compr):
            m = self.patch_map(p, True)
            idx = [m(*ijk) for ijk in _tensor([kv.ncp for kv in kvs])]
            out.append(table[np.asarray(idx, dtype=np.int64)])
        return out

    @classmethod
    def from_info(cls, info):
        """The global-form NURBS mesh a side channel describes (the twin of
        ``mf_nurbs_from_info``): its topology, one knot vector per edge class
        (taken from a patch that runs along it where one does, so the knots
        are exact), and the control points, weights and fields scattered into
        MFEM's numbering. Raises ``WriteError`` for an inconsistent one."""
        topo = info["topology"]
        if topo is None or int(topo["dimension"]) == 0:
            raise WriteError(
                "MFEM NURBS writer: the side channel has no patch topology"
            )
        n = cls.__new__(cls)
        n.filename = "the NURBS side channel"
        n.dim = int(topo["dimension"])
        geom, bgeom = GEOM_OF_DIM[n.dim], BDR_GEOM_OF_DIM[n.dim]
        pv = np.asarray(topo["patch_vertices"], dtype=np.int64)
        pa = np.asarray(topo["patch_attributes"], dtype=np.int64)
        bv = np.asarray(topo["boundary_vertices"], dtype=np.int64)
        ba = np.asarray(topo["boundary_attributes"], dtype=np.int64)
        n.patches = [(int(a), geom, [int(v) for v in row], 0) for a, row in zip(pa, pv)]
        n.bpatches = [
            (int(a), bgeom, [int(v) for v in row], 0) for a, row in zip(ba, bv)
        ]
        n.edge_rows = [
            tuple(int(v) for v in row)
            for row in np.asarray(topo["edges"], dtype=np.int64).reshape(-1, 3)
        ]
        n.nv = int(topo["num_vertices"])
        n.kvs = None
        n.weights = n.space = n.nodes = None
        pt = info.get("patch_topology")
        n.nc_patch = pt is not None
        n.vertex_to_knotspan = []
        n.nc_coords = None
        n.master_edges = set()
        n.master_faces = set()
        n.master_edge_verts = {}
        n.master_face_verts = {}
        n.master_edge_slots = {"mesh": {}, "space": {}}
        n.master_face_slots = {"mesh": {}, "space": {}}
        n.hanging_vertices = set()
        if pt is not None:
            cols = 7 if n.dim == 3 else 4
            vk = np.asarray(pt["vertex_to_knotspan"], dtype=np.int64).reshape(-1, cols)
            n.vertex_to_knotspan = [[int(v) for v in row] for row in vk]
            if pt.get("coordinates") is not None:
                n.nc_coords = np.asarray(pt["coordinates"], dtype=np.float64)
        patches = info["patches"]
        kvs = [
            [KnotVector(int(d), k) for d, k in zip(p["degrees"], p["knots"])]
            for p in patches
        ]
        n.patch_data = [(row, None, None) for row in kvs]
        try:
            n._topology()
        except ReadError as exc:
            raise WriteError(str(exc).replace("MFEM NURBS mesh:", "MFEM NURBS writer:"))
        # The knot table: per edge class, a patch that runs along it if any.
        table = list(n.kvs)
        for k in range(len(table)):
            for p in range(len(n.patches)):
                kvdir = n._kv_dir(p)
                hit = [
                    d
                    for d, e in enumerate(n._dir_edges(p))
                    if _unsign(n.edge_to_ukv[e]) == k and kvdir[d] == 1
                ]
                if hit:
                    table[k] = kvs[p][hit[0]]
                    break
        n.kvs = table
        n.patch_data = None
        n._knot_vectors()
        try:
            n._build_nc_masters()
            n._offsets()
            n._build_nc_slots()
        except ReadError as exc:
            raise WriteError(str(exc).replace("MFEM NURBS mesh:", "MFEM NURBS writer:"))
        for p, row in enumerate(kvs):
            for d, kv in enumerate(row):
                want = n.compr[p][d]
                scale = max(1.0, float(np.max(np.abs(want.knots))))
                if (
                    kv.order != want.order
                    or len(kv.knots) != len(want.knots)
                    or np.max(np.abs(kv.knots - want.knots)) > 1e-12 * scale
                ):
                    raise WriteError(
                        f"MFEM NURBS writer: patch {p} disagrees in direction {d} with "
                        "the knot vector its edge shares"
                    )
        sdim = np.asarray(patches[0]["control_points"]).shape[1]
        nfields = len(info["field_names"])
        tables = [np.full((n.num_dofs, sdim + 1), np.nan)]
        for k in range(nfields):
            cols = np.asarray(patches[0]["fields"][k]).shape[1]
            tables.append(np.full((n.num_dofs, cols), np.nan))
        for p, patch in enumerate(patches):
            m = n.patch_map(p, True)
            idx = np.asarray(
                [m(*ijk) for ijk in _tensor([kv.ncp for kv in n.compr[p]])],
                dtype=np.int64,
            )
            rows = [
                np.column_stack(
                    [
                        np.asarray(patch["control_points"], dtype=np.float64),
                        np.asarray(patch["weights"], dtype=np.float64),
                    ]
                )
            ] + [np.asarray(f, dtype=np.float64) for f in patch["fields"]]
            for t, r in zip(tables, rows):
                old = t[idx]
                seen = ~np.isnan(old[:, 0])
                if np.any(
                    np.abs(old[seen] - r[seen])
                    > 1e-12 * np.maximum(1.0, np.abs(r[seen]))
                ):
                    raise WriteError(
                        f"MFEM NURBS writer: patch {p} disagrees with a neighbour on a "
                        "control point they share"
                    )
                t[idx[~seen]] = r[~seen]
        from ._mfem import _Space

        n.space = _Space("NURBS")
        n.space.vdim, n.space.ordering = sdim, 1
        n.nodes = tables[0][:, :sdim].ravel()
        n.weights = tables[0][:, sdim].copy()
        n.fields = tables[1:]
        return n

    # --- control points -----------------------------------------------------------
    def control_points(self):
        """The weights and Cartesian control points (num_dofs x sdim) in MFEM's
        global numbering."""
        if self.patch_data is not None:
            sdim = self.patch_data[0][1]
            w = np.full(self.num_dofs, np.nan)
            x = np.full((self.num_dofs, sdim), np.nan)
            for p, (kvs, psdim, cps) in enumerate(self.patch_data):
                if psdim != sdim:
                    raise ReadError("MFEM NURBS mesh: patches of different dimensions")
                if [kv.ncp for kv in kvs] != [kv.ncp for kv in self.compr[p]]:
                    raise ReadError(
                        "MFEM NURBS mesh: a patch disagrees with its knot vectors"
                    )
                m = self.patch_map(p, True)
                for t, ijk in enumerate(_tensor([kv.ncp for kv in kvs])):
                    g = m(*ijk)
                    w[g] = cps[t, sdim]
                    x[g] = cps[t, :sdim] / cps[t, sdim]
            return w, x
        if self.space is None:
            raise ReadError(f"MFEM NURBS mesh: {self.filename} has no control points")
        from ._mfem import _field_table

        vdim = self.space.vdim
        if len(self.nodes) != self.num_dofs * vdim:
            raise ReadError(
                f"MFEM NURBS mesh: {len(self.nodes)} node values for "
                f"{self.num_dofs} control points of dimension {vdim}"
            )
        x = _field_table(self.nodes, self.space, vdim)
        w = self.weights if self.weights is not None else np.ones(self.num_dofs)
        return w, x

    def evaluate(self, weights, table, element, refs):
        """``table`` (num_dofs x ncomp) at the reference points ``refs`` of a
        knot-span element: the rational (NURBS) interpolant."""
        _, _, _, _, p, spans = element
        kvs = self.compr[p]
        m = self.patch_map(p, True)
        out = np.zeros((len(refs), table.shape[1]))
        for t, r in enumerate(refs):
            per_dir = []
            for d, kv in enumerate(kvs):
                s = kv.spans[spans[d]]
                per_dir.append((s - kv.order, kv.basis(s, r[d])))
            num = np.zeros(table.shape[1])
            den = 0.0
            for idx in _tensor([kv.order + 1 for kv in kvs]):
                n = 1.0
                cp = []
                for d, a in enumerate(idx):
                    n *= per_dir[d][1][a]
                    cp.append(per_dir[d][0] + a)
                g = m(*cp)
                nw = n * weights[g]
                num += nw * table[g]
                den += nw
            out[t] = num / den
        return out


def _tensor(counts):
    """Lexicographic multi-indices, the first fastest."""
    if len(counts) == 1:
        return [(i,) for i in range(counts[0])]
    if len(counts) == 2:
        return [(i, j) for j in range(counts[1]) for i in range(counts[0])]
    return [
        (i, j, k)
        for k in range(counts[2])
        for j in range(counts[1])
        for i in range(counts[0])
    ]

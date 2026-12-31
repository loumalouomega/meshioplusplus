# Format side channels: what a format carries that a mesh cannot hold (MDPA's
# tables, geometries, Mesh blocks and constraints), kept by `read_with_info` in
# an opaque handle for `write_with_info` to put back. The C API's
# `mio_format_info` (v16.27.0).

const MIO_MDPA_PROPERTIES = Int32(0)
const MIO_MDPA_ENTITY_NAMES = Int32(1)
const MIO_MDPA_SKIPPED = Int32(2)
const MIO_MDPA_MODEL_PART_DATA = Int32(3)
const MIO_MDPA_TABLES = Int32(4)
const MIO_MDPA_GEOMETRIES = Int32(5)
const MIO_MDPA_MESH_BLOCKS = Int32(6)
const MIO_MDPA_SUBMODELPARTS = Int32(7)
const MIO_MDPA_RAW_BLOCKS = Int32(8)
const MIO_GMSH_BOUNDING_ENTITIES = Int32(0)
const MIO_GMSH_PERIODIC = Int32(1)
const MIO_NURBS_PATCHES = Int32(0)
const MIO_NURBS_FIELDS = Int32(1)
const MIO_NURBS_TOPOLOGY = Int32(2)
const MIO_NURBS_CELL_MAP = Int32(3)
const MIO_EXODUS_INFO_RECORDS = Int32(0)
const MIO_EXODUS_QA_RECORDS = Int32(1)
const MIO_EXODUS_ASSEMBLIES = Int32(2)
const MIO_BREP_FILE = Int32(0)
const MIO_BREP_BREPS = Int32(1)
const MIO_BREP_PATCHES = Int32(2)
const MIO_BREP_FACES = Int32(3)
const MIO_BREP_LOOPS = Int32(4)
const MIO_BREP_TRIMS = Int32(5)
const MIO_BREP_EDGES = Int32(6)
const MIO_BREP_VERTICES = Int32(7)
const MIO_BREP_REFS = Int32(8)

"""
    FormatInfo

A format's side channel, returned by [`read_with_info`](@ref). Released by a
finalizer; [`close`](@ref) does it deterministically and is idempotent. Inspect
an MDPA one with [`mdpa_info`](@ref), a Gmsh one with [`gmsh_info`](@ref), an
MFEM NURBS one with [`nurbs_info`](@ref), an Exodus one with
[`exodus_info`](@ref), or a B-rep one (Kratos CAD JSON, STEP, IGES) with
[`brep_info`](@ref).
"""
mutable struct FormatInfo
    ptr::Ptr{Cvoid}

    function FormatInfo(ptr::Ptr{Cvoid})
        info = new(ptr)
        finalizer(info) do x
            if x.ptr != C_NULL
                ccall(_sym(:mio_format_info_free), Cvoid, (Ptr{Cvoid},), x.ptr)
                x.ptr = C_NULL
            end
        end
        info
    end
end

function Base.close(info::FormatInfo)
    if info.ptr != C_NULL
        ccall(_sym(:mio_format_info_free), Cvoid, (Ptr{Cvoid},), info.ptr)
        info.ptr = C_NULL
    end
    nothing
end

function _handle(info::FormatInfo)
    info.ptr == C_NULL && throw(MeshioError(MIO_ERR_INVALID_ARG, "FormatInfo is closed"))
    info.ptr
end

"""
    read_with_info(path; format="", options=nothing, deflection=0.0,
                   angular_deflection=0.5, heal=false, sew_tolerance=0.0,
                   geometry="auto")
        -> (Mesh, Union{FormatInfo,Nothing})

Read a mesh, keeping what it cannot hold. For a format with a side channel
(currently `"mdpa"`, `"gmsh"`, `"mfem"` and `"cad_json"`, plus `"step"` and
`"iges"` in a build with OpenCASCADE) the second value is a [`FormatInfo`](@ref); for every other
format it is `nothing` and the read is exactly [`read`](@ref)'s.

STEP and IGES take the triangulation's `deflection` (a length, at most 0
automatic) and `angular_deflection` (radians), and `heal=true` heals the shape
before it is extracted (`ShapeFix_Shape`, then sewing at `sew_tolerance`, at
most 0 automatic; a positive `sew_tolerance` sews without `heal`). The heal
report is the `"heal"` member of the file-level JSON string of the B-rep side
channel.

STEP also takes `geometry`: `"brep"`, which needs OpenCASCADE, `"tessellated"`,
the triangles an AP242 file stores, or `"auto"`, the first when the file holds a
B-rep and the build has OpenCASCADE.
"""
function read_with_info(path::AbstractString; format::AbstractString="",
                        options::Union{Nothing,ReadOptions}=nothing,
                        deflection::Real=0.0, angular_deflection::Real=0.5,
                        heal::Bool=false, sew_tolerance::Real=0.0,
                        geometry::AbstractString="auto")
    code = findfirst(==(geometry), ("auto", "brep", "tessellated"))
    code === nothing &&
        throw(ArgumentError("geometry must be \"auto\", \"brep\" or \"tessellated\""))
    info = Ref{Ptr{Cvoid}}(C_NULL)
    cad = Ref(_CCadReadOpts(Float64(deflection), Float64(angular_deflection),
                            heal ? Int32(1) : Int32(0), Int32(code - 1), Float64(sew_tolerance),
                            (0, 0, 0, 0)))
    ptr = _with_read_opts(options === nothing ? ReadOptions() : options) do ref
        ccall(_sym(:mio_read_with_info2), Ptr{Cvoid},
              (Cstring, Cstring, Ptr{_CReadOpts}, Ptr{_CCadReadOpts}, Ptr{Ptr{Cvoid}}),
              path, format, ref, cad, info)
    end
    mesh = Mesh(_check_ptr(ptr))
    mesh, info[] == C_NULL ? nothing : FormatInfo(info[])
end

"""
    write_with_info(mesh, info, path; format="")

Write a mesh, restoring the side channel `info` came back with. `info ===
nothing` writes exactly as [`write`](@ref); a side channel of another format
throws.
"""
function write_with_info(m::Mesh, info::Union{FormatInfo,Nothing}, path::AbstractString;
                         format::AbstractString="")
    h = info === nothing ? C_NULL : _handle(info)
    _check(ccall(_sym(:mio_write_with_info), Cint, (Cstring, Ptr{Cvoid}, Cstring, Ptr{Cvoid}),
                 path, _handle(m), format, h))
end

"""
    format_name(info) -> String

The format the side channel belongs to (`"mdpa"`, `"gmsh"` or `"mfem"`).
"""
format_name(info::FormatInfo) =
    _getstring((buf, n) -> ccall(_sym(:mio_format_info_format), Int64,
                                 (Ptr{Cvoid}, Ptr{UInt8}, Int64), _handle(info), buf, n))

_mdpa_count(h, section) = Int(_check_count(ccall(_sym(:mio_mdpa_info_count), Int64,
                                                 (Ptr{Cvoid}, Int32), h, section), "mdpa count"))

_mdpa_string(h, section, i, field) =
    _getstring((buf, n) -> ccall(_sym(:mio_mdpa_info_string), Int64,
                                 (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{UInt8}, Int64),
                                 h, section, Int64(i), Int32(field), buf, n))

function _mdpa_int(h, section, i, field)
    v = Ref{Int64}(0)
    _check(ccall(_sym(:mio_mdpa_info_int), Cint, (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{Int64}),
                 h, section, Int64(i), Int32(field), v))
    v[]
end

"""Copy one borrowed array out of the handle, in C (row-major) order, reshaped
column-major: an `(rows, cols)` C array comes back as a `(cols, rows)` matrix."""
function _mdpa_copy(f)
    data = Ref{Ptr{Cvoid}}(C_NULL); dt = Ref{Cint}(0); nd = Ref{Int32}(0)
    shape = zeros(Int64, MIO_MAX_NDIM)
    _check(f(data, dt, nd, shape))
    T = _jltype(dt[])
    dims = Tuple(Int.(reverse(shape[1:nd[]])))
    total = prod(dims; init=1)
    total == 0 && return zeros(T, dims)
    copy(unsafe_wrap(Array, Ptr{T}(data[]), dims))
end

_mdpa_array(h, section, i, field) =
    _mdpa_copy((d, t, n, s) -> ccall(_sym(:mio_mdpa_info_array), Cint,
                                     (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{Ptr{Cvoid}}, Ptr{Cint},
                                      Ptr{Int32}, Ptr{Int64}),
                                     h, section, Int64(i), Int32(field), d, t, n, s))

"""
    gmsh_info(info) -> NamedTuple

Copy of Gmsh `bounding_entities` (signed entity tags per cell block) and
`periodic` links `(entity, affine, node_pairs)`. Entity is `(dimension, slave tag,
master tag)` in file ids. Node pairs are 1-based point rows in a `(2, N)` matrix;
ordering/duplicates are kept. Mesh operations do not remap the side channel.
"""
function gmsh_info(info::FormatInfo)
    h = _handle(info)
    format_name(info) == "gmsh" ||
        throw(MeshioError(MIO_ERR_INVALID_ARG, "not a gmsh side channel"))
    n(section) = Int(_check_count(ccall(_sym(:mio_gmsh_info_count), Int64,
                                       (Ptr{Cvoid}, Int32), h, section), "gmsh count"))
    a(section, i, field) = _mdpa_copy((d, t, nd, s) -> ccall(_sym(:mio_gmsh_info_array), Cint,
        (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{Ptr{Cvoid}}, Ptr{Cint}, Ptr{Int32}, Ptr{Int64}),
        h, section, Int64(i), Int32(field), d, t, nd, s))
    (bounding_entities=[a(MIO_GMSH_BOUNDING_ENTITIES, i, 0)
                        for i in 0:n(MIO_GMSH_BOUNDING_ENTITIES)-1],
     periodic=[(entity=Tuple(a(MIO_GMSH_PERIODIC, i, 0)),
                affine=a(MIO_GMSH_PERIODIC, i, 1),
                node_pairs=a(MIO_GMSH_PERIODIC, i, 2) .+ 1)
               for i in 0:n(MIO_GMSH_PERIODIC)-1])
end

"""
    exodus_info(info) -> NamedTuple

Copy of an Exodus side channel (v24.0.0): `info_records` (strings), `qa_records`
(`(name, version, date, time)` per producing code) and `assemblies` `(name, id,
type, members)`. `type` says what the members are, as Exodus codes it: 1 element
blocks, 2 node sets, 3 side sets, 16 assemblies; `members` holds their names.
[`write_with_info`](@ref) writes all three back from the handle.
"""
function exodus_info(info::FormatInfo)
    h = _handle(info)
    format_name(info) == "exodus" ||
        throw(MeshioError(MIO_ERR_INVALID_ARG, "not an exodus side channel"))
    n(section) = Int(_check_count(ccall(_sym(:mio_exodus_info_count), Int64,
                                       (Ptr{Cvoid}, Int32), h, section), "exodus count"))
    function ival(i, field)
        v = Ref{Int64}(0)
        _check(ccall(_sym(:mio_exodus_info_int), Cint,
                     (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{Int64}),
                     h, MIO_EXODUS_ASSEMBLIES, Int64(i), Int32(field), v))
        v[]
    end
    str(section, i, field) = _getstring((buf, len) -> ccall(_sym(:mio_exodus_info_string), Int64,
                                                            (Ptr{Cvoid}, Int32, Int64, Int64,
                                                             Ptr{UInt8}, Int64),
                                                            h, section, Int64(i), Int64(field),
                                                            buf, len))
    (info_records=[str(MIO_EXODUS_INFO_RECORDS, i, 0) for i in 0:n(MIO_EXODUS_INFO_RECORDS)-1],
     qa_records=[(name=str(MIO_EXODUS_QA_RECORDS, i, 0), version=str(MIO_EXODUS_QA_RECORDS, i, 1),
                  date=str(MIO_EXODUS_QA_RECORDS, i, 2), time=str(MIO_EXODUS_QA_RECORDS, i, 3))
                 for i in 0:n(MIO_EXODUS_QA_RECORDS)-1],
     assemblies=[(name=str(MIO_EXODUS_ASSEMBLIES, i, 0), id=ival(i, 0), type=Int(ival(i, 1)),
                  members=[str(MIO_EXODUS_ASSEMBLIES, i, 1 + k) for k in 0:Int(ival(i, 2))-1])
                 for i in 0:n(MIO_EXODUS_ASSEMBLIES)-1])
end

"""
    nurbs_info(info) -> NamedTuple

Copy of an MFEM NURBS side channel (v16.40.0): the patches an `MFEM NURBS mesh`
was sampled from. `patches` holds `(degrees, knots, control_points, weights,
fields)` per patch, `control_points` a `(space_dimension, points)` matrix with
direction 1 fastest and each field a `(components, points)` matrix of control
values; then `field_names`, `topology` (`nothing` when the source states none;
else `(dimension, num_vertices, patch_vertices, patch_attributes,
boundary_vertices, boundary_attributes, edges)`, `edges` as `(knot vector,
vertex, vertex)` columns) and the cell map `cell_patch`, `cell_span` (a
`(3, cells)` matrix) and `boundary_cell_patch`. Vertices, patches and knot
spans are 1-based; attributes and knot-vector ids stay as the file spelled
them. [`write_with_info`](@ref) writes the patches back from the handle.
"""
function nurbs_info(info::FormatInfo)
    h = _handle(info)
    format_name(info) == "mfem" ||
        throw(MeshioError(MIO_ERR_INVALID_ARG, "not an mfem (NURBS) side channel"))
    n(section) = Int(_check_count(ccall(_sym(:mio_nurbs_info_count), Int64,
                                       (Ptr{Cvoid}, Int32), h, section), "nurbs count"))
    a(section, i, field) = _mdpa_copy((d, t, nd, s) -> ccall(_sym(:mio_nurbs_info_array), Cint,
        (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{Ptr{Cvoid}}, Ptr{Cint}, Ptr{Int32}, Ptr{Int64}),
        h, section, Int64(i), Int32(field), d, t, nd, s))
    function ival(section, i, field)
        v = Ref{Int64}(0)
        _check(ccall(_sym(:mio_nurbs_info_int), Cint, (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{Int64}),
                     h, section, Int64(i), Int32(field), v))
        v[]
    end
    names = [_getstring((buf, len) -> ccall(_sym(:mio_nurbs_info_string), Int64,
                                            (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{UInt8}, Int64),
                                            h, MIO_NURBS_FIELDS, Int64(k), Int32(0), buf, len))
             for k in 0:n(MIO_NURBS_FIELDS)-1]
    patches = [(degrees=a(MIO_NURBS_PATCHES, p, 0),
                knots=[a(MIO_NURBS_PATCHES, p, 3 + d) for d in 0:ival(MIO_NURBS_PATCHES, p, 0)-1],
                control_points=a(MIO_NURBS_PATCHES, p, 1),
                weights=a(MIO_NURBS_PATCHES, p, 2),
                fields=[a(MIO_NURBS_PATCHES, p, 6 + k) for k in 0:length(names)-1])
               for p in 0:n(MIO_NURBS_PATCHES)-1]
    topology = if n(MIO_NURBS_TOPOLOGY) == 0
        nothing
    else
        edges = a(MIO_NURBS_TOPOLOGY, 0, 4)
        edges[2:3, :] .+= 1
        (dimension=ival(MIO_NURBS_TOPOLOGY, 0, 0), num_vertices=ival(MIO_NURBS_TOPOLOGY, 0, 1),
         patch_vertices=a(MIO_NURBS_TOPOLOGY, 0, 0) .+ 1,
         patch_attributes=a(MIO_NURBS_TOPOLOGY, 0, 1),
         boundary_vertices=a(MIO_NURBS_TOPOLOGY, 0, 2) .+ 1,
         boundary_attributes=a(MIO_NURBS_TOPOLOGY, 0, 3), edges=edges)
    end
    cells(field) = n(MIO_NURBS_CELL_MAP) == 0 ? Int64[] : a(MIO_NURBS_CELL_MAP, 0, field) .+ 1
    (patches=patches, field_names=names, topology=topology,
     cell_patch=cells(0), cell_span=cells(1), boundary_cell_patch=cells(2))
end

"""
    brep_info(info) -> NamedTuple

Copy of a B-rep side channel: a Kratos CAD JSON handle (`"cad_json"`), or a
STEP/IGES one read through OpenCASCADE. `patches` holds `(degrees, knots,
control_points, weights)` per face surface, `control_points` a `(3, points)`
matrix with direction 1 fastest and the knots in the full form; `faces` holds
`(id, name, patch, swapped_normal, trimmed, rational, reduced_knots,
control_point_ids, loops, embedded_edges, surface_extra, extra)`, each loop
`(type, trims, extra)` and each trim `(trim_index, direction, curve, extra)`;
`edges` holds `(id, name, curve, topology, extra)` (`curve` is `nothing` for an
edge without a 3-D curve) and `vertices` `(id, name, topology, extra)`, each
topology entry `(id, name, trim_index, relative_direction, local_coordinates,
extra)`; `breps` holds `(id, name, faces, edges, vertices, extra)`; and
`extra` is the file's other members. A curve is `(degree, knots, reduced_knots,
rational, control_points, weights, ids, active_range, extra)`. Indices (a
face's `patch`, a brep's lists) are 1-based; ids (-1 where the file names the
entity instead), trim indices and the `extra` JSON texts stay as the file
spelled them. [`write_with_info`](@ref) writes the B-rep back as CAD JSON.
"""
function brep_info(info::FormatInfo)
    h = _handle(info)
    format_name(info) in ("cad_json", "step", "iges", "openscad") ||
        throw(MeshioError(MIO_ERR_INVALID_ARG, "not a B-rep side channel"))
    n(section) = Int(_check_count(ccall(_sym(:mio_brep_info_count), Int64,
                                       (Ptr{Cvoid}, Int32), h, section), "brep count"))
    a(section, i, field) = _mdpa_copy((d, t, nd, s) -> ccall(_sym(:mio_brep_info_array), Cint,
        (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{Ptr{Cvoid}}, Ptr{Cint}, Ptr{Int32}, Ptr{Int64}),
        h, section, Int64(i), Int32(field), d, t, nd, s))
    function ival(section, i, field)
        v = Ref{Int64}(0)
        _check(ccall(_sym(:mio_brep_info_int), Cint, (Ptr{Cvoid}, Int32, Int64, Int32, Ptr{Int64}),
                     h, section, Int64(i), Int32(field), v))
        v[]
    end
    str(section, i, field) = _getstring((buf, len) -> ccall(_sym(:mio_brep_info_string), Int64,
                                                            (Ptr{Cvoid}, Int32, Int64, Int32,
                                                             Ptr{UInt8}, Int64),
                                                            h, section, Int64(i), Int32(field),
                                                            buf, len))
    curve(section, i) = (degree=Int(ival(section, i, 10)), knots=a(section, i, 12),
                         reduced_knots=ival(section, i, 12) != 0,
                         rational=ival(section, i, 11) != 0, control_points=a(section, i, 10),
                         weights=a(section, i, 11), ids=a(section, i, 13),
                         active_range=a(section, i, 14), extra=str(section, i, 10))
    trim(t) = (trim_index=ival(MIO_BREP_TRIMS, t, 2), direction=ival(MIO_BREP_TRIMS, t, 3) != 0,
               curve=curve(MIO_BREP_TRIMS, t), extra=str(MIO_BREP_TRIMS, t, 0))
    ref(r) = (id=ival(MIO_BREP_REFS, r, 0), name=str(MIO_BREP_REFS, r, 0),
              trim_index=ival(MIO_BREP_REFS, r, 1), relative_direction=ival(MIO_BREP_REFS, r, 2),
              local_coordinates=a(MIO_BREP_REFS, r, 0), extra=str(MIO_BREP_REFS, r, 1))
    span(first, count) = first:first+count-1
    patches = [(degrees=Int32[ival(MIO_BREP_PATCHES, p, 0), ival(MIO_BREP_PATCHES, p, 1)],
                knots=[a(MIO_BREP_PATCHES, p, 2), a(MIO_BREP_PATCHES, p, 3)],
                control_points=a(MIO_BREP_PATCHES, p, 0), weights=a(MIO_BREP_PATCHES, p, 1))
               for p in 0:n(MIO_BREP_PATCHES)-1]
    faces = map(0:n(MIO_BREP_FACES)-1) do f
        iv(k) = ival(MIO_BREP_FACES, f, k)
        loops = [(type=str(MIO_BREP_LOOPS, l, 0),
                  trims=[trim(t) for t in span(ival(MIO_BREP_LOOPS, l, 1), ival(MIO_BREP_LOOPS, l, 2))],
                  extra=str(MIO_BREP_LOOPS, l, 1))
                 for l in span(iv(6), iv(7))]
        embedded = [trim(t) for t in span(iv(8), iv(9)) if ival(MIO_BREP_TRIMS, t, 1) < 0]
        (id=iv(0), name=str(MIO_BREP_FACES, f, 0), patch=Int(iv(1)) + 1,
         swapped_normal=iv(2) != 0, trimmed=iv(3) != 0, rational=iv(4) != 0,
         reduced_knots=iv(5) != 0, control_point_ids=a(MIO_BREP_FACES, f, 0), loops=loops,
         embedded_edges=embedded, surface_extra=str(MIO_BREP_FACES, f, 2),
         extra=str(MIO_BREP_FACES, f, 1))
    end
    edges = [(id=ival(MIO_BREP_EDGES, e, 0), name=str(MIO_BREP_EDGES, e, 0),
              curve=ival(MIO_BREP_EDGES, e, 1) != 0 ? curve(MIO_BREP_EDGES, e) : nothing,
              topology=[ref(r) for r in span(ival(MIO_BREP_EDGES, e, 2), ival(MIO_BREP_EDGES, e, 3))],
              extra=str(MIO_BREP_EDGES, e, 1))
             for e in 0:n(MIO_BREP_EDGES)-1]
    vertices = [(id=ival(MIO_BREP_VERTICES, v, 0), name=str(MIO_BREP_VERTICES, v, 0),
                 topology=[ref(r) for r in span(ival(MIO_BREP_VERTICES, v, 1),
                                                ival(MIO_BREP_VERTICES, v, 2))],
                 extra=str(MIO_BREP_VERTICES, v, 1))
                for v in 0:n(MIO_BREP_VERTICES)-1]
    breps = [(id=ival(MIO_BREP_BREPS, b, 0), name=str(MIO_BREP_BREPS, b, 0),
              faces=a(MIO_BREP_BREPS, b, 0) .+ 1, edges=a(MIO_BREP_BREPS, b, 1) .+ 1,
              vertices=a(MIO_BREP_BREPS, b, 2) .+ 1, extra=str(MIO_BREP_BREPS, b, 1))
             for b in 0:n(MIO_BREP_BREPS)-1]
    (patches=patches, breps=breps, faces=faces, edges=edges, vertices=vertices,
     extra=str(MIO_BREP_FILE, 0, 0))
end

function _mdpa_data(h, section, i)
    n = Int(_check_count(ccall(_sym(:mio_mdpa_info_data_count), Int64,
                               (Ptr{Cvoid}, Int32, Int64), h, section, Int64(i)), "mdpa data"))
    out = Pair{String,Any}[]
    for e in 0:n-1
        kind = ccall(_sym(:mio_mdpa_info_data_kind), Int32, (Ptr{Cvoid}, Int32, Int64, Int64),
                     h, section, Int64(i), Int64(e))
        _check_count(kind, "mdpa data kind")
        key = _getstring((buf, len) -> ccall(_sym(:mio_mdpa_info_data_string), Int64,
                                             (Ptr{Cvoid}, Int32, Int64, Int64, Int32, Ptr{UInt8},
                                              Int64),
                                             h, section, Int64(i), Int64(e), Int32(0), buf, len))
        value = if kind == 1
            _getstring((buf, len) -> ccall(_sym(:mio_mdpa_info_data_string), Int64,
                                           (Ptr{Cvoid}, Int32, Int64, Int64, Int32, Ptr{UInt8},
                                            Int64),
                                           h, section, Int64(i), Int64(e), Int32(1), buf, len))
        else
            a = _mdpa_copy((d, t, nd, s) -> ccall(_sym(:mio_mdpa_info_data_array), Cint,
                                                  (Ptr{Cvoid}, Int32, Int64, Int64,
                                                   Ptr{Ptr{Cvoid}}, Ptr{Cint}, Ptr{Int32},
                                                   Ptr{Int64}),
                                                  h, section, Int64(i), Int64(e), d, t, nd, s))
            kind == 0 && length(a) == 1 ? a[1] : permutedims(a)
        end
        push!(out, key => value)
    end
    out
end

"""
    mdpa_info(info) -> NamedTuple

**Copy** of an MDPA side channel as plain Julia values:

* `properties` — `(id, values)` per `Begin Properties` block;
* `entity_names` — `(name, is_condition)` per cell block;
* `skipped` — what `ReadOptions(lenient=true)` skipped;
* `model_part_data` — the non-numeric `ModelPartData` entries (`key => text`);
* `tables` — `(header, values)`, `values` a `(rows, columns)` matrix;
* `geometries` — `(name, type, connectivity, ids)`, `connectivity` 1-based
  `(nodes_per_geometry, num_geometries)` like [`connectivity`](@ref);
* `mesh_blocks` — `(id, data, nodes, element_ids, condition_ids)`, `nodes`
  1-based points, the ids as the file spelled them;
* `submodelparts` — `(name, data, tables, geometry_ids, constraint_ids)`;
* `raw_blocks` — `(header, body, terminator)`, kept verbatim (`Constraints`, ...).

`data`/`values` entries are `key => value` pairs: a number, a string, or a
`(rows, columns)` matrix for an inline table.
"""
function mdpa_info(info::FormatInfo)
    h = _handle(info)
    format_name(info) == "mdpa" ||
        throw(MeshioError(MIO_ERR_INVALID_ARG, "not an mdpa side channel"))
    n(section) = _mdpa_count(h, section)
    (
        properties=[(id=_mdpa_int(h, MIO_MDPA_PROPERTIES, i, 0),
                     values=_mdpa_data(h, MIO_MDPA_PROPERTIES, i))
                    for i in 0:n(MIO_MDPA_PROPERTIES)-1],
        entity_names=[(name=_mdpa_string(h, MIO_MDPA_ENTITY_NAMES, i, 0),
                       is_condition=_mdpa_int(h, MIO_MDPA_ENTITY_NAMES, i, 0) == 1)
                      for i in 0:n(MIO_MDPA_ENTITY_NAMES)-1],
        skipped=[_mdpa_string(h, MIO_MDPA_SKIPPED, i, 0) for i in 0:n(MIO_MDPA_SKIPPED)-1],
        model_part_data=_mdpa_data(h, MIO_MDPA_MODEL_PART_DATA, 0),
        tables=[(header=_mdpa_string(h, MIO_MDPA_TABLES, i, 0),
                 values=permutedims(_mdpa_array(h, MIO_MDPA_TABLES, i, 0)))
                for i in 0:n(MIO_MDPA_TABLES)-1],
        geometries=[(name=_mdpa_string(h, MIO_MDPA_GEOMETRIES, i, 0),
                     type=_mdpa_string(h, MIO_MDPA_GEOMETRIES, i, 1),
                     connectivity=_mdpa_array(h, MIO_MDPA_GEOMETRIES, i, 0) .+ 1,
                     ids=_mdpa_array(h, MIO_MDPA_GEOMETRIES, i, 1))
                    for i in 0:n(MIO_MDPA_GEOMETRIES)-1],
        mesh_blocks=[(id=_mdpa_int(h, MIO_MDPA_MESH_BLOCKS, i, 0),
                      data=_mdpa_data(h, MIO_MDPA_MESH_BLOCKS, i),
                      nodes=_mdpa_array(h, MIO_MDPA_MESH_BLOCKS, i, 0) .+ 1,
                      element_ids=_mdpa_array(h, MIO_MDPA_MESH_BLOCKS, i, 1),
                      condition_ids=_mdpa_array(h, MIO_MDPA_MESH_BLOCKS, i, 2))
                     for i in 0:n(MIO_MDPA_MESH_BLOCKS)-1],
        submodelparts=[(name=_mdpa_string(h, MIO_MDPA_SUBMODELPARTS, i, 0),
                        data=_mdpa_data(h, MIO_MDPA_SUBMODELPARTS, i),
                         tables=_mdpa_array(h, MIO_MDPA_SUBMODELPARTS, i, 0),
                         geometry_ids=_mdpa_array(h, MIO_MDPA_SUBMODELPARTS, i, 1),
                         constraint_ids=_mdpa_array(h, MIO_MDPA_SUBMODELPARTS, i, 2))
                       for i in 0:n(MIO_MDPA_SUBMODELPARTS)-1],
        raw_blocks=[(header=_mdpa_string(h, MIO_MDPA_RAW_BLOCKS, i, 0),
                     body=_mdpa_string(h, MIO_MDPA_RAW_BLOCKS, i, 1),
                     terminator=_mdpa_string(h, MIO_MDPA_RAW_BLOCKS, i, 2))
                    for i in 0:n(MIO_MDPA_RAW_BLOCKS)-1],
    )
end

# --- the isogeometric layer (v16.43.0; doc/iga.md) -----------------------------

function _iga_opts(; subdivisions=1, elevate=0, sample_subdivisions=0, trim_samples=16,
                   edges=true, trim=true)
    three(v) = v isa Integer ? ntuple(_ -> Int32(v), 3) :
               ntuple(d -> Int32(v[min(d, length(v))]), 3)
    _CIgaOpts(three(subdivisions), three(elevate), Int32(sample_subdivisions),
              Int32(trim_samples), Int32(edges), Int32(trim), (Int32(0), Int32(0)),
              ntuple(_ -> Int64(0), 6))
end

"""
    iga_refine(info; subdivisions=1, elevate=0, sample_subdivisions=0,
               trim_samples=16, edges=true, trim=true) -> (Mesh, FormatInfo)

Refine every patch (every face surface of a B-rep) of a NURBS model exactly:
degree elevation by `elevate`, then knot insertion splitting each knot span in
`subdivisions` parts (an integer, or one per direction; an `"mfem"` model refines
every direction alike). The geometry, fields and trimming loops do not change.
`info` comes from [`read_with_info`](@ref) of an MFEM NURBS mesh, Kratos CAD JSON,
STEP or IGES. Returns the refined model sampled (`sample_subdivisions` cells per
knot span, 0 automatic) and the refined model, for [`write_with_info`](@ref). See
`doc/iga.md`.
"""
function iga_refine(info::FormatInfo; kwargs...)
    opts = _iga_opts(; kwargs...)
    refined = Ref{Ptr{Cvoid}}(C_NULL)
    ptr = ccall(_sym(:mio_iga_refine), Ptr{Cvoid},
                (Ptr{Cvoid}, Ref{_CIgaOpts}, Ptr{Ptr{Cvoid}}), _handle(info), Ref(opts), refined)
    mesh = Mesh(_check_ptr(ptr))
    mesh, FormatInfo(refined[])
end

"""
    iga_sample(info; sample_subdivisions=0, trim_samples=16, edges=true, trim=true)
        -> (Mesh, FormatInfo)

Sample a NURBS model into Lagrange cells: `sample_subdivisions` cells per knot
span and direction (0 automatic; the MFEM reader's own sampling for an `"mfem"`
model). The second value is the model with the sampling's cell-to-patch maps.
"""
function iga_sample(info::FormatInfo; kwargs...)
    opts = _iga_opts(; kwargs...)
    mapped = Ref{Ptr{Cvoid}}(C_NULL)
    ptr = ccall(_sym(:mio_iga_sample), Ptr{Cvoid},
                (Ptr{Cvoid}, Ref{_CIgaOpts}, Ptr{Ptr{Cvoid}}), _handle(info), Ref(opts), mapped)
    mesh = Mesh(_check_ptr(ptr))
    mesh, FormatInfo(mapped[])
end

"""
    iga_closest_point(info, points; patch=1) -> (; params, points, distances)

The point of patch `patch` of a NURBS model closest to each column of the
`(space_dim, N)` matrix `points` (a curve or a surface, rational or not): the
parameters `(d, N)`, the closest points `(space_dim, N)` and the distances `N`.
A point beyond the patch's edge lands on the edge; a volume is refused.
"""
function iga_closest_point(info::FormatInfo, points::AbstractMatrix{<:Real}; patch::Integer=1)
    q = Matrix{Float64}(points)
    n = size(q, 2)
    params = Matrix{Float64}(undef, 2, n)
    closest = Matrix{Float64}(undef, size(q, 1), n)
    dist = Vector{Float64}(undef, n)
    pdim = Ref{Int32}(0)
    st = ccall(_sym(:mio_iga_closest_point), Cint,
               (Ptr{Cvoid}, Int64, Ptr{Cdouble}, Int64, Ptr{Cdouble}, Ptr{Cdouble},
                Ptr{Cdouble}, Ptr{Int32}),
               _handle(info), Int64(patch - 1), q, Int64(n), params, closest, dist, pdim)
    _check(st)
    return (params=params[1:pdim[], :], points=closest, distances=dist)
end

"""
    iga_remove_knots(info; direction=1, knots=Float64[], tolerance=0.0, patch=1,
                     sample_subdivisions=0) -> (Mesh, FormatInfo, report)

Remove knots from direction `direction` (1-based) of patch `patch` of a NURBS
model while the geometry and the NURBS fields move by at most `tolerance` (The
NURBS Book's A5.8; 0 removes only what is exact up to rounding, which undoes a
knot insertion). `knots` lists the values to remove, one copy per entry (empty:
every copy of every interior knot). The reduced model is sampled again; the
`report` is a named tuple `(knots, requested, removed, num_removed)`, per
distinct knot value, ascending. A B-rep, and a model whose patch topology joins
several patches, are refused.
"""
function iga_remove_knots(info::FormatInfo; direction::Integer=1,
                          knots::AbstractVector{<:Real}=Float64[], tolerance::Real=0.0,
                          patch::Integer=1, sample_subdivisions::Integer=0)
    kn = collect(Float64, knots)
    GC.@preserve kn begin
        opts = _CIgaRemoveOpts(Int64(patch - 1), Int32(direction - 1), Int32(sample_subdivisions),
                               Float64(tolerance), isempty(kn) ? C_NULL : pointer(kn),
                               Int64(length(kn)), (0, 0, 0, 0))
        n = Ref{Int64}(0)
        reduced = Ref{Ptr{Cvoid}}(C_NULL)
        # the first call sizes the report, the second fills it
        ptr = ccall(_sym(:mio_iga_remove_knots), Ptr{Cvoid},
                    (Ptr{Cvoid}, Ref{_CIgaRemoveOpts}, Ptr{Ptr{Cvoid}}, Int64, Ptr{Cdouble},
                     Ptr{Int32}, Ptr{Int32}, Ptr{Int64}),
                    _handle(info), Ref(opts), reduced, 0, C_NULL, C_NULL, C_NULL, n)
        close(Mesh(_check_ptr(ptr)))
        close(FormatInfo(reduced[]))
        rk = Vector{Float64}(undef, n[])
        rq = Vector{Int32}(undef, n[])
        rr = Vector{Int32}(undef, n[])
        reduced = Ref{Ptr{Cvoid}}(C_NULL)
        ptr = ccall(_sym(:mio_iga_remove_knots), Ptr{Cvoid},
                    (Ptr{Cvoid}, Ref{_CIgaRemoveOpts}, Ptr{Ptr{Cvoid}}, Int64, Ptr{Cdouble},
                     Ptr{Int32}, Ptr{Int32}, Ptr{Int64}),
                    _handle(info), Ref(opts), reduced, n[], rk, rq, rr, n)
        mesh = Mesh(_check_ptr(ptr))
        report = (knots=rk, requested=Int.(rq), removed=Int.(rr), num_removed=Int(sum(rr)))
        return mesh, FormatInfo(reduced[]), report
    end
end

"""
    iga_bezier_extract(info, patch=1) -> Mesh

Bezier extraction of patch `patch` (1-based) of a NURBS model: every interior
knot raised to multiplicity `p` and the net cut at its knot spans into one VTK
Bezier curve, quadrilateral or hexahedron cell per span product, `(p+1)^d`
unshared points each, with the cell data `HigherOrderDegrees`, `iga:patch` and
`iga:span` and, for a rational patch, the point data `RationalWeights`. A patch
with unequal degrees is refused (raise them with [`iga_refine`](@ref) first).
"""
function iga_bezier_extract(info::FormatInfo, patch::Integer=1)
    ptr = ccall(_sym(:mio_iga_bezier_extract), Ptr{Cvoid},
                (Ptr{Cvoid}, Int64), _handle(info), Int64(patch - 1))
    Mesh(_check_ptr(ptr))
end

# --- mesh generation from CAD (v17.13.0; doc/mesh_cad.md) ----------------------

const _MESH_CAD_FACE_STATUS_NAMES = ("ok", "empty", "open_loop", "self_intersecting",
                                     "degenerate", "projection_failed", "budget_exceeded",
                                     "unsupported", "other")

const _MESH_CAD_SMOOTH_METHODS = ("laplacian", "odt")

"""
    mesh_cad_surface(info; target_size, max_chordal_deviation=0.0,
                     min_points_per_edge=0, tolerance=0.0, record_face_ids=true,
                     edges=true, match_unreferenced_trims=true, strict=false,
                     max_points=50_000_000, min_angle=0.0, smooth_iterations=0,
                     smooth_method="laplacian", order=1, grading=0.0,
                     curvature_deviation=0.0, cells_across_gaps=0.0, pole_rings=0,
                     face_sizes=nothing, edge_sizes=nothing, background=nothing,
                     background_array="size", metric="mean", virtual_edges=false,
                     reparam_condition_number=0.0, model_tolerances=true,
                     virtual_faces=true, lop_corners=false,
                     metric_background=nothing, metric_array="", metric_error=0.0)
        -> (; mesh, num_points, num_triangles, ..., faces, warnings,
              angle_histogram, corners, virtual_edges, reparametrised, merged_faces,
              tolerance_uses, lopped_corners)

Triangulate the faces of a B-rep (`info` from [`read_with_info`](@ref) of Kratos
CAD JSON, STEP or IGES) into one conforming surface mesh with edges of about
`target_size`: every edge sampled once and shared by the faces that use it, each
face a constrained Delaunay triangulation of its parameters lifted onto its
surface. A face that cannot be meshed is left out and listed in `faces` (its
`status` and `reason`), never meshed wrong; `strict=true` throws instead.
`min_angle` (degrees, under 60) refines every face until its triangles'
smallest angles on the surface reach it; the corners under 60 degrees and the
poles that keep triangles below it are in `corners` (1-based `face` and
`point`), every angle in the 18 ten-degree bins of `angle_histogram`.
`smooth_iterations` passes of guarded smoothing (`"laplacian"` or `"odt"`)
follow. `order` 2 or 3 writes curved `triangle6` or `triangle10` elements (and
`line3` or `line4` edges) whose nodes lie on the surfaces and edges; an element
whose Jacobian is not positive everywhere is kept straight-sided and counted in
`num_curved_straightened`. `curvature_deviation` and `cells_across_gaps` size
the mesh by the surface's curvature and its local feature size, `grading`
limiting the size's growth (0 is 1.5); `pole_rings` grades the poles
(v17.18.0). Sizes given per face or edge (`face_sizes`, `edge_sizes`: a
`Dict` or pairs of a 1-based index and a size) or by a `background` mesh's
one-component point data `background_array` join the same field; each face
record lists the 1-based edges that `limited_by_edges` its given size;
`metric` (`"mean"` or `"varying"`) and `virtual_edges` as in the doc
(v17.19.0). `reparam_condition_number` meshes a face whose metric's condition
number over its coarse mesh passes it in a flattening of that mesh,
`model_tolerances` accepts the gaps the model declares, `virtual_faces`
meshes a sliver face with its neighbour (both on by default since v19.0.0)
and `lop_corners` lops acute corners
(Pav and Walkington 2005) in place of concentric shells (v17.20.0);
`reparametrised`, `merged_faces`, `tolerance_uses` and `lopped_corners` report
them, every index 1-based. A `metric_background` mesh whose 9-component point
data `metric_array` is a field's Hessian (or whose 1-component one is the
field, its Hessian then taken), with the target interpolation error
`metric_error`, sizes the triangles by an anisotropic metric (roadmap 6.10.2;
`min_metric_angle` is the least corner angle in the metric, 0 without one).
`untangle` (order 2 or 3) moves a face's own high-order nodes (quads' too) to
untangle a folded curved element before it is straightened (6.6.3,
`num_untangled`); `quads` (`"none"`, `"dominant"` or `"all"`) recombines the
triangles into a quad-dominant or all-quad mesh (6.8, `num_quads`,
`num_leftover_triangles`, `min_quad_scaled_jacobian`; `order` 2 or 3 writes
quad9 or quad16; `"all"` takes no `virtual_edges`), pairing them by
`quad_pairs` (`"matching"`, the default, a maximum matching, or `"greedy"`;
6.8.1). `reparam_condition_number`, `virtual_faces` and `metric_background`
take every order. See `doc/mesh_cad.md`.
"""
function mesh_cad_surface(info::FormatInfo; target_size::Real, max_chordal_deviation::Real=0.0,
                          min_points_per_edge::Integer=0, tolerance::Real=0.0,
                          record_face_ids::Bool=true, edges::Bool=true,
                          match_unreferenced_trims::Bool=true, strict::Bool=false,
                          max_points::Integer=50_000_000, min_angle::Real=0.0,
                          smooth_iterations::Integer=0,
                          smooth_method::AbstractString="laplacian", order::Integer=1,
                          grading::Real=0.0, curvature_deviation::Real=0.0,
                          cells_across_gaps::Real=0.0, pole_rings::Integer=0,
                          face_sizes=nothing, edge_sizes=nothing,
                          background::Union{Nothing,Mesh}=nothing,
                          background_array::AbstractString="size",
                          metric::AbstractString="mean", virtual_edges::Bool=false,
                          reparam_condition_number::Real=0.0, model_tolerances::Bool=true,
                          virtual_faces::Bool=true, lop_corners::Bool=false,
                          metric_background::Union{Nothing,Mesh}=nothing,
                          metric_array::AbstractString="", metric_error::Real=0.0,
                          untangle::Bool=false, quads::AbstractString="none",
                          quad_pairs::AbstractString="matching")
    method = findfirst(==(smooth_method), _MESH_CAD_SMOOTH_METHODS)
    method === nothing &&
        throw(ArgumentError("meshio++: mesh_cad_surface: smooth_method must be " *
                            "\"laplacian\" or \"odt\", got \"$smooth_method\""))
    opts = _CMeshCadSurfaceOpts(Cdouble(target_size), Cdouble(max_chordal_deviation),
                                Cdouble(tolerance), Int64(min_points_per_edge),
                                Int64(max_points), Int32(record_face_ids), Int32(edges),
                                Int32(match_unreferenced_trims), Int32(strict),
                                Cdouble(min_angle), Int32(smooth_iterations), Int32(method - 1),
                                Int32(order), Int32(pole_rings), Cdouble(grading),
                                Cdouble(curvature_deviation), Cdouble(cells_across_gaps))
    metric in ("mean", "varying") ||
        throw(ArgumentError("meshio++: mesh_cad_surface: metric must be \"mean\" or " *
                            "\"varying\", got \"$metric\""))
    quads_code = findfirst(==(quads), ("none", "dominant", "all"))
    quads_code === nothing &&
        throw(ArgumentError("meshio++: mesh_cad_surface: quads must be \"none\", " *
                            "\"dominant\" or \"all\", got \"$quads\""))
    pairs_code = findfirst(==(quad_pairs), ("matching", "greedy"))
    pairs_code === nothing &&
        throw(ArgumentError("meshio++: mesh_cad_surface: quad_pairs must be \"matching\" " *
                            "or \"greedy\", got \"$quad_pairs\""))
    # Given sizes as (0-based index, size) arrays, kept alive across the call.
    pairs(x) = x === nothing ? Pair{Int,Float64}[] :
               [Int(first(p)) - 1 => Float64(last(p)) for p in (x isa AbstractDict ? collect(x) : x)]
    fpairs, epairs = pairs(face_sizes), pairs(edge_sizes)
    fidx, fsz = Int64[first(p) for p in fpairs], Cdouble[last(p) for p in fpairs]
    eidx, esz = Int64[first(p) for p in epairs], Cdouble[last(p) for p in epairs]
    bname = Vector{UInt8}(codeunits(String(background_array)))
    push!(bname, 0x00)
    mname = Vector{UInt8}(codeunits(String(metric_array)))
    push!(mname, 0x00)
    report = Ref{_CMeshCadSurfaceReport}()
    ptr = GC.@preserve fidx fsz eidx esz bname background mname metric_background begin
        ex = _CMeshCadSurfaceOptsEx(Int32(metric == "varying"), Int32(virtual_edges),
                                    isempty(fidx) ? C_NULL : pointer(fidx),
                                    isempty(fsz) ? C_NULL : pointer(fsz), Int64(length(fidx)),
                                    isempty(eidx) ? C_NULL : pointer(eidx),
                                    isempty(esz) ? C_NULL : pointer(esz), Int64(length(eidx)),
                                    background === nothing ? C_NULL : _handle(background),
                                    pointer(bname), Cdouble(reparam_condition_number),
                                    Int32(model_tolerances), Int32(virtual_faces),
                                    Int32(lop_corners), Int32(untangle),
                                    metric_background === nothing ? C_NULL :
                                    _handle(metric_background),
                                    pointer(mname), Cdouble(metric_error),
                                    Int32(quads_code - 1), Int32(pairs_code - 1), (Int64(0),))
        ccall(_sym(:mio_mesh_cad_surface2), Ptr{Cvoid},
              (Ptr{Cvoid}, Ref{_CMeshCadSurfaceOpts}, Ref{_CMeshCadSurfaceOptsEx},
               Ref{_CMeshCadSurfaceReport}),
              _handle(info), Ref(opts), Ref(ex), report)
    end
    mesh = Mesh(_check_ptr(ptr))
    r = report[]
    faces = map(0:r.num_faces-1) do f
        st = ccall(_sym(:mio_mesh_cad_surface_face_status), Int32, (Int64,), f)
        reason = _getstring((buf, n) -> ccall(_sym(:mio_mesh_cad_surface_face_reason), Int64,
                                              (Int64, Ptr{UInt8}, Int64), f, buf, n))
        nlim = ccall(_sym(:mio_mesh_cad_surface_face_size_limits), Int64,
                     (Int64, Ptr{Int64}, Int64), f, C_NULL, 0)
        lim = zeros(Int64, max(nlim, 0))
        nlim > 0 && ccall(_sym(:mio_mesh_cad_surface_face_size_limits), Int64,
                          (Int64, Ptr{Int64}, Int64), f, lim, nlim)
        (face=Int(f) + 1,
         status=0 <= st < length(_MESH_CAD_FACE_STATUS_NAMES) ?
                _MESH_CAD_FACE_STATUS_NAMES[st + 1] : string(st),
         reason=reason, limited_by_edges=Int.(lim) .+ 1)
    end
    nvirtual = ccall(_sym(:mio_mesh_cad_surface_num_virtual_edges), Int64, ())
    virtual = map(0:nvirtual-1) do k
        n = ccall(_sym(:mio_mesh_cad_surface_virtual_edge), Int64, (Int64, Ptr{Int64}, Int64),
                  k, C_NULL, 0)
        chain = zeros(Int64, max(n, 0))
        ccall(_sym(:mio_mesh_cad_surface_virtual_edge), Int64, (Int64, Ptr{Int64}, Int64),
              k, chain, n)
        Int.(chain) .+ 1
    end
    nre = ccall(_sym(:mio_mesh_cad_surface_num_reparametrised), Int64, ())
    reparametrised = map(0:nre-1) do k
        f, c, d, m = Ref{Int64}(), Ref{Cdouble}(), Ref{Cdouble}(), Ref{Int32}()
        _check(ccall(_sym(:mio_mesh_cad_surface_reparametrised), Cint,
                     (Int64, Ref{Int64}, Ref{Cdouble}, Ref{Cdouble}, Ref{Int32}), k, f, c, d, m))
        why = _getstring((buf, n) -> ccall(_sym(:mio_mesh_cad_surface_reparam_reason), Int64,
                                           (Int64, Ptr{UInt8}, Int64), k, buf, n))
        (face=Int(f[]) + 1, condition_number=Float64(c[]), condition_number_disc=Float64(d[]),
         taken=m[] != 0, method=m[] == 1 ? "conformal" : m[] == 2 ? "mean_value" : m[] == 3 ? "annulus" : "none",
         reason=why)
    end
    nmerged = ccall(_sym(:mio_mesh_cad_surface_num_merged_faces), Int64, ())
    merged_faces = map(0:nmerged-1) do k
        s, h, w, m = Ref{Int64}(), Ref{Int64}(), Ref{Cdouble}(), Ref{Int32}()
        _check(ccall(_sym(:mio_mesh_cad_surface_merged_face), Cint,
                     (Int64, Ref{Int64}, Ref{Int64}, Ref{Cdouble}, Ref{Int32}), k, s, h, w, m))
        n = ccall(_sym(:mio_mesh_cad_surface_merged_face_edges), Int64,
                  (Int64, Ptr{Int64}, Int64), k, C_NULL, 0)
        shared = zeros(Int64, max(n, 0))
        n > 0 && ccall(_sym(:mio_mesh_cad_surface_merged_face_edges), Int64,
                       (Int64, Ptr{Int64}, Int64), k, shared, n)
        why = _getstring((buf, n) -> ccall(_sym(:mio_mesh_cad_surface_merged_face_reason), Int64,
                                           (Int64, Ptr{UInt8}, Int64), k, buf, n))
        (sliver=Int(s[]) + 1, host=h[] < 0 ? 0 : Int(h[]) + 1, width=Float64(w[]),
         edges=Int.(shared) .+ 1, merged=m[] != 0, reason=why)
    end
    nuses = ccall(_sym(:mio_mesh_cad_surface_num_tolerance_uses), Int64, ())
    tolerance_uses = map(0:nuses-1) do k
        e, d, g, w = Ref{Int64}(), Ref{Cdouble}(), Ref{Cdouble}(), Ref{Int32}()
        _check(ccall(_sym(:mio_mesh_cad_surface_tolerance_use), Cint,
                     (Int64, Ref{Int64}, Ref{Cdouble}, Ref{Cdouble}, Ref{Int32}), k, e, d, g, w))
        (edge=Int(e[]) + 1, declared=Float64(d[]), gap=Float64(g[]),
         where=("closed_start", "corner", "projection", "pairing")[w[] + 1])
    end
    nlopped = ccall(_sym(:mio_mesh_cad_surface_num_lopped_corners), Int64, ())
    lopped_corners = map(0:nlopped-1) do k
        f, p, nf = Ref{Int64}(), Ref{Int64}(), Ref{Int64}()
        a, l, rr, t, b, m = (Ref{Cdouble}() for _ in 1:6)
        w, g = Ref{Int32}(), Ref{Int32}()
        _check(ccall(_sym(:mio_mesh_cad_surface_lopped_corner), Cint,
                     (Int64, Ref{Int64}, Ref{Int64}, Ref{Cdouble}, Ref{Cdouble}, Ref{Cdouble},
                      Ref{Cdouble}, Ref{Cdouble}, Ref{Int64}, Ref{Cdouble}, Ref{Int32},
                      Ref{Int32}), k, f, p, a, l, rr, t, b, nf, m, w, g))
        why = _getstring((buf, n) -> ccall(_sym(:mio_mesh_cad_surface_lopped_corner_reason),
                                           Int64, (Int64, Ptr{UInt8}, Int64), k, buf, n))
        (face=Int(f[]) + 1, point=Int(p[]) + 1, angle_deg=Float64(a[]), lfs0=Float64(l[]),
         lop_radius=Float64(rr[]), turning_deg=Float64(t[]), stated_bound_deg=Float64(b[]),
         num_forced=Int(nf[]), min_forced_deg=Float64(m[]), within_two_radii=w[] != 0,
         guaranteed=g[] != 0, reason=why)
    end
    nuntangled = ccall(_sym(:mio_mesh_cad_surface_num_untangled), Int64, ())
    nq, nleft, qsj = Ref{Int64}(0), Ref{Int64}(0), Ref{Cdouble}(0.0)
    _check(ccall(_sym(:mio_mesh_cad_surface_quad_stats), Cint,
                 (Ref{Int64}, Ref{Int64}, Ref{Cdouble}), nq, nleft, qsj))
    text = _getstring((buf, n) -> ccall(_sym(:mio_mesh_cad_surface_warnings), Int64,
                                        (Ptr{UInt8}, Int64), buf, n))
    histogram = zeros(Int64, 18)
    ccall(_sym(:mio_mesh_cad_surface_angle_histogram), Int64, (Ptr{Int64}, Int64),
          histogram, Int64(length(histogram)))
    ncorners = ccall(_sym(:mio_mesh_cad_surface_num_corners), Int64, ())
    corners = map(0:ncorners-1) do k
        c = Ref{_CMeshCadCorner}()
        _check(ccall(_sym(:mio_mesh_cad_surface_corner), Cint, (Int64, Ref{_CMeshCadCorner}),
                     k, c))
        (face=Int(c[].face) + 1, point=Int(c[].point) + 1, u=Float64(c[].u),
         v=Float64(c[].v), x=collect(Float64, c[].x), angle_deg=Float64(c[].angle_deg),
         min_forced_deg=Float64(c[].min_forced_deg), reach=Float64(c[].reach),
         pole=c[].pole != 0)
    end
    (mesh=mesh, num_points=Int(r.num_points), num_triangles=Int(r.num_triangles),
     num_edge_segments=Int(r.num_edge_segments), num_faces=Int(r.num_faces),
     num_failed=Int(r.num_failed), num_edges=Int(r.num_edges),
     num_open_edges=Int(r.num_open_edges), num_non_manifold_edges=Int(r.num_non_manifold_edges),
     num_misoriented_edges=Int(r.num_misoriented_edges),
     num_degenerate_dropped=Int(r.num_degenerate_dropped), tolerance=Float64(r.tolerance),
     min_angle_deg=Float64(r.min_angle_deg), max_angle_deg=Float64(r.max_angle_deg),
     min_edge=Float64(r.min_edge), max_edge=Float64(r.max_edge),
     max_edge_gap=Float64(r.max_edge_gap), faces=faces,
     warnings=isempty(text) ? String[] : String.(Base.split(text, '\n')),
     num_refinement_points=Int(r.num_refinement_points),
     num_faces_below_bound=Int(r.num_faces_below_bound), num_smoothed=Int(r.num_smoothed),
     min_input_angle_deg=Float64(r.min_input_angle_deg), angle_histogram=histogram,
     corners=corners, num_curved_straightened=Int(r.num_curved_straightened),
     virtual_edges=virtual, reparametrised=reparametrised, merged_faces=merged_faces,
     tolerance_uses=tolerance_uses, lopped_corners=lopped_corners,
     num_untangled=Int(nuntangled), num_quads=Int(nq[]),
     num_leftover_triangles=Int(nleft[]), min_quad_scaled_jacobian=Float64(qsj[]),
     min_metric_angle=Float64(ccall(_sym(:mio_mesh_cad_surface_min_metric_angle),
                                    Cdouble, ())))
end

"""
    project_to_cad(mesh, info; face_array="cad:face", edge_array="cad:edge",
                   max_distance=0.0, trim_samples=16)
        -> (; mesh, num_projected, num_on_edges, num_on_curves, num_corners,
              num_ambiguous, num_too_far, num_failed, num_outside_trim, max_move,
              outside_trim)

Move every point of `mesh` onto the CAD face or edge its cells name
(`cad:face` on triangles and quads, `cad:edge` on lines, as `mesh_cad_surface`
writes them) of the B-rep `info` (roadmap 6.10.1): a point on one edge's lines
onto that edge, on two or more (a corner) onto the lowest, a point whose cells
name one face onto its surface (Newton point inversion); a point on two faces
and no edge stays. A point farther than `max_distance` (0: no limit) stays.
`num_on_curves` counts the points on edges that went onto the edge's own 3-D
curve (else onto its trim lifted through its face).
`outside_trim` lists (1-based) the points projected outside their face's trims,
kept and never clamped. Data and regions pass through.
"""
function project_to_cad(mesh::Mesh, info::FormatInfo; face_array::AbstractString="cad:face",
                        edge_array::AbstractString="cad:edge", max_distance::Real=0.0,
                        trim_samples::Integer=16)
    fname = Vector{UInt8}(codeunits(String(face_array)))
    push!(fname, 0x00)
    ename = Vector{UInt8}(codeunits(String(edge_array)))
    push!(ename, 0x00)
    report = Ref{_CProjectToCadReport}()
    ptr = GC.@preserve fname ename begin
        opts = _CProjectToCadOpts(pointer(fname), pointer(ename), Cdouble(max_distance),
                                  Int32(trim_samples), Int32(0), (0, 0, 0, 0))
        ccall(_sym(:mio_project_to_cad), Ptr{Cvoid},
              (Ptr{Cvoid}, Ptr{Cvoid}, Ref{_CProjectToCadOpts}, Ref{_CProjectToCadReport}),
              _handle(mesh), _handle(info), Ref(opts), report)
    end
    out = Mesh(_check_ptr(ptr))
    r = report[]
    n = ccall(_sym(:mio_project_to_cad_outside_trim), Int64, (Ptr{Int64}, Int64), C_NULL, 0)
    outside = zeros(Int64, max(n, 0))
    n > 0 && ccall(_sym(:mio_project_to_cad_outside_trim), Int64, (Ptr{Int64}, Int64),
                   outside, n)
    (mesh=out, num_projected=Int(r.num_projected), num_on_edges=Int(r.num_on_edges),
     num_on_curves=Int(r.num_on_curves), num_corners=Int(r.num_corners), num_ambiguous=Int(r.num_ambiguous),
     num_too_far=Int(r.num_too_far), num_failed=Int(r.num_failed),
     num_outside_trim=Int(r.num_outside_trim), max_move=Float64(r.max_move),
     outside_trim=Int.(outside) .+ 1)
end

const MIO_IGA_POINTS = Int32(0)
const MIO_IGA_DERIVATIVES = Int32(1)
const MIO_IGA_NORMALS = Int32(2)
const MIO_IGA_INSIDE = Int32(3)
const MIO_IGA_FIELD = Int32(4)
const MIO_IGA_SECOND_DERIVATIVES = Int32(5)

"""
    iga_evaluate(info, patch, params; derivatives=0, trim_samples=16)
        -> (; points, fields, derivatives, normals, inside, second_derivatives)

Evaluate patch `patch` (1-based; the face of a B-rep) of a NURBS model at the
parametric coordinates in `params`, a `(d, N)` matrix with one column per point
(`d` the parametric dimension), each inside the patch's knot range. `points` is
`(space dimension, N)`, `fields` one `(components, N)` matrix per NURBS field.
With `derivatives=1`, `derivatives` is `(space dimension, d, N)` and `normals`
`(3, N)` (surfaces in 3-D); with `derivatives=2`, `second_derivatives` is
`(space dimension, d, d, N)`, the symmetric `d2 x / d u_k d u_l`; for a B-rep face `inside` is a `Vector{Bool}` of the
trimming test. Absent parts are `nothing`.
"""
function iga_evaluate(info::FormatInfo, patch::Integer, params::AbstractMatrix{<:Real};
                      derivatives::Integer=0, trim_samples::Integer=16)
    flat = Vector{Float64}(vec(params))
    ev = ccall(_sym(:mio_iga_evaluate), Ptr{Cvoid},
               (Ptr{Cvoid}, Int64, Ptr{Float64}, Int64, Int32, Int32),
               _handle(info), Int64(patch - 1), flat, Int64(size(params, 2)),
               Int32(derivatives), Int32(trim_samples))
    _check_ptr(ev)
    try
        arr(which, index=0) = _mdpa_copy((d, t, nd, s) -> ccall(
            _sym(:mio_iga_evaluation_array), Cint,
            (Ptr{Cvoid}, Int32, Int64, Ptr{Ptr{Cvoid}}, Ptr{Cint}, Ptr{Int32}, Ptr{Int64}),
            ev, which, Int64(index), d, t, nd, s))
        opt(which) = try
            arr(which)
        catch e
            e isa MeshioError ? nothing : rethrow()
        end
        nf = Int(ccall(_sym(:mio_iga_evaluation_num_fields), Int64, (Ptr{Cvoid},), ev))
        inside = opt(MIO_IGA_INSIDE)
        (points=arr(MIO_IGA_POINTS), fields=[arr(MIO_IGA_FIELD, k) for k in 0:nf-1],
         derivatives=opt(MIO_IGA_DERIVATIVES), normals=opt(MIO_IGA_NORMALS),
         inside=inside === nothing ? nothing : Vector{Bool}(inside .!= 0),
         second_derivatives=opt(MIO_IGA_SECOND_DERIVATIVES))
    finally
        ccall(_sym(:mio_iga_evaluation_free), Cvoid, (Ptr{Cvoid},), ev)
    end
end

# Multi-file / transient datasets: an ordered plan over a set of files (or the
# steps inside one multi-step file), read one step at a time.
#
# See doc/sequences.md. The C-side handle stores paths, per-file step indices
# and time values, and never a mesh -- which is why `read_step` returns an
# owning `Mesh` rather than a borrow the sequence would have to cache.

"""
    Sequence(pattern; format="", times=nothing, time_from="auto")
    Sequence(paths::AbstractVector{<:AbstractString}; ..., sort=false)

An ordered, lazily-read multi-file dataset.

Built from a glob `pattern` (`*` and `?` only -- **no** `**` or `[set]`; the
directory part is taken literally) or from an explicit list of `paths`, whose
order is the caller's and is kept unless `sort=true`.

Ordering is **natural-numeric**, so `out_9.vtu` precedes `out_10.vtu` — a
lexicographic sort gets that backwards, which is why the rule is documented
rather than left to the filesystem.

Each entry carries a time value and a record of where it came from
([`time_source`](@ref)): `:explicit`, `:file`, `:filename` or `:index` (the
fallback). "The file said 0.25" and "nothing said anything, so this is
position 3" are different facts.

Nothing is read until [`read_step`](@ref), and the sequence caches nothing, so
a 500-step dataset is traversable without materialising it:

```julia
seq = Sequence("out_*.vtu")
for i in 1:length(seq)
    mesh = read_step(seq, i)
    # ... one mesh alive at a time ...
end
close(seq)
```

Like [`Mesh`](@ref), the handle is released by a finalizer; [`close`](@ref)
does it deterministically and is idempotent. The `do`-block form closes it even
if the body throws.
"""
mutable struct Sequence
    ptr::Ptr{Cvoid}

    function Sequence(ptr::Ptr{Cvoid})
        s = new(ptr)
        finalizer(s) do x
            if x.ptr != C_NULL
                ccall(_sym(:mio_sequence_free), Cvoid, (Ptr{Cvoid},), x.ptr)
                x.ptr = C_NULL
            end
        end
        s
    end
end

# Mirror of C `mio_sequence_opts`; field order and types are ABI.
struct _SequenceOpts
    format::Cstring
    times::Ptr{Cdouble}
    num_times::Int64
    time_from::Int32
    sort::Int32
    reserved::NTuple{6,Int64}
end

const _TIME_FROM = Dict("auto" => Int32(0), "file" => Int32(1),
                        "filename" => Int32(2), "index" => Int32(3))
const _TIME_SOURCE = (:explicit, :file, :filename, :index)

function _sequence_opts(format, times, time_from, sort)
    code = get(_TIME_FROM, String(time_from), nothing)
    code === nothing && throw(ArgumentError(
        "time_from must be \"auto\", \"file\", \"filename\" or \"index\", got $(time_from)"))
    tvec = times === nothing ? Cdouble[] : Cdouble[Float64(t) for t in times]
    (_SequenceOpts(Base.unsafe_convert(Cstring, Base.cconvert(Cstring, String(format))),
                   isempty(tvec) ? Ptr{Cdouble}(C_NULL) : pointer(tvec),
                   Int64(length(tvec)), code, Int32(sort), ntuple(_ -> Int64(0), 6)),
     tvec)
end

function Sequence(pattern::AbstractString; format::AbstractString="",
                  times=nothing, time_from="auto")
    fmt = Base.cconvert(Cstring, String(format))
    opts, tvec = _sequence_opts(format, times, time_from, false)
    GC.@preserve fmt tvec begin
        Sequence(_check_ptr(ccall(_sym(:mio_sequence_open_ex), Ptr{Cvoid},
                                  (Cstring, Ref{_SequenceOpts}), pattern, Ref(opts))))
    end
end

function Sequence(paths::AbstractVector{<:AbstractString}; format::AbstractString="",
                  times=nothing, time_from="auto", sort::Bool=false)
    isempty(paths) && throw(ArgumentError("the path list is empty"))
    fmt = Base.cconvert(Cstring, String(format))
    opts, tvec = _sequence_opts(format, times, time_from, sort)
    cpaths = [Base.cconvert(Cstring, String(p)) for p in paths]
    ptrs = [Base.unsafe_convert(Cstring, p) for p in cpaths]
    GC.@preserve fmt tvec cpaths begin
        Sequence(_check_ptr(ccall(_sym(:mio_sequence_open_list), Ptr{Cvoid},
                                  (Ptr{Cstring}, Int64, Ref{_SequenceOpts}),
                                  ptrs, Int64(length(ptrs)), Ref(opts))))
    end
end

function Sequence(f::Function, args...; kwargs...)
    seq = Sequence(args...; kwargs...)
    try
        f(seq)
    finally
        close(seq)
    end
end

function _handle(s::Sequence)
    s.ptr == C_NULL && throw(MeshioError(MIO_ERR_INVALID_ARG, "sequence has been closed"))
    s.ptr
end

"""
    close(seq::Sequence)

Release the sequence handle deterministically. Idempotent; the finalizer does
the same thing later if you do not.
"""
function Base.close(s::Sequence)
    if s.ptr != C_NULL
        ccall(_sym(:mio_sequence_free), Cvoid, (Ptr{Cvoid},), s.ptr)
        s.ptr = C_NULL
    end
    nothing
end

"""
    length(seq::Sequence)

The number of steps.
"""
Base.length(s::Sequence) =
    Int(_check_count(ccall(_sym(:mio_sequence_count), Int64, (Ptr{Cvoid},), _handle(s)),
                     "mio_sequence_count"))

"""
    path(seq, i)

Entry `i`'s file path (1-based).
"""
function path(s::Sequence, i::Integer)
    handle = _handle(s)
    _getstring() do buf, len
        ccall(_sym(:mio_sequence_path), Int64, (Ptr{Cvoid}, Int64, Ptr{UInt8}, Int64),
              handle, Int64(i - 1), buf, len)
    end
end

"""
    step(seq, i)

Entry `i`'s step index **within its own file** — 0 for a single-step file, so a
directory of `.vtu`s and one multi-step `.xdmf` have the same shape.
"""
step(s::Sequence, i::Integer) =
    Int(_check_count(ccall(_sym(:mio_sequence_step), Int64, (Ptr{Cvoid}, Int64),
                           _handle(s), Int64(i - 1)), "mio_sequence_step"))

"""
    time(seq, i)

Entry `i`'s time value.
"""
function time(s::Sequence, i::Integer)
    out = Ref{Cdouble}(0.0)
    _check(ccall(_sym(:mio_sequence_time), Cint, (Ptr{Cvoid}, Int64, Ref{Cdouble}),
                 _handle(s), Int64(i - 1), out))
    out[]
end

"""
    time_source(seq, i)

Where entry `i`'s time came from: `:explicit`, `:file`, `:filename` or
`:index`.
"""
function time_source(s::Sequence, i::Integer)
    code = ccall(_sym(:mio_sequence_time_source), Int32, (Ptr{Cvoid}, Int64),
                 _handle(s), Int64(i - 1))
    _check_count(code, "mio_sequence_time_source")
    _TIME_SOURCE[code + 1]
end

"""
    read_step(seq, i)

Read entry `i` (1-based). The returned [`Mesh`](@ref) is **owned** by the
caller and independent of the sequence, which caches nothing — that is what
keeps a long dataset traversable.
"""
read_step(s::Sequence, i::Integer) =
    Mesh(_check_ptr(ccall(_sym(:mio_sequence_read), Ptr{Cvoid}, (Ptr{Cvoid}, Int64),
                          _handle(s), Int64(i - 1))))

# Iteration: `for mesh in seq` yields one owned mesh per step, lazily.
Base.iterate(s::Sequence, i::Int=1) = i > length(s) ? nothing : (read_step(s, i), i + 1)
Base.eltype(::Type{Sequence}) = Mesh
Base.IteratorSize(::Type{Sequence}) = Base.HasLength()

# `_WriteOpts` in mesh.jl mirrors C `mio_write_opts`. `to_timeseries`
# uses it to select transient encoding; it
# drives `XdmfTimeSeriesWriter` directly rather than the registry, so `ascii`
# is the one option with anywhere to go (selects the XDMF "XML" data format,
# needing no HDF5, over the default "HDF"). `codec`/`float_format` have no
# effect there and are left at their MIO_*_DEFAULT / null values.
const _MIO_ENCODING_ASCII = Cint(1)

"""
    to_timeseries(seq, out_path; format="", ascii=false)

Fan-in: write every step into one multi-step file. Streams — one mesh alive at
a time. A format that cannot hold a series throws naming itself and pointing at
`{step}`, never a silent truncation to the first step.

`ascii=true` selects XDMF's `"XML"` data format (everything inline, no HDF5
needed) instead of the default `"HDF"` — the option a build without HDF5
support (this notebook's environment among them, see `doc/julia.md`) needs.
"""
function to_timeseries(s::Sequence, out_path::AbstractString; format::AbstractString="",
                       ascii::Bool=false)
    if !ascii
        _check(ccall(_sym(:mio_sequence_to_timeseries), Cint, (Ptr{Cvoid}, Cstring, Cstring),
                     _handle(s), out_path, format))
        return nothing
    end
    opts = _WriteOpts(_MIO_ENCODING_ASCII, Cint(0), Ptr{Cchar}(C_NULL), ntuple(_ -> Int64(0), 5))
    _check(ccall(_sym(:mio_sequence_to_timeseries_ex), Cint,
                 (Ptr{Cvoid}, Cstring, Cstring, Ref{_WriteOpts}),
                 _handle(s), out_path, format, Ref(opts)))
    nothing
end

const _RESAMPLE_METHODS = Dict(:linear => Int32(0), :nearest => Int32(1), :previous => Int32(2))

"""
    resample(seq, out_path, times; method=:linear, clamp=false, blend_points=false, format="")

Resample the sequence onto `times` and write it: one file per target time when
`out_path` carries `{step}`/`{index}`, else one series file. `method` is
`:linear` (blend the bracketing steps), `:nearest` or `:previous`; `clamp` takes
the end steps for a time outside the source range instead of failing. At most
two source meshes are held at once. See `doc/sequences.md`.
"""
function resample(s::Sequence, out_path::AbstractString, times::AbstractVector{<:Real};
                  method::Symbol=:linear, clamp::Bool=false, blend_points::Bool=false,
                  format::AbstractString="")
    haskey(_RESAMPLE_METHODS, method) ||
        throw(ArgumentError("meshio++: resample: unknown method :$method"))
    t = Float64.(collect(times))
    GC.@preserve t begin
        opts = _CResampleOpts(pointer(t), Int64(length(t)), _RESAMPLE_METHODS[method],
                              Int32(clamp), Int32(blend_points), Int32(0), ntuple(_ -> Int64(0), 6))
        _check(ccall(_sym(:mio_sequence_resample), Cint,
                     (Ptr{Cvoid}, Cstring, Cstring, Ref{_CResampleOpts}),
                     _handle(s), out_path, format, Ref(opts)))
    end
    nothing
end

"""
    timeseries_to_sequence(in_path, out_pattern; in_format="", out_format="")

Fan-out: write each step of the multi-step file `in_path` to `out_pattern`,
which must contain `{step}` or `{index}`. Streams likewise.
"""
function timeseries_to_sequence(in_path::AbstractString, out_pattern::AbstractString;
                                in_format::AbstractString="", out_format::AbstractString="")
    _check(ccall(_sym(:mio_timeseries_to_sequence), Cint,
                 (Cstring, Cstring, Cstring, Cstring),
                 in_path, in_format, out_pattern, out_format))
    nothing
end

"""
    run_sequence_file(settings_path)

Run a sequence settings document: the pipeline schema plus `Mode`,
`Input.Pattern`, `Input.Paths`, `Input.Times` and `Input.TimeFrom`. A document
using none of those behaves exactly as [`run_pipeline_file`](@ref).
"""
function run_sequence_file(settings_path::AbstractString)
    _check(ccall(_sym(:mio_sequence_pipeline_run_file), Cint, (Cstring,), settings_path))
    nothing
end

"""
    run_sequence_json(json_text)

[`run_sequence_file`](@ref) over JSON text.
"""
function run_sequence_json(json_text::AbstractString)
    _check(ccall(_sym(:mio_sequence_pipeline_run_json), Cint, (Cstring,), json_text))
    nothing
end

# BEGIN math on meshes
"""
    sequence_pod(s, field; kwargs...)

The mass-orthonormal modes that hold the most energy of a field over time, out of core.

- `field`: the numeric array to decompose
- `location`: "point" or "cell"
- `num_modes`: modes to return at most
- `method`: "auto", "snapshots" or "randomized"
- `oversampling`: extra directions of the randomized sketch
- `power_iterations`: passes that refine the sketch
- `seed`: seed of the sketch
- `max_snapshots`: the most steps held in memory at once
- `subtract_mean`: decompose the fluctuation about the mean
- `mass_weighted`: weigh by the lumped mass

Returns `(; mesh, num_steps, num_modes, num_reads, total_energy, captured_energy,
randomized)`. See `doc/modal_decomposition.md`.
"""
function sequence_pod(s::Sequence, field::AbstractString; location::AbstractString="point",
                      num_modes::Integer=10, method::AbstractString="auto",
                      oversampling::Integer=10, power_iterations::Integer=1,
                      seed::Integer=0, max_snapshots::Integer=64, subtract_mean::Bool=true,
                      mass_weighted::Bool=true)
    field_c = _nul(field)
    location_c = _nul(location)
    method_c = _nul(method)
    rep = Ref{_CSequencePodReport}()
    ptr = GC.@preserve field_c location_c method_c begin
        opts = _CSequencePodOpts(pointer(field_c), pointer(location_c),
                                 Int64(num_modes), pointer(method_c),
                                 Int64(oversampling), Int64(power_iterations),
                                 Int64(seed), Int64(max_snapshots),
                                 Int32(subtract_mean), Int32(mass_weighted), ntuple(_ ->
                                 Int64(0), 6))
        ccall(_sym(:mio_sequence_pod), Ptr{Cvoid},
              (Ptr{Cvoid}, Ref{_CSequencePodOpts}, Ptr{_CSequencePodReport}),
              _handle(s), Ref(opts), rep)
    end
    mesh = Mesh(_check_ptr(ptr))
    r = rep[]
    (mesh=mesh, num_steps=Int(r.num_steps), num_modes=Int(r.num_modes),
     num_reads=Int(r.num_reads), total_energy=r.total_energy,
     captured_energy=r.captured_energy, randomized=r.randomized != 0)
end

"""
    sequence_dmd(s, field; kwargs...)

The modes of a field over time that grow, decay or oscillate at one rate each, with their
rates, frequencies and amplitudes.

- `field`: the numeric array to decompose
- `location`: "point" or "cell"
- `rank`: the rank of the linear map; 0 is every direction above `tolerance`
- `tolerance`: the smallest singular value kept, over the largest
- `delays`: consecutive steps stacked into one state
- `sparsity`: 0 keeps every mode, towards 1 fewer
- `time_step`: the spacing of the steps; 0 takes it from their times
- `method`: "auto", "snapshots" or "randomized"
- `oversampling`: extra directions of the randomized sketch
- `power_iterations`: passes that refine the sketch
- `seed`: seed of the sketch
- `max_snapshots`: the most steps held in memory at once
- `max_directions`: the largest subspace when `rank` is 0
- `subtract_mean`: fit the fluctuation about the mean
- `mass_weighted`: weigh by the lumped mass

Returns `(; mesh, num_steps, rank, num_modes, num_reads, time_step, residual)`. See
`doc/modal_decomposition.md`.
"""
function sequence_dmd(s::Sequence, field::AbstractString; location::AbstractString="point",
                      rank::Integer=0, tolerance::Real=1e-10, delays::Integer=1,
                      sparsity::Real=0.0, time_step::Real=0.0,
                      method::AbstractString="auto", oversampling::Integer=10,
                      power_iterations::Integer=1, seed::Integer=0,
                      max_snapshots::Integer=64, max_directions::Integer=64,
                      subtract_mean::Bool=false, mass_weighted::Bool=true)
    field_c = _nul(field)
    location_c = _nul(location)
    method_c = _nul(method)
    rep = Ref{_CSequenceDmdReport}()
    ptr = GC.@preserve field_c location_c method_c begin
        opts = _CSequenceDmdOpts(pointer(field_c), pointer(location_c), Int64(rank),
                                 Cdouble(tolerance), Int64(delays), Cdouble(sparsity),
                                 Cdouble(time_step), pointer(method_c),
                                 Int64(oversampling), Int64(power_iterations),
                                 Int64(seed), Int64(max_snapshots),
                                 Int64(max_directions), Int32(subtract_mean),
                                 Int32(mass_weighted), ntuple(_ -> Int64(0), 6))
        ccall(_sym(:mio_sequence_dmd), Ptr{Cvoid},
              (Ptr{Cvoid}, Ref{_CSequenceDmdOpts}, Ptr{_CSequenceDmdReport}),
              _handle(s), Ref(opts), rep)
    end
    mesh = Mesh(_check_ptr(ptr))
    r = rep[]
    (mesh=mesh, num_steps=Int(r.num_steps), rank=Int(r.rank), num_modes=Int(r.num_modes),
     num_reads=Int(r.num_reads), time_step=r.time_step, residual=r.residual)
end
# END math on meshes

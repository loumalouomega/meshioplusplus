# An embedded Model Context Protocol server: the mesh operations as tools an AI
# agent calls with JSON-RPC messages. See doc/mcp.md, "Embedding the server".

"""
    McpServer(; root="", tools=String[], cache_bytes=-1, name="", version="", instructions="")

An MCP server that answers JSON-RPC 2.0 messages with [`handle_message`](@ref), whatever
carries them, or serves standard input and output with [`serve_stdio`](@ref).

No path a client gives may leave `root` (empty: no limit). `tools` names the
built-in tools to offer (empty: all). `cache_bytes` bounds the meshes kept
between calls: 0 keeps none, a negative value is the default of 512 MiB. `name`,
`version` and `instructions` replace meshio++'s own. [`add_tool!`](@ref) adds a
tool of your own.
"""
mutable struct McpServer
    ptr::Ptr{Cvoid}
    tools::Vector{Any}  # the callbacks' boxes, whose addresses the C side holds

    function McpServer(ptr::Ptr{Cvoid})
        finalizer(close, new(ptr, Any[]))
    end
end

# Mirror of C `mio_mcp_opts`; field order and types are ABI.
struct _McpOpts
    root::Cstring
    tools::Ptr{Cstring}
    num_tools::Int64
    cache_bytes::Int64
    name::Cstring
    version::Cstring
    instructions::Cstring
    reserved::NTuple{4,Int64}
end

function McpServer(; root::Union{Nothing,AbstractString}=nothing, tools=String[], cache_bytes::Integer=-1,
                   name::AbstractString="", version::AbstractString="",
                   instructions::AbstractString="")
    root == "" && throw(ArgumentError("root is empty; leave it out for no limit"))
    texts = [Base.cconvert(Cstring, String(t)) for t in (something(root, ""), name, version, instructions)]
    c = [Base.unsafe_convert(Cstring, t) for t in texts]
    names = [Base.cconvert(Cstring, String(t)) for t in tools]
    ptrs = [Base.unsafe_convert(Cstring, t) for t in names]
    null(k, t) = isempty(t) ? Cstring(C_NULL) : c[k]
    GC.@preserve texts names ptrs begin
        opts = _McpOpts(c[1], isempty(ptrs) ? Ptr{Cstring}(C_NULL) : pointer(ptrs),
                        Int64(length(ptrs)), Int64(cache_bytes), null(2, name),
                        null(3, version), null(4, instructions), ntuple(_ -> Int64(0), 4))
        McpServer(_check_ptr(ccall(_sym(:mio_mcp_server_create), Ptr{Cvoid},
                                   (Ref{_McpOpts},), Ref(opts))))
    end
end

function _handle(s::McpServer)
    s.ptr == C_NULL && throw(MeshioError(MIO_ERR_INVALID_ARG, "MCP server has been closed"))
    s.ptr
end

"""
    close(server::McpServer)

Release the server. Idempotent; the finalizer does the same later.
"""
function Base.close(s::McpServer)
    if s.ptr != C_NULL
        ccall(_sym(:mio_mcp_server_free), Cvoid, (Ptr{Cvoid},), s.ptr)
        s.ptr = C_NULL
    end
    nothing
end

"""
    handle_message(server, message) -> Union{String,Nothing}

Answer one JSON-RPC message, or a batch of them; `nothing` for a message that
gets no reply, a notification.
"""
function handle_message(s::McpServer, message::AbstractString)
    text = String(message)
    reply = Ref{Ptr{UInt8}}(C_NULL)
    len = Ref{Int64}(0)
    GC.@preserve s _check(ccall(_sym(:mio_mcp_server_handle), Cint,
                                (Ptr{Cvoid}, Ptr{UInt8}, Int64, Ref{Ptr{UInt8}}, Ref{Int64}),
                                _handle(s), text, Int64(sizeof(text)), reply, len))
    len[] == 0 ? nothing : unsafe_string(reply[], len[])
end

# Runs a host's tool for the C side; no exception may leave it.
function _mcp_run(arguments::Cstring, user_data::Ptr{Cvoid}, reply::Ptr{Cvoid})::Cvoid
    try
        tool = unsafe_pointer_to_objref(user_data)[]
        json = String(Base.invokelatest(tool, unsafe_string(arguments)))
        ccall(_sym(:mio_mcp_reply_json), Cvoid, (Ptr{Cvoid}, Cstring), reply, json)
    catch e
        text = replace(sprint(showerror, e), '\0' => ' ')
        ccall(_sym(:mio_mcp_reply_error), Cvoid, (Ptr{Cvoid}, Cstring), reply, text)
    end
    nothing
end

"""
    add_tool!(f, server, name, description; schema="")

Offer a tool of your own. `f` takes the call's arguments as JSON text and returns
its result as JSON text; an exception becomes the tool's error, which the model
reads. `schema` is the JSON Schema of the arguments, an object's.
"""
function add_tool!(f, s::McpServer, name::AbstractString, description::AbstractString;
                   schema::AbstractString="")
    box = Ref{Any}(f)
    callback = @cfunction(_mcp_run, Cvoid, (Cstring, Ptr{Cvoid}, Ptr{Cvoid}))
    _check(ccall(_sym(:mio_mcp_server_add_tool), Cint,
                 (Ptr{Cvoid}, Cstring, Cstring, Cstring, Ptr{Cvoid}, Ptr{Cvoid}),
                 _handle(s), name, description, schema, callback, pointer_from_objref(box)))
    push!(s.tools, box)
    nothing
end

"""
    serve_stdio(server)

Serve MCP on standard input and output until input ends.
"""
function serve_stdio(s::McpServer)
    GC.@preserve s _check(ccall(_sym(:mio_mcp_server_serve_stdio), Cint, (Ptr{Cvoid},),
                                _handle(s)))
    nothing
end

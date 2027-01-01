function mcp_server_add_tool(server, name, description, fn, varargin)
%MCP_SERVER_ADD_TOOL  Offer a tool of your own.
%   mio.mcp_server_add_tool(SERVER, NAME, DESCRIPTION, FN) offers the function
%   handle FN, which takes the call's arguments as JSON text and returns its
%   result as JSON text. An error it raises becomes the tool's error, which the
%   model reads.
%   Option (positional or name/value):
%     'schema'  the JSON Schema of the arguments, an object's ('' for none)

    o = mio.internal.opts(varargin, {'schema', ''}, 'mio.mcp_server_add_tool');
    if ~isa(fn, 'function_handle')
        error('meshioplusplus:argument', 'fn must be a function handle');
    end
    [~, key] = mio.internal.mcp_tool(fn);
    meshioplusplus_mex('mio_mcp_server_add_tool', server, mio.internal.str(name, 'name'), ...
        mio.internal.str(description, 'description'), mio.internal.str(o.schema, 'schema'), key);
end

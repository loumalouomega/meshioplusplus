function server = mcp_server(varargin)
%MCP_SERVER  An embedded Model Context Protocol server.
%   SERVER = mio.mcp_server(...) offers the mesh operations as tools an AI
%   agent calls with JSON-RPC messages: answer them with
%   mio.mcp_server_handle, whatever carries them, or serve standard input and
%   output with mio.mcp_server_serve_stdio.
%   Options (positional in this order, or name/value):
%     'root'          directory no path may leave, [] for no limit ([])
%     'tools'         cell array of the built-in tools to offer, [] for all ([])
%     'cache_bytes'   meshes kept between calls; 0 none, negative 512 MiB (-1)
%     'name'          server name given to clients ([])
%     'version'       its version ([])
%     'instructions'  text told to the model ([])
%   Free it with mio.mcp_server_free or by clearing it.
%
%   See also mio.mcp_server_add_tool.

    o = mio.internal.opts(varargin, {'root', [], 'tools', [], 'cache_bytes', -1, ...
        'name', [], 'version', [], 'instructions', []}, 'mio.mcp_server');
    if ischar(o.root) && isempty(o.root)
        error('meshioplusplus:argument', 'root is empty; pass [] for no limit');
    end
    server = meshioplusplus_mex('mio_mcp_server_create', mio.internal.str(o.root, 'root'), ...
        o.tools, o.cache_bytes, mio.internal.str(o.name, 'name'), ...
        mio.internal.str(o.version, 'version'), ...
        mio.internal.str(o.instructions, 'instructions'));
end

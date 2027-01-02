function mcp_server_serve_stdio(server)
%MCP_SERVER_SERVE_STDIO  Serve MCP on standard input and output.
%   mio.mcp_server_serve_stdio(SERVER) returns when input ends.

    meshioplusplus_mex('mio_mcp_server_serve_stdio', server);
end

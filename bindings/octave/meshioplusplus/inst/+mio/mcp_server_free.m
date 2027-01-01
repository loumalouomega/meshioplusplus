function mcp_server_free(server)
%MCP_SERVER_FREE  Release an MCP server now.
%   mio.mcp_server_free(SERVER) is idempotent, and a no-op for anything that is
%   not a mio.McpServerHandle.

    meshioplusplus_mex('mio_mcp_server_free', server);
end

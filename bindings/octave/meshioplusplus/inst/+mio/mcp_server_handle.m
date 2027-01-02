function reply = mcp_server_handle(server, message)
%MCP_SERVER_HANDLE  Answer one JSON-RPC message, or a batch of them.
%   REPLY = mio.mcp_server_handle(SERVER, MESSAGE) returns the reply as JSON
%   text, or [] for a message that gets none, a notification.

    reply = meshioplusplus_mex('mio_mcp_server_handle', server, ...
        mio.internal.str(message, 'message'));
end

classdef McpServerHandle < mio.Handle
%MCPSERVERHANDLE  An embedded MCP server (mio.mcp_server).

    methods
        function obj = McpServerHandle(id)
            obj@mio.Handle(id);
        end

        function disp(obj)
            if numel(obj) ~= 1
                fprintf('  %s array of mio.McpServerHandle\n', mat2str(size(obj)));
            elseif obj.is_open()
                fprintf('  <mio.McpServerHandle>\n');
            else
                fprintf('  <mio.McpServerHandle: released>\n');
            end
        end
    end
end

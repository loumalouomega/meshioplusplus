function [ok, text] = mcp_tool(first, arguments)
%MCP_TOOL  The functions mio.mcp_server_add_tool offers, kept by key.
%   [~, KEY] = mcp_tool(FN) keeps FN. [OK, TEXT] = mcp_tool(KEY, ARGUMENTS) runs
%   it: TEXT is its JSON, or with OK false what went wrong. It raises nothing.

    persistent tools
    if nargin == 1
        tools{end + 1} = first;
        ok = true;
        text = sprintf('%d', numel(tools));
        return;
    end
    ok = false;
    try
        text = tools{str2double(first)}(arguments);
        if ischar(text) && isrow(text)
            ok = true;
        else
            text = 'the tool must return a char row vector of JSON';
        end
    catch err
        text = err.message;
    end
end

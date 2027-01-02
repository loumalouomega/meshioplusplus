function tests = test_mcp()
%TEST_MCP  The embedded MCP server (mcp.c).
    tests = {
        'messages are answered and function handles called', @t_server
    };
end

function t_server()
    dir = tempname();
    mkdir(dir);
    cleanup = onCleanup(@() rmdir(dir, 's'));
    server = mio.mcp_server('root', dir, 'tools', {'icosa_sphere', 'info'}, 'name', 'solver');
    assert(server.is_open());
    reply = mio.mcp_server_handle(server, '{"jsonrpc":"2.0","id":1,"method":"initialize"}');
    assert(~isempty(strfind(reply, '"name":"solver"')));
    assert(isempty(mio.mcp_server_handle(server, ...
        '{"jsonrpc":"2.0","method":"notifications/initialized"}')));

    mio.mcp_server_add_tool(server, 'double', 'Twice n.', @twice, ...
        'schema', '{"type":"object","properties":{"n":{"type":"integer"}}}');
    mio.mcp_server_add_tool(server, 'bad', '', @(a) error('no licence'));
    mio.mcp_server_add_tool(server, 'odd', '', @(a) 1);
    expect_error(@() mio.mcp_server_add_tool(server, 'info', '', @twice), 'already');
    expect_error(@() mio.mcp_server_add_tool(server, 'x', '', 'twice'), 'function handle');
    assert(~isempty(strfind(call(server, 'double', '{"n":21}'), '"text":"42"')));
    assert(~isempty(strfind(call(server, 'bad', '{}'), 'no licence')));
    assert(~isempty(strfind(call(server, 'odd', '{}'), 'char row vector')));
    assert(~isempty(strfind(call(server, 'icosa_sphere', '{"output_path":"s.vtu"}'), 'num_points')));
    assert(exist(fullfile(dir, 's.vtu'), 'file') == 2);
    assert(~isempty(strfind(call(server, 'info', '{"input_path":"../s.vtu"}'), 'outside')));
    expect_error(@() mio.mcp_server('root', ''), 'root is empty');
    expect_error(@() mio.mcp_server('tools', {'no_such_tool'}), 'no tool named');
    mio.mcp_server_free(server);
    mio.mcp_server_free(server);
    expect_error(@() mio.mcp_server_handle(server, '{}'), 'released');
end

function text = twice(arguments)
    text = sprintf('%d', 2 * sscanf(arguments, '{"n":%d}'));
end

function reply = call(server, name, arguments)
    reply = mio.mcp_server_handle(server, sprintf( ...
        ['{"jsonrpc":"2.0","id":1,"method":"tools/call",' ...
        '"params":{"name":"%s","arguments":%s}}'], name, arguments));
end

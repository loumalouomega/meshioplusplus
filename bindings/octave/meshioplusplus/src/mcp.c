/* An embedded Model Context Protocol server: see doc/mcp.md, "Embedding the
 * server". A port of the R binding's src/mcp.c; see mio_oct.h for the layout.
 *
 * A MEX file cannot keep a function handle between calls in every version, so a
 * host's functions stay in mio.internal.mcp_tool, which the callback here asks
 * for by key. */

#include "mio_oct.h"

#include <stdlib.h>
#include <string.h>

// NOLINTBEGIN(misc-use-anonymous-namespace,readability-identifier-naming)

static mio_mcp_server* omcp_of(const mxArray* a) {
    return (mio_mcp_server*)mio_o_unwrap(a, MIO_O_MCP_SERVER, "server");
}

/* mcp_server_create(root, tools, cache_bytes, name, version, instructions) */
static mxArray* O_mio_mcp_server_create(const mxArray** a) {
    mio_mcp_opts opts;
    mio_mcp_opts_init(&opts);
    opts.root = mio_o_opt_string(a[0]);
    opts.tools = mio_o_names(a[1], &opts.num_tools, "tools");
    opts.cache_bytes = mio_o_int64(a[2], "cache_bytes");
    opts.name = mio_o_opt_string(a[3]);
    opts.version = mio_o_opt_string(a[4]);
    opts.instructions = mio_o_opt_string(a[5]);
    mio_mcp_server* server = mio_mcp_server_create(&opts);
    if (server == NULL)
        mio_o_fail("mcp_server");
    return mio_o_wrap(MIO_O_MCP_SERVER, server);
}

/* Idempotent, and a no-op for anything that is not a server handle. */
static mxArray* O_mio_mcp_server_free(const mxArray** a) {
    if (mio_o_kind_of(a[0]) == (int)MIO_O_MCP_SERVER)
        mio_o_release(a[0], MIO_O_MCP_SERVER);
    return NULL;
}

/* mcp_server_handle(server, message) */
static mxArray* O_mio_mcp_server_handle(const mxArray** a) {
    const char* reply = NULL;
    int64_t len = 0;
    mio_o_check(
        mio_mcp_server_handle(omcp_of(a[0]), mio_o_string(a[1], "message"), -1, &reply, &len),
        "mcp_server_handle");
    return len == 0 ? mio_o_empty() : mio_o_str(reply);
}

/* [ok, text] = mio.internal.mcp_tool(key, arguments) catches its own errors: one
 * raised through here would jump over the server's frames. */
static void omcp_run(const char* arguments, void* user_data, mio_mcp_reply* reply) {
    mxArray* in[2] = {mxCreateString((const char*)user_data), mxCreateString(arguments)};
    mxArray* out[2] = {NULL, NULL};
    mxArray* error = mexCallMATLABWithTrap(2, out, 2, in, "mio.internal.mcp_tool");
    char* text = error == NULL && out[1] != NULL ? mxArrayToString(out[1]) : NULL;
    if (text == NULL)
        mio_mcp_reply_error(reply, "the tool failed");
    else if (mxIsLogicalScalarTrue(out[0]))
        mio_mcp_reply_json(reply, text);
    else
        mio_mcp_reply_error(reply, text);
    if (text != NULL)
        mxFree(text);
    if (error != NULL)
        mxDestroyArray(error);
    for (int i = 0; i < 2; ++i) {
        mxDestroyArray(in[i]);
        if (out[i] != NULL)
            mxDestroyArray(out[i]);
    }
}

/* mcp_server_add_tool(server, name, description, schema, key). The key is never
 * freed: a server may use it until the process ends. */
static mxArray* O_mio_mcp_server_add_tool(const mxArray** a) {
    mio_mcp_server* server = omcp_of(a[0]);
    const char* name = mio_o_string(a[1], "name");
    const char* description = mio_o_string(a[2], "description");
    const char* schema = mio_o_opt_string(a[3]);
    const char* given = mio_o_string(a[4], "key");
    const size_t size = strlen(given) + 1;
    char* key = (char*)malloc(size);
    if (key == NULL)
        mio_o_error("mcp_server_add_tool", "out of memory");
    memcpy(key, given, size);
    const mio_status status =
        mio_mcp_server_add_tool(server, name, description, schema, omcp_run, key);
    if (status != MIO_OK)
        free(key);
    mio_o_check(status, "mcp_server_add_tool");
    return NULL;
}

static mxArray* O_mio_mcp_server_serve_stdio(const mxArray** a) {
    mio_o_check(mio_mcp_server_serve_stdio(omcp_of(a[0])), "mcp_server_serve_stdio");
    return NULL;
}
// NOLINTEND(misc-use-anonymous-namespace,readability-identifier-naming)

static const mio_o_entry kEntries[] = {
    MIO_O_ENTRY(mio_mcp_server_create, 6),      MIO_O_ENTRY(mio_mcp_server_free, 1),
    MIO_O_ENTRY(mio_mcp_server_handle, 2),      MIO_O_ENTRY(mio_mcp_server_add_tool, 5),
    MIO_O_ENTRY(mio_mcp_server_serve_stdio, 1),
};

const mio_o_entry* mio_o_table_mcp(size_t* n) {
    *n = sizeof(kEntries) / sizeof(kEntries[0]);
    return kEntries;
}

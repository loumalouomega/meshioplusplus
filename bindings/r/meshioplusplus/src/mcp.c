/* An embedded Model Context Protocol server: see doc/mcp.md, "Embedding the
 * server".
 *
 * The functions a host offers as tools are kept alive in the external pointer's
 * protected value, for as long as the server that holds their addresses. */

#include "mio_r.h"

SEXP mio_r_mcp_tag = NULL;

static void mio_r_mcp_finalizer(SEXP x) {
    mio_mcp_server *server = (mio_mcp_server *)R_ExternalPtrAddr(x);
    if (server != NULL) {
        mio_mcp_server_free(server);
        R_ClearExternalPtr(x);
    }
}

static mio_mcp_server *mcp_of(SEXP x) {
    return (mio_mcp_server *)mio_r_handle(x, mio_r_mcp_tag, "mio_mcp_server");
}

SEXP R_mio_mcp_server_create(SEXP root, SEXP tools, SEXP cache_bytes, SEXP name, SEXP version,
                             SEXP instructions) {
    mio_mcp_opts opts;
    mio_mcp_opts_init(&opts);
    opts.root = mio_r_opt_string(root);
    opts.cache_bytes = mio_r_int64(cache_bytes, "cache_bytes");
    opts.name = mio_r_opt_string(name);
    opts.version = mio_r_opt_string(version);
    opts.instructions = mio_r_opt_string(instructions);
    SEXP shelter = R_NilValue;
    opts.tools = mio_r_names(tools, &opts.num_tools, &shelter);
    mio_mcp_server *server = mio_mcp_server_create(&opts);
    UNPROTECT(1);
    if (server == NULL) mio_r_fail("mcp_server");
    return mio_r_wrap_handle(server, mio_r_mcp_tag, mio_r_mcp_finalizer, "mio_mcp_server");
}

SEXP R_mio_mcp_server_free(SEXP server) {
    if (TYPEOF(server) == EXTPTRSXP && R_ExternalPtrTag(server) == mio_r_mcp_tag)
        mio_r_mcp_finalizer(server);
    return R_NilValue;
}

SEXP R_mio_mcp_server_handle(SEXP server, SEXP message) {
    const char *reply = NULL;
    int64_t len = 0;
    mio_r_check(mio_mcp_server_handle(mcp_of(server), mio_r_string(message, "message"), -1, &reply,
                                      &len),
                "mcp_server_handle");
    return len == 0 ? R_NilValue : Rf_ScalarString(Rf_mkCharCE(reply, CE_UTF8));
}

/* Run a host's function. R's errors are longjmps, which must not cross the
 * server's frames: R_tryEvalSilent stops them here. */
static void mcp_run(const char *arguments, void *user_data, mio_mcp_reply *reply) {
    SEXP fn = (SEXP)user_data;
    SEXP text = PROTECT(Rf_ScalarString(Rf_mkCharCE(arguments, CE_UTF8)));
    SEXP call = PROTECT(Rf_lang2(fn, text));
    int failed = 0;
    SEXP out = PROTECT(R_tryEvalSilent(call, R_GlobalEnv, &failed));
    if (failed)
        mio_mcp_reply_error(reply, R_curErrorBuf());
    else if (TYPEOF(out) != STRSXP || Rf_length(out) != 1 || STRING_ELT(out, 0) == NA_STRING)
        mio_mcp_reply_error(reply, "the tool must return one string of JSON");
    else
        mio_mcp_reply_json(reply, Rf_translateCharUTF8(STRING_ELT(out, 0)));
    UNPROTECT(3);
}

SEXP R_mio_mcp_server_add_tool(SEXP server, SEXP name, SEXP description, SEXP schema, SEXP fn) {
    mio_mcp_server *s = mcp_of(server);
    if (!Rf_isFunction(fn)) Rf_error("fn must be a function");
    mio_r_check(mio_mcp_server_add_tool(s, mio_r_string(name, "name"),
                                        mio_r_string(description, "description"),
                                        mio_r_opt_string(schema), mcp_run, (void *)fn),
                "mcp_server_add_tool");
    R_SetExternalPtrProtected(server, Rf_cons(fn, R_ExternalPtrProtected(server)));
    return R_NilValue;
}

SEXP R_mio_mcp_server_serve_stdio(SEXP server) {
    mio_r_check(mio_mcp_server_serve_stdio(mcp_of(server)), "mcp_server_serve_stdio");
    return R_NilValue;
}

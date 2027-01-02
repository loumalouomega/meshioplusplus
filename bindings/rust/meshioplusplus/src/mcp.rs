//! An embedded Model Context Protocol server: the mesh operations as tools an AI agent calls.

use std::ffi::CStr;
use std::os::raw::{c_char, c_void};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{check_ptr, check_status, opt_cstring, opt_ptr, to_cstring, Error, Result};

/// Options of [`McpServer::new`].
#[derive(Debug, Clone, Default)]
pub struct McpOptions<'a> {
    /// The directory no path may leave; `None` is no limit.
    pub root: Option<&'a str>,
    /// The built-in tools to offer; empty is all of them.
    pub tools: &'a [&'a str],
    /// Bytes of meshes kept between calls: 0 is none, `None` the default of 512 MiB.
    pub cache_bytes: Option<i64>,
    /// The name, version and instructions given to clients, in place of meshio++'s own.
    pub name: Option<&'a str>,
    /// See `name`.
    pub version: Option<&'a str>,
    /// See `name`.
    pub instructions: Option<&'a str>,
}

/// A host's tool: the call's arguments as JSON in, the result as JSON or a message out.
type ToolFn = Box<dyn Fn(&str) -> std::result::Result<String, String> + Send>;

/// An MCP server (`mio_mcp_server`). It answers JSON-RPC 2.0 messages, whatever carries them;
/// see `doc/mcp.md`, "Embedding the server".
pub struct McpServer {
    ptr: NonNull<sys::mio_mcp_server>,
    // Boxed twice: the C side holds the inner box's address, which must not move.
    tools: Vec<Box<ToolFn>>,
}

unsafe impl Send for McpServer {}

impl Drop for McpServer {
    fn drop(&mut self) {
        unsafe { sys::mio_mcp_server_free(self.ptr.as_ptr()) };
    }
}

/// Run a host's tool for the C side; nothing may unwind into it.
unsafe extern "C" fn run_tool(
    arguments: *const c_char,
    user_data: *mut c_void,
    reply: *mut sys::mio_mcp_reply,
) {
    let tool = &*(user_data as *const ToolFn);
    let text = CStr::from_ptr(arguments).to_string_lossy();
    let result = catch_unwind(AssertUnwindSafe(|| tool(&text)))
        .unwrap_or_else(|_| Err("the tool panicked".to_string()));
    // A zero byte would cut the text short.
    match result.map(|json| to_cstring(&json)) {
        Ok(Ok(json)) => sys::mio_mcp_reply_json(reply, json.as_ptr()),
        Ok(Err(_)) => sys::mio_mcp_reply_error(reply, c_text(b"the result holds a zero byte\0")),
        Err(message) => match to_cstring(&message.replace('\0', " ")) {
            Ok(message) => sys::mio_mcp_reply_error(reply, message.as_ptr()),
            Err(_) => sys::mio_mcp_reply_error(reply, c_text(b"the tool failed\0")),
        },
    }
}

fn c_text(bytes: &'static [u8]) -> *const c_char {
    bytes.as_ptr() as *const c_char
}

impl McpServer {
    /// Create a server. Fails when the root is not a directory or a tool is unknown.
    pub fn new(options: &McpOptions) -> Result<Self> {
        // An empty root would lift the limit it was meant to set.
        if options.root == Some("") {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: "meshio++: mcp: the root is empty".to_string(),
            });
        }
        let root = opt_cstring(options.root)?;
        let name = opt_cstring(options.name)?;
        let version = opt_cstring(options.version)?;
        let instructions = opt_cstring(options.instructions)?;
        let tools = options
            .tools
            .iter()
            .map(|tool| to_cstring(tool))
            .collect::<Result<Vec<_>>>()?;
        let tool_ptrs: Vec<*const c_char> = tools.iter().map(|tool| tool.as_ptr()).collect();
        let mut opts = sys::mio_mcp_opts::default();
        unsafe { sys::mio_mcp_opts_init(&mut opts) };
        opts.root = opt_ptr(&root);
        opts.name = opt_ptr(&name);
        opts.version = opt_ptr(&version);
        opts.instructions = opt_ptr(&instructions);
        if !tool_ptrs.is_empty() {
            opts.tools = tool_ptrs.as_ptr();
            opts.num_tools = tool_ptrs.len() as i64;
        }
        if let Some(bytes) = options.cache_bytes {
            opts.cache_bytes = bytes;
        }
        let ptr = check_ptr(unsafe { sys::mio_mcp_server_create(&opts) })?;
        Ok(Self {
            ptr,
            tools: Vec::new(),
        })
    }

    /// Answer one JSON-RPC message or a batch; `None` for one that gets no reply, a notification.
    pub fn handle(&mut self, message: &str) -> Result<Option<String>> {
        let mut reply: *const c_char = std::ptr::null();
        let mut len = 0i64;
        check_status(unsafe {
            sys::mio_mcp_server_handle(
                self.ptr.as_ptr(),
                message.as_ptr() as *const c_char,
                message.len() as i64,
                &mut reply,
                &mut len,
            )
        })?;
        if len == 0 {
            return Ok(None);
        }
        let text = unsafe { CStr::from_ptr(reply) };
        Ok(Some(text.to_string_lossy().into_owned()))
    }

    /// Offer a tool of your own. `schema` is the JSON Schema of its arguments (an object's, or
    /// empty for none); `tool` takes them as JSON and returns its result as JSON, or a message
    /// for the model.
    pub fn add_tool<F>(&mut self, name: &str, description: &str, schema: &str, tool: F) -> Result<()>
    where
        F: Fn(&str) -> std::result::Result<String, String> + Send + 'static,
    {
        let name = to_cstring(name)?;
        let description = to_cstring(description)?;
        let schema = to_cstring(schema)?;
        let boxed: Box<ToolFn> = Box::new(Box::new(tool));
        check_status(unsafe {
            sys::mio_mcp_server_add_tool(
                self.ptr.as_ptr(),
                name.as_ptr(),
                description.as_ptr(),
                schema.as_ptr(),
                Some(run_tool),
                &*boxed as *const ToolFn as *mut c_void,
            )
        })?;
        self.tools.push(boxed);
        Ok(())
    }

    /// Serve MCP on standard input and output until input ends.
    pub fn serve_stdio(&mut self) -> Result<()> {
        check_status(unsafe { sys::mio_mcp_server_serve_stdio(self.ptr.as_ptr()) })
    }
}

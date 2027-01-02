"""``meshioplusplus chat``: questions about mesh files, answered through the tools.

A thin loop over :mod:`meshioplusplus.mcp._tools`: the model names a tool, the
same :func:`~meshioplusplus.mcp._tools.call_tool` the MCP front-ends use runs it
in this process (one dispatch, one path sandbox, one JSON sanitizer), and the
report goes back until the model answers in words. Only :class:`AnthropicModel`
knows the provider; the loop takes anything with its ``reply`` method, which is
how the tests drive it. Docs: ``doc/chat.md``.
"""

import json

from .mcp._schemas import tool_schemas
from .mcp._tools import call_tool

DEFAULT_MODEL = "claude-opus-5-6"
EFFORTS = ("low", "medium", "high", "xhigh", "max")

# Loaded up front; the others are found through the provider's tool search, so a
# question does not carry some 270 schemas.
_COMMON_TOOLS = (
    "formats",
    "info",
    "detect",
    "stats",
    "quality",
    "data_info",
    "regions",
    "convert",
    "clean",
)
_SEARCH_ABOVE = 30

# The reasons to stop that leave a whole message; tools run only on "tool_use".
_STOPS = ("end_turn", "stop_sequence", "tool_use", "pause_turn")

# What `read_only` withholds: the parameters that name something a tool writes,
# and the tools that write or start something without being given one.
# `test_read_only_offers_no_writer` holds both to the tools' own code.
_WRITE_PARAMETERS = frozenset(
    {
        "cad_json_output_path",
        "image_path",
        "mesh_output_path",
        "output_path",
        "pairs_path",
        "segments_path",
        "step_path",
    }
)
_WRITING_TOOLS = frozenset(
    {
        "dataset_add",
        "dataset_update",
        "export_cae",
        "export_dataset",
        "partition",
        "pipeline",
        "ro_crate",
        "split",
        "train_mark_best",
        "train_predict",
        "train_start",
        "train_stop",
    }
)

_SYSTEM = """\
You answer questions about mesh and CAD files for someone at a terminal, using \
the meshio++ tools. Paths are relative to the working directory, and nothing \
outside it can be reached. Look at a file with a tool before saying what it \
holds. Tools that take output_path or out_path write that file: choose a new \
name unless the user asks for the file to be replaced. A tool that fails returns \
{"error": ...}; say what went wrong, or try another way. Reply in short plain \
text without Markdown, and name every file you wrote."""


class ChatError(RuntimeError):
    """A turn that could not be answered; the conversation is as before it."""


def _without_outputs(schema):
    """A tool's schema with no parameter that writes, or ``None`` if it needs one."""
    if schema["name"] in _WRITING_TOOLS:
        return None
    inputs = schema["input_schema"]
    if _WRITE_PARAMETERS & set(inputs.get("required", ())):
        return None
    kept = {k: v for k, v in inputs["properties"].items() if k not in _WRITE_PARAMETERS}
    return {**schema, "input_schema": {**inputs, "properties": kept}}


def select_tools(allow=None, read_only=False):
    """The schemas offered to the model.

    ``allow`` keeps only the named tools. ``read_only`` withholds every tool that
    must write a file and removes the output parameters of the ones that may.
    """
    schemas = tool_schemas()
    if allow is not None:
        unknown = sorted(set(allow) - {s["name"] for s in schemas})
        if unknown:
            raise ValueError(f"meshio++: chat: unknown tool {', '.join(unknown)}")
        schemas = [s for s in schemas if s["name"] in set(allow)]
    if read_only:
        schemas = [s for s in map(_without_outputs, schemas) if s is not None]
    if not schemas:
        raise ValueError("meshio++: chat: no tool is left to offer")
    return schemas


class Chat:
    """One conversation: the history, the tools it may call and the model."""

    def __init__(self, model, tools, on_text=None, on_tool=None):
        self.model = model
        self.tools = tools
        self.messages = []
        self._parameters = {
            t["name"]: set(t["input_schema"]["properties"]) for t in tools
        }
        self._on_text = on_text or (lambda text: None)
        self._on_tool = on_tool or (lambda name, arguments: None)

    def _run(self, block):
        """The ``tool_result`` of one ``tool_use`` block, which never raises."""
        name, arguments = block.name, block.input
        if name not in self._parameters or not isinstance(arguments, dict):
            report = {"error": f"no tool '{name}' is offered here"}
        elif set(arguments) - self._parameters[name]:
            extra = ", ".join(sorted(set(arguments) - self._parameters[name]))
            report = {"error": f"'{name}' does not take {extra} here"}
        else:
            self._on_tool(name, arguments)
            report = call_tool(name, arguments)
        return {
            "type": "tool_result",
            "tool_use_id": block.id,
            "content": json.dumps(report, ensure_ascii=False),
            "is_error": isinstance(report, dict) and "error" in report,
        }

    def ask(self, question):
        """Answer one question and return the text of the reply.

        Raises :class:`ChatError` when there is no answer. The turn is then taken
        out of the history, whose earlier part never changes.
        """
        start = len(self.messages)
        self.messages.append({"role": "user", "content": question})
        try:
            return self._answer()
        except BaseException:
            del self.messages[start:]
            raise

    def _answer(self):
        while True:
            reply = self.model.reply(self.tools, self.messages, self._on_text)
            if reply.stop_reason == "refusal":
                raise ChatError("the model declined to answer")
            if reply.stop_reason == "max_tokens":
                raise ChatError("the reply was cut off at the model's length limit")
            if reply.stop_reason not in _STOPS:
                raise ChatError(f"the model stopped with '{reply.stop_reason}'")
            self.messages.append({"role": "assistant", "content": reply.content})
            if reply.stop_reason == "pause_turn":
                continue
            if reply.stop_reason != "tool_use":
                return "".join(b.text for b in reply.content if b.type == "text")
            if any(b.type == "text" for b in reply.content):
                self._on_text("\n")
            results = [self._run(b) for b in reply.content if b.type == "tool_use"]
            self.messages.append({"role": "user", "content": results})


def has_anthropic():
    """Whether the ``anthropic`` SDK is importable (the ``[chat]`` extra)."""
    try:
        import anthropic  # noqa: F401
    except ImportError:
        return False
    return True


class AnthropicModel:
    """Claude through the ``anthropic`` SDK, which finds the credentials itself."""

    def __init__(self, model=DEFAULT_MODEL, effort="medium", client=None):
        if client is None:
            if not has_anthropic():
                raise ImportError(
                    "meshio++: chat: anthropic is not installed; install it with "
                    "`pip install meshioplusplus[chat]`"
                )
            import anthropic

            client = anthropic.Anthropic()
        self._client = client
        self._model = model
        self._effort = effort

    @staticmethod
    def _declare(tools):
        if len(tools) <= _SEARCH_ABOVE:
            return tools
        search = {
            "type": "tool_search_tool_bm25_20251119",
            "name": "tool_search_tool_bm25",
        }
        return [search] + [
            t if t["name"] in _COMMON_TOOLS else {**t, "defer_loading": True}
            for t in tools
        ]

    def reply(self, tools, messages, on_text):
        """The model's next message; ``on_text`` receives its words as they come."""
        import anthropic

        # A request the model declines is answered by another model, where the
        # API offers one: there is none for Haiku.
        fallback = (
            {}
            if "haiku" in self._model
            else {
                "fallbacks": "default",
                "betas": ["server-side-fallback-2026-07-01"],
            }
        )
        try:
            with self._client.beta.messages.stream(
                model=self._model,
                max_tokens=64000,
                system=_SYSTEM,
                tools=self._declare(tools),
                messages=messages,
                output_config={"effort": self._effort},
                cache_control={"type": "ephemeral"},
                **fallback,
            ) as stream:
                for text in stream.text_stream:
                    on_text(text)
                return stream.get_final_message()
        except anthropic.AuthenticationError:
            raise ChatError(
                "the API refused the credentials; run `ant auth login` or check "
                "ANTHROPIC_API_KEY"
            ) from None
        except anthropic.NotFoundError:
            raise ChatError(f"the API has no model '{self._model}'") from None
        except anthropic.RateLimitError:
            raise ChatError("the API's rate limit was reached; try again") from None
        except anthropic.APIStatusError as e:
            raise ChatError(f"the API answered {e.status_code}: {e.message}") from None
        except anthropic.APIConnectionError:
            raise ChatError("the API could not be reached") from None
        except anthropic.AnthropicError as e:  # no credentials found
            raise ChatError(str(e)) from None

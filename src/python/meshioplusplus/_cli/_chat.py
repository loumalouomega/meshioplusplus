"""``meshioplusplus chat``: ask about mesh files in words (needs [chat] and a key)."""

import json
import os
import sys

from .._chat import (
    DEFAULT_MODEL,
    EFFORTS,
    AnthropicModel,
    Chat,
    ChatError,
    select_tools,
)
from ..mcp import set_root


def add_args(parser):
    parser.add_argument(
        "question",
        type=str,
        nargs="?",
        default=None,
        help="answer this and exit (default: a conversation on the terminal)",
    )
    parser.add_argument(
        "--root",
        type=str,
        default=None,
        metavar="DIR",
        help="the only directory whose files can be read or written "
        "(default: the working directory)",
    )
    parser.add_argument(
        "--read-only",
        action="store_true",
        help="offer no tool, or parameter, that writes a file",
    )
    parser.add_argument(
        "--allow",
        type=str,
        action="append",
        default=None,
        metavar="TOOL[,TOOL...]",
        help="offer only these tools (repeatable; the names of the MCP server)",
    )
    parser.add_argument(
        "--model",
        type=str,
        default=DEFAULT_MODEL,
        help=f"the Claude model that answers (default: {DEFAULT_MODEL})",
    )
    parser.add_argument(
        "--effort",
        type=str,
        choices=EFFORTS,
        default="medium",
        help="how much the model works on an answer (default: medium)",
    )


def _show_tool(name, arguments):
    shown = ", ".join(
        f"{k}={json.dumps(v, ensure_ascii=False)}" for k, v in arguments.items()
    )
    print(f"> {name}({shown})", file=sys.stderr, flush=True)


def _show_text(text):
    print(text, end="", flush=True)


def _converse(chat):
    """Questions from standard input, one a line, until it ends."""
    prompt = "you> " if sys.stdin.isatty() else ""
    while True:
        try:
            question = input(prompt).strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return 0
        if question in ("exit", "quit"):
            return 0
        if not question:
            continue
        try:
            chat.ask(question)
        except ChatError as e:
            print(f"\nmeshio++: chat: {e}", file=sys.stderr)
        except KeyboardInterrupt:
            print("\nmeshio++: chat: stopped", file=sys.stderr)
        print()


def chat_cmd(args, model=None):
    allow = args.allow and [n for part in args.allow for n in part.split(",") if n]
    root = args.root or os.getcwd()
    if not os.path.isdir(root):
        print(f"meshio++: chat: no directory '{root}'", file=sys.stderr)
        return 1
    try:
        tools = select_tools(allow, args.read_only)
        model = model or AnthropicModel(args.model, args.effort)
    except (ImportError, ValueError) as e:
        print(e, file=sys.stderr)
        return 1
    set_root(root)
    chat = Chat(model, tools, on_text=_show_text, on_tool=_show_tool)
    if args.question is None:
        return _converse(chat)
    try:
        chat.ask(args.question)
    except ChatError as e:
        print(f"meshio++: chat: {e}", file=sys.stderr)
        return 1
    print()
    return 0

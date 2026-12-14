"""The IPython console dock: an in-process kernel sharing the session namespace.

Cells typed here run in the same namespace as the window's commands, and a
cell that succeeds is appended to the session log, so typed work and clicked
work end up in one replayable macro. Magics:

* ``%macro list`` -- the macros found in :func:`~..session.macro_dirs`;
* ``%macro run <name|file>`` -- run one (logged as ``session.run_macro(...)``);
* ``%macro save <file>`` -- write the session log as a macro;
* ``%mio <verb> <args...>`` -- a ``meshioplusplus`` CLI verb, on files.

Magic lines are logged as the Python call they stand for, never as ``%...``,
so a saved macro stays plain Python.
"""

from __future__ import annotations

import shlex

from IPython.core.magic import Magics, line_magic, magics_class
from qtconsole.inprocess import QtInProcessKernelManager
from qtconsole.rich_jupyter_widget import RichJupyterWidget

from ..session import Session, call_text, find_macros


@magics_class
class SessionMagics(Magics):
    def __init__(self, shell, session: Session):
        super().__init__(shell)
        self.session = session

    @line_magic
    def macro(self, line):
        args = shlex.split(line)
        if not args or args[0] == "list":
            for name, path in find_macros().items():
                print(f"{name:24s} {path}")
            return None
        verb, rest = args[0], args[1:]
        if verb in ("run", "save") and len(rest) != 1:
            raise ValueError(f"usage: %macro {verb} <name|file>")
        if verb == "run":
            self.session.execute(call_text("session", "run_macro", rest[0]))
        elif verb == "save":
            self.session.save_macro(rest[0])
            print(f"saved {len(self.session.log)} command(s) to {rest[0]}")
        else:
            raise ValueError("usage: %macro list | run <name|file> | save <file>")
        return None

    @line_magic
    def mio(self, line):
        code = call_text("session", "cli", shlex.split(line))
        self.session.execute(code)


class Console(RichJupyterWidget):
    """A qtconsole widget on an in-process kernel bound to ``session``."""

    def __init__(self, session: Session, parent=None):
        super().__init__(parent)
        self.session = session
        self.kernel_manager = QtInProcessKernelManager()
        self.kernel_manager.start_kernel(show_banner=False)
        self.kernel_manager.kernel.gui = "qt"
        self.kernel_client = self.kernel_manager.client()
        self.kernel_client.start_channels()
        shell = self.kernel_manager.kernel.shell
        session.bind_namespace(shell.user_ns)
        shell.register_magics(SessionMagics(shell, session))
        shell.events.register("pre_run_cell", self._pre_run_cell)
        shell.events.register("post_run_cell", self._post_run_cell)
        self._log_mark = 0
        self.banner = (
            "meshio++ GUI console. Predefined: session, mio, np, mesh (the active document).\n"
            "%macro list | run <name|file> | save <file>   %mio <verb> <args>\n"
        )

    def _pre_run_cell(self, info):
        self._log_mark = len(self.session.log)

    def _post_run_cell(self, result):
        if not result.success:
            return
        self.session.adopt_namespace_mesh()
        cell = (result.info.raw_cell or "").strip()
        # A cell that went through session.execute (a magic, or a direct call)
        # is in the log already; logging the cell too would replay it twice.
        if cell and cell[0] not in "%!?" and len(self.session.log) == self._log_mark:
            self.session.record(cell)

    def echo(self, code: str) -> None:
        """Show a command the window ran, as a comment, without running it."""
        lines = "\n".join(f"# {line}" for line in code.splitlines())
        self._append_plain_text(lines + "\n", before_prompt=True)

    def shutdown(self) -> None:
        self.kernel_client.stop_channels()
        self.kernel_manager.shutdown_kernel()

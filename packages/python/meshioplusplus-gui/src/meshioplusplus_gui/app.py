"""``meshioplusplus-gui``: open the window, or run macros without one."""

from __future__ import annotations

import argparse
import sys

from .session import Session, call_text


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="meshioplusplus-gui",
        description="meshio++ desktop GUI: a VTK viewport and an IPython console over the meshio++ Python API.",
    )
    parser.add_argument("files", nargs="*", help="meshes to open")
    parser.add_argument(
        "--series",
        action="append",
        default=[],
        help="open a transient dataset: a glob such as 'out_*.vtu' or a multi-step file (repeatable)",
    )
    parser.add_argument(
        "--macro",
        action="append",
        default=[],
        help="run a Python or CLI pipeline JSON macro file or name after opening (repeatable)",
    )
    parser.add_argument(
        "--headless",
        action="store_true",
        help="run the files and macros without a window, then exit",
    )
    parser.add_argument(
        "--screenshot",
        metavar="PNG",
        help="with --headless: render the result off screen to a PNG",
    )
    parser.add_argument(
        "--fresh",
        action="store_true",
        help="ignore the stored window layout, theme and recent files, and do not update them",
    )
    parser.add_argument(
        "--save-log",
        metavar="PY",
        help="with --headless: write the session log as a .py macro or .json pipeline",
    )
    return parser


def _startup_commands(args) -> list[str]:
    return (
        [call_text("session", "open", f) for f in args.files]
        + [call_text("session", "open_series", g) for g in args.series]
        + [call_text("session", "run_macro", m) for m in args.macro]
    )


def run_headless(args) -> int:
    session = Session()
    for code in _startup_commands(args):
        session.execute(code)
    if args.screenshot:
        from .render import screenshot

        screenshot(session, args.screenshot)
    if args.save_log:
        session.save_macro(args.save_log)
    return 0


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.headless:
        return run_headless(args)
    if args.screenshot or args.save_log:
        build_parser().error("--screenshot and --save-log need --headless")

    from PySide6.QtWidgets import QApplication

    from .ui.main_window import MainWindow

    app = QApplication.instance() or QApplication(sys.argv[:1])
    window = MainWindow(persist_workspace=not args.fresh)
    window.show()
    commands = _startup_commands(args)
    for code in commands:
        window.run_command(code)
    if not commands and window.start_page_at_launch:
        from PySide6.QtCore import QTimer

        # After the event loop starts, so the window is drawn behind the page.
        QTimer.singleShot(0, window.show_start_page)
    elif not commands:
        from PySide6.QtCore import QTimer

        QTimer.singleShot(0, window.startup_recovery)
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())

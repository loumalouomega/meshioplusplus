"""A process that runs one hosted workspace's tools (:mod:`._hosted`).

Started as a script, not as a module: the confinement below binds the calling
thread and those it starts later, so it has to be in place before NumPy or the
core create theirs. Everything above ``main``'s imports is standard library.

The protocol is one JSON document per line: the configuration first, answered
by ``{"ready": true}``, then a ``{"name", "args"}`` per call, each answered by
its report.
"""

import ctypes
import json
import os
import resource
import sys

# linux/landlock.h; the numbers are the same on every architecture.
_CREATE, _ADD_RULE, _RESTRICT_SELF = 444, 445, 446
_EXECUTE, _WRITE_FILE, _READ_FILE, _READ_DIR = 1 << 0, 1 << 1, 1 << 2, 1 << 3
_IOCTL_DEV = 1 << 15
#: The file rights each version of the interface added to the thirteen of the first.
_FS_RIGHTS = {1: 1 << 13, 2: 1 << 14, 3: 1 << 15, 5: 1 << 16}
_MIN_ABI = 3  # truncation is a right of its own from here on


class _Ruleset(ctypes.Structure):
    _fields_ = [
        ("fs", ctypes.c_uint64),
        ("net", ctypes.c_uint64),
        ("scoped", ctypes.c_uint64),
    ]


class _PathRule(ctypes.Structure):
    _pack_ = 1
    _layout_ = "ms"
    _fields_ = [("access", ctypes.c_uint64), ("fd", ctypes.c_int32)]


def _libc():
    return ctypes.CDLL(None, use_errno=True)


def landlock_abi():
    """The version of the kernel's Landlock interface, 0 when there is none."""
    if not sys.platform.startswith("linux"):
        return 0
    return max(0, _libc().syscall(_CREATE, None, ctypes.c_size_t(0), 1))


def confine(readable, writable):
    """Leave this process the directories named, no TCP and no signals to others."""
    abi = landlock_abi()
    if abi < _MIN_ABI:
        raise OSError(f"Landlock {_MIN_ABI} or later is needed, found {abi}")
    libc = _libc()
    rights = _FS_RIGHTS[max(v for v in _FS_RIGHTS if v <= abi)] - 1
    rules = _Ruleset(rights, 0b11 if abi >= 4 else 0, 0b11 if abi >= 6 else 0)
    size = 24 if abi >= 6 else 16 if abi >= 4 else 8
    ruleset = libc.syscall(_CREATE, ctypes.byref(rules), ctypes.c_size_t(size), 0)
    if ruleset < 0:
        raise OSError(ctypes.get_errno(), "landlock_create_ruleset")
    read = _EXECUTE | _READ_FILE | _READ_DIR
    for path, access in [
        *((p, read) for p in readable),
        *((p, rights & ~_IOCTL_DEV) for p in writable),
    ]:
        try:
            fd = os.open(path, os.O_PATH | os.O_CLOEXEC)
        except OSError:
            continue  # absent here, so there is nothing to allow
        if not os.path.isdir(path):
            access &= _READ_FILE | _WRITE_FILE
        rule = _PathRule(access, fd)
        failed = libc.syscall(_ADD_RULE, ruleset, 1, ctypes.byref(rule), 0)
        os.close(fd)
        if failed:
            raise OSError(ctypes.get_errno(), f"landlock_add_rule: {path}")
    no_new_privileges = 38
    if libc.prctl(no_new_privileges, 1, 0, 0, 0) or libc.syscall(
        _RESTRICT_SELF, ruleset, 0
    ):
        raise OSError(ctypes.get_errno(), "landlock_restrict_self")
    os.close(ruleset)


def relative_paths(report, root):
    """``report`` with every path below ``root`` written from there."""
    if isinstance(report, str):
        return report.replace(root + os.sep, "").replace(root, ".")
    if isinstance(report, dict):
        return {k: relative_paths(v, root) for k, v in report.items()}
    if isinstance(report, list):
        return [relative_paths(v, root) for v in report]
    return report


def main():
    # Whatever a library prints must not end up between two reports.
    answers = os.fdopen(os.dup(1), "w", encoding="utf-8")
    os.dup2(2, 1)
    config = json.loads(sys.stdin.readline())

    def answer(document):
        answers.write(json.dumps(document) + "\n")
        answers.flush()

    try:
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
        resource.setrlimit(resource.RLIMIT_AS, (config["memory"], config["memory"]))
        confine(config["readable"], config["writable"])
        sys.path[:] = config["sys_path"]
        for finder in sys.meta_path:
            # A development install rebuilds the core when it is imported.
            if hasattr(finder, "rebuild_flag"):
                finder.rebuild_flag = False
        from meshioplusplus.mcp import _tools
    except Exception as e:  # noqa: BLE001 - the server needs the reason
        answer({"fatal": f"{type(e).__name__}: {e}"})
        return 1
    _tools.set_root(config["root"])
    root = _tools.get_root()
    answer({"ready": True})
    for line in sys.stdin:
        call = json.loads(line)
        report = _tools.call_tool(call["name"], call["args"])
        answer(relative_paths(report, root))
    return 0


if __name__ == "__main__":
    sys.exit(main())

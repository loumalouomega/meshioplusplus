"""API keys: in the operating system's keychain, or for this run only.

Never in a settings file: a keychain backend that stores plain text is not
used, and without a proper one a key is forgotten when the program ends.
"""

from __future__ import annotations

from typing import Optional

__all__ = ["delete_key", "get_key", "keychain", "set_key"]

SERVICE = "meshioplusplus-gui"

_memory: dict = {}


def keychain():
    """The usable ``keyring`` backend, or ``None``."""
    try:
        import keyring
        from keyring.backends import chainer, fail, null
    except ImportError:
        return None

    def secure(backend) -> bool:
        module = type(backend).__module__
        return not isinstance(
            backend, (fail.Keyring, null.Keyring)
        ) and not module.startswith("keyrings.alt")

    try:
        backend = keyring.get_keyring()
        if isinstance(backend, chainer.ChainerBackend):
            backend = next((b for b in backend.backends if secure(b)), None)
        return backend if backend is not None and secure(backend) else None
    except Exception:  # a keychain that cannot be opened is none
        return None


def get_key(name: str) -> Optional[str]:
    if name in _memory:
        return _memory[name]
    backend = keychain()
    try:
        return backend.get_password(SERVICE, name) if backend else None
    except Exception:  # locked, or the user declined
        return None


def set_key(name: str, value: str) -> bool:
    """Keep ``value``; whether it outlives this run."""
    backend = keychain()
    if backend is not None:
        try:
            backend.set_password(SERVICE, name, value)
            _memory.pop(name, None)
            return True
        except Exception:
            pass
    _memory[name] = value
    return False


def delete_key(name: str) -> None:
    _memory.pop(name, None)
    backend = keychain()
    if backend is not None:
        try:
            backend.delete_password(SERVICE, name)
        except Exception:  # there was none
            pass

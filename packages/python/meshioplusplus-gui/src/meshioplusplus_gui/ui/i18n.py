"""Lightweight translation catalog and workspace preference persistence (18.1.5)."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

from ..project import atomic_write_text

_CATALOGS: dict[str, dict[str, str]] = {
    "en": {},
    "fr": {
        "Open": "Ouvrir",
        "Save as": "Enregistrer sous",
        "Undo": "Annuler",
        "Redo": "Rétablir",
        "Documents": "Documents",
        "Model Tree": "Arbre du modèle",
        "Problem": "Problème",
        "Ready": "Prêt",
    },
    "es": {
        "Open": "Abrir",
        "Save as": "Guardar como",
        "Undo": "Deshacer",
        "Redo": "Rehacer",
        "Documents": "Documentos",
        "Model Tree": "Árbol del modelo",
        "Problem": "Problema",
        "Ready": "Listo",
    },
}

_CURRENT_LOCALE = "en"


def set_locale(locale: str) -> None:
    global _CURRENT_LOCALE
    if locale not in _CATALOGS:
        raise ValueError(
            f"unsupported locale {locale!r}; choose from {sorted(_CATALOGS)}"
        )
    _CURRENT_LOCALE = locale


def get_locale() -> str:
    return _CURRENT_LOCALE


def tr(text: str, locale: str | None = None) -> str:
    loc = locale or _CURRENT_LOCALE
    return _CATALOGS.get(loc, {}).get(text, text)


def _prefs_path() -> Path:
    cfg = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config"))
    return cfg / "meshioplusplus-gui" / "workspace_prefs.json"


def save_workspace_prefs(prefs: dict[str, Any], path: Path | None = None) -> Path:
    target = path or _prefs_path()
    atomic_write_text(target, json.dumps(prefs, indent=2, sort_keys=True) + "\n")
    return target


def load_workspace_prefs(path: Path | None = None) -> dict[str, Any]:
    target = path or _prefs_path()
    if not target.is_file():
        return {}
    try:
        return json.loads(target.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}

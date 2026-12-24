"""Runtime symbol resolution helper so monkeypatching attributes on ``app`` works inside ``yoda_ui``."""
from __future__ import annotations

import sys


def resolve_app_attr(name: str, fallback):
    """Return ``getattr(sys.modules['app'], name)`` when ``app`` is imported, else ``fallback``."""
    app_mod = sys.modules.get("app")
    if app_mod is not None and hasattr(app_mod, name):
        return getattr(app_mod, name)
    return fallback

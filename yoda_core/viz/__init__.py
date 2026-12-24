"""Optional 3D / VTK / PyVista visualization helpers for Yoda Studio."""
from __future__ import annotations

import importlib

__all__ = ["build_pose_stick_mesh"]


def __getattr__(name: str):
    if name == "build_pose_stick_mesh":
        mod = importlib.import_module(".docking_mesh", __name__)
        return getattr(mod, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

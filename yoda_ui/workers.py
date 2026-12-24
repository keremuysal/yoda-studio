"""Background workers (QThreadPool/QRunnable + QThread), CancelToken, and TrajectoryVTKCache."""
from __future__ import annotations

import hashlib
import re
import threading
import time
from collections import OrderedDict
from typing import Any

import numpy as np
import pyvista as pv
import requests
from PySide6.QtCore import QObject, QRunnable, QThread, Signal

from yoda_core.pdb_io import fetch_structure


class TaskCancelledError(Exception):
    """Raised internally when a background ComputeWorker detects cancellation."""


class CancelToken:
    """Thread-safe cooperative cancellation token tagged with a generation id."""

    def __init__(self, generation: int = 0):
        self.generation = int(generation)
        self._event = threading.Event()

    def cancel(self) -> None:
        self._event.set()

    def is_cancelled(self) -> bool:
        return self._event.is_set()

    def check(self) -> None:
        if self._event.is_set():
            raise TaskCancelledError()


class ComputeWorkerSignals(QObject):
    """Qt signals for ComputeWorker (delivered to the main GUI thread)."""

    result_ready = Signal(int, object)
    error = Signal(int, str)
    cancelled = Signal(int)
    progress = Signal(int, str)
    finished = Signal(int)


class ComputeWorker(QRunnable):
    """Generic QRunnable background worker that computes pure data off the GUI thread.

    Workers must NEVER touch QWidget, self.plotter, vtkActor, or live VTK scenes.
    """

    def __init__(
        self,
        fn,
        *args,
        generation: int = 0,
        cancel_token: CancelToken | None = None,
        pass_token: bool = False,
        **kwargs,
    ):
        super().__init__()
        self.setAutoDelete(True)
        self.fn = fn
        self.args = args
        self.kwargs = kwargs
        self.generation = int(generation)
        self.cancel_token = cancel_token if cancel_token is not None else CancelToken(generation)
        self.pass_token = pass_token
        self.signals = ComputeWorkerSignals()

    def _safe_emit(self, sig, *payload) -> None:
        try:
            sig.emit(*payload)
        except RuntimeError:
            pass

    def run(self) -> None:
        try:
            if self.cancel_token.is_cancelled():
                self._safe_emit(self.signals.cancelled, self.generation)
                return
            call_kwargs = dict(self.kwargs)
            if self.pass_token:
                call_kwargs['cancel_token'] = self.cancel_token
            result = self.fn(*self.args, **call_kwargs)
            if self.cancel_token.is_cancelled():
                self._safe_emit(self.signals.cancelled, self.generation)
                return
            self._safe_emit(self.signals.result_ready, self.generation, result)
        except TaskCancelledError:
            self._safe_emit(self.signals.cancelled, self.generation)
        except Exception as exc:
            if self.cancel_token.is_cancelled():
                self._safe_emit(self.signals.cancelled, self.generation)
            else:
                self._safe_emit(self.signals.error, self.generation, str(exc))
        finally:
            self._safe_emit(self.signals.finished, self.generation)


def _estimate_vtk_entry_bytes(obj: Any) -> int:
    """Estimate memory footprint in bytes for VTK arrays, PolyData, or NumPy arrays."""
    if obj is None:
        return 0
    if isinstance(obj, np.ndarray):
        return int(obj.nbytes)
    if isinstance(obj, pv.DataSet):
        total = 0
        try:
            pts = obj.points
            if pts is not None:
                total += int(pts.nbytes)
        except Exception:
            pass
        try:
            for name in obj.point_data.keys():
                arr = obj.point_data[name]
                if hasattr(arr, 'nbytes'):
                    total += int(arr.nbytes)
        except Exception:
            pass
        try:
            if hasattr(obj, 'faces') and obj.faces is not None:
                total += int(obj.faces.nbytes)
            if hasattr(obj, 'lines') and obj.lines is not None:
                total += int(obj.lines.nbytes)
        except Exception:
            pass
        return max(total, 64)
    if hasattr(obj, 'GetNumberOfTuples') and hasattr(obj, 'GetNumberOfComponents') and hasattr(obj, 'GetDataTypeSize'):
        try:
            return max(
                int(obj.GetNumberOfTuples()) * int(obj.GetNumberOfComponents()) * int(obj.GetDataTypeSize()),
                64,
            )
        except Exception:
            pass
    if isinstance(obj, (bytes, bytearray, memoryview)):
        return len(obj)
    return 64


class TrajectoryVTKCache:
    """Byte-bounded LRU cache (default 256 MB) for trajectory VTK point/mesh data."""

    DEFAULT_MAX_BYTES = 256 * 1024 * 1024  # 256 MB

    def __init__(self, max_bytes: int = DEFAULT_MAX_BYTES):
        self.max_bytes = max(1, int(max_bytes))
        self._data: OrderedDict[int, Any] = OrderedDict()
        self._sizes: dict[int, int] = {}
        self._current_bytes: int = 0

    @property
    def current_bytes(self) -> int:
        return self._current_bytes

    def get(self, key: int, default: Any = None) -> Any:
        if key not in self._data:
            return default
        self._data.move_to_end(key)
        return self._data[key]

    def put(self, key: int, value: Any, nbytes: int | None = None) -> bool:
        size = int(nbytes) if nbytes is not None else _estimate_vtk_entry_bytes(value)
        size = max(0, size)
        if key in self._data:
            self._current_bytes -= self._sizes.pop(key, 0)
            del self._data[key]
        if size > self.max_bytes:
            return False
        while self._data and (self._current_bytes + size > self.max_bytes):
            old_key, _ = self._data.popitem(last=False)
            self._current_bytes -= self._sizes.pop(old_key, 0)
        self._data[key] = value
        self._sizes[key] = size
        self._current_bytes += size
        return True

    def __setitem__(self, key: int, value: Any) -> None:
        self.put(key, value)

    def __getitem__(self, key: int) -> Any:
        if key not in self._data:
            raise KeyError(key)
        self._data.move_to_end(key)
        return self._data[key]

    def __contains__(self, key: object) -> bool:
        return key in self._data

    def __len__(self) -> int:
        return len(self._data)

    def keys(self):
        return self._data.keys()

    def clear(self) -> None:
        self._data.clear()
        self._sizes.clear()
        self._current_bytes = 0


def _structure_cache_key(atoms: list[dict]) -> str:
    """Compute a fast deterministic cache key for a structure's coordinates and atom identity."""
    if not atoms:
        return "empty"
    h = hashlib.blake2b(digest_size=16)
    coords = np.empty((len(atoms), 3), dtype=np.float32)
    meta_parts = []
    for i, a in enumerate(atoms):
        coords[i, 0] = float(a.get('x', 0.0))
        coords[i, 1] = float(a.get('y', 0.0))
        coords[i, 2] = float(a.get('z', 0.0))
        meta_parts.append(
            f"{a.get('chain', '')}:{a.get('resi', 0)}:{a.get('icode', '')}:"
            f"{a.get('res_name', '')}:{a.get('name', '')}:{a.get('elem', '')}:{a.get('category', '')}"
        )
    h.update(coords.tobytes())
    h.update("|".join(meta_parts).encode("utf-8", errors="ignore"))
    return h.hexdigest()


class FetchWorker(QThread):
    result_ready = Signal(str, str)
    finished_result = Signal(object)
    error = Signal(str)

    def __init__(self, code: str):
        super().__init__()
        self.code = code
        self._is_cancelled = False

    def cancel(self):
        self._is_cancelled = True

    def run(self):
        try:
            res = fetch_structure(self.code)
            if not self._is_cancelled:
                self.finished_result.emit(res)
                self.result_ready.emit(res.text, res.label)
        except Exception as e:
            if not self._is_cancelled:
                self.error.emit(str(e))


class BlastWorker(QThread):
    result_ready = Signal(str)
    error = Signal(str)
    progress = Signal(str)

    def __init__(self, sequence, program, database):
        super().__init__()
        self.sequence = sequence
        self.program = program
        self.database = database
        self._is_cancelled = False

    def cancel(self):
        self._is_cancelled = True

    def run(self):
        try:
            self.progress.emit("Submitting to NCBI BLAST...")
            params = {
                'CMD': 'Put',
                'PROGRAM': self.program,
                'DATABASE': self.database,
                'QUERY': self.sequence,
                'TOOL': 'YodaStudio',
                'EMAIL': 'user@yodastudio.org'
            }
            res = requests.post('https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi', data=params, timeout=20)
            if self._is_cancelled:
                return

            rid_match = re.search(r'RID = (.*)', res.text)
            if not rid_match:
                self.error.emit("Failed to get RID from NCBI.")
                return
            rid = rid_match.group(1).strip()

            poll_params = {'CMD': 'Get', 'FORMAT_OBJECT': 'SearchInfo', 'RID': rid}
            wait_time = 0
            while not self._is_cancelled:
                for _ in range(15):
                    if self._is_cancelled:
                        return
                    time.sleep(1)
                wait_time += 15
                self.progress.emit(f"Waiting for NCBI server... (RID: {rid}, Elapsed: {wait_time}s)")

                poll_res = requests.get('https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi', params=poll_params, timeout=20)
                if self._is_cancelled:
                    return
                if 'Status=WAITING' in poll_res.text:
                    continue
                if 'Status=FAILED' in poll_res.text or 'Status=UNKNOWN' in poll_res.text:
                    self.error.emit("BLAST search failed or expired on server.")
                    return
                if 'Status=READY' in poll_res.text:
                    if 'ThereAreHits=yes' in poll_res.text:
                        break
                    else:
                        self.result_ready.emit("No hits found.")
                        return

            if self._is_cancelled:
                return

            self.progress.emit("Retrieving results...")
            retrieve_params = {
                'CMD': 'Get',
                'FORMAT_TYPE': 'Text',
                'ALIGNMENT_VIEW': 'Tabular',
                'RID': rid
            }
            final_res = requests.get('https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi', params=retrieve_params, timeout=25)
            if self._is_cancelled:
                return

            pre_match = re.search(r'<PRE>(.*?)</PRE>', final_res.text, re.DOTALL | re.IGNORECASE)
            self.result_ready.emit(pre_match.group(1) if pre_match else final_res.text)

        except Exception as e:
            if not self._is_cancelled:
                self.error.emit(str(e))

"""The one instrumentable allocation point of the accumulator payload (plan section B.3, row MEM-1).

Every array of the accumulator-payload class that a transport backend allocates (the grid
accumulators ``edep``, the per-history tally and counter rows, the influence accumulators) is
created through :func:`alloc_zeros` and, when it is dropped before the end of the run, announced
through :func:`release`. Without an active recorder both are plain ``numpy`` calls; inside
``with record_allocations() as rec`` every call appends an event ``(kind, tag, nbytes)`` with
``kind`` in ``("alloc", "release")`` so that the audit can take the peak of the running sum
(amendment A-8: lifetimes across chunks are observed, a lingering array fails the audit).
"""

from __future__ import annotations

import weakref
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from numpy.typing import DTypeLike, NDArray

__all__ = [
    "AllocationRecorder",
    "alloc_device_zeros",
    "alloc_zeros",
    "note_alloc",
    "record_allocations",
    "release",
    "track",
]

# Dense group buffers and their host copies or views: lifetime-controlled under a recorder. A weak
# reference to each is kept; a released buffer must be dead (no lingering view or alias) by the next
# event, and a new object of a tag may only appear after the previous one of that tag died. Device
# memory itself cannot be observed from Python: for a Warp array the control sees the wrapper object
# (and, on CUDA, the host ``numpy()`` copy), not the allocation behind it.
LIFETIME_TAGS = frozenset({"influence", "influence_host", "influence_view"})


@dataclass
class AllocationRecorder:
    """Allocation and release events of the payload class, in call order."""

    events: list[tuple[str, str, int]] = field(default_factory=list)
    refs: list[tuple[str, weakref.ref[Any]]] = field(default_factory=list)
    pending: list[tuple[str, weakref.ref[Any]]] = field(default_factory=list)

    def _check(self, refs: list[tuple[str, weakref.ref[Any]]], what: str) -> None:
        for tag, ref in refs:
            if ref() is not None:
                raise AssertionError(f"{what}: the {tag!r} buffer is still alive (lingering view)")

    def watch(self, tag: str, arr: Any) -> None:
        """Keep a weak reference to a lifetime-controlled buffer (the previous one of the tag, and
        every released one, must be dead before this event)."""
        self._check([r for r in self.refs if r[0] == tag], f"before a new {tag!r}")
        self.refs.append((tag, weakref.ref(arr)))

    def assert_freed(self) -> None:
        """Every released and every watched buffer is dead (call after the run returned)."""
        self._check(self.pending, "after the release")
        self._check(self.refs, "at the end")

    def running(self) -> list[int]:
        """The running sum of live bytes after every event."""
        total, out = 0, []
        for kind, _tag, nbytes in self.events:
            total += nbytes if kind == "alloc" else -nbytes
            out.append(total)
        return out

    @property
    def peak_bytes(self) -> int:
        """The peak of the running sum (0 without events)."""
        return max(self.running(), default=0)

    @property
    def live_bytes(self) -> int:
        """Bytes allocated and not released at the end of the recording."""
        r = self.running()
        return r[-1] if r else 0


_ACTIVE: AllocationRecorder | None = None


@contextmanager
def record_allocations() -> Iterator[AllocationRecorder]:
    """Record the payload allocations of the code run inside the ``with`` block."""
    global _ACTIVE
    previous, rec = _ACTIVE, AllocationRecorder()
    _ACTIVE = rec
    try:
        yield rec
    finally:
        _ACTIVE = previous


def _event(kind: str, tag: str, nbytes: int) -> None:
    assert _ACTIVE is not None
    _ACTIVE._check(_ACTIVE.pending, "right after a release")  # a released buffer died by now
    _ACTIVE.pending.clear()
    _ACTIVE.events.append((kind, tag, nbytes))


def track(tag: str, arr: Any) -> None:
    """Lifetime control only (no bytes): watch a host view of a dense buffer."""
    if _ACTIVE is not None:
        _ACTIVE.watch(tag, arr)


def alloc_zeros(tag: str, shape: tuple[int, ...], dtype: DTypeLike) -> NDArray[Any]:
    """``numpy.zeros`` of a payload array, recorded as an allocation of its ``nbytes``."""
    arr = np.zeros(shape, dtype=dtype)
    if _ACTIVE is not None:
        _event("alloc", tag, int(arr.nbytes))
        if tag in LIFETIME_TAGS:
            _ACTIVE.watch(tag, arr)
    return arr


def alloc_device_zeros(tag: str, shape: tuple[int, ...], dtype: Any, device: str) -> Any:
    """``warp.zeros`` of a payload array on ``device`` (``dtype`` a Warp scalar type), recorded as
    an allocation of its byte size (V3-007 S3: the Warp driver's device payload)."""
    import warp as wp

    arr = wp.zeros(shape, dtype=dtype, device=device)
    if _ACTIVE is not None:
        _event("alloc", tag, int(arr.capacity))
        if tag in LIFETIME_TAGS:
            _ACTIVE.watch(tag, arr)  # the wrapper object; device memory cannot be observed
    return arr


def note_alloc(tag: str, arr: Any) -> None:
    """Record an allocation made by a library call (a CUDA ``numpy()`` host copy)."""
    if _ACTIVE is not None:
        _event("alloc", tag, _nbytes(arr))
        if tag in LIFETIME_TAGS:
            _ACTIVE.watch(tag, arr)


def _nbytes(arr: Any) -> int:
    n = getattr(arr, "nbytes", None)
    return int(arr.capacity if n is None else n)  # a Warp array has ``capacity`` (bytes), no nbytes


def release(tag: str, arr: Any) -> None:
    """Announce that the caller drops the payload array ``arr`` now (recorded with its nbytes;
    ``arr`` is a ``numpy`` or a Warp array)."""
    if _ACTIVE is not None:
        _event("release", tag, _nbytes(arr))
        if tag in LIFETIME_TAGS:
            _ACTIVE.pending.append((tag, weakref.ref(arr)))  # dead by the next event

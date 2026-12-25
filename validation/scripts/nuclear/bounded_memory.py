"""Bounded-memory helpers for validation steps over large host partials (stdlib only).

A-13 clarification 9 (e), (g): any bind, combine, seal or rebuild step over host partials processes
one unit at a time, prints one progress line per unit, refuses when the process peak (``VmHWM`` of
``/proc/self/status``) exceeds a budget, and may run under a soft ``RLIMIT_AS`` so that an overshoot
is a ``MemoryError`` (a refusal) instead of an out-of-memory kill.  No numpy, no ionmc import.
"""

from __future__ import annotations

import contextlib
import gc
import resource
import sys
import time
from collections.abc import Callable, Iterator, Sequence
from typing import TextIO, TypeVar

GIB = 1 << 30
T = TypeVar("T")
R = TypeVar("R")
_STATUS_KEYS = ("VmRSS", "VmHWM", "VmSize", "VmPeak")


class BudgetExceeded(RuntimeError):
    """The process peak memory exceeded the budget (the caller refuses; nothing is written)."""


def read_status(text: str | None = None) -> dict[str, int]:
    """Bytes of ``VmRSS``, ``VmHWM``, ``VmSize`` and ``VmPeak`` (``/proc/self/status`` is in kB).
    ``text`` is injectable for tests; a missing ``/proc`` raises ``OSError`` (the budget cannot be
    enforced, so callers refuse)."""
    if text is None:
        with open("/proc/self/status", encoding="ascii") as fh:
            text = fh.read()
    out: dict[str, int] = {}
    for line in text.splitlines():
        key, _, rest = line.partition(":")
        if key in _STATUS_KEYS:
            out[key] = int(rest.split()[0]) * 1024
    missing = [k for k in _STATUS_KEYS if k not in out]
    if missing:
        raise OSError(f"/proc/self/status lacks {missing}")
    return out


def mem_available(text: str | None = None) -> int:
    """``MemAvailable`` of ``/proc/meminfo`` in bytes (``OSError`` when unreadable)."""
    if text is None:
        with open("/proc/meminfo", encoding="ascii") as fh:
            text = fh.read()
    for line in text.splitlines():
        key, _, rest = line.partition(":")
        if key == "MemAvailable":
            return int(rest.split()[0]) * 1024
    raise OSError("/proc/meminfo has no MemAvailable")


def reset_peak() -> bool:
    """Reset ``VmHWM`` to the current RSS (write ``5`` to ``/proc/self/clear_refs``); best effort."""
    try:
        with open("/proc/self/clear_refs", "w", encoding="ascii") as fh:
            fh.write("5")
    except OSError:
        return False
    return True


@contextlib.contextmanager
def address_space_limit(limit: int) -> Iterator[int]:
    """Soft ``RLIMIT_AS`` = ``min(limit, hard)`` inside the block; the previous soft value is
    restored in ``finally``; the hard limit is never raised.  Yields the soft limit applied."""
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    new = limit if hard == resource.RLIM_INFINITY else min(limit, hard)
    if soft != resource.RLIM_INFINITY:
        new = min(new, soft)  # never loosen an existing, stricter soft limit
    resource.setrlimit(resource.RLIMIT_AS, (new, hard))
    try:
        yield new
    finally:
        resource.setrlimit(resource.RLIMIT_AS, (soft, hard))


def _hms(seconds: float) -> str:
    s = int(round(seconds))
    return f"{s // 3600}h{s % 3600 // 60:02d}m{s % 60:02d}s" if s >= 3600 else f"{s // 60}m{s % 60:02d}s"


class Monitor:
    """One progress line per unit; ``done`` raises ``BudgetExceeded`` when ``VmHWM`` > ``budget``
    (``VmHWM`` is cumulative unless ``reset_peak`` worked, so the check is conservative)."""

    def __init__(self, label: str, n: int, budget: int, *, out: TextIO | None = None,
                 status: Callable[[], dict[str, int]] | None = None,
                 clock: Callable[[], float] = time.monotonic) -> None:  # fmt: skip
        self.label, self.n, self.budget = label, n, budget
        self.out = out
        self._status = status
        self._clock = clock
        self.peak = 0
        self.reset_ok = False
        self._t0 = clock()
        self._u0 = self._t0

    def _read(self) -> dict[str, int]:
        return self._status() if self._status is not None else read_status()

    def start_unit(self) -> None:
        self.reset_ok = reset_peak()
        self._u0 = self._clock()

    def done(self, i: int, name: str) -> dict[str, float]:
        gc.collect()
        st = self._read()
        now = self._clock()
        hwm = st["VmHWM"]
        self.peak = max(self.peak, hwm)
        width = len(str(self.n))
        print(f"[{self.label} {i:0{width}d}/{self.n}] {name} rss {st['VmRSS'] / GIB:.2f} GiB "
              f"unit-peak {hwm / GIB:.2f} GiB peak {self.peak / GIB:.2f} GiB "
              f"budget {self.budget / GIB:.2f} GiB unit {now - self._u0:.1f} s "
              f"total {_hms(now - self._t0)}", file=self.out if self.out is not None else sys.stderr,
              flush=True)  # fmt: skip
        if hwm > self.budget:
            raise BudgetExceeded(f"{name}: VmHWM {hwm / GIB:.2f} GiB exceeds the budget "
                                 f"{self.budget / GIB:.2f} GiB")  # fmt: skip
        return {"rss": float(st["VmRSS"]), "unit_peak": float(hwm), "peak": float(self.peak),
                "unit_seconds": now - self._u0, "total_seconds": now - self._t0}  # fmt: skip


def sequential(items: Sequence[T], work: Callable[[T], R], mon: Monitor,
               name: Callable[[T], str] = str) -> list[R]:  # fmt: skip
    """``work`` over ``items`` in order, one at a time; ``mon.start_unit`` before and ``mon.done``
    (gc, progress line, budget check) after each; returns the compact results only."""
    out: list[R] = []
    for i, item in enumerate(items, 1):
        mon.start_unit()
        out.append(work(item))
        mon.done(i, name(item))
    return out

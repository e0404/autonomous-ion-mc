"""``validation/scripts/nuclear/bounded_memory.py`` (A-13 clarification 9 (e), (g)): status parsing,
the progress line, the budget, sequential order and the address-space limit.
Not a clinical claim."""

from __future__ import annotations

import importlib.util
import io
import resource
import subprocess
import sys
from pathlib import Path

import pytest

PATH = (
    Path(__file__).resolve().parents[2] / "validation" / "scripts" / "nuclear" / "bounded_memory.py"
)
spec = importlib.util.spec_from_file_location("bounded_memory_t", PATH)
assert spec is not None and spec.loader is not None
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
GIB = M.GIB

STATUS = (
    "Name:\tpython\nVmPeak:\t 4000000 kB\nVmSize:\t 3000000 kB\n"
    "VmHWM:\t 2000000 kB\nVmRSS:\t 1000000 kB\n"
)


def test_read_status_and_mem_available_parse() -> None:
    st = M.read_status(STATUS)
    assert st == {"VmRSS": 1000000 * 1024, "VmHWM": 2000000 * 1024, "VmSize": 3000000 * 1024,
                  "VmPeak": 4000000 * 1024}  # fmt: skip
    assert M.mem_available("MemTotal: 5 kB\nMemAvailable:   2048 kB\n") == 2048 * 1024
    with pytest.raises(OSError):
        M.read_status("Name:\tx\n")
    with pytest.raises(OSError):
        M.mem_available("MemTotal: 5 kB\n")
    assert M.read_status()["VmRSS"] > 0


def _mon(hwm: list[int], budget: int = 20 * GIB) -> tuple[object, io.StringIO]:
    out = io.StringIO()
    it = iter(hwm)
    clock = iter(float(x) for x in range(0, 1000, 10))

    def status() -> dict[str, int]:
        h = next(it)
        return {"VmRSS": 3 * GIB, "VmHWM": h, "VmSize": h, "VmPeak": h}

    return M.Monitor(
        "seal-bind", 28, budget, out=out, status=status, clock=lambda: next(clock)
    ), out


def test_monitor_line_format_and_budget() -> None:
    mon, out = _mon([GIB * 17, GIB * 21])
    mon.start_unit()
    mon.done(7, "c3-case24-B")
    line = out.getvalue().strip()
    assert line.startswith("[seal-bind 07/28] c3-case24-B rss 3.00 GiB unit-peak 17.00 GiB "
                           "peak 17.00 GiB budget 20.00 GiB unit ")  # fmt: skip
    assert " total " in line
    mon.start_unit()
    with pytest.raises(M.BudgetExceeded):
        mon.done(8, "next")
    assert "[seal-bind 08/28]" in out.getvalue()  # the line is printed before the refusal


def test_sequential_order_gc_and_budget() -> None:
    mon, out = _mon([GIB, GIB, GIB])
    seen: list[int] = []
    res = M.sequential([3, 1, 2], lambda x: (seen.append(x), x * 2)[1], mon, name=lambda x: f"u{x}")
    assert seen == [3, 1, 2] and res == [6, 2, 4]
    assert [ln.split()[2] for ln in out.getvalue().splitlines()] == ["u3", "u1", "u2"]
    mon2, _ = _mon([GIB, 30 * GIB, GIB])
    done: list[int] = []
    with pytest.raises(M.BudgetExceeded):
        M.sequential([1, 2, 3], lambda x: done.append(x), mon2)
    assert done == [1, 2]  # stops after the unit that exceeded the budget


def test_address_space_limit_restores_and_never_raises_hard() -> None:
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    with M.address_space_limit(1 << 45) as lim:
        assert resource.getrlimit(resource.RLIMIT_AS)[0] == lim
    assert resource.getrlimit(resource.RLIMIT_AS) == (soft, hard)
    with pytest.raises(RuntimeError), M.address_space_limit(1 << 45):
        raise RuntimeError("x")
    assert resource.getrlimit(resource.RLIMIT_AS) == (soft, hard)
    code = (
        "import importlib.util, resource, sys\n"
        f"s = importlib.util.spec_from_file_location('m', {str(PATH)!r})\n"
        "m = importlib.util.module_from_spec(s)\n"
        "s.loader.exec_module(m)\n"
        "resource.setrlimit(resource.RLIMIT_AS, (1 << 40, 1 << 40))\n"
        "with m.address_space_limit(1 << 45) as lim:\n"
        "    print(lim, resource.getrlimit(resource.RLIMIT_AS))\n"
        "print(resource.getrlimit(resource.RLIMIT_AS))\n"
    )
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    first, second = r.stdout.strip().splitlines()
    assert first.startswith(str(1 << 40)) and second == f"({1 << 40}, {1 << 40})"

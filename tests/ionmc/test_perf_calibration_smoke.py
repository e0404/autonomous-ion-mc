"""CI-safe tests of the perf_calibration.py --smoke option (no transport, no tables, no host)."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pytest

REPO = Path(__file__).resolve().parents[2]


def _pc() -> Any:
    name = "perfcal_smoke_under_test"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(
        name, REPO / "benchmarks/transport/perf_calibration.py"
    )
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def test_perfcal_smoke_point_caps_and_leaves_frozen_data() -> None:
    pc = _pc()
    before = repr(pc.JOBS)
    for j, pts in pc.JOBS.items():
        for pt in pts:
            if j in (0, 1):
                continue
            s = pc.smoke_point(pt)
            assert (
                isinstance(s.n, int)
                and s.n <= max(40, pt.nbeamlets)
                and s.n % max(pt.nbeamlets, 1) == 0
            )
            assert s.n_batches == 2 and s.budget == "33"
            assert s.grid_mm in (None, 4.0)
            assert len({k for _, k in s.runs}) == len(s.runs)
    assert repr(pc.JOBS) == before


def test_perfcal_summarize_refuses_smoke_records(tmp_path: Path) -> None:
    pc = _pc()
    (tmp_path / "J2-smoke-p0.json").write_text(
        json.dumps({"job": "J2", "smoke": True, "status": "FAILED-SMOKE"})
    )
    with pytest.raises(SystemExit, match="smoke"):
        pc.summarize(tmp_path, {}, None)


def test_perfcal_frozen_batches_have_no_fallback_in_stubbed_validate() -> None:
    pc = _pc()
    seen: list[int] = []

    def refusing(n: int, b: int, budget: int | None) -> dict[str, Any]:
        seen.append(b)
        msg = "per-batch accumulators need 99999999999 bytes"
        return {
            "accepted": False,
            "class": "UnsupportedCombinationError",
            "message": msg,
            "accumulator_bytes": 99999999999,
        }

    pt = pc.JOBS[2][0]  # CF-DL 2 mm, N = 1000, frozen n_batches = 20
    r = pc.runnable(pt, refusing, None, 1e9, 1e9)
    assert not r["runnable"] and set(seen) == {pt.n_batches} and r["refusal"]["rule"] == "b"
    for j in (2, 3, 6, 7, 8):  # every cell with a stated n_batches is tried at that value only
        for q in pc.JOBS[j]:
            if isinstance(q.n, int) and isinstance(q.n_batches, int):
                seen.clear()
                pc.runnable(q, refusing, None, 1e9, 1e9)
                assert set(seen) == {q.n_batches}, (j, q.p)


def test_perfcal_j0_coverage_cells_are_seedless_and_expected_to_refuse() -> None:
    pc = _pc()
    assert [(p.n, p.n_batches) for p in pc.J0_COVERAGE] == [(1000, 2), (1000, 10)]
    assert not any(e["job"] == "J0" for e in pc.planned_ledger()["entries"])
    # J0 cell statuses: VALIDATE_OK (accepted) / NOT_RUNNABLE (refused); never RECORDED
    assert "VALIDATE_OK" in pc.STATUS_WORDS

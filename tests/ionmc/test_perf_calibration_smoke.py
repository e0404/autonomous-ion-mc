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

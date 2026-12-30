"""The CI test partition is deterministic, disjoint and complete."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "infrastructure" / "ci" / "partition_tests.py"
_spec = importlib.util.spec_from_file_location("partition_tests", SCRIPT)
assert _spec is not None and _spec.loader is not None
PT = importlib.util.module_from_spec(_spec)
sys.modules["partition_tests"] = PT
_spec.loader.exec_module(PT)


def test_partition_complete_disjoint_deterministic_n3() -> None:
    found = {p for pat in ("test_*.py", "*_test.py") for p in (ROOT / "tests").rglob(pat)}
    expected = sorted(p.relative_to(ROOT).as_posix() for p in found)
    parts = [PT.shard_files(3, i) for i in range(3)]
    flat = [f for p in parts for f in p]
    assert sorted(flat) == expected
    assert len(flat) == len(set(flat))
    assert all(parts)
    assert parts == [PT.shard_files(3, i) for i in range(3)]
    for f in PT.HEAVY_FILES:
        assert f in expected


def test_collect_files_matches_both_pytest_patterns(tmp_path: Path) -> None:
    for rel in ("a/test_one.py", "a/two_test.py", "b/test_three_test.py", "b/helper.py"):
        path = tmp_path / "tests" / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
    files = PT.collect_files(tmp_path)
    assert files == ["tests/a/test_one.py", "tests/a/two_test.py", "tests/b/test_three_test.py"]
    flat = [f for part in PT.partition(files, 2) for f in part]
    assert sorted(flat) == files


def test_heavy_files_are_spread() -> None:
    parts = [set(PT.shard_files(3, i)) for i in range(3)]
    assert all(len(p & set(PT.HEAVY_FILES)) == 2 for p in parts)


@pytest.mark.parametrize(("shards", "index"), [(0, 0), (-1, 0), (3, 3), (3, -1)])
def test_invalid_arguments_refused(shards: int, index: int) -> None:
    with pytest.raises(ValueError):
        PT.shard_files(shards, index)
    r = subprocess.run(
        [sys.executable, str(SCRIPT), "--shards", str(shards), "--index", str(index)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r.returncode != 0


def test_cli_prints_shard() -> None:
    r = subprocess.run(
        [sys.executable, str(SCRIPT), "--shards", "3", "--index", "1"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert r.stdout.split() == PT.shard_files(3, 1)

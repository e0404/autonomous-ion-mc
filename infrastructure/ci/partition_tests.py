"""Deterministic partition of the test files into CI shards (stdlib only).

``python infrastructure/ci/partition_tests.py --shards N --index i`` prints the test files of
shard ``i`` (one POSIX path per line, relative to the repository root). The partition is disjoint
and complete over ``tests/**/test_*.py`` and ``tests/**/*_test.py`` (pytest's default
``python_files``): files are assigned longest-weight-first (ties by name) to the currently lightest
shard (ties by index), with a static weight table for the known heavy files (everything else has
weight 1).
"""

from __future__ import annotations

import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HEAVY_WEIGHT = 10
HEAVY_FILES = (
    "tests/ionmc/test_v3_009_contract.py",
    "tests/ionmc/test_v3_009_ion_transport.py",
    "tests/ionmc/test_v3_007_beamlets.py",
    "tests/ionmc/test_v3_009_let.py",
    "tests/ionmc/test_tables_determinism.py",
    "tests/ionmc/test_scoring_transport.py",
)


def collect_files(root: Path = ROOT) -> list[str]:
    """Every ``test_*.py`` or ``*_test.py`` below ``root/tests``, sorted, as POSIX paths."""
    found = {p for pat in ("test_*.py", "*_test.py") for p in (root / "tests").rglob(pat)}
    return sorted(p.relative_to(root).as_posix() for p in found)


def partition(files: list[str], shards: int) -> list[list[str]]:
    """Greedy longest-first assignment into ``shards`` lists (each sorted)."""
    if shards < 1:
        raise ValueError(f"shards must be >= 1, got {shards}")
    heavy = set(HEAVY_FILES)
    order = sorted(files, key=lambda f: (-(HEAVY_WEIGHT if f in heavy else 1), f))
    loads = [0] * shards
    out: list[list[str]] = [[] for _ in range(shards)]
    for f in order:
        i = min(range(shards), key=lambda k: (loads[k], k))
        loads[i] += HEAVY_WEIGHT if f in heavy else 1
        out[i].append(f)
    return [sorted(s) for s in out]


def shard_files(shards: int, index: int, root: Path = ROOT) -> list[str]:
    if shards < 1:
        raise ValueError(f"shards must be >= 1, got {shards}")
    if not 0 <= index < shards:
        raise ValueError(f"index must be in [0, {shards}), got {index}")
    return partition(collect_files(root), shards)[index]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--shards", type=int, required=True)
    ap.add_argument("--index", type=int, required=True)
    args = ap.parse_args()
    try:
        files = shard_files(args.shards, args.index)
    except ValueError as exc:
        ap.error(str(exc))
    print("\n".join(files))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

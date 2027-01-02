"""QUAL-6 reproduction record for D3(a) (plan A-11 clarification 2).

Recomputes ``validation/results/nuclear/v3-009/qual6-attempt-3.json`` from the working tree with the
committed reproducer ``qual6_reproduce.build_record`` and reports the maximum absolute relative deviation
over every numeric field against the tolerance 1e-9.  Reproducibility only: no grading, no model-vs-data
value.  Not a clinical claim.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[3]
RESULTS = REPO / "validation/results/nuclear/v3-009"
REFERENCE = RESULTS / "qual6-attempt-3.json"
TOLERANCE = 1e-9
SKIP_KEYS = ("computed_at_head", "src_ionmc_tree", "module_sha256", "ion_xs_sha256")


def _walk(a: Any, b: Any, path: str, out: list[tuple[str, float]]) -> None:
    if isinstance(a, dict):
        if not isinstance(b, dict) or set(a) != set(b):
            raise ValueError(f"key set differs at {path!r}")
        for k in a:
            _walk(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list):
        if not isinstance(b, list) or len(a) != len(b):
            raise ValueError(f"length differs at {path!r}")
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            _walk(x, y, f"{path}[{i}]", out)
    elif isinstance(a, bool) or a is None or isinstance(a, str):
        if a != b:
            raise ValueError(f"value differs at {path!r}: {a!r} != {b!r}")
    else:
        fa, fb = float(a), float(b)
        out.append((path, abs(fa - fb) / max(abs(fb), 1.0)))


def max_abs_relative_deviation(fresh: dict[str, Any], rec: dict[str, Any]) -> tuple[float, str]:
    out: list[tuple[str, float]] = []
    _walk(
        {k: v for k, v in fresh.items() if k not in SKIP_KEYS},
        {k: v for k, v in rec.items() if k not in SKIP_KEYS},
        "",
        out,
    )
    path, dev = max(out, key=lambda t: t[1])
    return dev, path


def _head() -> str:
    return subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO, check=True, capture_output=True, text=True
    ).stdout.strip()


def build(ame_table: dict[Any, Any]) -> dict[str, Any]:
    sys.path.insert(0, str(RESULTS))
    try:
        import qual6_reproduce as q  # type: ignore[import-not-found]
    finally:
        sys.path.remove(str(RESULTS))
    rec = json.loads(REFERENCE.read_text())
    fresh = q.build_record(ame_table)
    dev, where = max_abs_relative_deviation(fresh, rec)
    return {
        "schema": "ionmc-v3009-b2-qual6-reproduction-1",
        "reference_file": str(REFERENCE.relative_to(REPO)),
        "reference_sha256": hashlib.sha256(REFERENCE.read_bytes()).hexdigest(),
        "code_sha": _head(),
        "module_sha256_working_tree": hashlib.sha256(
            (REPO / "src/ionmc/nuclear/ion_partition.py").read_bytes()
        ).hexdigest(),
        "module_sha256_recorded": rec["module_sha256"],
        "max_abs_deviation": dev,
        "max_abs_deviation_field": where,
        "tolerance": TOLERANCE,
        "reproduced": bool(dev <= TOLERANCE),
        "verdict_recorded": rec["verdict"],
        "note": "reproducibility only; QUAL-6 is a recorded FAIL (A-2), never re-graded",
        "not_a_clinical_claim": True,
    }


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(prog="v3009_qual6_reproduce")
    ap.add_argument("--out", default=str(RESULTS / "b2/data/qual6-reproduction.json"))
    ns = ap.parse_args(argv)
    from ionmc.data import ame, cache

    path = cache.verify("ame2020-mass", cache.resolve_cache_dir())
    table = ame.load_ame2020(Path(path).read_text())
    rec = build(table)
    Path(ns.out).write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: rec[k] for k in ("max_abs_deviation", "reproduced", "code_sha")}))
    return 0 if rec["reproduced"] else 3


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

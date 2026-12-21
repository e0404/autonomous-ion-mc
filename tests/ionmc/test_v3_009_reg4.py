"""V3-009 REG-4 row (S7a): no bundles, partials or sample arrays in Git; the V3-009 result
summaries hold aggregates only.  Modelled on test_v3_006_results (REG-4/REG-5).  Not a clinical
claim."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "validation/results/nuclear/v3-009"
MAX_BYTES = 2_000_000
MAX_ARRAY = 10_000
# A-14 clarification 4: the EXFOR O2170 transcription set (E1.json and its two blind reader copies
# under b2-a14/data/) is a verbatim data record, not a summary; its per-file cap is 4 MB.
DATA_DIR = "b2-a14/data/"
DATA_MAX_BYTES = 4_000_000


def _tracked() -> list[str]:
    out = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True)
    return out.stdout.splitlines()


def test_no_arrays_bundles_or_partials_tracked() -> None:
    bad = [
        f for f in _tracked()
        if f.endswith((".npz", ".npy")) or f.startswith(".ionmc-cache/")
        or "v3009-partials" in f or "/partials/" in f or f.endswith(".ionmcbundle")
    ]  # fmt: skip
    # the pre-existing small test fixtures of earlier tasks are not V3-009 evidence
    bad = [f for f in bad if "v3-009" in f or f.startswith(".ionmc-cache/") or "v3009" in f]
    assert bad == []


def _longest(o: Any) -> int:
    if isinstance(o, list):
        return max([len(o), *(_longest(x) for x in o)], default=0)
    if isinstance(o, dict):
        return max((_longest(v) for v in o.values()), default=0)
    return 0


def test_v3_009_json_summaries_are_aggregates() -> None:
    files = sorted(RESULTS.rglob("*.json"))  # recursive: topas/, topas/runs/, grading/ ...
    assert files
    for f in files:
        rel = f.relative_to(RESULTS).as_posix()
        cap = DATA_MAX_BYTES if rel.startswith(DATA_DIR) else MAX_BYTES
        assert f.stat().st_size <= cap, rel
        assert _longest(json.loads(f.read_text())) <= MAX_ARRAY, rel

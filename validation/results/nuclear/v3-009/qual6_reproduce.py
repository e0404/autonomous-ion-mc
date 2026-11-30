"""Reproduce the CURRENT module's QUAL-6 record (qual6-attempt-3.json): NUCFRG2-type model vs the
TP-3533 printed NUCFRG2 column, no N_R; prints JSON.  Reads the AME2020 file from IONMC_CACHE_DIR.

Attempt history: attempt 1 (never committed module: shift-to-A_F-1 unbound rule, mean-E_x), 5/12;
attempt 2 (commit 793cf8df: after-split unbound rule, mean-E_x), 4/12, superseded; attempt 3
(S2b fix 1: branch-wise E_x, eq.(23)), this script.  Not a clinical claim.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

from ionmc.data import ame, cache
from ionmc.nuclear.ion_partition import nucfrg2_channels

CASES = [
    ((6, 12), (6, 12), 250.0, (6, 11), 56.19),
    ((6, 12), (6, 12), 250.0, (5, 10), 57.46),
    ((6, 12), (6, 12), 250.0, (4, 7), 20.37),
    ((6, 12), (6, 12), 250.0, (3, 6), 30.80),
    ((6, 12), (6, 12), 403.0, 5, 114.62),
    ((6, 12), (6, 12), 403.0, 4, 40.79),
    ((6, 12), (6, 12), 418.0, 5, 114.50),
    ((5, 11), (6, 12), 326.0, 4, 99.31),
    ((8, 16), (6, 12), 441.0, 7, 133.8),
    ((8, 16), (6, 12), 441.0, 6, 111.3),
    ((8, 16), (6, 12), 491.0, 5, 75.5),
    ((8, 16), (6, 12), 491.0, 4, 32.8),
]


REPO = Path(__file__).resolve().parents[4]
GATE = "every one of the 12 values within 10 % relative -> PASS; otherwise FAIL"
REPRODUCTION = (
    "verified at the committing HEAD by "
    "tests/ionmc/test_v3_009_ion_partition.py::test_qual6_attempt3_record_reproducible "
    "(the test recomputes every field below from the committed code)"
)


def load_ame() -> dict:
    path = cache.verify("ame2020-mass", cache.resolve_cache_dir())
    return ame.load_ame2020(Path(path).read_text())


def _git(*args: str) -> str:
    return subprocess.run(
        ["git", *args], cwd=REPO, check=True, capture_output=True, text=True
    ).stdout.strip()


def _provenance() -> tuple[str, str]:
    """(HEAD sha, tree id of src/ionmc at HEAD); refuses to run on a dirty src/ionmc."""
    if _git("status", "--porcelain", "--", "src/ionmc"):
        raise SystemExit("refusing to run: src/ionmc has uncommitted changes (commit first)")
    return _git("rev-parse", "HEAD"), _git("rev-parse", "HEAD:src/ionmc")


def _sha(rel: str) -> str:
    return hashlib.sha256((REPO / rel).read_bytes()).hexdigest()


def rows(table: dict) -> list[dict]:
    out = []
    for proj, targ, e, q, printed in CASES:
        c = nucfrg2_channels(*proj, *targ, e, ame=table)
        if isinstance(q, tuple):
            sel = (c.za[:, 0] == q[0]) & (c.za[:, 1] == q[1])
        else:
            sel = c.za[:, 0] == q
        ours = float(c.sigma_mb[sel].sum())
        rel = ours / printed - 1.0
        out.append(
            {
                "projectile": list(proj),
                "target": list(targ),
                "e_mev_per_u": e,
                "quantity": list(q) if isinstance(q, tuple) else f"Z={q}",
                "ours_mb": ours,
                "printed_mb": printed,
                "rel_diff": rel,
                "pass_10pct": abs(rel) <= 0.10,
            }
        )
    return out


def build_record(table: dict) -> dict:
    """The complete attempt-3 document (recomputed from the committed code)."""
    r = rows(table)
    c = nucfrg2_channels(6, 12, 6, 12, 250.0, ame=table)
    n_pass = sum(x["pass_10pct"] for x in r)

    def tot(z: int, a: int) -> float:
        return float(c.sigma_mb[(c.za[:, 0] == z) & (c.za[:, 1] == a)].sum())

    ks = range(1, 9)
    head, tree = _provenance()
    man = cache.read_manifest("ame2020-mass", cache.resolve_cache_dir())
    return {
        "date": "2026-11-30",
        "computed_at_head": head,
        "src_ionmc_tree": tree,
        "module_sha256": _sha("src/ionmc/nuclear/ion_partition.py"),
        "ion_xs_sha256": _sha("src/ionmc/nuclear/ion_xs.py"),
        "ame2020_source": {"id": "ame2020-mass", "sha256": man["sha256"]},
        "reproduction": REPRODUCTION,
        "gate": GATE,
        "verdict": "PASS" if n_pass == len(r) else "FAIL",
        "n_pass": n_pass,
        "cases": r,
        "diagnostics": {
            "12C+C_250_sigma_DeltaA_mb": {
                "average": {str(k): c.sigma_da_mb.get(k, 0.0) for k in ks},
                "E_x=E'_x": {str(k): c.sigma_da_branches_mb["ex"].get(k, 0.0) for k in ks},
                "E_x=0": {str(k): c.sigma_da_branches_mb["zero"].get(k, 0.0) for k in ks},
            },
            "11C_mb": tot(6, 11),
            "11B_mb": tot(5, 11),
            "dropped_sigma_mb": c.dropped_sigma_mb,
            "sigma_abs_tripathi_mb": c.sigma_abs_mb,
            "sum_A_sigma_mb": c.sum_a_sigma_mb,
            "n_r": c.n_r,
        },
        "statement": "Not a clinical claim.",
    }


if __name__ == "__main__":
    json.dump(build_record(load_ame()), sys.stdout, indent=1)
    print()

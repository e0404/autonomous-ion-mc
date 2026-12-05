"""LET-3 regression fixture of V3-009 (decision 0047, S6b step 0): nuclear-off ion LET.

A regression guard produced by the code under test, NOT an independent reference.  It records the
LET quantities (``let_t``, ``let_d``, ``let_d_eps``, tally group ``dose``) of EM-only ion runs
(``nuclear=False``, ``bethe-ionmc-v2``, python backend, straggling on, MCS off) before the S6b
mixed-field LET change, so that the nuclear-off ion LET of any later tree can be compared bitwise
(LET-3: a nuclear-off ion run does not change when the ion + nuclear LET is added).  It needs no
data and no nuclear table.

Seeds come from the rehearsal window 20905000-20906999 of the ``frag9`` family rules (plan
v3-009-acceptance, section C; non-evidence).  ``python let3_fixture.py`` refuses to run on a dirty
``src/ionmc`` and writes ``let3-fixture.json`` next to this script with ``computed_at_head``,
``src_ionmc_tree`` and ``bound_sha256`` of every file in ``BOUND_MODULES``.  After S6b edits the
LET modules the working-tree hashes differ BY DESIGN; the CI test recomputes the cases bitwise,
the LV-tier test checks the bound commit.  Not a clinical claim.
"""

from __future__ import annotations

import dataclasses
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
OUT = HERE / "let3-fixture.json"
BOUND_MODULES = (
    "src/ionmc/transport/reference.py",
    "src/ionmc/transport/scoring_ref.py",
    "src/ionmc/transport/channels.py",
    "src/ionmc/transport/tally.py",
    "src/ionmc/transport/tables.py",
    "src/ionmc/scoring.py",
    "src/ionmc/config.py",
    "src/ionmc/simulation.py",
    "src/ionmc/species.py",
    "src/ionmc/physics/stopping_models.py",
    "tests/ionmc/_v3_009_world.py",  # make_config only (no table is built or patched)
)
"""Every file the fixture depends on; the sha256 of each is stored in ``bound_sha256``.  The
generator itself is not listed: it is committed AFTER the head it records (records-only commit)."""
QUANTITIES = ("let_t", "let_d", "let_d_eps")
# (registry species, E/u in MeV, N histories, seed in the rehearsal window 20905000-20906999)
CASES = (
    ("alpha", 150.0, 48, 20905001),
    ("carbon12", 200.0, 48, 20905002),
    ("oxygen16", 200.0, 48, 20905003),
)
NOTE = (
    "Regression guard produced by the code under test, not an independent reference. Nuclear-off "
    "ion LET (LET-3) of the S6a head; the CI test recomputes the cases bitwise."
)


def _world() -> Any:
    name = "v3009_world"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, REPO / "tests/ionmc/_v3_009_world.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _digest(a: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def run_case(proj: str, e_per_u: float, n: int, seed: int) -> dict[str, Any]:
    """One nuclear-off ion run; the digests and a few sampled values of the LET channel arrays."""
    from ionmc.scoring import TallyRequest
    from ionmc.simulation import Simulation

    w = _world()
    c = w.make_config(proj, e_per_u, n=n, nuclear=False, seed=seed)
    c = dataclasses.replace(c, tallies=tuple(TallyRequest(q, "dose", q) for q in QUANTITIES))
    res = Simulation(c).run()
    qs = res.grids[0].quantities
    out: dict[str, Any] = {
        "projectile": proj,
        "e_per_u_mev": e_per_u,
        "n_histories": n,
        "seed": seed,
        "quantities": {},
    }
    for q in QUANTITIES:
        mean, std = np.asarray(qs[q].mean), np.asarray(qs[q].std)
        mask = np.asarray(qs[q].defined_mask)
        nz = np.flatnonzero(np.isfinite(mean).ravel() & mask.ravel())
        pick = nz[np.linspace(0, nz.size - 1, min(5, nz.size)).astype(int)] if nz.size else nz
        out["quantities"][q] = {
            "shape": list(mean.shape),
            "mean_sha256": _digest(mean),
            "std_sha256": _digest(std),
            "defined_mask_sha256": _digest(mask),
            "n_defined": int(mask.sum()),
            "samples": [{"flat_index": int(i), "mean": float(mean.ravel()[i])} for i in pick],
        }
    for k in ("edep_excluded_from_let",):  # the automatic exclusion channel (LET-4)
        out["quantities"][k] = {"mean_sha256": _digest(np.asarray(qs[k].mean))}
    return out


def compute_cases() -> list[dict[str, Any]]:
    return [run_case(*c) for c in CASES]


def _git(*args: str) -> str:
    return subprocess.run(
        ["git", *args], cwd=REPO, check=True, capture_output=True, text=True
    ).stdout.strip()


def bound_hashes() -> dict[str, str]:
    return {r: hashlib.sha256((REPO / r).read_bytes()).hexdigest() for r in BOUND_MODULES}


def provenance() -> dict[str, Any]:
    """HEAD sha, ``src/ionmc`` tree id and the sha256 of every bound file; refuses a dirty
    ``src/ionmc`` (the s3a_records.py pattern)."""
    if _git("status", "--porcelain", "--", "src/ionmc"):
        raise SystemExit("refusing to run: src/ionmc has uncommitted changes (commit first)")
    return {
        "computed_at_head": _git("rev-parse", "HEAD"),
        "src_ionmc_tree": _git("rev-parse", "HEAD:src/ionmc"),
        "bound_sha256": bound_hashes(),
    }


def main() -> None:
    prov = provenance()
    rec = {
        "row": "LET-3 regression fixture (V3-009 S6b step 0)",
        "note": NOTE,
        **prov,
        "cases": compute_cases(),
    }
    OUT.write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n")
    print(f"wrote {OUT} at {prov['computed_at_head']}")


if __name__ == "__main__":
    main()

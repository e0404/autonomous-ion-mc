"""Generator of the committed golden 1.1 fixture ``golden/`` (plan V3-007 row PER-3).

Run from the repository root with the project environment::

    python tests/ionmc/data/v3_007/gen_golden.py

It transports a tiny beamlet set (2 beamlets x 8 histories, python backend, float64, a 2 x 2 x 2
influence grid, threshold 0) and stores the resulting ``ionmc.result/1.1`` bundle (``kind =
"influence"``) as ``golden/``: ``result.json``, ``report.md``, ``plots/*.svg`` and
``arrays/<member>.npy`` (one small file per catalogue array). The compressed
``arrays.npz`` is NOT committed: the test assembles it with
``ionmc.results.write_npz`` from the ``.npy`` files (the pattern of V3-006). The bundle is
written with ``zlib_level = 0`` and fixed synthetic code and environment records, so a
regeneration on another machine gives the same bytes. Not a clinical claim.
"""

from __future__ import annotations

import dataclasses
import json
import os
import shutil
import tempfile
import zipfile
from pathlib import Path
from typing import Any

from ionmc import provenance as prov
from ionmc import results
from ionmc.config import InfluenceOptions, PhysicsOptions, RunOptions, SimulationConfig
from ionmc.geometry import BoxPhantom
from ionmc.materials import WATER
from ionmc.physics.projectiles import PROTON
from ionmc.scoring import ScoringGrid
from ionmc.simulation import Result, Simulation
from ionmc.sources import Beamlet, BeamletSet

HERE = Path(__file__).resolve().parent
OUT = HERE / "golden"
TREE_OID = "0123456789abcdef0123456789abcdef01234567"
CODE = {
    "package_tree_oid": TREE_OID,
    "ionmc_version": "0.1.0.dev0",
    "git_commit": None,
    "git_dirty": None,
    "source": "unavailable",
    "status": "unknown",
    "reason": "synthetic golden fixture: not produced by a code version",
}
ENVIRONMENT: dict[str, Any] = {
    "python_version": "3.12.0",
    "platform": "synthetic-golden-fixture",
    "numpy_version": "0",
    "warp_version": None,
    "warp_devices": [],
    "warp_error": None,
}


def config() -> SimulationConfig:
    beams = (
        Beamlet((-1.0, -1.0, -5.0), (0.0, 0.0, 1.0), 20.0, 0.2, 0.5, 8, 1.5, "spot-a"),
        Beamlet((1.0, 1.0, -5.0), (0.0, 0.0, 1.0), 22.0, 0.2, 0.5, 8, None, "spot-b"),
    )
    return SimulationConfig(
        BeamletSet(PROTON, beams),
        BoxPhantom((-2.0, -2.0, 0.0), (4.0, 4.0, 8.0), WATER),
        (ScoringGrid((-2.0, -2.0, 0.0), (2.0, 2.0, 2.0), (2, 2, 2), "dose"),),
        PhysicsOptions(nuclear=False, stopping_model="bethe-ionmc-v1"),
        RunOptions("python", "float64", 11, None, n_batches=4),
        influence=InfluenceOptions("dose", threshold_rel=0.0),
    )


def synthetic_result() -> Result:
    res = Simulation(config()).run()
    env = {
        **ENVIRONMENT,
        "ionmc_version": CODE["ionmc_version"],
        "provenance_snapshot": {"code": dict(CODE), "environment": dict(ENVIRONMENT)},
    }
    return dataclasses.replace(res, environment=env, timings={"total": 0.1})


def build(out: Path = OUT) -> Path:
    """Write the committed golden directory ``out`` (replacing it)."""
    old_oid = prov.package_tree_oid
    prov.package_tree_oid = lambda *a, **k: TREE_OID
    cwd = Path.cwd()
    try:
        with tempfile.TemporaryDirectory() as td:
            res = synthetic_result()
            os.chdir(td)
            bundle = results.save(
                res, "golden", zlib_level=0, schema_version="1.1"
            )  # relative path
            if out.exists():
                shutil.rmtree(out)
            out.mkdir(parents=True)
            for name in ("result.json", "report.md"):
                shutil.copyfile(bundle / name, out / name)
            if (bundle / "plots").is_dir():  # the S6 per-beamlet and grid plots
                shutil.copytree(bundle / "plots", out / "plots")
            (out / "arrays").mkdir()
            with zipfile.ZipFile(bundle / "arrays.npz") as zf:
                for info in zf.infolist():
                    (out / "arrays" / info.filename).write_bytes(zf.read(info))
    finally:
        os.chdir(cwd)
        prov.package_tree_oid = old_oid
    doc: Any = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert doc["run"]["output_path"] == "golden" and doc["schema_version"] == "1.1"
    return out


if __name__ == "__main__":
    print(build())

"""V3-009 S6b: CAP-11 lookup tables of an ion + nuclear run, keyed by species with the Z-key
expansion (expanded before transport, persisted expanded).  Synthetic table (no data
dependency).  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import config as cfg
from ionmc import results
from ionmc.errors import UnsupportedCombinationError
from ionmc.lookup import LookupTable, expand_z_keys, lookup_capable
from ionmc.scoring import TallyRequest
from ionmc.simulation import Simulation
from ionmc.species import producible, species_by_name


def _load() -> Any:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    spec = importlib.util.spec_from_file_location("v3009_world", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_world"] = mod
    spec.loader.exec_module(mod)
    return mod


W = _load()
C12 = species_by_name("carbon12").projectile
NAMES = sorted(n for n, _ in producible(C12, nuclear=True) if lookup_capable(n))
AXIS = [0.0, 100.0, 5000.0, 10000.0]


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


def _table(values: dict[str, float], name: str = "t", **kw: Any) -> LookupTable:
    from ionmc.lookup import resample_uniform

    axis, vals, rec = resample_uniform(
        AXIS, {n: [v] * 4 for n, v in values.items()}, n_points=5, spacing="linear"
    )
    return LookupTable(name, "q", "1", "let_water_kev_um", "linear", axis, vals, "c", "CC0-1.0",
                       "built in the test", True, resampling=rec, **kw)  # fmt: skip


def _run(mp: pytest.MonkeyPatch, world: Any, reqs: tuple[Any, ...], lks: tuple[Any, ...]) -> Any:
    world.patch(mp)
    c = W.make_config("carbon12", 200.0, n=192, seed=20905102)
    c = dataclasses.replace(
        c, tallies=reqs, lookups=lks, run=dataclasses.replace(c.run, n_batches=16)
    )
    return c


def _write_z_file(tmp_path: Path, zs: tuple[int, ...]) -> Path:
    doc = {
        "name": "zt", "quantity": "q", "units": "1", "axis": "let_water_kev_um",
        "axis_spacing": "linear", "axis_values": [0.0, 2500.0, 5000.0, 7500.0, 10000.0],
        "species": {f"Z={z}": [1.0 + 0.1 * z] * 5 for z in zs},
        "citation": "c", "license": "CC0-1.0", "source": "test", "synthetic": True,
    }  # fmt: skip
    p = tmp_path / "zt.json"
    p.write_text(json.dumps(doc))
    return p


def test_z_key_expansion_persisted_expanded(tmp_path: Path) -> None:
    p = _write_z_file(tmp_path, (1, 2, 3, 4, 5, 6))
    with pytest.raises(UnsupportedCombinationError):
        LookupTable.from_file(p)  # Z keys need the producible set
    t = LookupTable.from_file(p, producible_names=NAMES)
    assert set(t.values) == set(NAMES) and not any(k.startswith("Z=") for k in t.values)
    assert t.file_sha256 == hashlib.sha256(p.read_bytes()).hexdigest()
    assert float(t.values["boron10"][0]) == pytest.approx(1.5)  # Z = 5
    prov = t.provenance()
    assert list(t.z_key_expansion["Z=4"]) == sorted(n for n in NAMES if "beryllium" in n)
    assert "Z=4" not in prov["species"] and "z_key_expansion" not in prov  # schema-frozen record
    assert _table({"carbon12": 1.0}).z_key_expansion is None
    with pytest.raises(UnsupportedCombinationError):
        expand_z_keys({"Z=9": [1.0]}, NAMES)
    with pytest.raises(UnsupportedCombinationError):
        expand_z_keys({"Z=6": [1.0], "carbon12": [2.0]}, NAMES)


def test_missing_producible_isotope_refused_before_transport(
    world: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    t = LookupTable.from_file(_write_z_file(tmp_path, (1, 2, 3, 5, 6)), producible_names=NAMES)
    c = _run(monkeypatch, world, (TallyRequest("ls", "dose", "lookup_sum", lookup="zt"),), (t,))
    with pytest.raises(UnsupportedCombinationError, match="beryllium"):
        cfg.validate(c)


def test_subset_table_species_filtered_runs_and_absent_row_refused(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A proton-only table with species=("proton",) runs (the common quantum covers the selected
    rows only, review 686e6852 (2)); a request selecting a species absent from the table is
    refused before transport with an error naming it."""
    tab = _table({"proton": 1.0}, "tp")
    ok = (TallyRequest("p", "dose", "lookup_sum", lookup="tp", species=("proton",)),)
    res = Simulation(_run(monkeypatch, world, ok, (tab,))).run()
    assert np.asarray(res.grids[0].quantities["p"].mean).sum() > 0.0
    bad = (TallyRequest("h", "dose", "lookup_sum", lookup="tp", species=("helium4",)),)
    with pytest.raises(UnsupportedCombinationError, match="helium4"):
        cfg.validate(_run(monkeypatch, world, bad, (tab,)))


def test_lookup_attribution_per_true_species(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    ones, two_p = {n: 1.0 for n in NAMES}, {n: (2.0 if n == "proton" else 1.0) for n in NAMES}
    reqs = (
        TallyRequest("a", "dose", "lookup_sum", lookup="t1"),
        TallyRequest("b", "dose", "lookup_sum", lookup="t2"),
        TallyRequest("ap", "dose", "lookup_sum", lookup="t1", species=("proton",)),
        TallyRequest("bp", "dose", "lookup_sum", lookup="t2", species=("proton",)),
    )
    res = Simulation(
        _run(monkeypatch, world, reqs, (_table(ones, "t1"), _table(two_p, "t2")))
    ).run()
    q = lambda k: np.asarray(res.grids[0].quantities[k].mean)  # noqa: E731
    assert q("ap").sum() > 0.0
    rb = lambda k: res.grids[0].quantities[k].rounding_bound  # noqa: E731
    assert np.all(
        np.abs(q("bp") - 2.0 * q("ap")) <= 1e-12 * q("ap").max() + rb("bp") + 2 * rb("ap")
    )  # the proton row
    other = np.abs((q("b") - q("bp")) - (q("a") - q("ap")))  # other species, different quanta
    assert np.all(other <= rb("a") + rb("ap") + rb("b") + rb("bp") + 1e-12 * q("a").max())


def test_species_blind_table_reproduces_per_species_sum(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    blind = _table({n: 1.3 for n in NAMES}, "blind")
    reqs = [TallyRequest("all", "dose", "lookup_sum", lookup="blind")]
    reqs += [
        TallyRequest(f"s_{n}", "dose", "lookup_sum", lookup="blind", species=(n,)) for n in NAMES
    ]
    res = Simulation(_run(monkeypatch, world, tuple(reqs), (blind,))).run()
    q = lambda k: np.asarray(res.grids[0].quantities[k].mean)  # noqa: E731
    tot, parts = q("all"), sum(q(f"s_{n}") for n in NAMES)
    # ONE common quantum for every species partial of a table (CAP-11): the integer accumulators
    # add exactly, so the species-blind sum reproduces the per-species sum
    assert tot.max() > 0.0
    # integer-exact accumulators; only the float summation of the species means remains (1e-12)
    assert np.max(np.abs(tot - parts)) <= 1e-12 * tot.max()


def test_save_reopen_preserves_request_effective_and_table_hash(
    world: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    t = LookupTable.from_file(_write_z_file(tmp_path, (1, 2, 3, 4, 5, 6)), producible_names=NAMES)
    c = _run(
        monkeypatch,
        world,
        (
            TallyRequest("ls", "dose", "lookup_sum", lookup="zt"),
            TallyRequest("fl", "dose", "fluence"),
            TallyRequest("lt", "dose", "let_t"),
        ),
        (t,),
    )
    res = Simulation(c).run()
    doc = results.load(results.save(res, tmp_path / "bundle")).doc
    lk = doc["provenance"]["data"]["lookups"][0]
    assert lk["content_sha256"] == t.content_sha256 and lk["file_sha256"] == t.file_sha256
    assert set(lk["species"]) == set(NAMES) and "Z=6" not in lk["species"]
    assert len(doc["requested"]["lookups"]) == 1
    # [2026-12-02, V3-009 S6b: lookup Z-key provenance] field: accounting.ion_nuclear.lookup_z_keys
    assert set(doc["provenance"]["data"]["lookups"][0]["species"]) == set(NAMES)
    zk = doc["accounting"]["ion_nuclear"]["lookup_z_keys"]
    assert zk == {"zt": {k: list(v) for k, v in t.z_key_expansion.items()}}
    assert set(zk["zt"]) == {f"Z={z}" for z in range(1, 7)}
    # the report renders the species LET rows of the reopened bundle
    from ionmc.report import regenerate_report

    assert b"Species LET and fluence tallies" in regenerate_report(tmp_path / "bundle")["report.md"]


def test_memory_per_history_rows_tight_budget_twin(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """S6a open point: the per-history python rows over N are counted (old budget refused)."""
    from ionmc.transport.tally import ION_NUCLEAR_TALLY_NAMES, N_FIXED_TALLIES, NUCLEAR_TALLY_NAMES

    reqs = (TallyRequest("f", "dose", "fluence"),)
    c = _run(monkeypatch, world, reqs, ())
    eff = cfg.validate(c)
    plan = eff.channels
    assert plan is not None
    n = int(eff.run.n_histories)
    cols = (
        N_FIXED_TALLIES + 2 * len(c.scoring) + plan.n_residual
        + len(NUCLEAR_TALLY_NAMES) + len(ION_NUCLEAR_TALLY_NAMES)
    )  # fmt: skip
    old = plan.memory_bytes  # without the per-history rows (the old accounting)
    new = old + n * cols * 8
    assert 0 < old < new
    for budget, ok in ((old, False), (new - 1, False), (new, True)):
        cc = dataclasses.replace(c, run=dataclasses.replace(c.run, memory_budget_bytes=budget))
        if ok:
            cfg.validate(cc)
        else:
            with pytest.raises(UnsupportedCombinationError):
                cfg.validate(cc)

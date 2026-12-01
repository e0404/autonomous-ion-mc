"""V3-009 S5a: result schema 1.2 (decision 0047 section 13; rows PER-12, REG-3, CAP-10a part,
CONS-2 persisted part for a pencil run).  Synthetic qualified table of ``_v3_009_world.py`` (no
data or cache dependency).  Not a clinical claim."""

from __future__ import annotations

import copy
import dataclasses
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import _result_schema_1_2 as frozen12
from ionmc import results
from ionmc.errors import UnsupportedCombinationError
from ionmc.results import ResultFormatError, load, save
from ionmc.simulation import Simulation
from ionmc.transport.tally import ION_NUCLEAR_COUNTER_NAMES, ION_NUCLEAR_TALLY_NAMES

DATA = Path(__file__).resolve().parent / "data"


def _load_world() -> Any:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    spec = importlib.util.spec_from_file_location("v3009_world", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_world"] = mod
    spec.loader.exec_module(mod)
    return mod


W = _load_world()


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


@pytest.fixture
def patched(world: Any, monkeypatch: pytest.MonkeyPatch) -> Any:
    world.patch(monkeypatch)
    return world


def _doc(b: Path) -> dict[str, Any]:
    out: dict[str, Any] = json.loads((b / "result.json").read_text(encoding="utf-8"))
    return out


def _mutate(b: Path, fn: Any) -> None:
    d = _doc(b)
    fn(d)
    (b / "result.json").write_bytes(results.canonical_bytes(d))


def _strip_volatile(doc: dict[str, Any]) -> dict[str, Any]:
    d = copy.deepcopy(doc)
    d["run"]["timings"] = None
    d["run"]["output_path"] = None
    d["files"] = None
    return d


@pytest.fixture
def ion_bundle(patched: Any, tmp_path: Path) -> Path:
    res = Simulation(W.make_config(n=16, e_per_u=200.0)).run()
    return save(res, tmp_path / "ionnuc")


def test_per12_keys_are_the_engine_names() -> None:
    assert frozen12.SCHEMA_VERSION == "1.2" and results.WRITTEN_SCHEMA_VERSION == "1.2"
    assert results.KNOWN_VERSIONS == ("1.0", "1.1", "1.2")
    assert frozen12.ION_NUCLEAR_COUNTER_KEYS == ION_NUCLEAR_COUNTER_NAMES
    assert set(frozen12.ION_NUCLEAR_BALANCE_KEYS) <= set(ION_NUCLEAR_TALLY_NAMES)
    assert [r["index"] for r in frozen12.SPECIES_AXIS] == list(range(16))
    assert frozen12.SPECIES_AXIS[0] == {"index": 0, "z": 1, "class": "primary"}
    assert frozen12.SPECIES_AXIS[15] == {"index": 15, "z": 8, "class": "secondary"}


def test_per12_round_trip_every_run_type(patched: Any, tmp_path: Path) -> None:
    from ionmc.config import PhysicsOptions, RunOptions, SimulationConfig
    from ionmc.geometry import BoxPhantom
    from ionmc.materials import WATER
    from ionmc.physics.projectiles import PROTON
    from ionmc.scoring import ScoringGrid
    from ionmc.sources import PencilBeamSource

    def proton_cfg() -> SimulationConfig:
        return SimulationConfig(
            PencilBeamSource(PROTON, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), 100.0),
            BoxPhantom((-30.0, -30.0, 0.0), (60.0, 60.0, 50.0), WATER),
            (ScoringGrid((-30.0, -30.0, 0.0), (10.0, 10.0, 10.0), (6, 6, 5)),),
            PhysicsOptions(nuclear=False, stopping_model="bethe-ionmc-v1"),
            RunOptions("python", "float64", 5, 8, n_batches=4),
        )

    cases = {
        "base": proton_cfg(),
        "ion_em": W.make_config(nuclear=False, n=8),
        "ion_nuclear": W.make_config(n=16),
    }
    for name, cfg in cases.items():
        res = Simulation(cfg).run()
        dest = save(res, tmp_path / name)
        loaded = load(dest)
        assert loaded.doc["schema_version"] == "1.2"
        for a in results._collect_arrays(res, True):
            got = loaded.arrays[a.name]
            assert got.dtype == a.data.dtype and np.array_equal(got, a.data, equal_nan=True)
        # a second save of the loaded content is identical apart from timings and the path set
        again = save(res, tmp_path / f"{name}2")
        assert _strip_volatile(_doc(dest)) == _strip_volatile(_doc(again))
    d = _doc(tmp_path / "ion_nuclear")
    assert d["species_axis"] == [dict(r) for r in frozen12.SPECIES_AXIS]
    assert set(d["accounting"]["ion_nuclear"]) == set(frozen12.ION_NUCLEAR_ACCOUNTING_KEYS)
    assert set(d["accounting"]["energy_balance"]["ion_nuclear_mev"]) == set(
        frozen12.ION_NUCLEAR_BALANCE_KEYS
    )
    assert len(d["accounting"]["energy_balance"]["nuclear_mev"]) == 6
    assert "species_axis" not in _doc(tmp_path / "ion_em")


def test_per12_golden_1_0_1_1_still_load() -> None:
    for g in (DATA / "v3_006" / "golden", DATA / "v3_007" / "golden"):
        assert (g / "result.json").is_file()
    # the committed fixtures are version-1.0/1.1 documents; their full load and report
    # regeneration is asserted by test_v3_006_results / test_v3_007_persist (unchanged)
    v = {json.loads((g / "result.json").read_text())["schema_version"]
         for g in (DATA / "v3_006" / "golden", DATA / "v3_007" / "golden")}  # fmt: skip
    assert v == {"1.0", "1.1"}


def test_per12_unknown_1_3_refused(ion_bundle: Path, patched: Any, tmp_path: Path) -> None:
    _mutate(ion_bundle, lambda d: d.update(schema_version="1.3"))
    with pytest.raises(ResultFormatError, match="unknown schema_version"):
        load(ion_bundle)
    res = Simulation(W.make_config(n=8)).run()
    with pytest.raises(UnsupportedCombinationError, match="1.3"):
        save(res, tmp_path / "x", schema_version="1.3")


NEW_KEYS = [
    ("top", "species_axis"),
    ("acc", "ion_nuclear"),
    ("eb", "ion_nuclear_mev"),
    ("counters", "generation_cap_overflow"),
    ("counters", "fragment_untabulated"),
]


@pytest.mark.parametrize(("where", "key"), NEW_KEYS)
def test_per12_old_versions_reject_new_keys(
    patched: Any, tmp_path: Path, where: str, key: str
) -> None:
    res = Simulation(W.make_config(nuclear=False, n=8)).run()
    b = save(res, tmp_path / "b11", schema_version="1.1")
    assert _doc(b)["schema_version"] == "1.1"

    def inject(d: dict[str, Any]) -> None:
        tgt = {"top": d, "acc": d["accounting"], "eb": d["accounting"]["energy_balance"],
               "counters": d["accounting"]["counters"]}[where]  # fmt: skip
        tgt[key] = 0

    _mutate(b, inject)
    with pytest.raises(ResultFormatError, match=key):
        load(b)


def test_per12_missing_ion_nuclear_block_refused(ion_bundle: Path) -> None:
    for fn in (
        lambda d: d.pop("species_axis"),
        lambda d: d["accounting"].pop("ion_nuclear"),
        lambda d: d["accounting"]["energy_balance"].pop("ion_nuclear_mev"),
    ):
        b = ion_bundle.parent / "m"
        b.mkdir(exist_ok=True)
        import shutil

        shutil.rmtree(b)
        shutil.copytree(ion_bundle, b)
        _mutate(b, fn)
        with pytest.raises(ResultFormatError):
            load(b)


def _tamper(d: dict[str, Any], which: str) -> None:
    blk = d["accounting"]["ion_nuclear"]
    if which == "M_estimate":
        blk["M_p_estimate"] = blk["M_p_estimate"] * 1.001 + 1e-3
    elif which == "kappa_z1":
        blk["kappa_z1"] = blk["kappa_z1"] * 1.5
    elif which == "cons5":
        blk["cons5"]["within_bounds"] = not blk["cons5"]["within_bounds"]
    elif which == "species_axis":
        d["species_axis"][3]["z"] = 7


@pytest.mark.parametrize("which", ["M_estimate", "kappa_z1", "cons5", "species_axis"])
def test_per12_derived_fields_tampered(ion_bundle: Path, which: str) -> None:
    _mutate(ion_bundle, lambda d: _tamper(d, which))
    with pytest.raises(ResultFormatError):
        load(ion_bundle)


def test_cons2_forced_above_domain_pencil_save_reopen(
    patched: Any, tmp_path: Path
) -> None:
    cfg = W.make_config(n=20, e_per_u=200.0)
    twin = Simulation(cfg).run()
    sim = Simulation(cfg)
    it = sim.effective.ion_nuclear
    tab = it.tables[0]
    small = dataclasses.replace(tab, e_max_mev=np.full_like(tab.e_max_mev, 20.0))
    it.tables[0] = small  # the forcing hook of test_cons2_cons4_end_to_end_and_forced_above_domain
    try:
        forced = sim.run()
    finally:
        it.tables[0] = tab
    t = forced.ion_nuclear_tallies
    assert t["fragment_above_domain_energy"] > 0.0
    assert forced.counters.fragment_above_domain > 0
    assert twin.counters.fragment_above_domain == 0
    b = save(forced, tmp_path / "forced")
    loaded = load(b)  # the closure including the term holds after the reopen (1e-9)
    eb = loaded.doc["accounting"]["energy_balance"]
    n = eb["nuclear_mev"]
    dest = sum(eb[k] for k in ("step_deposit_mev", "cutoff_mev", "escaped_mev", "truncated_mev",
                               "unaccounted_mev"))  # fmt: skip
    dest += n["nuclear_local"] + n["nuclear_escaped_neutron"] + n["nuclear_escaped_gamma"]
    dest += n["nuclear_binding"] + n["nuclear_imbalance"]
    dest += eb["ion_nuclear_mev"]["fragment_above_domain_energy"]
    assert abs(eb["initial_mev"] - dest) <= 1e-9 * max(1.0, eb["initial_mev"])
    assert loaded.doc["accounting"]["counters"]["fragment_above_domain"] > 0
    # the unforced twin differs only in the column and the counter(s) it drives
    tw = load(save(twin, tmp_path / "twin")).doc["accounting"]["energy_balance"]["ion_nuclear_mev"]
    assert tw["fragment_above_domain_energy"] == 0.0
    # negative control: without the term the closure fails on reopen
    _mutate(b, lambda d: d["accounting"]["energy_balance"]["ion_nuclear_mev"].update(
        fragment_above_domain_energy=0.0))  # fmt: skip
    with pytest.raises(ResultFormatError):
        load(b)


def test_species_tallies_pencil_ion_nuclear(ion_bundle: Path) -> None:
    loaded = load(ion_bundle)
    g = loaded.doc["effective"]["scoring"][0]["name"]
    en = loaded.grid_array(g, "energy_mev")
    sp = loaded.grid_array(g, "species_energy_mev")
    ds = loaded.grid_array(g, "species_dose_gy")
    dose = loaded.grid_array(g, "dose_gy")
    assert sp.shape == (*en.shape, 16)
    assert np.all(np.abs(sp.sum(axis=-1) - en) <= 1e-12 * max(1.0, float(en.max())))
    ok = ~np.isnan(dose)
    assert np.all(np.abs(ds.sum(axis=-1)[ok] - dose[ok]) <= 1e-12 * float(np.nanmax(dose)))
    z_p = loaded.doc["effective"]["source"]["z"]
    frag = sp[..., [2 * (z - 1) + c for z in range(1, z_p) for c in (0, 1)]]
    assert float(frag.sum()) > 0.0  # at least one Z < Z_P slice is non-zero
    assert float(sp[..., 2 * (z_p - 1)].sum()) > 0.0  # the primary slice
    assert float(sp[..., 2 * (z_p - 1) + 1].sum()) >= 0.0


def test_capability_persisted_true(patched: Any) -> None:
    from ionmc import config as cfg

    eff = cfg.validate(W.make_config(n=8))
    s = eff.summary()["nuclear"]
    assert s["persisted"] is True and "persisted_reason" not in s


def test_ion_nuclear_save_at_1_1_refused(patched: Any, tmp_path: Path) -> None:
    res = Simulation(W.make_config(n=8)).run()
    for v in ("1.1", "1.0"):
        with pytest.raises(UnsupportedCombinationError, match="ion . nuclear results require"):
            save(res, tmp_path / f"v{v}", schema_version=v)
        assert not (tmp_path / f"v{v}").exists()


def test_frozen12_v2_entries_equal_the_registry() -> None:
    """The data copy of ``bethe-ionmc-v2`` in the frozen module cannot drift from the registry."""
    from ionmc.physics.stopping_models import STOPPING_MODELS, spec_sha256

    spec = STOPPING_MODELS[frozen12.V2_MODEL_ID]
    assert spec.model_id == frozen12.V2_MODEL_ID and spec.version == "2"
    assert set(spec.domain.species) == set(frozen12.V2_SPECIES)
    assert dict(spec.domain.e_max_per_u) == frozen12.REGISTERED_E_MAX_PER_U[frozen12.V2_MODEL_ID]
    assert float(min(spec.domain.e_min_per_u.values())) == 1.0
    assert frozen12.REGISTERED_SOURCE_CLASS[frozen12.V2_MODEL_ID] == "BetheStoppingSource"
    assert spec.domain.material_rule.startswith("any ")
    assert len(spec_sha256(spec)) == 64


def test_species_slice_memory_budget(patched: Any) -> None:
    """The pencil accumulator budget counts the composite plus the 16 species planes."""
    from ionmc import config as cfg

    base = W.make_config(n=8)
    voxels = sum(g.n_voxels for g in base.scoring)
    old = base.run.n_batches * voxels * 8
    new = old * (1 + frozen12.N_SPECIES)

    def with_budget(b: int) -> Any:
        return dataclasses.replace(
            base, run=dataclasses.replace(base.run, memory_budget_bytes=b)
        )

    with pytest.raises(UnsupportedCombinationError, match="memory budget"):
        cfg.validate(with_budget(old))
    cfg.validate(with_budget(new))
    with pytest.raises(UnsupportedCombinationError, match="memory budget"):
        cfg.validate(with_budget(new - 1))

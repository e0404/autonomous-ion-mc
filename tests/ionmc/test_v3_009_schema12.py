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


def test_cons2_forced_above_domain_pencil_save_reopen(patched: Any, tmp_path: Path) -> None:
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


def test_frozen12_v3_entries_equal_the_registry() -> None:
    """The data copy of ``bethe-ionmc-v3`` (A-7) cannot drift from the registry."""
    from ionmc.physics.stopping_models import STOPPING_MODELS, spec_sha256

    spec = STOPPING_MODELS[frozen12.V3_MODEL_ID]
    assert spec.model_id == frozen12.V3_MODEL_ID and spec.version == "3"
    assert set(spec.domain.species) == set(frozen12.V2_SPECIES)  # the v2 species set
    assert dict(spec.domain.e_max_per_u) == frozen12.REGISTERED_E_MAX_PER_U[frozen12.V3_MODEL_ID]
    assert set(spec.domain.e_max_per_u.values()) == {1000.0} == {frozen12.V3_E_MAX_PER_U}
    assert float(min(spec.domain.e_min_per_u.values())) == 1.0
    assert frozen12.REGISTERED_SOURCE_CLASS[frozen12.V3_MODEL_ID] == "BetheStoppingSource"
    assert frozen12.REGISTERED_MATERIAL_RULE[frozen12.V3_MODEL_ID] == "any"
    assert spec.domain.material_rule.startswith("any ") and len(spec_sha256(spec)) == 64
    # v2 stays readable: its window is still 500
    assert set(frozen12.REGISTERED_E_MAX_PER_U[frozen12.V2_MODEL_ID].values()) == {500.0}


def test_species_slice_memory_budget(patched: Any) -> None:
    """The pencil accumulator budget counts the composite plus the 16 species planes."""
    from ionmc import config as cfg

    base = W.make_config(n=8)
    voxels = sum(g.n_voxels for g in base.scoring)
    old = base.run.n_batches * voxels * 8
    new = old * (1 + frozen12.N_SPECIES)

    def with_budget(b: int) -> Any:
        return dataclasses.replace(base, run=dataclasses.replace(base.run, memory_budget_bytes=b))

    with pytest.raises(UnsupportedCombinationError, match="memory budget"):
        cfg.validate(with_budget(old))
    cfg.validate(with_budget(new))
    with pytest.raises(UnsupportedCombinationError, match="memory budget"):
        cfg.validate(with_budget(new - 1))


def test_species_planes_are_recorded_allocations(patched: Any) -> None:
    """MEM-9 input: the retained species planes go through ``alloc_zeros`` like the composite
    grid, so an ion + nuclear run records 17 planes; a nuclear-off run still records one."""
    from ionmc.config import validate
    from ionmc.transport import reference as ref
    from ionmc.transport.alloc import record_allocations

    def grid_bytes(cfg: Any) -> int:
        eff = validate(cfg)
        with record_allocations() as rec:
            ref.run_reference(eff)
        return sum(n for kind, tag, n in rec.events if kind == "alloc" and tag == "grid")

    on, off = W.make_config(n=8), W.make_config(n=8, nuclear=False)
    plane = on.run.n_batches * sum(g.n_voxels for g in on.scoring) * 8
    assert grid_bytes(on) == plane * (1 + frozen12.N_SPECIES)
    assert grid_bytes(off) == plane


# [2026-12-01, V3-009 S5b] test_per12_ion_nuclear_beamlet_bundle_refused_by_reader removed: the
# reader refusal is lifted (tests/ionmc/test_v3_009_schema12_beamlets.py).


def _mutate_arrays(src: Path, dst: Path, fn: Any) -> Path:
    """Edit arrays of a bundle and recompute every digest (only a semantic binding can catch it)."""
    import shutil

    from ionmc.configio import array_content_sha256

    loaded = load(src)
    d = copy.deepcopy(loaded.doc)
    arrays = {k: np.array(v) for k, v in loaded.arrays.items()}
    fn(arrays, d)
    arrs = []
    for e in d["arrays"]:
        a = arrays[e["name"]]
        e["content_sha256"] = array_content_sha256(a)
        arrs.append(results._Arr(e["name"], a, tuple(e["axes"]), e["grid"], e["units"],
                                 e["definition"], e["origin"]))  # fmt: skip
    shutil.copytree(src, dst)
    results.write_npz(dst / "arrays.npz", arrs)
    sha, size = results._sha256_path(dst / "arrays.npz")
    d["files"]["arrays.npz"] = {"sha256": sha, "size": size}
    (dst / "result.json").write_bytes(results.canonical_bytes(d))
    return dst


def _species_names(doc: dict[str, Any]) -> tuple[str, str, str]:
    by = {e["origin"]["array"]: e["name"] for e in doc["arrays"] if e["origin"]["kind"] == "grid"}
    return by["species_energy_mev"], by["species_dose_gy"], by["mass_g"]


def test_species_slices_tier1_tamper_regressions(ion_bundle: Path, tmp_path: Path) -> None:
    load(ion_bundle)  # control: the valid bundle loads
    e_n, d_n, m_n = _species_names(_doc(ion_bundle))

    def moved_energy(a: dict[str, Any], _d: dict[str, Any]) -> None:
        e = a[e_n]
        k = np.unravel_index(np.argmax(e.sum(axis=-1)), e.shape[:-1])
        delta = 0.5 * e[(*k, 0)] if e[(*k, 0)] > 0 else 0.5 * e[(*k,)].max()
        i = int(np.argmax(e[k]))
        j = 1 if i != 1 else 0
        e[(*k, i)] -= delta  # compensating +-delta: the sum is unchanged
        e[(*k, j)] += delta

    def moved_dose(a: dict[str, Any], _d: dict[str, Any]) -> None:
        ds = a[d_n]
        k = np.unravel_index(np.nanargmax(np.nansum(ds, axis=-1)), ds.shape[:-1])
        i = int(np.nanargmax(ds[k]))
        j = 1 if i != 1 else 0
        t = 0.5 * ds[(*k, i)]
        ds[(*k, i)] -= t  # same total, redistributed
        ds[(*k, j)] += t

    def nan_one_slice(a: dict[str, Any], _d: dict[str, Any]) -> None:
        a[d_n][(0, 0, 0, 3)] = np.nan if a[m_n][0, 0, 0] > 0 else 1.0

    def negative(a: dict[str, Any], _d: dict[str, Any]) -> None:
        a[e_n][(0, 0, 0, 3)] = -1e-30

    for n, fn in enumerate((moved_energy, moved_dose, nan_one_slice, negative)):
        b = _mutate_arrays(ion_bundle, tmp_path / f"t{n}", fn)
        with pytest.raises(ResultFormatError):
            load(b)


def test_path_terms_provenance_tamper_regressions(patched: Any, tmp_path: Path) -> None:
    """REVIEW-a35bd99d (2): path_terms_rule and path_terms are bound to the frozen rule id and to
    the effective.tallies.bounds path_term keys."""
    from ionmc.scoring import TallyRequest

    cfg = W.make_config(n=16, e_per_u=200.0)
    cfg = dataclasses.replace(cfg, tallies=(TallyRequest("d", "dose", "dose"),))
    b = save(Simulation(cfg).run(), tmp_path / "pt")
    load(b)  # control
    species = sorted(_doc(b)["accounting"]["ion_nuclear"]["path_terms"])
    assert species, "the run carries per-species path terms"
    s0 = species[0]

    def rule(d: dict[str, Any]) -> None:
        d["accounting"]["ion_nuclear"]["path_terms_rule"] += "-x"

    def acc_only(d: dict[str, Any]) -> None:
        d["accounting"]["ion_nuclear"]["path_terms"][s0]["mpb_mm"] *= 1.5

    def bound_only(d: dict[str, Any]) -> None:
        d["effective"]["tallies"]["bounds"][f"path_term:{s0}:t_lab_max_mev"] *= 1.5

    def added(d: dict[str, Any]) -> None:
        d["accounting"]["ion_nuclear"]["path_terms"]["bogus"] = dict(
            d["accounting"]["ion_nuclear"]["path_terms"][s0]
        )

    def removed(d: dict[str, Any]) -> None:
        del d["accounting"]["ion_nuclear"]["path_terms"][s0]

    def bad_n(d: dict[str, Any]) -> None:
        d["accounting"]["ion_nuclear"]["path_terms"][s0]["n_max"] = -1

    for i, fn in enumerate((rule, acc_only, bound_only, added, removed, bad_n)):
        dst = tmp_path / f"pt{i}"
        import shutil

        shutil.copytree(b, dst)
        _mutate(dst, fn)
        with pytest.raises(ResultFormatError):
            load(dst)


def test_ion_nuclear_dose_and_species_fluence_save_reopen(patched: Any, tmp_path: Path) -> None:
    """REVIEW-a35bd99d (1): an ion + nuclear run with a dose tally and a species fluence tally
    (Z-slice request) reopens with the channels of the in-memory plan; a tampered species row, an
    energy bound or the memory is refused."""
    from ionmc.scoring import TallyRequest, z_slice_fluence_request
    from ionmc.species import species_by_name

    proj = species_by_name("carbon12").projectile
    cfg = W.make_config(n=16, e_per_u=200.0)
    cfg = dataclasses.replace(cfg, tallies=(
        TallyRequest("d", "dose", "dose"),
        z_slice_fluence_request("f2", "dose", 2, proj, "all"),
    ))  # fmt: skip
    res = Simulation(cfg).run()
    b = save(res, tmp_path / "ds")
    loaded = load(b)
    mem = res.effective_config.channels
    assert mem is not None
    got = loaded.doc["effective"]["tallies"]
    assert [c["species"] for c in got["channels"]] == [
        [i for i, v in enumerate(c.species) if v] for c in mem.channels
    ]
    assert got["memory_bytes"] == mem.memory_bytes
    assert any(len(c["species"]) > 2 for c in got["channels"])  # default rows hold fragment ids

    def species(d: dict[str, Any]) -> None:
        c = next(c for c in d["effective"]["tallies"]["channels"] if c["kind"] == "N")
        c["species"] = c["species"][:-1]

    def energy(d: dict[str, Any]) -> None:
        bd = d["effective"]["tallies"]["bounds"]
        bd["Q_min_mev"] = -1.0 - abs(bd["Q_min_mev"])  # a larger exothermic bound, E_bound stale

    def memory(d: dict[str, Any]) -> None:
        d["effective"]["tallies"]["memory_bytes"] -= 8

    import shutil

    for i, fn in enumerate((species, energy, memory)):
        dst = tmp_path / f"dsx{i}"
        shutil.copytree(b, dst)
        _mutate(dst, fn)
        with pytest.raises(ResultFormatError):
            load(dst)


def test_reader_uses_frozen_engine_definitions(
    patched: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """REVIEW-98b086d2: tier 1 of the 1.2 reader reads only the frozen rule id and species rows;
    drift of the live constant or registry neither breaks a valid bundle nor weakens the check."""
    import shutil

    from ionmc import species as sp
    from ionmc.scoring import TallyRequest
    from ionmc.transport import ion_path_terms as ipt

    cfg = dataclasses.replace(W.make_config(n=16, e_per_u=200.0),
                              tallies=(TallyRequest("d", "dose", "dose"),))  # fmt: skip
    b = save(Simulation(cfg).run(), tmp_path / "fz")
    load(b)
    # (a) a drifted live rule id: the valid bundle loads, the tampered one is still refused
    monkeypatch.setattr(ipt, "PATH_TERMS_RULE", "ion-nuclear-path-terms-v1")
    load(b)
    bad = tmp_path / "fz_bad"
    shutil.copytree(b, bad)
    _mutate(bad, lambda d: d["accounting"]["ion_nuclear"].__setitem__(
        "path_terms_rule", "ion-nuclear-path-terms-v1"))  # fmt: skip
    with pytest.raises(ResultFormatError):
        load(bad)
    # (b) an eligible fragment appended to the live registry: the frozen rows still apply
    extra = dataclasses.replace(sp.REGISTRY[-2], name="lithium5x", id=31, transported=False)
    monkeypatch.setattr(sp, "REGISTRY", (*sp.REGISTRY[:-1], extra, sp.REGISTRY[-1]))
    load(b)


def test_frozen_engine_definitions_equal_the_live_ones_today() -> None:
    """Drift test (2026-12-01): a live change of the path-terms rule or of the species ids needs a
    conscious schema 1.3 decision, not a silent change of what 1.2 means."""
    from ionmc import species as sp
    from ionmc.transport.ion_path_terms import PATH_TERMS_RULE

    assert PATH_TERMS_RULE in frozen12.PATH_TERMS_RULES  # the frozen set {v1, v2}
    assert PATH_TERMS_RULE == "ion-nuclear-path-terms-v2"  # the writer emits v2
    assert frozen12.PATH_TERMS_RULES == {"ion-nuclear-path-terms-v1", "ion-nuclear-path-terms-v2"}
    assert frozen12.READABLE_PATH_TERMS_RULES == {"ion-nuclear-path-terms-v2"}
    assert frozen12.SPECIES_IDS == {s.name: s.id for s in sp.REGISTRY}
    assert frozen12.TRANSPORTED_IDS == sp.transported_ids()
    assert frozen12.NUCLEAR_LOCAL_ID == sp.species_by_name(sp.NUCLEAR_LOCAL).id
    assert frozen12.N_SPECIES_SLOTS == sp.N_SPECIES_SLOTS
    for n, ids in frozen12.ION_NUCLEAR_SPECIES_IDS.items():
        prj = sp.species_by_name(n).projectile
        assert prj is not None
        assert ids == tuple(s.id for s in sp.ion_nuclear_species(prj))


def test_frozen_species_za_equals_the_live_registry_today() -> None:
    """Drift test [2026-12-05, V3-009 S6b-1 fix 1]: the frozen 1.2 species -> (Z, A, transported)
    table equals the live registry of every ion species today."""
    from ionmc import species as sp

    live = {
        s.name: (s.projectile.z, s.projectile.a, s.transported)
        for s in sp.REGISTRY
        if s.projectile is not None
    }
    assert frozen12.SPECIES_ZA == live
    assert set(frozen12.SPECIES_ZA) == set(frozen12.SPECIES_IDS) - {"nuclear_local"}


def test_lookup_z_keys_check_uses_frozen_species_table(
    patched: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """[2026-12-05, V3-009 S6b-1 fix 1] a valid bundle with non-empty lookup_z_keys loads after
    the live registry drifted (species removed); a tampered Z key is still refused."""
    import shutil

    from ionmc import species as sp
    from ionmc.lookup import LookupTable
    from ionmc.scoring import TallyRequest

    f = tmp_path / "zt.json"
    f.write_text(json.dumps({
        "name": "zt", "quantity": "q", "units": "1", "axis": "let_water_kev_um",
        "axis_spacing": "linear", "axis_values": [0.0, 2500.0, 5000.0, 7500.0, 10000.0],
        "species": {f"Z={z}": [1.0 + 0.1 * z] * 5 for z in (1, 2, 3, 4, 5, 6)},
        "citation": "c", "license": "CC0-1.0", "source": "test", "synthetic": True,
    }))  # fmt: skip
    cfg0 = W.make_config("carbon12", 200.0, n=16, seed=20905102)
    prod = sorted(n for n, _ in sp.producible(cfg0.source.projectile, nuclear=True))
    from ionmc.lookup import lookup_capable

    t = LookupTable.from_file(f, producible_names=[n for n in prod if lookup_capable(n)])
    req = TallyRequest("ls", "dose", "lookup_sum", lookup="zt")
    cfg = dataclasses.replace(cfg0, lookups=(t,), tallies=(req,))
    b = save(Simulation(cfg).run(), tmp_path / "zk")
    assert load(b).doc["accounting"]["ion_nuclear"]["lookup_z_keys"]["zt"]
    # live registry drift: the fragment species no longer resolve live
    # a REAL registry drift: a fragment dropped, another renamed (the live tables rebuilt)
    fr = [s for s in sp.REGISTRY if s.id >= 7 and s.projectile is not None]
    renamed = dataclasses.replace(fr[1], name="lithium7_renamed")
    drifted = tuple(renamed if s.id == fr[1].id else s for s in sp.REGISTRY if s.id != fr[0].id)
    monkeypatch.setattr(sp, "REGISTRY", drifted)
    monkeypatch.setattr(sp, "_BY_NAME", {s.name: s for s in drifted})
    load(b)
    bad = tmp_path / "zk_bad"
    shutil.copytree(b, bad)
    _mutate(bad, lambda d: d["accounting"]["ion_nuclear"]["lookup_z_keys"]["zt"].update(
        {"Z=6": d["accounting"]["ion_nuclear"]["lookup_z_keys"]["zt"].pop("Z=5")}))  # fmt: skip
    with pytest.raises(ResultFormatError):
        load(bad)


# --- [2026-12-05, V3-009 S6b-2] per-species LS2 sub-accumulators and path-term rule v2 ----------


@pytest.fixture
def let_bundle(patched: Any, tmp_path: Path) -> Path:
    from ionmc.scoring import TallyRequest

    c = dataclasses.replace(
        W.make_config(n=16, e_per_u=200.0),
        tallies=(TallyRequest("ld", "dose", "let_d"), TallyRequest("flu", "dose", "fluence")),
    )
    return save(Simulation(c).run(), tmp_path / "let")


def _ls2(d: dict[str, Any]) -> tuple[list[dict[str, Any]], int, list[int]]:
    ch = d["effective"]["tallies"]["channels"]
    par = next(i for i, c in enumerate(ch) if c["kind"] == "LS2" and "recombined_from" in c)
    return ch, par, ch[par]["recombined_from"]


def test_s6b2_round_trip_and_recombined_layout(let_bundle: Path) -> None:
    load(let_bundle)
    ch, par, kids = _ls2(_doc(let_bundle))
    assert len(kids) >= 3 and all(k > par for k in kids)
    assert ch[par]["k"] == max(ch[k]["k"] for k in kids)
    assert all("recombined_from" not in ch[k] and len(ch[k]["species"]) == 1 for k in kids)
    b = _doc(let_bundle)["effective"]["tallies"]["bounds"]
    assert any(k.startswith("ls2_sub:primary:") for k in b) and "path_term:energy:bound_mm" in b
    assert _doc(let_bundle)["accounting"]["ion_nuclear"]["path_terms_rule"].endswith("-v2")


def _s6b2_tamper(let_bundle: Path, tmp_path: Path, fn: Any, tag: str) -> None:
    import shutil

    dst = tmp_path / tag
    shutil.copytree(let_bundle, dst)
    _mutate(dst, fn)
    with pytest.raises(ResultFormatError):
        load(dst)


def test_s6b2_tamper_regressions(let_bundle: Path, tmp_path: Path) -> None:
    def sub_k(d: dict[str, Any]) -> None:
        ch, _p, kids = _ls2(d)
        ch[kids[0]]["k"] -= 1

    def rec_k(d: dict[str, Any]) -> None:
        ch, p, _k = _ls2(d)
        ch[p]["k"] += 1

    def rec_idx(d: dict[str, Any]) -> None:
        ch, p, kids = _ls2(d)
        ch[p]["recombined_from"] = kids[:-1]

    def rule(d: dict[str, Any]) -> None:
        d["accounting"]["ion_nuclear"]["path_terms_rule"] = "ion-nuclear-path-terms-v1"

    def rule_junk(d: dict[str, Any]) -> None:
        d["accounting"]["ion_nuclear"]["path_terms_rule"] = "ion-nuclear-path-terms-v3"

    def sbar(d: dict[str, Any]) -> None:
        b = d["effective"]["tallies"]["bounds"]
        b["ls2_sub:primary:s_bar_max"] *= 1.5

    def energy(d: dict[str, Any]) -> None:
        d["effective"]["tallies"]["bounds"]["path_term:energy:bound_mm"] *= 2.0

    for i, fn in enumerate((sub_k, rec_k, rec_idx, rule, rule_junk, sbar, energy)):
        _s6b2_tamper(let_bundle, tmp_path, fn, f"t{i}")


def test_s6b2_fix1_v1_and_unknown_rules_are_refused_by_name(
    let_bundle: Path, tmp_path: Path
) -> None:
    import shutil

    load(let_bundle)  # the valid v2 bundle loads
    for tag, rule, msg in (
        ("v1", "ion-nuclear-path-terms-v1", "no bundle of this layout is readable"),
        ("v3", "ion-nuclear-path-terms-v3", "unknown path-term rule"),
    ):
        dst = tmp_path / tag
        shutil.copytree(let_bundle, dst)

        def edit(d: dict[str, Any], rule: str = rule) -> None:
            d["accounting"]["ion_nuclear"]["path_terms_rule"] = rule

        _mutate(dst, edit)
        with pytest.raises(ResultFormatError, match=msg):
            load(dst)


def test_s6b2_v1_rule_is_accepted_by_its_own_recomputation() -> None:
    """A v1 record (no energy term, B_L = 1.25 (mpb + sum N mpb_s)) passes the rule check and
    fails under v2; the frozen set holds both."""
    from ionmc.results import _check_b_l_rule

    b = {"B_L_term_primary_mm": 1.25 * 100.0, "path_term:proton:n_max": 4.0,
         "path_term:proton:mpb_mm": 50.0, "E_bound_mev": 2400.0}  # fmt: skip
    b["B_L_mm"] = 1.25 * (100.0 + 200.0)
    _check_b_l_rule("ion-nuclear-path-terms-v1", b)
    with pytest.raises(ResultFormatError):
        _check_b_l_rule("ion-nuclear-path-terms-v2", b)
    b2 = {**b, "path_term:energy:e_avail_mev": 2400.0, "path_term:energy:s_min_lin": 0.25,
          "path_term:energy:bound_mm": 9600.0}  # fmt: skip
    _check_b_l_rule("ion-nuclear-path-terms-v2", b2)  # min(200, 9600) = 200: same B_L
    with pytest.raises(ResultFormatError):
        _check_b_l_rule("ion-nuclear-path-terms-v1", b2)


def _sub_names(d: dict[str, Any]) -> list[str]:
    return sorted(e["name"] for e in d["arrays"] if e["origin"]["array"].startswith("batch_sub_"))


def test_s6b2_persists_raw_sub_accumulators_and_reader_reverifies(
    let_bundle: Path, tmp_path: Path
) -> None:
    d = _doc(let_bundle)
    ch, _par, kids = _ls2(d)
    names = _sub_names(d)
    assert len(names) == len(kids) >= 3
    loaded = load(let_bundle)
    assert all(loaded.arrays[n].dtype == np.int64 for n in names)
    num = next(e["name"] for e in d["arrays"]
               if e["origin"]["array"] == "batch_num" and e["origin"]["name"] == "ld")  # fmt: skip
    from ionmc.transport.channels import recombine_ls2

    subs = [(loaded.arrays[n].reshape(loaded.arrays[n].shape[0], -1), ch[j]["k"])
            for n, j in zip(names, kids, strict=True)]  # fmt: skip
    a, k = recombine_ls2(subs)
    assert np.array_equal(loaded.arrays[num].reshape(a.shape), a.astype(np.float64) * 2.0**-k)

    def bump_sub(arrays: dict[str, Any], _d: dict[str, Any]) -> None:
        n = next(x for x in names if arrays[x].any())
        arrays[n] = arrays[n].copy()
        arrays[n].flat[int(np.argmax(arrays[n]))] += 1

    def bump_num(arrays: dict[str, Any], _d: dict[str, Any]) -> None:
        arrays[num] = arrays[num] * (1.0 + 1e-6)

    for i, fn in enumerate((bump_sub, bump_num)):
        dst = _mutate_arrays(let_bundle, tmp_path / f"arr{i}", fn)
        with pytest.raises(ResultFormatError):
            load(dst)

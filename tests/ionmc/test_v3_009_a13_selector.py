"""V3-009 A-13 item (3): the explicit candidate selector ``physics.nuclear_ion_candidate``.

Synthetic fixtures in CI; the real candidate table tests are LV / cache-only (``IONMC_LV_TIER=1``;
a missing cache skips unless ``IONMC_REQUIRE_DATA=1``, which fails).  Engineering only; not a
clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import json
import os
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import ionmc
from ionmc import config as cfg
from ionmc import configio
from ionmc.data import cache
from ionmc.errors import UnsupportedCombinationError
from ionmc.nuclear import ion_a12_candidate as ac
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.sources import Beamlet, BeamletSet
from ionmc.species import species_by_name

HERE = Path(__file__).resolve().parent
A13_HISTORY = HERE / "data" / "cap_a13_history" / "pre-a13-2026-12-20.json"
A13_PIN = HERE / "data" / "v3_009_a13_candidate_pin_host.json"
PRE_A13_COMMIT_CMD = ("git", "rev-parse", "HEAD")
CAND_ID = "d89fb4213fd1bfdb78f5b6d662fa7b2a5877002ce60c2b75fca3202d95587f8a"
DEFAULT_ID = "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"
SM = "bethe-ionmc-v3"
LV = os.environ.get("IONMC_LV_TIER") == "1"
lv = pytest.mark.skipif(not LV, reason="real candidate table (LV tier, cache)")
# eff_digest (v3009_driver.eff_digest) of the default synthetic C 250 config (``_c250`` of the
# PAR-HIST test), computed at the clean tree 8071f802 BEFORE any A-13 src edit
PRE_A13_EFF_DIGEST_C250 = "4d77dcfad830e62f7b800e85cb909ca6ff510f516129342f944a6b1e8b77c485"
CANDIDATE_LITERAL = [
    {
        "name": "a12-k",
        "table_id": CAND_ID,
        "labels": ["single-node", "same-technique"],
        "default": False,
    }
]
RECORD_LITERAL = {
    "name": "a12-k",
    "table_id": CAND_ID,
    "labels": ["single-node", "same-technique"],
    "k1_status": "UNVALIDATED",
    "evidence_class": "a13-candidate",
}


def _load_b1_flip() -> Any:  # snapshot_contract / encode_sweep of the CAP-B1 flip test, by path
    name = "v3009_cap_b1_flip_for_a13"
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, HERE / "test_v3_009_cap_b1_flip.py")
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
    return sys.modules[name]


def write_a13_history_fixture(path: Path = A13_HISTORY) -> None:
    """Written ONCE at the clean tree before the selector edit; never regenerated."""
    flip = _load_b1_flip()
    snap = flip.snapshot_contract()
    commit = subprocess.run(
        PRE_A13_COMMIT_CMD, capture_output=True, text=True, check=True, cwd=HERE
    ).stdout.strip()
    doc: dict[str, Any] = {
        "date": "2026-12-20",
        "commit": commit,
        "status": "pre-A-13 selector; history only",
        "capabilities": json.loads(json.dumps(ionmc.capabilities())),
        "capabilities_nuclear": json.loads(json.dumps(ionmc.capabilities(nuclear=True))),
    }
    doc.update(flip.encode_sweep(snap["cap1_sweep"]))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, sort_keys=True, separators=(",", ":")) + "\n")


# -- synthetic world: the A-13 candidate id carried by the synthetic table ----------------------


def _flip() -> Any:
    return _load_b1_flip()


def _world() -> Any:
    return _flip().W.get_world()


def _cand_table(world: Any) -> NuclearIonTable:
    t = world.table
    return NuclearIonTable({**t.info, "table_id": CAND_ID}, t.arrays, Path("synthetic"))


@pytest.fixture
def base() -> Iterator[Any]:
    """The synthetic 12C ion + nuclear python config (P2) with the default loader patched; the
    candidate loader (``load_candidate_a12``) is patched to the synthetic table of id CAND_ID."""
    world = _world()
    with pytest.MonkeyPatch.context() as mp:
        eff = _flip()._p2(world, mp)
        mp.setattr(ac, "load_candidate_a12", lambda *_a, **_k: _cand_table(world))
        yield eff.requested


def _with(c: Any, *, backend: str = "python", precision: str = "float64", **ph: Any) -> Any:
    run = dataclasses.replace(c.run, backend=backend, precision=precision)
    return dataclasses.replace(c, run=run, physics=dataclasses.replace(c.physics, **ph))


def _cand(c: Any, **kw: Any) -> Any:
    return _with(c, nuclear_table_id=CAND_ID, nuclear_ion_candidate="a12-k", **kw)


def _refuses(c: Any, rule: str) -> None:
    with pytest.raises(UnsupportedCombinationError) as ei:
        cfg.validate(c)
    assert rule in str(ei.value), str(ei.value)


# -- test 1: the field ---------------------------------------------------------------------------


def test_field_default_last_and_validated() -> None:
    names = [f.name for f in dataclasses.fields(cfg.PhysicsOptions)]
    assert names[-1] == "nuclear_ion_candidate" and names[-2] == "nuclear_control"
    assert cfg.PhysicsOptions(nuclear=False, stopping_model=SM).nuclear_ion_candidate == "none"
    assert cfg.NUCLEAR_ION_CANDIDATES == ("none", "a12-k")
    assert cfg.A13_CANDIDATE_TABLE_ID == CAND_ID
    for bad in ("x", "A12-K", ""):
        with pytest.raises(UnsupportedCombinationError):
            cfg.PhysicsOptions(
                nuclear=True,
                nuclear_table_id=CAND_ID,
                stopping_model=SM,
                nuclear_ion_candidate=bad,
            )
    with pytest.raises(UnsupportedCombinationError, match="must be a string"):
        cfg.PhysicsOptions(nuclear=False, stopping_model=SM, nuclear_ion_candidate=1)  # type: ignore[arg-type]
    assert cfg.a13_candidate_record() == RECORD_LITERAL
    with pytest.raises(TypeError):
        cfg.A13_CANDIDATE_RECORD["name"] = "x"  # type: ignore[index]
    assert "source" not in cfg.A13_CANDIDATE_RECORD


# -- test 2: refusals on every backend ------------------------------------------------------------

BACKENDS = (
    ("python", "float64"),
    ("warp-cpu", "float64"),
    ("warp-cpu", "float32"),
    ("warp-cuda", "float64"),
    ("warp-cuda", "float32"),
)


@pytest.mark.parametrize(("backend", "precision"), BACKENDS)
def test_selector_refusals_on_every_backend(base: Any, backend: str, precision: str) -> None:
    kw = {"backend": backend, "precision": precision}
    # the candidate id without the selector (part b): every backend
    _refuses(_with(base, nuclear_table_id=CAND_ID, **kw), "ion-nuclear-candidate-explicit")
    # the selector with the default id (part a)
    _refuses(
        _with(base, nuclear_table_id=DEFAULT_ID, nuclear_ion_candidate="a12-k", **kw),
        "ion-nuclear-candidate-explicit",
    )
    # proton source / nuclear off: ion-only
    proton = species_by_name("proton").projectile
    psrc = dataclasses.replace(base.source, projectile=proton, kinetic_energy_mev=150.0)
    pc = dataclasses.replace(_cand(base, **kw), source=psrc, tallies=(), lookups=())
    _refuses(pc, "ion-nuclear-candidate-ion-only")
    # the candidate table id on a proton run without the selector: part (b) still holds
    pb = dataclasses.replace(
        _with(base, nuclear_table_id=CAND_ID, **kw), source=psrc, tallies=(), lookups=()
    )
    _refuses(pb, "ion-nuclear-candidate-explicit")
    off = _cand(base, nuclear=False, **kw)
    _refuses(off, "ion-nuclear-candidate-ion-only")
    if (backend, precision) == ("python", "float64"):
        cfg.validate(_cand(base, **kw))  # the one accepted python cell
        cfg.validate(base)  # the default is untouched
    elif (backend, precision) == ("warp-cpu", "float64"):
        cfg.validate(_cand(base, **kw))
        _refuses(_cw(base, workers=2), "ion-nuclear-warp-single-process")
        _refuses(_cand_beamlets(base), "ion-nuclear-warp-pencil-only")
        _refuses(_cand(base, truncated_hinge_diagnostic=True, **kw), "truncated_hinge_diagnostic")
    else:
        _refuses(_cand(base, **kw), "ion-nuclear-candidate-backends")


def _cw(c: Any, workers: int) -> Any:
    k = _cand(c, backend="warp-cpu")
    return dataclasses.replace(k, run=dataclasses.replace(k.run, cpu_workers=workers))


def _cand_beamlets(c: Any) -> Any:
    k = _cand(c, backend="warp-cpu")
    src, nb = k.source, k.run.n_batches
    bset = BeamletSet(
        src.projectile,
        tuple(
            Beamlet((x, 0.0, -5.0), (0.0, 0.0, 1.0), src.kinetic_energy_mev, n_histories=nb)
            for x in (-2.0, 2.0)
        ),
    )
    run = dataclasses.replace(k.run, n_histories=2 * nb)
    return dataclasses.replace(k, source=bset, run=run, tallies=(), lookups=())


def test_verify_sealed_refuses_the_candidate(base: Any) -> None:
    with pytest.raises(UnsupportedCombinationError):
        cfg.validate(_cand(base), purpose="verify-sealed")


# -- test 3: the default loader cannot resolve the candidate id: covered by
# test_v3_009_a12_candidate.py::test_default_loader_cannot_resolve_a_candidate (not duplicated)


# -- test 4: "none" is bitwise the pre-A-13 behaviour ---------------------------------------------


def test_none_leaves_requested_summary_and_digest_unchanged(base: Any) -> None:
    assert "nuclear_ion_candidate" not in configio.to_dict(base)["physics"]
    eff = cfg.validate(base)
    assert "ion_candidate" not in eff.ion_nuclear.summary()
    assert eff.ion_nuclear.ion_candidate == "none"
    kd = configio.to_dict(_cand(base))["physics"]
    assert kd["nuclear_ion_candidate"] == "a12-k" and kd["nuclear_table_id"] == CAND_ID
    # the key is read by the schema-driven physics reader (the CLI / TOML key is PHYSICS_FIELDS;
    # ``from_dict`` of any ion table stops earlier at the proton-only dataset probe, pre-existing)
    read = configio._read(kd, "physics", configio.PHYSICS_FIELDS)
    assert read["nuclear_ion_candidate"] == "a12-k"


@lv
def test_default_c250_eff_digest_is_the_pre_a13_literal() -> None:  # pragma: no cover
    """Host pin (E040-PC011; see the LV-gated run): the digest covers runtime-generated table
    content; CI run 50678719308 produced aba19119... on the GitHub runner (Python 3.12, numpy
    2.5.3), so the literal is enforced on the host that took it. REVIEW-499a1553 / CI 50678719308.
    """
    for p in _real_paths():
        _need(p)
    PH = _flip()._par_hist()
    drv = _flip().PIN.driver_module()
    with pytest.MonkeyPatch.context() as mp:
        eff = PH._c250(_world(), mp)
        assert drv.eff_digest(eff) == PRE_A13_EFF_DIGEST_C250


SUMMARY_KEYS_C250 = HERE / "data" / "v3_009_a13_default_c250_summary_keys.json"


def test_default_c250_effective_summary_carries_no_candidate_trace() -> None:
    PH = _flip()._par_hist()
    with pytest.MonkeyPatch.context() as mp:
        eff = PH._c250(_world(), mp)
    summ = eff.summary()
    text = json.dumps(summ, default=str)
    assert "ion_candidate" not in text
    assert "a12-k" not in text
    assert eff.ion_nuclear.ion_candidate == "none"
    pre = json.loads(SUMMARY_KEYS_C250.read_text())
    assert sorted(summ) == pre["top_level_keys"]
    assert _key_paths(summ) == pre["key_paths"]


def _key_paths(obj: Any, prefix: str = "") -> list[str]:
    """Recursive key paths of nested dicts (no values; lists are not descended)."""
    out: list[str] = []
    if isinstance(obj, dict):
        for k in sorted(obj):
            path = f"{prefix}/{k}" if prefix else str(k)
            out.append(path)
            out.extend(_key_paths(obj[k], path))
    return sorted(out)


# -- test 5: capability report, pre/post -----------------------------------------------------------


A17_WORDS = "; status: unvalidated (V3-009 A-17)"
A17_STATUS = {"scope": "ion-nuclear", "status": "unvalidated", "amendment": "V3-009 A-17"}


def _strip_a17_words(report: dict[str, Any]) -> None:
    """Remove exactly the A-17 (8)(c) words from the three ion nuclear entry texts."""
    for ion in ("alpha", "carbon12", "oxygen16"):
        text = report["species_details"][ion]["nuclear"]
        assert text.endswith(A17_WORDS)
        report["species_details"][ion]["nuclear"] = text.removesuffix(A17_WORDS)


def test_capability_reports_equal_the_pre_a13_file_except_the_one_key() -> None:
    flip = _flip()
    pre = json.loads(A13_HISTORY.read_text())
    assert pre["date"] == "2026-12-20" and len(pre["commit"]) == 40
    live = json.loads(json.dumps(ionmc.capabilities()))
    _strip_a17_words(live)
    assert json.dumps(live, sort_keys=True, separators=(",", ":")) == json.dumps(
        pre["capabilities"], sort_keys=True, separators=(",", ":")
    )
    live_n = json.loads(json.dumps(ionmc.capabilities(nuclear=True)))
    assert live_n["nuclear"]["ion"]["candidates"] == CANDIDATE_LITERAL
    del live_n["nuclear"]["ion"]["candidates"]
    assert live_n["nuclear"]["ion"].pop("validation_status") == A17_STATUS
    _strip_a17_words(live_n)
    assert json.dumps(live_n, sort_keys=True, separators=(",", ":")) == json.dumps(
        pre["capabilities_nuclear"], sort_keys=True, separators=(",", ":")
    )
    assert "candidates" not in json.dumps(ionmc.capabilities())
    # the CAP-1 sweep is bitwise (no candidate dimension in contract.Matrix)
    mod = _flip()
    snap = mod.snapshot_contract()
    assert mod.encode_sweep(snap["cap1_sweep"]) == {
        k: v for k, v in pre.items() if k.startswith("cap1_sweep_")
    }
    assert "source" not in CANDIDATE_LITERAL[0]
    assert flip is not None


# -- test 6: results persist / read back / binding / contract replay -------------------------------


def _run_saved(c: Any, tmp_path: Path) -> Any:
    from ionmc import results
    from ionmc.simulation import Simulation

    small = dataclasses.replace(c, run=dataclasses.replace(c.run, n_histories=8, n_batches=2))
    r = Simulation(small).run()
    return results.load(results.save(r, tmp_path / "bundle"))


def test_candidate_result_persists_reads_back_and_binds(base: Any, tmp_path: Path) -> None:
    from ionmc import results

    loaded = _run_saved(_cand(base), tmp_path)  # shape + binding + contract replay at load
    nuc = loaded.doc["effective"]["nuclear"]
    assert nuc["ion_candidate"] == RECORD_LITERAL and nuc["table_id"] == CAND_ID
    assert loaded.doc["requested"]["physics"]["nuclear_ion_candidate"] == "a12-k"
    bad = json.loads(json.dumps(loaded.doc))
    bad["effective"]["nuclear"]["ion_candidate"]["name"] = "a12-x"
    with pytest.raises(results.ResultFormatError, match="ion_candidate"):
        results._check_effective_binding(bad)
    bad = json.loads(json.dumps(loaded.doc))
    del bad["effective"]["nuclear"]["ion_candidate"]
    with pytest.raises(results.ResultFormatError, match="ion_candidate presence"):
        results._check_effective_binding(bad)
    bad = json.loads(json.dumps(loaded.doc))
    bad["requested"]["physics"].pop("nuclear_ion_candidate")
    with pytest.raises(results.ResultFormatError):
        results._check_effective_binding(bad)


def test_default_result_persists_without_the_block(base: Any, tmp_path: Path) -> None:
    loaded = _run_saved(base, tmp_path)
    assert "ion_candidate" not in loaded.doc["effective"]["nuclear"]
    assert "nuclear_ion_candidate" not in loaded.doc["requested"]["physics"]


def test_contract_replay_for_candidate_and_none(base: Any) -> None:
    from ionmc import contract

    for c in (base, _cand(base)):
        eff = cfg.validate(c)
        contract.reconcile(c, eff)  # candidate request <-> effective block; none: no block
    eff_none = cfg.validate(base).summary()
    eff_none["nuclear"]["ion_candidate"] = dict(RECORD_LITERAL)
    with pytest.raises(UnsupportedCombinationError, match="ion_candidate"):
        contract.reconcile(base, eff_none)


# -- LV / cache-only: the real candidate table -----------------------------------------------------


def _need(path: Path) -> None:
    if not path.is_file():
        msg = f"{path.name} not in the cache"
        if os.environ.get("IONMC_REQUIRE_DATA") == "1" or LV:
            pytest.fail(("IONMC_REQUIRE_DATA=1 but " if not LV else "IONMC_LV_TIER=1 but ") + msg)
        pytest.skip(msg)


def _real_paths() -> tuple[Path, Path]:
    d = cache.resolve_cache_dir(None) / "derived"
    return (
        d / f"{ac.FILE_PREFIX}{CAND_ID}.npz",
        d / f"nuclear-ion-{DEFAULT_ID}.npz",
    )


def _real_cfg(world_mp: pytest.MonkeyPatch | None = None, *, backend: str = "python") -> Any:
    """The PAR-HIST C 250 world with the REAL candidate table (no loader patch)."""
    PH = _flip()._par_hist()
    world = _world()
    with pytest.MonkeyPatch.context() as mp:
        eff = PH._c250(world, mp)
    c = eff.requested
    ph = dataclasses.replace(c.physics, nuclear_table_id=CAND_ID, nuclear_ion_candidate="a12-k")
    run = dataclasses.replace(c.run, backend=backend, precision="float64")
    return dataclasses.replace(c, physics=ph, run=run)


@lv
def test_lv_candidate_eff_table_equals_loader_arrays() -> None:  # pragma: no cover
    for p in _real_paths():
        _need(p)
    eff = cfg.validate(_real_cfg())
    t = eff.ion_nuclear.table
    ref = ac.load_candidate_a12(None, CAND_ID, allow_a12_candidate=True)
    assert t.table_id == ref.table_id == CAND_ID and t.info["npz_sha256"] == ref.info["npz_sha256"]
    assert set(t.arrays) == set(ref.arrays)
    for k, a in ref.arrays.items():
        assert np.array_equal(np.asarray(t.arrays[k]), np.asarray(a)), k
    assert eff.ion_nuclear.summary()["ion_candidate"] == RECORD_LITERAL


@lv
def test_lv_he_and_o_blocks_bitwise_to_the_default_table() -> None:  # pragma: no cover
    from ionmc.nuclear.ion_tables import ARRAY_SCHEMA

    for p in _real_paths():
        _need(p)
    k = ac.load_candidate_a12(None, CAND_ID, allow_a12_candidate=True)
    d = NuclearIonTable.load(DEFAULT_ID, cache.resolve_cache_dir(None))
    for name in ("grid_e_per_u", "sigma_r_mb", "n_r"):  # grid, sigma_R and n_r: whole arrays
        assert np.array_equal(k.arrays[name], d.arrays[name]), name
    per_projectile = [n for n, (shape, _dt) in ARRAY_SCHEMA.items() if shape[0] == "P"]
    assert per_projectile
    for proj in ((2, 4), (8, 16)):  # the 4He and 16O blocks
        pk, pd = k.projectiles.index(proj), d.projectiles.index(proj)
        for name in per_projectile:
            a, b = np.asarray(k.arrays[name][pk]), np.asarray(d.arrays[name][pd])
            assert a.dtype == b.dtype and a.tobytes() == b.tobytes(), (proj, name)


@lv
def test_lv_warp_cpu_host_pack_equals_device_readback() -> None:  # pragma: no cover
    from ionmc.transport import ion_nuclear_device as D

    for p in _real_paths():
        _need(p)
    eff = cfg.validate(_real_cfg(backend="warp-cpu"))
    host = D.build_host_pack(eff.ion_nuclear, eff)
    back = D.readback(D.upload(host, "cpu"))
    assert set(back) == set(host.arrays)
    for name, arr in host.arrays.items():
        assert back[name].tobytes() == arr.tobytes(), name
    # the 12C rows against the host candidate table
    it = eff.ion_nuclear
    assert it.table.table_id == CAND_ID
    sid12 = next(i for i, p in it.species.items() if (p.z, p.a) == (6, 12))
    assert sid12 in host.sid_list


# -- test 11: the candidate-path pin (generated LATER at the clean selector commit) ----------------

PIN_NOTE = "regression guard, not an independent reference"
PIN_N = 20
# the PY-REF node P9 (campaign main C 250) seed, _v3_009_pyref_pin.P9_SEED (frag9 row 18, k = 1);
# no campaign seed is consumed
PIN_SEED = 20900000 + 100 * 18 + 1


def _pin_compute() -> dict[str, Any]:
    """12C 250 MeV/u (PAR-HIST ``_c250`` world), 20 histories, "a12-k", python, fixed seed."""
    from ionmc.transport import reference as ref

    pin = _flip().PIN
    c = _real_cfg()
    c = dataclasses.replace(c, run=dataclasses.replace(c.run, seed=PIN_SEED, n_histories=PIN_N))
    eff = cfg.validate(c)
    captured: dict[str, Any] = {}
    real = ref.rows_to_partial

    def spy(h0: int, h1: int, tally_rows: Any, counter_rows: Any, *a: Any, **k: Any) -> Any:
        captured["t"] = np.array(tally_rows, copy=True)
        captured["c"] = np.array(counter_rows, copy=True)
        return real(h0, h1, tally_rows, counter_rows, *a, **k)

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(ref, "rows_to_partial", spy)
        runner = ref._Reference(eff)
        part = runner.run_range(0, PIN_N)
    comps = pin.components_of(runner, part, captured["t"], captured["c"])
    return {
        "digest": pin.stream_digest(comps),
        "components": comps,
        "table_id": eff.ion_nuclear.table.table_id,
        "npz_sha256": eff.ion_nuclear.table.info.get("npz_sha256"),
        "ion_candidate": eff.ion_nuclear.summary()["ion_candidate"],
        "n": PIN_N,
        "seed": PIN_SEED,
    }


def write_a13_candidate_pin() -> None:
    """Generate ``data/v3_009_a13_candidate_pin_host.json`` ONCE at the clean selector commit::

        .venv/bin/python tests/ionmc/test_v3_009_a13_selector.py --write-pin

    (needs the real candidate table in the cache; never regenerated afterwards)."""
    commit = subprocess.run(
        PRE_A13_COMMIT_CMD, capture_output=True, text=True, check=True, cwd=HERE
    ).stdout.strip()
    doc = {
        "selector_commit": commit,
        "fingerprint": _flip().PIN.fingerprint(),
        "note": PIN_NOTE,
        **_pin_compute(),
    }
    A13_PIN.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")


@lv
def test_lv_candidate_path_pin() -> None:  # pragma: no cover
    for p in _real_paths():
        _need(p)
    if not A13_PIN.is_file():
        pytest.skip("candidate-path pin not generated yet (generated at the clean selector commit)")
    pin = json.loads(A13_PIN.read_text())
    assert pin["note"] == PIN_NOTE
    here = _flip().PIN.fingerprint()
    if pin["fingerprint"] != here:
        pytest.skip(f"host-bound pin: recorded {pin['fingerprint']} != this host {here}")
    got = _pin_compute()
    for k in ("table_id", "npz_sha256", "ion_candidate", "n", "seed"):
        assert got[k] == pin[k], k
    bad = [k for k in pin["components"] if got["components"].get(k) != pin["components"][k]]
    assert not bad, bad
    assert got["digest"] == pin["digest"]


# -- configio dataset verification is candidate-aware (review REVIEW-076d80e2, F1) ----------------


def test_dataset_ids_takes_the_candidate_branch_only_for_a12_k(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    DatasetError = configio.DatasetError
    calls: list[tuple[Any, ...]] = []

    def fake(cdir: Any, tid: str, *, allow_a12_candidate: bool) -> None:
        calls.append((Path(cdir), tid, allow_a12_candidate))

    monkeypatch.setattr(ac, "load_candidate_a12", fake)
    ids = configio._dataset_ids(
        "bethe-ionmc-v3", (), True, CAND_ID, tmp_path, "a12-k", projectile_z=6
    )
    assert calls == [(tmp_path, CAND_ID, True)]
    assert ids == (f"{ac.FILE_PREFIX}{CAND_ID}",)
    for kw in ({}, {"nuclear_ion_candidate": "none"}):  # [REVIEW-ccd8158d] refused BEFORE the probe
        calls.clear()
        with pytest.raises(UnsupportedCombinationError, match="ion-nuclear-candidate-explicit"):
            configio._dataset_ids("bethe-ionmc-v3", (), True, CAND_ID, tmp_path, **kw)
        assert calls == []
    with pytest.raises(DatasetError, match="nuclear table"):  # the default path: the proton probe
        configio._dataset_ids("bethe-ionmc-v3", (), True, DEFAULT_ID, tmp_path, "none")
    assert configio._dataset_ids("bethe-ionmc-v3", (), False, None, tmp_path, "a12-k") == ()

    def boom(*_a: Any, **_k: Any) -> None:
        raise ac.NuclearTableStaleError("stale")

    monkeypatch.setattr(ac, "load_candidate_a12", boom)
    with pytest.raises(DatasetError, match="stale"):
        configio._dataset_ids(
            "bethe-ionmc-v3", (), True, CAND_ID, tmp_path, "a12-k", projectile_z=6
        )


def test_physics_from_and_verify_datasets_pass_the_selector(
    base: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: list[Any] = []

    def spy(*a: Any, **k: Any) -> tuple[str, ...]:  # [REVIEW-e696cf3e] + projectile_z keyword
        seen.append(a[5])
        return ()

    monkeypatch.setattr(configio, "_dataset_ids", spy)
    for value in ("a12-k", "none"):
        configio._physics_from(
            {
                "nuclear": True,
                "nuclear_table_id": CAND_ID if value == "a12-k" else DEFAULT_ID,
                "stopping_model": "bethe-ionmc-v1",
                "nuclear_ion_candidate": value,
            }
        )
    configio._physics_from({"nuclear": False, "stopping_model": "bethe-ionmc-v1"})
    configio.verify_datasets(_cand(base))
    assert seen == ["a12-k", "none", "none", "a12-k"]


def _lv_toml(tmp_path: Path) -> Path:
    toml = tmp_path / "cand_c12.toml"
    toml.write_text(
        "\n".join(
            [
                'schema = "ionmc.config"',
                'schema_version = "1.0"',
                "[source]",
                'projectile = "carbon12"',
                "position_mm = [0.0, 0.0, -5.0]",
                "direction = [0.0, 0.0, 1.0]",
                "kinetic_energy_mev = 3000.0",
                "[geometry]",
                'type = "box"',
                "lower_mm = [-10.0, -10.0, 0.0]",
                "size_mm = [20.0, 20.0, 200.0]",
                'material = "water"',
                "[[scoring]]",
                'name = "dose"',
                "origin_mm = [-10.0, -10.0, 0.0]",
                "spacing_mm = [10.0, 10.0, 10.0]",
                "shape = [2, 2, 20]",
                "[physics]",
                "nuclear = true",
                f'nuclear_table_id = "{CAND_ID}"',
                'nuclear_ion_candidate = "a12-k"',
                'stopping_model = "bethe-ionmc-v1"',
                "[run]",
                'backend = "python"',
                'precision = "float64"',
                "seed = 5",
                "n_histories = 4",
                "n_batches = 2",
                "",
            ]
        ),
        encoding="utf-8",
    )
    return toml


@lv
def test_lv_toml_and_cli_check_load_the_candidate_arm(  # pragma: no cover
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    from ionmc.cli import main

    _need(_real_paths()[0])
    toml = _lv_toml(tmp_path)
    loaded = configio.load_toml_full(toml)
    assert loaded.config.physics.nuclear_ion_candidate == "a12-k"
    assert configio.verify_datasets(loaded.config)[-1] == f"{ac.FILE_PREFIX}{CAND_ID}"
    assert main(["check", str(toml)]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["nuclear"]["ion_candidate"] == RECORD_LITERAL


# -- selector semantics are validated BEFORE any dataset probe (review REVIEW-ccd8158d) -----------


def _sel_toml(tmp_path: Path, table_id: str, selector: str | None, name: str = "sel.toml") -> Path:
    lines = _lv_toml(tmp_path).read_text(encoding="utf-8").splitlines()
    out = [ln for ln in lines if not ln.startswith(("nuclear_table_id", "nuclear_ion_candidate"))]
    at = out.index("[physics]") + 1
    extra = [f'nuclear_table_id = "{table_id}"']
    if selector is not None:
        extra.append(f'nuclear_ion_candidate = "{selector}"')
    toml = tmp_path / name
    toml.write_text("\n".join([*out[:at], *extra, *out[at:], ""]), encoding="utf-8")
    return toml


INVALID_PAIRINGS = (
    pytest.param(DEFAULT_ID, "a12-k", id="a12-k+default-id"),
    pytest.param(CAND_ID, "none", id="candidate-id+none"),
    pytest.param(CAND_ID, None, id="candidate-id+absent"),
    pytest.param(DEFAULT_ID, "bogus", id="unknown-selector"),
)


@pytest.fixture
def empty_cache(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """An empty cache: any dataset probe would be a DatasetError, so a rule refusal proves that
    the validation ran first."""
    cdir = tmp_path / "empty-cache"
    cdir.mkdir()
    monkeypatch.setenv(cache.CACHE_ENV, str(cdir))
    return cdir


@pytest.mark.parametrize(("table_id", "selector"), INVALID_PAIRINGS)
def test_invalid_pairing_is_the_rule_refusal_through_the_loader(
    tmp_path: Path, empty_cache: Path, table_id: str, selector: str | None
) -> None:
    toml = _sel_toml(tmp_path, table_id, selector)
    with pytest.raises(UnsupportedCombinationError) as ei:
        configio.load_toml_full(toml)
    assert not isinstance(ei.value, configio.DatasetError)
    msg = str(ei.value)
    assert "ion-nuclear-candidate-explicit" in msg or "nuclear_ion_candidate" in msg
    assert "bogus" in msg or "ion-nuclear-candidate-explicit" in msg


@pytest.mark.parametrize(("table_id", "selector"), INVALID_PAIRINGS)
def test_invalid_pairing_is_the_rule_refusal_through_cli_check(
    tmp_path: Path,
    empty_cache: Path,
    capsys: pytest.CaptureFixture[str],
    table_id: str,
    selector: str | None,
) -> None:
    from ionmc.cli import main

    toml = _sel_toml(tmp_path, table_id, selector)
    assert main(["check", str(toml)]) != 0
    err = capsys.readouterr().err
    assert "ion-nuclear-candidate-explicit" in err or "bogus" in err
    assert "missing dataset" not in err and "cache object" not in err


def test_pairing_helper_is_the_single_source_with_validate(base: Any) -> None:
    with pytest.raises(UnsupportedCombinationError, match="ion-nuclear-candidate-explicit"):
        cfg.check_ion_candidate_pairing("a12-k", DEFAULT_ID)
    with pytest.raises(UnsupportedCombinationError, match="ion-nuclear-candidate-explicit"):
        cfg.check_ion_candidate_pairing("none", CAND_ID)
    with pytest.raises(UnsupportedCombinationError, match="nuclear_ion_candidate"):
        cfg.check_ion_candidate_pairing("bogus", None)
    cfg.check_ion_candidate_pairing("a12-k", CAND_ID)
    cfg.check_ion_candidate_pairing("none", DEFAULT_ID)
    cfg.check_ion_candidate_pairing("none", None)


def _proton_a12k_toml(tmp_path: Path) -> Path:
    text = _lv_toml(tmp_path).read_text(encoding="utf-8")
    text = text.replace('projectile = "carbon12"', 'projectile = "proton"')
    text = text.replace("kinetic_energy_mev = 3000.0", "kinetic_energy_mev = 150.0")
    toml = tmp_path / "proton_a12k.toml"
    toml.write_text(text, encoding="utf-8")
    return toml


def test_proton_candidate_toml_is_the_ion_only_refusal_through_the_loader(
    tmp_path: Path, empty_cache: Path
) -> None:
    # [REVIEW-7e20b836] unpatched _dataset_ids, empty cache: the rule, not a DatasetError
    toml = _proton_a12k_toml(tmp_path)
    with pytest.raises(UnsupportedCombinationError, match="ion-nuclear-candidate-ion-only") as ei:
        configio.load_toml_full(toml)
    assert not isinstance(ei.value, configio.DatasetError)


def test_proton_candidate_toml_is_the_ion_only_refusal_through_cli_check(
    tmp_path: Path, empty_cache: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    from ionmc.cli import main

    assert main(["check", str(_proton_a12k_toml(tmp_path))]) != 0
    err = capsys.readouterr().err
    assert "ion-nuclear-candidate-ion-only" in err
    assert "missing dataset" not in err and "cache object" not in err


def test_ion_only_helper_equals_validate_refusal(base: Any) -> None:
    proton = species_by_name("proton").projectile
    psrc = dataclasses.replace(base.source, projectile=proton, kinetic_energy_mev=150.0)
    pc = dataclasses.replace(_cand(base), source=psrc, tallies=(), lookups=())
    with pytest.raises(UnsupportedCombinationError) as ev:
        cfg.validate(pc)
    with pytest.raises(UnsupportedCombinationError) as eh:
        cfg.check_ion_candidate_projectile("a12-k", 1, True)
    assert str(ev.value) == str(eh.value)
    with pytest.raises(UnsupportedCombinationError, match="ion-nuclear-candidate-ion-only"):
        cfg.check_ion_candidate_projectile("a12-k", 6, False)
    cfg.check_ion_candidate_projectile("a12-k", 6, True)
    cfg.check_ion_candidate_projectile("none", 1, False)


def test_valid_default_toml_path_calls_dataset_ids_as_before(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls: list[tuple[Any, ...]] = []

    def spy(*args: Any, **kwargs: Any) -> tuple[str, ...]:
        calls.append((args, kwargs))
        return ()

    monkeypatch.setattr(configio, "_dataset_ids", spy)
    configio.load_toml_full(_sel_toml(tmp_path, DEFAULT_ID, None, "default.toml"))
    # [2026-12-20, REVIEW-e696cf3e] the parsed projectile Z (carbon12 = 6) reaches the check
    kw = {"projectile_z": 6}
    assert calls == [(("bethe-ionmc-v1", (), True, DEFAULT_ID, None, "none"), kw)]
    calls.clear()
    configio.load_toml_full(_sel_toml(tmp_path, CAND_ID, "a12-k", "cand.toml"))
    assert calls == [(("bethe-ionmc-v1", (), True, CAND_ID, None, "a12-k"), kw)]


# -- ordinary ion + nuclear configurations verify the ION table (review REVIEW-e696cf3e) ----------


def test_ion_toml_with_selector_none_dispatches_to_the_ion_loader(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Unpatched ``_dataset_ids``: only the ion loader is spied; a Z >= 2 TOML never probes the
    proton sidecar (the empty cache would make that a DatasetError)."""
    cdir = tmp_path / "cache"
    cdir.mkdir()
    monkeypatch.setenv(cache.CACHE_ENV, str(cdir))
    calls: list[tuple[Any, ...]] = []

    def fake(table_id: str, cache_dir: Any = None, **kw: Any) -> None:
        calls.append((table_id, Path(cache_dir), kw))

    monkeypatch.setattr(NuclearIonTable, "load", staticmethod(fake))
    loaded = configio.load_toml_full(_sel_toml(tmp_path, DEFAULT_ID, None, "ion.toml"))
    assert calls == [(DEFAULT_ID, cdir, {})]
    assert configio.verify_datasets(loaded.config)[-1] == f"nuclear-ion-{DEFAULT_ID}"
    assert calls[-1] == (DEFAULT_ID, cdir, {}) and len(calls) == 2


def test_ion_toml_loader_refusal_is_a_dataset_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cdir = tmp_path / "cache"
    cdir.mkdir()
    monkeypatch.setenv(cache.CACHE_ENV, str(cdir))
    toml = _sel_toml(tmp_path, DEFAULT_ID, None, "ion.toml")
    with pytest.raises(configio.DatasetError, match="nuclear table .*is not in"):
        configio.load_toml_full(toml)


def test_proton_nuclear_dispatch_is_the_unchanged_proton_probe(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from ionmc.nuclear import tables as ptables

    (tmp_path / "derived").mkdir()
    (tmp_path / "derived" / f"nuclear-proton-{DEFAULT_ID}.json").write_text('{"sources": []}')
    calls: list[tuple[Any, ...]] = []
    monkeypatch.setattr(
        ptables.NuclearTable, "load", staticmethod(lambda c, t: calls.append((Path(c), t)))
    )

    def no_ion(*_a: Any, **_k: Any) -> None:
        raise AssertionError("the ion loader must not run for a proton run")

    monkeypatch.setattr(NuclearIonTable, "load", staticmethod(no_ion))
    for kw in ({}, {"projectile_z": 1}):
        ids = configio._dataset_ids("bethe-ionmc-v3", (), True, DEFAULT_ID, tmp_path, "none", **kw)
        assert ids == (f"nuclear-proton-{DEFAULT_ID}",)
    assert calls == [(tmp_path, DEFAULT_ID)] * 2


@lv
@pytest.mark.parametrize("projectile", ["carbon12", "oxygen16"])
def test_lv_default_table_toml_and_cli_check_load_for_ions(  # pragma: no cover
    tmp_path: Path, capsys: pytest.CaptureFixture[str], projectile: str
) -> None:
    from ionmc.cli import main

    _need(_real_paths()[1])
    toml = _sel_toml(tmp_path, DEFAULT_ID, None, f"{projectile}.toml")
    toml.write_text(
        toml.read_text(encoding="utf-8").replace("carbon12", projectile), encoding="utf-8"
    )
    loaded = configio.load_toml_full(toml)
    assert loaded.config.physics.nuclear_ion_candidate == "none"
    assert configio.verify_datasets(loaded.config)[-1] == f"nuclear-ion-{DEFAULT_ID}"
    assert main(["check", str(toml)]) == 0
    capsys.readouterr()


def _unpatched_run(tmp_path: Path, table_id: str, selector: str | None) -> dict[str, Any]:
    """``ionmc run`` on a 12C nuclear TOML with the real ``_dataset_ids`` (no monkeypatch)."""
    from ionmc.cli import main

    toml = _sel_toml(tmp_path, table_id, selector, "run.toml")
    toml.write_text(
        toml.read_text(encoding="utf-8").replace("seed = 5", "seed = 20901802"),
        encoding="utf-8",
    )  # outside every campaign seed range (adjacent to the PY-REF P9 seed 20901801)
    out = tmp_path / "bundle"
    assert main(["run", str(toml), "--out", str(out)]) == 0
    result = out / "result.json"
    assert result.is_file()
    return json.loads(result.read_text(encoding="utf-8"))["effective"]["nuclear"]  # type: ignore[no-any-return]


@lv
def test_lv_unpatched_run_default_table_has_no_candidate_block(  # pragma: no cover
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """REVIEW-499a1553 minor: unpatched run path (default ion table, no candidate key)."""
    _need(_real_paths()[1])
    nuc = _unpatched_run(tmp_path, DEFAULT_ID, None)
    capsys.readouterr()
    assert nuc["table_id"] == DEFAULT_ID
    assert "ion_candidate" not in nuc


@lv
def test_lv_unpatched_run_candidate_arm_carries_the_candidate_block(  # pragma: no cover
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """REVIEW-499a1553 minor: unpatched run path (candidate arm "a12-k")."""
    _need(_real_paths()[0])
    nuc = _unpatched_run(tmp_path, cfg.A13_CANDIDATE_TABLE_ID, "a12-k")
    capsys.readouterr()
    assert nuc["table_id"] == CAND_ID
    assert nuc["ion_candidate"]["name"] == "a12-k"


if __name__ == "__main__":
    if sys.argv[1:] != ["--write-pin"]:
        raise SystemExit("usage: test_v3_009_a13_selector.py --write-pin")
    write_a13_candidate_pin()

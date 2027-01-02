"""V3-009 CAP-B1 flip (plan row CAP-B1, B1.4): the public contract of ion + nuclear on warp-cpu
float64, the dated pre-flip history fixture and the validate-level refusals.

``snapshot_contract`` generates both the history fixture (written at the unmodified tree 0fe30eb,
2026-12-16) and the live view the flip test compares against it.  Synthetic fixtures only; not a
clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pytest

import ionmc
from ionmc import config as cfg
from ionmc import contract
from ionmc.errors import UnsupportedCombinationError
from ionmc.sources import Beamlet, BeamletSet
from ionmc.species import species_by_name
from ionmc.transport import warp_ion_nuclear as WN


def _load_pin() -> Any:  # the PAR-HIST fixture loader (tests/ionmc/_v3_009_pyref_pin.py)
    if "v3009_pyref_pin" in sys.modules:
        return sys.modules["v3009_pyref_pin"]
    p = Path(__file__).resolve().parent / "_v3_009_pyref_pin.py"
    spec = importlib.util.spec_from_file_location("v3009_pyref_pin", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_pyref_pin"] = mod
    spec.loader.exec_module(mod)
    return mod


PIN = _load_pin()
W = PIN.world_module()


def _p2(world: Any, mp: pytest.MonkeyPatch) -> Any:  # the PAR-HIST P2 case (12C, synthetic table)
    return PIN.CONFIGS["P2"][3](world, mp)


HISTORY = Path(__file__).resolve().parent / "data" / "cap_b1_history" / "pre-flip-2026-12-16.json"
PRE_FLIP_COMMIT = "0fe30eb8145ef931e2ab8ae6c0db0e5273204c54"


def _key(o: contract.Outcome) -> str:
    return "|".join(
        (o.species, o.domain_class, o.backend, o.precision, str(o.nuclear), o.tallies,
         str(o.trace), o.model, o.source, str(o.workers))
    )  # fmt: skip


def snapshot_contract() -> dict[str, Any]:
    """The contract view compared by the flip test: the capability report's nuclear section, the
    ``declared`` section and the CAP-1 sweep (pencil + beamlets, nuclear off/on, workers 1 and 2,
    no nuclear table: declared-supported nuclear cells are ``not-evaluated``).  Keys of
    ``cap1_sweep``: species|domain_class|backend|precision|nuclear|tallies|trace|model|source
    |workers."""
    matrix = contract.Matrix(nuclear=(False, True), sources=("pencil", "beamlets"), workers=(1, 2))
    sweep = {
        _key(o): {"declared": o.declared, "rule": o.rule, "actual": o.actual, "verdict": o.verdict}
        for o in contract.sweep(matrix)
    }
    assert len(sweep) == matrix.size()
    return {
        "date": "2026-12-16",
        "commit": PRE_FLIP_COMMIT,
        "status": "superseded by the CAP-B1 flip; history only",
        "nuclear_section": ionmc.capabilities(nuclear=True)["nuclear"],
        "declared": ionmc.capabilities()["declared"],
        "cap1_sweep": sweep,
    }


SWEEP_KEY_FIELDS = (
    "species", "domain_class", "backend", "precision", "nuclear", "tallies", "trace", "model",
    "source", "workers",
)  # fmt: skip
SWEEP_OUTCOME_FIELDS = ("declared", "rule", "actual", "verdict")
SWEEP_ENCODING = "v2-nested"


def encode_sweep(cells: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Lossless compact form of ``cap1_sweep``: the distinct (declared, rule, actual, verdict)
    outcomes are listed once and the cells form a nested dict over the ten key fields whose leaf is
    the outcome index."""
    outcomes: list[list[Any]] = []
    index: dict[str, int] = {}
    nested: dict[str, Any] = {}
    for key, cell in cells.items():
        parts = key.split("|")
        assert len(parts) == len(SWEEP_KEY_FIELDS) and set(cell) == set(SWEEP_OUTCOME_FIELDS)
        outcome = [cell[f] for f in SWEEP_OUTCOME_FIELDS]
        slot = index.setdefault(json.dumps(outcome), len(outcomes))
        if slot == len(outcomes):
            outcomes.append(outcome)
        node = nested
        for part in parts[:-1]:
            node = node.setdefault(part, {})
        node[parts[-1]] = slot
    return {
        "cap1_sweep_encoding": SWEEP_ENCODING,
        "cap1_sweep_fields": list(SWEEP_KEY_FIELDS),
        "cap1_sweep_outcome_fields": list(SWEEP_OUTCOME_FIELDS),
        "cap1_sweep_outcomes": outcomes,
        "cap1_sweep_nested": nested,
    }


def decode_sweep(doc: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Inverse of :func:`encode_sweep`: the flat ``species|...|workers`` -> outcome dict."""
    assert doc["cap1_sweep_encoding"] == SWEEP_ENCODING
    assert tuple(doc["cap1_sweep_fields"]) == SWEEP_KEY_FIELDS
    fields = doc["cap1_sweep_outcome_fields"]
    outcomes = doc["cap1_sweep_outcomes"]
    flat: dict[str, dict[str, Any]] = {}

    def walk(node: dict[str, Any], prefix: tuple[str, ...]) -> None:
        for part, child in node.items():
            if isinstance(child, dict):
                walk(child, (*prefix, part))
            else:
                flat["|".join((*prefix, part))] = dict(zip(fields, outcomes[child], strict=True))

    walk(doc["cap1_sweep_nested"], ())
    return flat


def write_history_fixture(path: Path = HISTORY) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    doc = snapshot_contract()
    doc.update(encode_sweep(doc.pop("cap1_sweep")))
    path.write_text(json.dumps(doc, sort_keys=True, separators=(",", ":")) + "\n")


# -- C.4: the flip changes exactly the enumerated cells -------------------------------------------


def _load_history() -> dict[str, Any]:
    doc: dict[str, Any] = json.loads(HISTORY.read_text())
    for k in [k for k in doc if k.startswith("cap1_sweep_")]:
        del doc[k]
    doc["cap1_sweep"] = decode_sweep(json.loads(HISTORY.read_text()))
    return doc


def test_cap_b1_history_fixture_is_compact_and_lossless() -> None:
    assert HISTORY.stat().st_size < 600_000
    doc = json.loads(HISTORY.read_text())
    decoded = decode_sweep(doc)
    assert len(decoded) == 9216 and doc["commit"] == PRE_FLIP_COMMIT
    assert decode_sweep(encode_sweep(decoded)) == decoded
    assert encode_sweep(decoded) == {k: v for k, v in doc.items() if k.startswith("cap1_sweep_")}


def test_cap_b1_history_fixture_is_pre_flip() -> None:
    h = _load_history()
    assert h["date"] == "2026-12-16" and h["commit"] == PRE_FLIP_COMMIT
    assert h["status"] == "superseded by the CAP-B1 flip; history only"
    assert h["nuclear_section"]["warp_backends"] == "not before V3-005B (rejected before transport)"
    assert h["nuclear_section"]["backends"] == ["python"]
    assert len(h["cap1_sweep"]) == 9216 and "ion_nuclear_run_combinations" not in h["declared"]


def _cell(key: str) -> dict[str, str]:
    f = key.split("|")
    names = ("species", "domain", "backend", "precision", "nuclear", "tallies", "trace", "model",
             "source", "workers")  # fmt: skip
    return dict(zip(names, f, strict=True))


def test_cap_b1_flip_changes_exactly_the_enumerated_cells() -> None:
    old = _load_history()
    live = snapshot_contract()
    old_sweep, new_sweep = old["cap1_sweep"], live["cap1_sweep"]
    assert old_sweep.keys() == new_sweep.keys()
    ions = {s.name for s in contract.SPECIES if s.z >= 2}
    changed = {k for k in old_sweep if old_sweep[k] != new_sweep[k]}
    assert changed  # not vacuous
    for k, o in old_sweep.items():  # every proton and every nuclear=False cell is identical
        c = _cell(k)
        if c["species"] not in ions or c["nuclear"] == "False" or c["backend"] == "python":
            assert new_sweep[k] == o, k
    for k in changed:  # the enumerated classes: ion x warp x nuclear, formerly nuclear-python-only
        c, o, n = _cell(k), old_sweep[k], new_sweep[k]
        assert c["species"] in ions and c["nuclear"] == "True" and c["backend"] != "python", k
        assert o["rule"] == "nuclear-python-only" and o["declared"] == contract.UNSUPPORTED, k
        if c["source"] == "beamlets":  # the beamlet predicate precedes the pencil ones
            assert n["rule"] == "ion-nuclear-warp-pencil-only", k
        elif c["backend"] == "warp-cuda":
            assert n["rule"] == "ion-nuclear-warp-cpu-only", k
        elif c["precision"] == "float32":
            assert n["rule"] == "ion-nuclear-float64-only", k
        elif c["workers"] == "2":
            assert n["rule"] == "ion-nuclear-warp-single-process", k
        else:  # warp-cpu float64 pencil single-process: the flip itself (or a later predicate)
            later = ("supported", "trace-float64-only", "tallies-need-channel-backend")
            assert n["rule"] in later or (  # an out-of-domain energy is refused first
                n["rule"] == "source-energy-domain" and c["domain"] in ("below", "above")
            ), k
    # the old rule held for every ion nuclear warp cell that reached it, and none stayed behind
    stale = [k for k, v in new_sweep.items() if v["rule"] == "nuclear-python-only"]
    assert stale and all(_cell(k)["species"] == "proton" for k in stale)
    flipped = [k for k in changed if new_sweep[k]["rule"] == "supported"]
    assert flipped and all(
        _cell(k)["backend"] == "warp-cpu" and _cell(k)["precision"] == "float64" for k in flipped
    )
    assert not [k for k, v in new_sweep.items() if v["verdict"] in ("third", "disagree")]
    # declared: the proton table is byte-identical, the ion table is new
    decl = dict(live["declared"])
    ion_table = decl.pop("ion_nuclear_run_combinations")
    assert decl == old["declared"]
    assert {(r["backend"], r["precision"]) for r in ion_table if r["status"] == contract.OK} >= {
        ("python", "float64"),
        ("warp-cpu", "float64"),  # fmt: skip
    }


def test_ion_nuclear_predicate_identical_across_ion_projectiles() -> None:
    ions = [s for s in contract.SPECIES if s.z >= 2]
    assert len(ions) >= 2
    import itertools

    for b, p, t, tr, wk in itertools.product(
        cfg.BACKENDS, cfg.PRECISIONS, (False, True), (False, True), (1, 2)
    ):
        ref = contract.run_combination_status(b, p, True, t, tr, wk, ions[0])
        for s in ions[1:]:
            assert contract.run_combination_status(b, p, True, t, tr, wk, s) == ref
            assert contract.beamlet_combination_status(
                b, p, True, False, False, 1, s
            ) == contract.beamlet_combination_status(b, p, True, False, False, 1, ions[0])


# -- C.5: validate-level refusals -----------------------------------------------------------------


def _refused(base: Any, rule: str, **run: Any) -> None:
    c = dataclasses.replace(base, run=dataclasses.replace(base.run, **run))
    with pytest.raises(UnsupportedCombinationError) as ei:
        cfg.validate(c)
    assert rule in str(ei.value), str(ei.value)


def test_cap_b1_validate_refusals() -> None:
    world = W.get_world()
    with pytest.MonkeyPatch.context() as mp:
        eff = _p2(world, mp)
        base = eff.requested
        assert base.run.backend == "python" and base.run.cpu_workers == 1
        cfg.validate(base)  # the python twin passes
        ok = dataclasses.replace(base, run=dataclasses.replace(base.run, backend="warp-cpu"))
        cfg.validate(ok)  # warp-cpu float64 pencil single-process passes
        _refused(base, "ion-nuclear-warp-cpu-only", backend="warp-cuda")  # no CUDA device needed
        _refused(base, "ion-nuclear-warp-cpu-only", backend="warp-cuda", precision="float32")
        _refused(base, "ion-nuclear-float64-only", backend="warp-cpu", precision="float32")
        _refused(base, "ion-nuclear-warp-single-process", backend="warp-cpu", cpu_workers=2)
        src = base.source
        nb = base.run.n_batches
        bset = BeamletSet(
            src.projectile,
            tuple(
                Beamlet((x, 0.0, -5.0), (0.0, 0.0, 1.0), src.kinetic_energy_mev, n_histories=nb)
                for x in (-2.0, 2.0)
            ),
        )
        run = dataclasses.replace(base.run, backend="warp-cpu", n_histories=2 * nb)
        c = dataclasses.replace(base, source=bset, run=run, tallies=(), lookups=())
        with pytest.raises(UnsupportedCombinationError) as ei:
            cfg.validate(c)
        assert "ion-nuclear-warp-pencil-only" in str(ei.value), str(ei.value)
        hinge = dataclasses.replace(base.physics, truncated_hinge_diagnostic=True)
        cfg.validate(dataclasses.replace(base, physics=hinge))  # python accepts it
        with pytest.raises(UnsupportedCombinationError) as ei:
            cfg.validate(dataclasses.replace(ok, physics=hinge))
        assert "truncated_hinge_diagnostic" in str(ei.value)
        # proton + nuclear stays python only (decision 0041)
        proton = species_by_name("proton").projectile
        psrc = dataclasses.replace(src, projectile=proton, kinetic_energy_mev=150.0)
        pc = dataclasses.replace(ok, source=psrc, tallies=(), lookups=())
        with pytest.raises(UnsupportedCombinationError) as ei:
            cfg.validate(pc)
        assert "requires backend 'python'" in str(ei.value), str(ei.value)


# -- the live capability section against the history ----------------------------------------------


def test_cap_b1_nuclear_section_post_flip() -> None:
    old = _load_history()["nuclear_section"]
    live = json.loads(json.dumps(ionmc.capabilities(nuclear=True)["nuclear"]))
    new_keys = {"backends_by_source"}
    changed = {"backends", "warp_backends", "source", "scope_of_the_fields_above", "ion"}
    assert set(live) - set(old) == new_keys
    assert set(old) <= set(live)
    for k in old:
        if k not in changed:
            assert json.dumps(live[k], sort_keys=True) == json.dumps(old[k], sort_keys=True), k
    # the A-13 key `candidates` is compared against
    # tests/ionmc/data/cap_a13_history/pre-a13-2026-12-20.json (test_v3_009_a13_selector.py)
    live["ion"] = {k: v for k, v in live["ion"].items() if k != "candidates"}
    assert {k for k in live["ion"] if k not in old["ion"]} == {
        "backends",
        "backend_qualification",
        "validation_status",  # [V3-009 A-17 (8)(c)]
    }
    for k in old["ion"]:
        assert live["ion"][k] == old["ion"][k], k
    for k in changed - {"ion"}:
        assert live[k] != old[k], k


# -- public warp-cpu run against python (design C.6, C.7) ------------------------------------------


def _par_hist() -> Any:  # the PAR-HIST config fixtures (``_c250``), loaded once by path
    name = "v3009_b1_par_hist"
    if name not in sys.modules:
        p = Path(__file__).resolve().parent / "test_v3_009_b1_par_hist.py"
        spec = importlib.util.spec_from_file_location(name, p)
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
    return sys.modules[name]


def _public_pair(trace: int) -> tuple[Any, Any, Any]:
    PH = _par_hist()
    from ionmc.simulation import Simulation

    world = W.get_world()
    with pytest.MonkeyPatch.context() as mp:
        eff = PH._c250(world, mp)
        base = eff.requested
        diag = dataclasses.replace(base.diagnostics, trace_histories=trace)
        base = dataclasses.replace(
            base, diagnostics=diag, run=dataclasses.replace(base.run, n_histories=8, n_batches=2)
        )
        warp = dataclasses.replace(base, run=dataclasses.replace(base.run, backend="warp-cpu"))
        r_py = Simulation(base).run()
        r_wp = Simulation(warp).run()
    return base, r_py, r_wp


def _assert_public_equal(r_py: Any, r_wp: Any) -> None:
    import numpy as np

    assert r_wp.backend == "warp-cpu" and r_wp.precision == "float64"
    assert r_py.backend == "python"
    assert r_py.counters == r_wp.counters
    for a, b in zip(r_py.grids, r_wp.grids, strict=True):
        for f in ("energy_mev", "batch_energy_mev", "species_energy_mev"):
            assert np.array_equal(getattr(a, f), getattr(b, f)), f
    for fld in dataclasses.fields(r_py.energy_balance):
        x, y = getattr(r_py.energy_balance, fld.name), getattr(r_wp.energy_balance, fld.name)
        if isinstance(x, float):
            assert abs(x - y) <= 1e-12 * max(abs(x), abs(y), 1e-300) + 0.0, fld.name
        else:
            assert x == y, fld.name
    assert r_py.ion_nuclear_tallies.keys() == r_wp.ion_nuclear_tallies.keys()
    for k, x in r_py.ion_nuclear_tallies.items():
        assert abs(x - r_wp.ion_nuclear_tallies[k]) <= 1e-12 * max(abs(x), 1e-300), k
    parts = r_wp.transport_report["partials"]
    assert parts and all(p["backend_qualification"] == WN.BACKEND_QUALIFICATION for p in parts)


def test_cap_b1_public_warp_equals_python_per_history() -> None:
    from ionmc.transport.parity import compare_traces

    _, r_py, r_wp = _public_pair(trace=8)
    _assert_public_equal(r_py, r_wp)
    v = compare_traces(r_py.diagnostics, r_wp.diagnostics, rtol=1e-10, atol=1e-10)
    assert v["pass"], v


def test_cap_b1_public_warp_equals_python_diagnostics_off() -> None:
    _, r_py, r_wp = _public_pair(trace=0)
    _assert_public_equal(r_py, r_wp)


def test_cap_b1_public_persist_roundtrip(tmp_path: Path) -> None:
    from ionmc import report, results

    _, _, r_wp = _public_pair(trace=0)
    dest = results.save(r_wp, tmp_path / "bundle")
    loaded = results.load(dest)  # schema 1.2 validation and invariants
    assert loaded.doc["run"]["backend"] == "warp-cpu"
    assert report.regenerate_report(dest)["report.md"]
    for f in Path(dest).rglob("*"):
        if f.is_file():
            assert b"b1-unqualified" not in f.read_bytes(), f


def test_cap_b1_run_range_routes_to_public_entry() -> None:
    from ionmc.transport import run as R

    assert R.run_range.__module__ == "ionmc.transport.run"
    assert WN.run_qualification is not WN.run_public_range
    with pytest.raises(UnsupportedCombinationError, match="warp-cpu"):
        WN.run_public_range(type("E", (), {"backend": "python"})(), 0, 1)


# -- fix 3 (REVIEW-2b4dc329): the public API docstrings state the backend contract -----------------
def test_cap_b1_api_docstrings_name_the_ion_nuclear_backends() -> None:
    """``help(PhysicsOptions)`` and the controls module agree with the contract: an ion + nuclear
    run is accepted on python and warp-cpu (derived), a proton + nuclear run on python only."""
    import ionmc.nuclear_controls as NC
    from ionmc import contract
    from ionmc.config import ION_PROJECTILES, PROTON, PhysicsOptions

    ion_ok = [b for b in ("python", "warp-cpu", "warp-cuda")
              if contract.run_combination_status(b, "float64", True, False, False, 1,
                                                 ION_PROJECTILES[0])[0] == contract.OK]  # fmt: skip
    proton_ok = [b for b in ("python", "warp-cpu", "warp-cuda")
                 if contract.run_combination_status(b, "float64", True, False, False, 1,
                                                    PROTON)[0] == contract.OK]  # fmt: skip
    assert ion_ok == ["python", "warp-cpu"] and proton_ok == ["python"]
    doc = PhysicsOptions.__doc__ or ""
    assert "warp-cpu float64" in doc and "proton" in doc and "python backend only" in doc
    assert "python backend or the qualified warp-cpu" in doc  # nuclear_control
    mdoc = NC.__doc__ or ""
    assert "python backend or the qualified" in mdoc and "warp-cpu float64 ion path" in mdoc
    assert "ion_event_host" in mdoc  # fragments_local lives in the shared event code

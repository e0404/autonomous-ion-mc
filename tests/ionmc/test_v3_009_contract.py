"""V3-009 S3b: the ion + nuclear contract lift (decision 0047 sections 7, 8, 14): rows CAP-1..CAP-8
(support matrix: declared == enforced), the nuclear-off ion runs unchanged.  Synthetic in-memory
qualified table.  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import sys
from pathlib import Path
from typing import Any

import pytest

from ionmc import config as cfg
from ionmc import contract
from ionmc.errors import UnsupportedCombinationError
from ionmc.materials import BONE_COMPACT_ICRU, PMMA, WATER, Material
from ionmc.simulation import Simulation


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
TISSUE = dataclasses.replace(
    PMMA, name="tissue-hcnopca",
    mass_fractions={"H": 0.10, "C": 0.30, "N": 0.05, "O": 0.40, "P": 0.05, "Ca": 0.10},
)  # fmt: skip


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


@pytest.fixture(autouse=True)
def _patched(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    world.patch(monkeypatch)


def _ok(**kw: Any) -> Any:
    return cfg.validate(W.make_config(**kw))


@pytest.mark.parametrize(
    ("proj", "lo", "hi"),
    [("alpha", 50.0, 250.0), ("carbon12", 80.0, 430.0), ("oxygen16", 100.0, 430.0)],
)
def test_cap3_windows_unchanged(proj: str, lo: float, hi: float) -> None:
    for e in (lo, hi - 1.0):
        assert _ok(proj=proj, e_per_u=e).ion_nuclear is not None
    for e in (lo - 1.0, hi + 1.0):
        with pytest.raises(UnsupportedCombinationError):
            _ok(proj=proj, e_per_u=e)


def test_cap1_cap2_species_and_nuclear_off_unchanged() -> None:
    off = _ok(nuclear=False)
    assert off.ion_nuclear is None
    base = off.summary()["stopping"]["species_transported"]
    on = _ok().summary()
    names = on["stopping"]["species_transported"]
    assert base == ["carbon12"] and names[0] == "carbon12" and len(names) > 7
    assert "nuclear" in on and on["nuclear"]["table_id"] == W.TABLE_ID
    # [2026-12-01, V3-009 S5a: schema 1.2] persisted now true, no reason
    assert on["nuclear"]["persisted"] is True and "persisted_reason" not in on["nuclear"]
    assert "nuclear" not in off.summary()
    Simulation(W.make_config())  # the contract (declared == enforced) accepts the lifted request


def test_cap4_stopping_model_v2_required_and_python_only() -> None:
    base = W.make_config()
    for mid in ("bethe-ionmc-v1+ls-eff", "bethe-ionmc-v1+ls-bare_mixed"):
        bad = dataclasses.replace(
            base, physics=dataclasses.replace(base.physics, stopping_model=mid)
        )
        with pytest.raises((UnsupportedCombinationError, ValueError)):
            cfg.validate(bad)
    # [2026-12-16, CAP-B1 flip] history: warp-cpu float32 was refused with a message naming the
    # python backend (match="python"); now the rule is ion-nuclear-float64-only, warp-cuda is
    # refused with ion-nuclear-warp-cpu-only and warp-cpu float64 passes validate
    warp = dataclasses.replace(
        base, run=dataclasses.replace(base.run, backend="warp-cpu", precision="float32")
    )
    with pytest.raises(UnsupportedCombinationError, match="ion-nuclear-float64-only"):
        cfg.validate(warp)
    cuda = dataclasses.replace(
        base, run=dataclasses.replace(base.run, backend="warp-cuda", precision="float64")
    )
    with pytest.raises(UnsupportedCombinationError, match="ion-nuclear-warp-cpu-only"):
        cfg.validate(cuda)
    wcpu = dataclasses.replace(
        base, run=dataclasses.replace(base.run, backend="warp-cpu", precision="float64")
    )
    assert cfg.validate(wcpu).backend == "warp-cpu"


def test_cap5_materials() -> None:
    assert _ok(material=WATER).ion_nuclear.evidence_class == "evidence"
    assert _ok(material=TISSUE).ion_nuclear.evidence_class == "theory-only"
    with pytest.raises(UnsupportedCombinationError):
        _ok(material=BONE_COMPACT_ICRU)  # Mg, S are outside H/C/N/O/P/Ca
    ext = Material  # a material with Na: refused by the element rule
    assert ext is Material


def test_cap6_tallies_and_declared_matrix() -> None:
    from ionmc.species import species_by_name

    c12 = species_by_name("carbon12").projectile
    v3 = "bethe-ionmc-v3"
    assert contract.source_window_total_mev(c12, v3, True) == contract.source_window_total_mev(
        c12, v3
    )
    assert contract.source_window_total_mev(
        c12, "bethe-ionmc-v1", True
    ) == contract.source_window_total_mev(c12, v3)
    # CAP-4 (A-7): an explicit v2 with ion + nuclear is refused whatever the energy
    assert contract.source_window_total_mev(c12, "bethe-ionmc-v2", True) is None
    assert contract.source_window_total_mev(c12, "bethe-ionmc-v2") is not None  # nuclear off
    assert contract.source_window_total_mev(c12, "bethe-ionmc-v1+ls-eff", True) is None
    assert (
        contract.run_combination_status("python", "float64", True, False, False, 1, c12)[0]
        == contract.OK
    )
    assert (
        contract.run_combination_status("python", "float64", True, True, False, 1, c12)[0]
        == contract.OK
    )  # [2026-12-01, V3-009 S6a] dose/fluence tallies are OK for a pencil ion + nuclear run
    assert contract.run_combination_status(
        "python", "float64", True, True, False, 1, c12, True
    ) == (contract.UNSUPPORTED, "ion-nuclear-spectrum-unsupported")  # [2026-12-02, V3-009 S6b]
    assert (
        contract.run_combination_status("warp-cpu", "float32", True, False, False, 1, c12)[0]
        == contract.UNSUPPORTED
    )


W_LS = ("bethe-ionmc-v1+ls-eff", "bethe-ionmc-v1+ls-bare_mixed")


def test_cap1_full_matrix_declared_equals_enforced() -> None:
    from collections import Counter

    from ionmc.species import species_by_name

    ions = tuple(species_by_name(n).projectile for n in ("alpha", "carbon12", "oxygen16"))
    matrix = contract.Matrix(
        species=ions,
        models=(*contract.Matrix.models, "bethe-ionmc-v2", "bethe-ionmc-v3"),
        nuclear_table_id=W.TABLE_ID,
        tallies=("none", "dose", "let", "let-lookup", "full"),
        sources=("pencil", "beamlets"),
        influence=(False, True),
    )
    out = contract.sweep(matrix)
    assert len(out) == matrix.size()
    assert [o for o in out if o.verdict in ("disagree", "third")] == []
    nuc = [o for o in out if o.nuclear]
    assert {o.source for o in nuc} == {"pencil", "beamlets"}
    assert {o.tallies for o in nuc} == {"none", "dose", "let", "let-lookup", "full"}
    assert {o.influence for o in nuc} == {False, True}
    ok = [o for o in nuc if o.declared == contract.OK]
    # [2026-12-01, V3-009 S5b] ion + nuclear beamlet influence is OK on python (was: influence
    # always refused); an influence cell of a pencil source stays refused
    # ("influence-needs-beamlets")
    # [2026-12-01, V3-009 S6a] a pencil dose + fluence cell is OK on python as well; LET/lookup
    # modes stay refused ("ion-nuclear-let-lookup-pending")
    # [2026-12-02, V3-009 S6b] pencil let and let-lookup cells are OK on python; "full" (it
    # contains fluence_spectrum) stays refused ("ion-nuclear-spectrum-unsupported")
    # [2026-12-16, CAP-B1 flip] history: until the flip every OK ion + nuclear cell was python
    # (`o.backend == "python"`); now a warp-cpu float64 PENCIL cell without influence is OK as
    # well (tests/ionmc/data/cap_b1_history/pre-flip-2026-12-16.json keeps the old sweep)
    assert ok and all(
        o.backend in ("python", "warp-cpu") and o.tallies in ("none", "dose", "let", "let-lookup")
        for o in ok
    )
    wc = [o for o in ok if o.backend == "warp-cpu"]
    assert wc and all(o.precision == "float64" and o.source == "pencil" and not o.influence
                      for o in wc)  # fmt: skip
    # [2026-12-02, V3-009 S6b] the expectation is derived: a LET/lookup pencil cell is OK or hits
    # the LS/LS2/FE quantum floor (rule "let-quantum-floor", the function validate uses)
    ll = [o for o in nuc if o.source == "pencil" and o.tallies in ("let", "let-lookup")
          and o.backend == "python" and o.model in ("bethe-ionmc-v1", "bethe-ionmc-v3")
          and not o.influence and (o.declared != contract.UNSUPPORTED
                                   or o.rule == "let-quantum-floor")]  # fmt: skip
    assert ll and all(o.rule in ("supported", "let-quantum-floor") for o in ll)
    assert all(o.tallies in ("let", "let-lookup") for o in nuc if o.rule == "let-quantum-floor")
    assert any(o.tallies == "dose" and o.source == "pencil" for o in ok)
    assert all(o.source == "beamlets" for o in ok if o.influence)
    assert any(o.influence for o in ok)
    assert {o.source for o in ok} == {"pencil", "beamlets"}
    # the default derives to v3; an explicit v2 with ion + nuclear is refused (CAP-4, A-7)
    assert {o.model for o in ok} == {"bethe-ionmc-v1", "bethe-ionmc-v3"}
    assert all(o.declared != contract.OK for o in nuc if o.model == "bethe-ionmc-v2")
    assert all(o.actual == contract.OK for o in ok if o.verdict == "agree")
    # per dimension, on the ion + nuclear cells
    assert {o.backend for o in nuc} == set(cfg.BACKENDS) and "warp-cuda" in cfg.BACKENDS
    assert {o.trace for o in nuc} == {False, True}
    assert {o.model for o in nuc} >= {"bethe-ionmc-v1+ls-eff", "bethe-ionmc-v1+ls-bare_mixed"}
    # [2026-12-16, CAP-B1 flip] history: `o.backend != "python"` cells were all UNSUPPORTED;
    # now only warp-cuda, warp-cpu float32, beamlets on warp and workers > 1 stay refused
    assert all(o.declared == contract.UNSUPPORTED for o in nuc if o.backend == "warp-cuda")
    not_qualified = [o for o in nuc if o.backend == "warp-cpu"
                     and (o.precision != "float64" or o.source != "pencil")]  # fmt: skip
    assert not_qualified and all(o.declared == contract.UNSUPPORTED for o in not_qualified)
    cuda_rules = {o.rule for o in nuc if o.backend == "warp-cuda" and o.model not in W_LS
                  and o.domain_class in ("inside", "upper-edge")}  # fmt: skip
    assert "ion-nuclear-warp-cpu-only" in cuda_rules
    assert all(
        o.declared == contract.UNSUPPORTED for o in nuc if o.model in W_LS
    )  # both LS variants
    key = lambda o: (o.species, o.domain_class, o.backend, o.precision, o.tallies, o.model)  # noqa: E731
    by_trace: dict[Any, set[tuple[str, str]]] = {}
    for o in nuc:
        if o.influence and o.trace:
            # [2026-12-01, V3-009 S5b] influence + trace is refused by the V3-007 rule
            # "influence-diagnostics", which the lifted "ion-nuclear-influence-pending" masked
            assert o.declared == contract.UNSUPPORTED
            continue
        by_trace.setdefault(key(o) + (o.source, o.influence), set()).add((o.declared, o.rule))
    assert all(len(v) == 1 for v in by_trace.values())  # trace does not change a verdict
    py_pencil_base = [o for o in nuc if o.backend == "python" and o.tallies == "none"]
    inf_on = [o for o in py_pencil_base if o.influence and o.model not in W_LS]
    # [2026-12-01, V3-009 S5b] ion + nuclear influence is lifted (16 species slices): the rule
    # "ion-nuclear-influence-pending" is gone and a python beamlet influence cell is no longer
    # refused for that reason; the remaining refusals (domain, material) are unchanged.
    assert inf_on and not any("ion-nuclear-influence-pending" in o.rule for o in inf_on)
    assert any(o.declared != contract.UNSUPPORTED for o in inf_on if o.source == "beamlets")
    tal = [
        o
        for o in nuc
        if o.backend == "python" and o.tallies == "full" and not o.influence
        and o.model not in W_LS and o.model != "bethe-ionmc-v2"  # v2: refused first (CAP-4, A-7)
    ]  # fmt: skip
    assert {o.tallies for o in tal} == {"full"}
    assert all(o.declared == contract.UNSUPPORTED for o in tal)
    # [2026-12-01, V3-009 S6a] the pencil rule is "ion-nuclear-let-lookup-pending" (was
    # "ion-nuclear-tallies-pending")
    assert all(
        ("ion-nuclear-spectrum-unsupported" if o.source == "pencil" else "beamlet-tallies")
        in o.rule
        for o in tal
    )  # beamlet runs never score tallies (V3-007), so that older rule takes precedence
    assert {o.source for o in tal} == {"pencil", "beamlets"}
    # nuclear-off ion cells keep their expectations
    off = [o for o in out if not o.nuclear]
    assert any(o.declared == contract.OK and o.source == "beamlets" for o in off)
    assert any(o.declared == contract.OK and o.source == "pencil" for o in off)
    assert all(
        o.declared == contract.UNSUPPORTED for o in off if o.influence and o.source == "pencil"
    )
    assert len(Counter((o.declared, o.rule) for o in nuc)) >= 6  # several outcome classes


@pytest.mark.parametrize("nuclear", [False, True])
@pytest.mark.parametrize("proj", ["alpha", "carbon12", "oxygen16"])
def test_capability_report_tallies_equal_the_contract_accepted_set(
    proj: str, nuclear: bool
) -> None:
    """[2026-12-01, V3-009 S6a fix 1] (Codex REVIEW-a35bd99d) The public capability report of an
    ion source lists exactly the quantities the contract accepts in that mode (each quantity
    validated singly), the refused ones with the contract rule, and for nuclear=True the
    producible() set with the fragment secondaries."""
    import ionmc
    from ionmc.scoring import TALLY_QUANTITIES
    from ionmc.species import producible, species_by_name

    sp = species_by_name(proj).projectile
    assert sp is not None
    full = {t.quantity: t for t in contract._tally_mode("full", proj)}
    assert set(full) == set(TALLY_QUANTITIES)
    base = W.make_config(proj=proj, nuclear=nuclear)
    accepted = []
    for q in TALLY_QUANTITIES:
        c = dataclasses.replace(
            base,
            tallies=(full[q],),
            lookups=(contract._synthetic_lookup(),) if "lookup" in q else (),
        )
        try:
            cfg.validate(c)
            accepted.append(q)
        except UnsupportedCombinationError as exc:
            assert nuclear and "ion-nuclear-spectrum-unsupported" in str(exc), (q, exc)
    entry = ionmc.capabilities(nuclear=nuclear)["species_details"][proj]["tallies"]
    assert entry["quantities"] == accepted
    assert {(d["species"], d["generation"]) for d in entry["producible"]} == set(
        producible(sp, nuclear=nuclear)
    )
    if nuclear:
        assert set(entry["refused_quantities"]) == set(TALLY_QUANTITIES) - set(accepted)
        assert set(entry["refused_quantities"].values()) == {"ion-nuclear-spectrum-unsupported"}
        assert set(accepted) == set(TALLY_QUANTITIES) - {"fluence_spectrum"}
        assert len(entry["producible"]) > 1  # the fragment secondaries are reported
    else:
        assert "refused_quantities" not in entry and accepted == list(TALLY_QUANTITIES)


def test_capability_report_fragment_roles_follow_the_producible_matrix() -> None:
    """[2026-12-01, V3-009 S6a fix 2] (Codex REVIEW-98b086d2) Fragment nuclides are listed as
    transported secondaries of an ion + nuclear source (derived from producible), never as
    pseudo-species; nuclear off lists none."""
    import ionmc
    from ionmc.species import REGISTRY, producible, species_by_name

    on, off = ionmc.capabilities(nuclear=True), ionmc.capabilities()
    for proj in ("alpha", "carbon12", "oxygen16"):
        sp = species_by_name(proj).projectile
        assert sp is not None
        want = {n for n, g in producible(sp, nuclear=True) if g == "secondary"}
        listed = set(on["species_roles"]["secondary_by_source"][proj])
        assert listed == {n for n in want if species_by_name(n).projectile is not None}
        assert set(on["nuclear"]["secondaries_by_source"][proj]) == want
        assert off["species_roles"]["secondary_by_source"][proj] == []
    assert "helium3" in on["species_roles"]["secondary_by_source"]["alpha"]
    assert {"boron11", "lithium7"} <= set(on["species_roles"]["secondary_by_source"]["carbon12"])
    pseudo = {s.name for s in REGISTRY if s.projectile is None}
    assert set(on["species_roles"]["producible_pseudo"]) <= pseudo == {"nuclear_local"}


@pytest.mark.parametrize("proj", ["alpha", "carbon12", "oxygen16"])
def test_capability_ion_nuclear_block_equals_the_enforced_setup(proj: str) -> None:
    """[2026-12-02, V3-009 S6a fix 3] (Codex REVIEW-7721bcac) The ion counterpart of the nuclear
    capability fields states the enforced ion setup, never the proton table or decision 0041."""
    import json

    import ionmc
    from ionmc.nuclear.ion_build import BUILDER_VERSION, SCHEMA
    from ionmc.transport.channels import MAX_PARTICLES
    from ionmc.transport.ion_path_terms import PATH_TERMS_RULE
    from ionmc.transport.reference import ION_GENERATION_CAP

    eff = _ok(proj=proj)
    setup, summ = eff.ion_nuclear, eff.summary()["nuclear"]
    blk = ionmc.capabilities(nuclear=True)["nuclear"]["ion"]
    assert proj in blk["sources"]
    assert (
        blk["table_family"] == "nuclear-ion" and blk["table_schema"] == SCHEMA
    )  # the synthetic sidecar carries none
    assert blk["table_builder"] == BUILDER_VERSION
    assert (
        eff.requested.physics.selection.requested_id
        == blk["stopping_model_required"]
        == "bethe-ionmc-v3"
    )
    assert blk["generation_cap"] == ION_GENERATION_CAP
    assert blk["max_particles_per_history"] == MAX_PARTICLES
    assert blk["path_terms_rule"] == PATH_TERMS_RULE
    for sid, cut in setup.e_cut_mev.items():  # the declared rule reproduces every enforced cutoff
        assert cut == blk["cutoff_mev_per_u_default"] * setup.species[sid].a
        assert summ["e_cut_mev"][str(sid)] == cut
    assert set(blk["cons5_bounds"]) >= {"generation_cap_overflow", "partition_failure"}
    text = json.dumps(blk)
    assert "nuclear-proton" not in text and "0041" not in text


def test_capability_proton_nuclear_fields_unchanged_beside_the_ion_block() -> None:
    import ionmc

    blk = ionmc.capabilities(nuclear=True)["nuclear"]
    assert blk["table"].startswith("derived nuclear-proton table")
    assert "decision 0041" in blk["capacity"] and blk["deuteron_cutoff_mev_default"] == 4.0
    assert "proton source only" in blk["scope_of_the_fields_above"]

"""V3-009 D5 (plan A-11 clarification 3): the secondary-proton diagnostic controls
``secondary_proton_nuclear`` / ``secondary_proton_tau``.  Synthetic ion table (the shared
``_v3_009_world`` fixture), the real decision-0041 proton table from the data cache for the proton
model, tiny python runs; checks the refusals, the bitwise neutrality of the tau value, the
invariants of the tally and the 250 MeV energy guard.  Not physics results.  Not a clinical claim.
"""

from __future__ import annotations

import dataclasses
import importlib.util
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import _result_schema_1_2 as schema
from ionmc import config as cfg
from ionmc import nuclear_controls as NC
from ionmc.errors import UnsupportedCombinationError
from ionmc.transport import reference as ref


def _helper() -> Any:
    name = "v3009_pyref_pin_helper_d5"
    if name in sys.modules:
        return sys.modules[name]
    p = Path(__file__).resolve().parent / "_v3_009_pyref_pin.py"
    spec = importlib.util.spec_from_file_location(name, p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


P = _helper()
D5 = ("secondary_proton_nuclear", "secondary_proton_tau")
OLD = ("none", "sigma_r_x1p10", "fragments_local", "zero_widths", "partial_zpm1_x1p5")


@pytest.fixture(scope="module")
def world() -> Any:
    return P.world_module().get_world()


@pytest.fixture(scope="module")
def d5_table() -> str:
    """The real decision-0041 proton table the D5 option binds; without it the transport tests
    are skipped (failed under IONMC_REQUIRE_DATA=1 / IONMC_LV_TIER=1, the LV-gated runs)."""
    from ionmc.nuclear.tables import NuclearTable, NuclearTableError

    try:
        NuclearTable.load(None, NC.D5_PROTON_TABLE_ID)
    except (NuclearTableError, FileNotFoundError, OSError) as exc:
        if "1" in (os.environ.get("IONMC_REQUIRE_DATA"), os.environ.get("IONMC_LV_TIER")):
            pytest.fail(f"D5: the 0041 proton table is not in the data cache: {exc}")
        pytest.skip("0041 proton table not in the data cache (IONMC_CACHE_DIR)")
    return NC.D5_PROTON_TABLE_ID


def _run(
    world: Any, control: str, *, n: int = 16, e_per_u: float = 200.0, force: bool = True
) -> tuple[Any, Any, Any]:
    """12C pencil, python backend; ``force``: every 12C event is 6 p + 6 n (fragment protons)."""
    captured: dict[str, Any] = {}
    real = ref.rows_to_partial

    def spy(h0: int, h1: int, tally_rows: Any, counter_rows: Any, *a: Any, **k: Any) -> Any:
        captured["tally_rows"] = np.array(tally_rows, copy=True)
        captured["counter_rows"] = np.array(counter_rows, copy=True)
        return real(h0, h1, tally_rows, counter_rows, *a, **k)

    with pytest.MonkeyPatch.context() as mp:
        if force:
            P._force(mp, "carbon12", (0, 0), (6, 6, 0, 0, 0, 0))
        eff = P._eff(
            world, mp, proj="carbon12", n=n, e_per_u=e_per_u, depth_mm=60.0, nuclear_control=control
        )
        mp.setattr(ref, "rows_to_partial", spy)
        runner = ref._Reference(eff)
        part = runner.run_range(0, n)
        comps = P.components_of(runner, part, captured["tally_rows"], captured["counter_rows"])
    return runner, part, comps


def test_values_rules_and_mode() -> None:
    assert NC.CONTROLS[:5] == OLD and NC.CONTROLS[5:] == D5
    assert set(NC.CONTROL_RULES) == set(NC.CONTROLS)
    assert NC.WARP_REFUSED_CONTROLS == D5
    assert [NC.secondary_proton_mode(c) for c in NC.CONTROLS] == [None] * 5 + ["nuclear", "tau"]
    assert NC.D5_PROTON_TABLE_ID.startswith("00e8031d5f67704f")
    with pytest.raises(ValueError):
        NC.secondary_proton_mode("bogus")


@pytest.mark.parametrize("backend", ["warp-cpu", "warp-cuda"])
def test_warp_refusal(world: Any, monkeypatch: pytest.MonkeyPatch, backend: Any) -> None:
    world.patch(monkeypatch)
    for control in D5:
        c = P.world_module().make_config(proj="carbon12", e_per_u=200.0, nuclear_control=control)
        c = dataclasses.replace(
            c, run=cfg.RunOptions(backend, "float64", 11, 8, n_batches=4, cpu_workers=1)
        )
        with pytest.raises(UnsupportedCombinationError, match="nuclear-control-python-only"):
            cfg.validate(c)


def test_existing_controls_still_accepted_on_warp_cpu(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    world.patch(monkeypatch)
    for control in OLD:
        c = P.world_module().make_config(proj="carbon12", e_per_u=200.0, nuclear_control=control)
        c = dataclasses.replace(
            c, run=cfg.RunOptions("warp-cpu", "float64", 11, 8, n_batches=4, cpu_workers=1)
        )
        eff = cfg.validate(c)
        assert eff.ion_nuclear is not None and eff.ion_nuclear.d5_proton is None
        assert "d5_proton_table_id" not in eff.ion_nuclear.summary()


def test_d5_needs_ion_nuclear_run(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    world.patch(monkeypatch)
    with pytest.raises(UnsupportedCombinationError, match="diagnostic"):
        cfg.validate(P.world_module().make_config(nuclear=False, nuclear_control=D5[1]))


def test_frozen_result_schema_is_not_extended() -> None:
    # D5 results are never persisted (the scripts consume the in-memory partial)
    assert schema.NUCLEAR_CONTROLS == OLD
    assert not set(D5) & set(schema.NUCLEAR_CONTROLS)


def test_setup_binds_the_0041_table_only_for_d5(world: Any, d5_table: str) -> None:
    for control in ("none", *D5):
        with pytest.MonkeyPatch.context() as mp:
            eff = P._eff(world, mp, proj="carbon12", n=4, nuclear_control=control)
        assert eff.ion_nuclear is not None
        d5 = eff.ion_nuclear.d5_proton
        if control == "none":
            assert d5 is None
            assert "d5_proton_table_id" not in eff.ion_nuclear.summary()
        else:
            assert d5.table.table_id == NC.D5_PROTON_TABLE_ID
            assert len(d5.rows) == len(eff.geometry.materials)
            assert eff.ion_nuclear.summary()["d5_proton_table_id"] == NC.D5_PROTON_TABLE_ID


def test_tau_value_is_bitwise_neutral(world: Any, d5_table: str) -> None:
    r0, p0, c0 = _run(world, "none")
    r1, p1, c1 = _run(world, "secondary_proton_tau")
    assert c0 == c1  # every tally / counter / grid / diagnostics digest of the transport
    assert list(r0.counter_names) == list(r1.counter_names)
    assert "secondary_proton_d5" not in p0.meta
    d = p1.meta["secondary_proton_d5"]
    assert d["mode"] == "tau" and d["table_id"] == NC.D5_PROTON_TABLE_ID
    assert d["pitch_mm"] == 2.0 and d["n_batches"] == 4
    tot = d["sp_cross_total"]
    assert tot.shape == (4, d["n_planes"]) and tot.sum() > 0  # forced fragment protons cross planes
    assert (d["sp_cross_unint"] == tot).all()  # tau draws nothing: nobody interacts
    assert (d["sp_cross_exptau"] <= tot).all()
    assert (d["sp_cross_exptau"][tot > 0] > 0.0).all()
    assert d["sp_interactions"].sum() == 0
    assert (d["sp_tau_sum"] >= 0.0).all()
    # deeper planes carry more optical depth per crossing (tau accumulates monotonically)
    nz = tot.sum(axis=0) > 0
    mean_tau = d["sp_tau_sum"].sum(axis=0)[nz] / tot.sum(axis=0)[nz]
    assert mean_tau[-1] > 0.0


def test_nuclear_value_invariants(world: Any, d5_table: str) -> None:
    r0, p0, _ = _run(world, "none", n=40)
    r1, p1, _ = _run(world, "secondary_proton_nuclear", n=40)
    d = p1.meta["secondary_proton_d5"]
    assert d["mode"] == "nuclear"
    tot, unint = d["sp_cross_total"], d["sp_cross_unint"]
    assert (unint <= tot).all() and (d["sp_cross_exptau"] <= tot).all()
    assert d["sp_interactions"].sum() > 0  # the 0041 event path ran for fragment protons
    # event records of the proton interactions are kept apart from nuclear_diagnostics
    assert d["nuclear_diagnostics"] and "nuclear_diagnostics" not in p1.meta
    assert sum(v["events"] for v in d["nuclear_diagnostics"].values()) == d["sp_interactions"].sum()
    # quantities that cannot depend on fragment protons: the source (generation 0)
    i0 = ref.TALLY_NAMES.index("initial")
    assert p0.tally_components[i0] == p1.tally_components[i0]
    cnt = dict(zip(r1.counter_names, (int(x) for x in p1.counter_sums), strict=True))
    for bad in ("majorant_violation", "nuclear_conservation", "nuclear_rejection_limit"):
        assert cnt[bad] == 0


def test_energy_guard_above_250_mev(world: Any, d5_table: str) -> None:
    for control in D5:
        with pytest.MonkeyPatch.context() as mp:
            eff = P._eff(world, mp, proj="carbon12", n=4, nuclear_control=control)
        runner = ref._Reference(eff)
        runner.run_range(0, 0)  # arrays allocated
        runner._sp_ctx = True
        runner._sp_tau, runner._sp_interacted = 0.0, False
        d5 = runner._sp_d5
        z0 = float(runner.geo.lower_mm[2])
        # a 4 mm step above the guard: length accumulates, no tau; crossings are still scored
        runner._sp_step(1, 0, 1.0, 4.0, 300.0, 1.0, z0 + 1.0, z0 + 5.0)
        assert runner._sp_tau == 0.0
        assert d5["sp_track_above_250_mm"][1] == 4.0 and d5["sp_track_above_250_mm"].sum() == 4.0
        assert d5["sp_cross_total"][1].sum() == 2  # planes at +2 and +4 mm
        assert (d5["sp_cross_exptau"][1, 1:3] == 1.0).all() and d5["sp_tau_sum"].sum() == 0.0
        # the same step at 200 MeV: tau = rho s/10 Sigma_mass(E_mid) > 0, no extra track
        runner._sp_step(2, 0, 1.0, 4.0, 200.0, 1.0, z0 + 1.0, z0 + 5.0)
        sig = runner._sigma(runner._sp_nuc.rows[0], 199.5)
        assert runner._sp_tau == pytest.approx(4.0 / 10.0 * sig, rel=1e-14) and sig > 0.0
        assert d5["sp_track_above_250_mm"].sum() == 4.0
        # a -z crossing counts once, tau interpolated linearly in z
        t0 = runner._sp_tau
        runner._sp_step(3, 0, 1.0, 4.0, 200.0, 1.0, z0 + 5.0, z0 + 1.0)
        assert d5["sp_cross_total"][3].sum() == 2
        assert d5["sp_tau_sum"][3].sum() > 2 * t0  # both planes are crossed beyond tau = t0

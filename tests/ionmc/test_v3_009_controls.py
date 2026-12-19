"""V3-009 S7a: diagnostic-only nuclear controls (ionmc.nuclear_controls).  Synthetic table, tiny
runs; checks the direction of each control, the refusals and the provenance.  Not physics results.
Not a clinical claim."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import config as cfg
from ionmc import nuclear_controls as NC
from ionmc.transport import reference as ref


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


@pytest.fixture(scope="module")
def world() -> Any:
    return W.get_world()


def _run(world: Any, mp: pytest.MonkeyPatch, control: str = "none", **kw: Any) -> Any:
    world.patch(mp)
    kw.setdefault("e_per_u", 300.0)
    kw.setdefault("n", 40)
    kw.setdefault("depth_mm", 80.0)
    eff = cfg.validate(W.make_config(nuclear_control=control, **kw))
    return eff, ref.run_reference(eff)


def test_default_is_none_and_recorded(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    eff, _ = _run(world, monkeypatch, n=4)
    assert eff.requested.physics.nuclear_control == "none"
    assert eff.summary()["nuclear"]["nuclear_control"] == "none"
    with pytest.raises(ValueError):
        NC.control_parts("bogus")


def test_refusals(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    world.patch(monkeypatch)
    with pytest.raises(Exception, match="nuclear_control"):
        cfg.PhysicsOptions(nuclear=False, nuclear_control="bogus")
    with pytest.raises(Exception, match="diagnostic"):
        cfg.validate(W.make_config(nuclear=False, nuclear_control="sigma_r_x1p10"))
    with pytest.raises(Exception, match="diagnostic"):
        cfg.validate(W.make_config(proj="proton", nuclear_control="zero_widths"))


def test_sigma_r_scales_rows_and_interactions(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    e0, r0 = _run(world, monkeypatch)
    e1, r1 = _run(world, monkeypatch, "sigma_r_x1p10")
    a = e0.ion_nuclear.rows[e0.ion_nuclear.primary_id][0]
    b = e1.ion_nuclear.rows[e1.ion_nuclear.primary_id][0]
    assert np.allclose(
        np.asarray(b.sigma_mass_cm2_g), 1.10 * np.asarray(a.sigma_mass_cm2_g), rtol=1e-12
    )
    assert e1.summary()["nuclear"]["nuclear_control"] == "sigma_r_x1p10"
    assert "branching unchanged" in e1.summary()["nuclear"]["nuclear_control_rule"]
    assert np.allclose(np.asarray(b.sigma_mass_cm2_g), 1.10 * np.asarray(a.sigma_mass_cm2_g))
    assert r1.counters["nuclear_conservation"] == 0 and r1.counters["majorant_violation"] == 0


def test_partial_rule_preserves_sigma_eff_and_scales_zp1(world: Any) -> None:
    t = world.table
    t2 = NC.scale_partial(t)
    assert np.array_equal(t2.arrays["sigma_eff_mb"], t.arrays["sigma_eff_mb"])
    za = t.arrays["chan_za"]
    c0, c1 = t.arrays["chan_cdf"], t2.arrays["chan_cdf"]
    seen = 0
    for p, (zp, _a) in enumerate(t.projectiles):
        hit = za[p, :, 0] == zp - 1
        pm0, pm1 = np.diff(c0[p], axis=-1, prepend=0.0), np.diff(c1[p], axis=-1, prepend=0.0)
        f0, f1 = pm0[..., hit].sum(-1), pm1[..., hit].sum(-1)
        ok = (f0 > 0) & (1.5 * f0 < 1)
        assert np.allclose(f1[ok], 1.5 * f0[ok], rtol=1e-10)
        assert np.allclose(c1[p][..., -1], c0[p][..., -1])
        assert np.all(pm1 >= -1e-15)
        seen += int(ok.sum())
    assert seen > 0
    assert t.arrays["chan_cdf"] is c0 and not np.array_equal(c0, c1)  # the original is untouched


def test_zero_widths_narrows_lateral_spread(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    _e0, _ = _run(world, monkeypatch, n=4)
    e1, _ = _run(world, monkeypatch, "zero_widths", n=4)
    k = e1.ion_nuclear.kin
    assert (k.sigma0_mev_c, k.sigma_d_mev_c) == (0.0, 0.0)
    from ionmc.nuclear import ion_events as IE

    kin0 = IE.IonKinematics(94.6, 200.0, 0.0, 16)

    def spread(kin: Any) -> float:
        rng = np.random.default_rng(5)
        xs = []
        for _ in range(60):
            u = rng.random(64).tolist()
            it = iter(u * 4)
            ev = IE.sample_ion_event(
                world.table,
                6,
                12,
                "O",
                world.targets["O"],
                300.0 * 12,
                (0.0, 0.0, 1.0),
                lambda attempt, slot, it=it: next(it),
                kin,
            )
            if ev.status == "ok":
                xs += [pr.direction[0] for pr in ev.products if pr.z >= 2]
        return float(np.std(xs)) if xs else 0.0

    assert spread(k) < spread(kin0)


def test_fragments_local_books_nuclear_local(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    _e0, r0 = _run(world, monkeypatch)
    _e1, r1 = _run(world, monkeypatch, "fragments_local")
    t0, t1 = r0.tallies, r1.tallies
    assert t1["nuclear_local"] > t0["nuclear_local"]
    for k in ("secondary_energy_p", "secondary_energy_d", "secondary_energy_t"):
        assert t1[k] == 0.0
    assert t1["fragment_above_domain_energy"] == 0.0
    for t in (t0, t1):  # the energy identity stays closed
        assert (
            abs(
                t["initial"]
                - sum(
                    t[k]
                    for k in (
                        "step_deposit",
                        "cutoff",
                        "escaped",
                        "truncated",
                        "unaccounted",
                        "nuclear_local",
                        "nuclear_binding",
                        "nuclear_escaped_neutron",
                        "fragment_above_domain_energy",
                    )
                    if k in t
                )
            )
            < 1e-6 * t["initial"]
        )


def test_sigma_r_scales_every_absolute_cross_section_branching_unchanged(world: Any) -> None:
    t = world.table
    rows, samp, _kin, rec = NC.apply_nuclear_control(t, None, "sigma_r_x1p10")
    assert rows is samp and rec["control"] == "sigma_r_x1p10"
    for k in NC.ABSOLUTE_SIGMA_ARRAYS:
        assert np.array_equal(samp.arrays[k], t.arrays[k] * 1.10), k
    for k in ("chan_cdf", "part_w", "part_counts", "chan_za", "z1_sigma_r_mb"):
        assert samp.arrays[k] is t.arrays[k], k
    assert t.arrays["sigma_eff_mb"] is not samp.arrays["sigma_eff_mb"]  # the original is untouched


def test_fragments_local_conserves_every_event(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    for ctl in ("none", "fragments_local"):
        _e, r = _run(world, monkeypatch, ctl, n=40)
        assert r.counters["nuclear_conservation"] == 0, ctl
        assert abs(r.tallies["nuclear_imbalance"]) <= 1e-9 * r.tallies["initial"], ctl
    _e, r = _run(world, monkeypatch, "fragments_local", n=40)
    assert r.tallies["nuclear_local"] > 0.0

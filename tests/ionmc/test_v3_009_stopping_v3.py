"""V3-009 A-7(i): the stopping id ``bethe-ionmc-v3`` (decision 0047 amendment A-7).

The v2 numerics (Sternheimer density effect included) and species set on a grid that holds the v2
nodes plus an extension segment to 1000 MeV/u.  Rows: STOP-ID-3 (v3 == v2 bitwise on the v2 domain,
v2 ``spec_sha256`` unchanged, v3 has its own), the window 1-1000 for every species, the density
effect at 1 GeV/u, the Z = 1 sigma_R at 999 MeV/u, the default-rule resolution (CAP-4: an explicit
v2 is refused with ion + nuclear) and the 700 MeV fragment proton inside the transport domain.
Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.errors import UnsupportedCombinationError
from ionmc.materials import WATER
from ionmc.physics import projectiles as pj
from ionmc.physics import stopping as st
from ionmc.physics.stopping_models import (
    BETHE_V2_ID,
    BETHE_V3_ID,
    DEFAULT_STOPPING_MODEL_ID,
    STOPPING_MODELS,
    resolve,
    spec_of,
    spec_sha256,
)
from ionmc.physics.stopping_selection import effective_model_id

V1_SHA256 = "3aa2d5b987c77afb228f4c015e579be7c9935fbbf1cfdb6accda44ccd9b9cc26"
V2_SHA256 = "c0bd31b8873619df79717df409f0fa45d4af62056ac7290e810ee29912398f98"
V3_SHA256 = "d7c2170078a647ff889074677dde9848727bb83c9c29d67236b810dca7232258"


def _species_projectiles() -> list[pj.Projectile]:
    from ionmc.species import species_by_name  # noqa: PLC0415

    out = []
    for name in sorted(STOPPING_MODELS[BETHE_V3_ID].domain.species):
        p = species_by_name(name).projectile
        assert p is not None, name
        out.append(p)
    return out


def test_stop_id_3_v3_equals_v2_bitwise_on_the_v2_domain() -> None:
    """S, range and every table array of every species on the v2 nodes are bitwise v2's."""
    v2, v3 = resolve(BETHE_V2_ID), resolve(BETHE_V3_ID)
    for p in _species_projectiles():
        t2, t3 = v2.table(WATER, p), v3.table(WATER, p)
        n = t2.energy_per_u.size
        assert n == 541 and t3.energy_per_u.size == 602 and t3.energy_per_u[-1] == 1000.0
        for f in ("energy_per_u", "s_el_mass", "s_el_linear", "csda_range_g_cm2", "range_mm"):
            a2, a3 = getattr(t2, f), getattr(t3, f)
            assert np.array_equal(a3[:n], a2), (p.name, f)
        assert t3.metadata["model_id"] == BETHE_V3_ID and t2.metadata["model_id"] == BETHE_V2_ID
        meta = {k: v for k, v in t3.metadata.items() if k != "model_id"}
        assert meta == {k: v for k, v in t2.metadata.items() if k != "model_id"}


def test_spec_sha256_v1_v2_unchanged_and_v3_own() -> None:
    assert spec_sha256(STOPPING_MODELS["bethe-ionmc-v1"]) == V1_SHA256
    assert spec_sha256(STOPPING_MODELS[BETHE_V2_ID]) == V2_SHA256  # 0044 immutability
    h3 = spec_sha256(STOPPING_MODELS[BETHE_V3_ID])
    assert h3 == V3_SHA256 and h3 not in (V1_SHA256, V2_SHA256)
    assert STOPPING_MODELS[BETHE_V3_ID].version == "3"
    assert spec_of(resolve(BETHE_V3_ID))[0] == BETHE_V3_ID
    assert spec_of(resolve(BETHE_V2_ID))[0] == BETHE_V2_ID


def test_v3_window_is_1_to_1000_for_every_species_and_the_v2_species_set() -> None:
    d2, d3 = STOPPING_MODELS[BETHE_V2_ID].domain, STOPPING_MODELS[BETHE_V3_ID].domain
    assert set(d3.species) == set(d2.species) and len(d3.species) == 31
    assert set(d3.e_min_per_u.values()) == {1.0}
    assert set(d3.e_max_per_u.values()) == {1000.0}
    assert set(d2.e_max_per_u.values()) == {500.0}


def test_v3_grid_construction_rule() -> None:
    """The v2 nodes + an extension segment, same points per decade; ``log_grid`` unchanged."""
    g2 = st.log_grid(1.0, 500.0, 200)
    g3 = st.log_grid_v3(1.0, 1000.0, 200)
    assert g2.size == 541 and g3.size == 602 and np.array_equal(g3[:541], g2)
    assert g3[-1] == 1000.0 and np.all(np.diff(g3) > 0.0)
    assert st.log_grid(1.0, 1000.0, 200).size == 601  # a fresh grid would share only one node
    assert np.intersect1d(g2, st.log_grid(1.0, 1000.0, 200)).size == 1
    ext = np.diff(np.log10(g3[540:]))
    assert ext.size == 61 and np.all(np.abs(ext - np.log10(2.0) / 61) < 1e-12)  # 200 / decade rule


@pytest.mark.parametrize("name", ["proton", "alpha", "carbon12", "oxygen16"])
def test_density_effect_at_1000_mev_per_u_is_inside_the_verified_range(name: str) -> None:
    """delta(1000 MeV/u, water) = 0.024 ... 0.027 (A-7(i) verification; the v2 formula)."""
    from ionmc.species import species_by_name  # noqa: PLC0415

    p = species_by_name(name).projectile
    assert p is not None
    _b2, bg2, _tmax = st.kinematics(np.array([1000.0]), p)
    d = float(st.density_effect(bg2, WATER)[0])
    assert 0.02 <= d <= 0.03
    s_with = st.bethe_mass_stopping(np.array([1000.0]), p, WATER)
    s_without = st.bethe_mass_stopping(
        np.array([1000.0]), p, dataclasses.replace(WATER, sternheimer=None)
    )
    assert -1.4e-3 <= float(s_with[0] / s_without[0] - 1.0) <= -1.1e-3
    _b2, bg2, _tmax = st.kinematics(np.array([600.0]), p)  # below beta gamma = 1.738: delta = 0
    assert float(st.density_effect(bg2, WATER)[0]) == 0.0


def test_default_rule_resolution_and_cap4_refusal_data() -> None:
    from ionmc import contract  # noqa: PLC0415
    from ionmc.species import species_by_name  # noqa: PLC0415

    c12 = species_by_name("carbon12").projectile
    assert c12 is not None
    assert effective_model_id(DEFAULT_STOPPING_MODEL_ID, c12, True) == BETHE_V3_ID
    assert effective_model_id(DEFAULT_STOPPING_MODEL_ID, c12, False) == DEFAULT_STOPPING_MODEL_ID
    assert (
        effective_model_id(DEFAULT_STOPPING_MODEL_ID, pj.PROTON, True) == DEFAULT_STOPPING_MODEL_ID
    )
    assert effective_model_id(BETHE_V2_ID, c12, False) == BETHE_V2_ID  # nuclear off: v2 accepted
    assert contract.source_window_total_mev(c12, BETHE_V2_ID, True) is None  # refused with nuclear
    assert contract.source_window_total_mev(c12, BETHE_V3_ID, True) is not None
    assert contract.source_window_total_mev(c12, BETHE_V2_ID, False) is not None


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


@pytest.fixture
def world(monkeypatch: pytest.MonkeyPatch) -> Any:
    w = W.get_world()
    w.patch(monkeypatch)
    return w


def test_z1_sigma_r_defined_up_to_1000_mev_per_u_and_grids_extend(world: Any) -> None:
    """The nuclear-ion builder bounds BOTH grids by ``e_max_per_u = 1000``: p / d / t sigma_R is
    defined at 999 MeV/u (it raised above 500 before) and refused above the grid end."""
    from ionmc.nuclear.ion_build import IonBuildOptions  # noqa: PLC0415
    from ionmc.nuclear.ion_tables import NuclearIonTable  # noqa: PLC0415

    assert IonBuildOptions().e_max_per_u == 1000.0
    t = NuclearIonTable.load(W.TABLE_ID)
    assert t.arrays["z1_grid"][-1] == 1000.0 and t.arrays["grid_e_per_u"][-1] == 1000.0
    for sp in ("proton", "deuteron", "triton"):
        for el in t.elements:
            assert np.isfinite(t.z1_sigma_r(sp, el, 999.0)) and t.z1_sigma_r(sp, el, 999.0) > 0.0
    with pytest.raises(UnsupportedCombinationError):
        t.z1_sigma_r("proton", t.elements[0], 1000.5)


def test_fragment_proton_at_700_mev_is_inside_the_transport_domain(world: Any) -> None:
    """A fragment proton of 700 MeV (E/A = 700 MeV/u) is transported under v3 (no
    ``fragment_above_domain``): every species table of an ion + nuclear run reaches 1000 MeV/u x A;
    under v2 the same proton lies above the 500 MeV/u table end."""
    from ionmc import config as cfg  # noqa: PLC0415

    eff = cfg.validate(W.make_config(n=4, e_per_u=200.0))
    it = eff.ion_nuclear
    assert it is not None
    assert eff.summary()["stopping"]["model_id_effective"] == BETHE_V3_ID
    for sid, p in it.species.items():
        assert float(it.tables[sid].e_max_mev.min()) >= 1000.0 * p.a - 1e-6, p.name
    proton_id = next(i for i, p in it.species.items() if p.name == "proton")
    assert 700.0 < float(it.tables[proton_id].e_max_mev.min())
    t2 = resolve(BETHE_V2_ID).table(WATER, pj.PROTON)
    assert 700.0 > float(t2.energy_per_u[-1] * pj.PROTON.a)  # v2: above its table end


def test_explicit_v2_is_refused_with_ion_nuclear_and_names_the_reason(world: Any) -> None:
    from ionmc import config as cfg  # noqa: PLC0415

    base = W.make_config(n=4, e_per_u=200.0)
    v2 = dataclasses.replace(
        base, physics=dataclasses.replace(base.physics, stopping_model=BETHE_V2_ID)
    )
    with pytest.raises(UnsupportedCombinationError, match=r"ends at 500 MeV/u, below the fragment"):
        cfg.validate(v2)
    off = dataclasses.replace(  # nuclear off: v2 stays accepted for an ion source
        v2,
        physics=dataclasses.replace(v2.physics, nuclear=False, nuclear_table_id=None),
    )
    assert cfg.validate(off).summary()["stopping"]["model_id_effective"] == BETHE_V2_ID

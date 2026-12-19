"""V3-009 B1 phase 2: device data of the warp-cpu ion nuclear backend (design 2.7, plan A-8 row
PAR-FN table equality): (T1) every host-pack block equals its source bytes, (T2) the readback of
the upload equals the host pack bitwise on cpu, (T3) the per-process device cache (hit, miss,
eviction at four), (T4) the slot map and the n_e / n_r padding guard, (T5) a mapping build failure
is deferred until the slot is needed.  Synthetic in-memory table (all Z >= 2 species tabulated);
multiple scattering off except where a mapping is needed (faked build).  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import os
import sys
import time
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import config as cfg
from ionmc.transport import ion_nuclear_device as D
from ionmc.transport import reference as ref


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
def eff() -> Iterator[Any]:
    with pytest.MonkeyPatch.context() as mp:
        W.get_world().patch(mp)
        yield cfg.validate(
            W.make_config(proj="carbon12", e_per_u=290.0, n=4, multiple_scattering=False)
        )


@pytest.fixture(scope="module")
def eff_mcs() -> Iterator[Any]:
    with pytest.MonkeyPatch.context() as mp:
        W.get_world().patch(mp)
        yield cfg.validate(
            W.make_config(proj="carbon12", e_per_u=290.0, n=4, multiple_scattering=True)
        )


@pytest.fixture(scope="module")
def host(eff: Any) -> D.IonNuclearHostPack:
    return D.build_host_pack(eff.ion_nuclear, eff)


def test_t1_host_blocks_equal_their_sources_bytewise(eff: Any, host: D.IonNuclearHostPack) -> None:
    it = eff.ion_nuclear
    a, n_mat = host.arrays, host.n_mat
    assert set(a) == set(D.INT_FIELDS) | set(D.REAL_FIELDS)
    assert all(a[k].dtype == np.int32 for k in D.INT_FIELDS)
    assert all(a[k].dtype == np.float64 for k in D.REAL_FIELDS)
    assert all(a[k].flags.c_contiguous for k in a)
    assert host.sid_list == tuple(sorted(it.species)) and host.map_eval == "unused"
    for k, sid in enumerate(host.sid_list):
        sp, t = it.species[sid], it.tables[sid]
        assert (int(a["z"][k]), int(a["a"][k]), int(a["sid_of_slot"][k])) == (sp.z, sp.a, sid)
        assert a["zf"][k].tobytes() == np.float64(sp.z).tobytes()
        assert a["mass"][k].tobytes() == np.float64(sp.mass_mev).tobytes()
        assert a["e_cut"][k].tobytes() == np.float64(it.e_cut_mev[sid]).tobytes()
        assert a["e_table_max"][k].tobytes() == np.float64(t.e_max_mev.min()).tobytes()
        assert int(a["pdt"][k]) == (sid if sid in (0, 1, 2) else -1)
        assert int(a["has_rows"][k]) == (1 if sid in it.rows else 0)
        assert int(a["n_e"][k]) == t.n_e and int(a["n_r"][k]) == t.n_r
        assert int(a["tab_off"][k]) == k * n_mat == int(a["map_off"][k])
        for m in range(n_mat):
            row = int(a["tab_off"][k]) + m
            for name, src in (
                ("ln_s_mass", t.ln_s_mass), ("r_mass", t.r_mass), ("f_mass", t.f_mass),
                ("d_f", t.d_f),
            ):  # fmt: skip
                assert a[name][row, : t.n_e].tobytes() == src[m].tobytes(), (sid, m, name)
            assert a["ln_e_of_r"][row, : t.n_r].tobytes() == t.ln_e_of_r[m].tobytes()
            for name, src1 in (
                ("ln_e0", t.ln_e0), ("inv_dln_e", t.inv_dln_e), ("ln_r0", t.ln_r0),
                ("inv_dln_r", t.inv_dln_r), ("z_over_a", t.z_over_a),
                ("inv_rho_xs", t.inv_rho_xs_cm2_g),
            ):  # fmt: skip
                assert a[name][row].tobytes() == src1[m].tobytes(), (sid, m, name)
        if sid in it.rows:
            off = int(a["nuc_off"][k])
            for m, r in enumerate(it.rows[sid]):
                for name, src2 in (
                    ("sigma_mass", r.sigma_mass_cm2_g), ("sig_hat_window", r.sigma_hat_window),
                    ("sig_hat_end", r.sigma_hat_end),
                ):  # fmt: skip
                    assert a[name][off + m].tobytes() == np.asarray(src2).tobytes()
        else:
            assert int(a["nuc_off"][k]) == -1
    g = np.asarray(it.table.arrays["grid_e_per_u"], dtype=np.float64)
    assert a["grid_eu"].tobytes() == g.tobytes() and a["lg_eu"].tobytes() == np.log(g).tobytes()
    z1_g = np.asarray(it.table.arrays["z1_grid"], dtype=np.float64)
    assert a["z1_g"].tobytes() == z1_g.tobytes() and a["z1_lg"].tobytes() == np.log(z1_g).tobytes()
    raw = np.asarray(it.table.arrays["z1_sigma_r_mb"], dtype=np.float64)
    assert a["z1_sig"].tobytes() == raw.tobytes()  # [3, T, Z] flattened to [3 T, Z]
    for m, me in enumerate(it.mat_elements):
        assert int(a["n_mat_el"][m]) == len(me)
        for j, (sym, w) in enumerate(me):
            assert int(a["mat_el_t"][m, j]) == it.table.elements.index(sym)
            assert a["mat_el_w"][m, j].tobytes() == np.float64(w).tobytes()
    assert host.kappa_z1 == it.kappa_z1 and not host.errors
    assert a["map_ok"].tolist() == [1] * host.n_slots  # nothing to build: multiple scattering off


def test_t2_readback_equals_host_bitwise_on_cpu(host: D.IonNuclearHostPack) -> None:
    dev = D.upload(host, "cpu")
    assert dev.device == "cpu"
    back = D.readback(dev)
    assert set(back) == set(host.arrays)
    for name, arr in host.arrays.items():
        assert back[name].dtype == arr.dtype and back[name].shape == arr.shape, name
        assert back[name].tobytes() == arr.tobytes(), name
    assert D.device_sha256(dev) == dev.device_sha256() == dev.sha256 == D.host_sha256(host)
    # the hash sees a one-ulp edit of any array
    arrays = dict(host.arrays)
    arrays["sigma_mass"] = host.arrays["sigma_mass"].copy()
    arrays["sigma_mass"][0, 0] = np.nextafter(arrays["sigma_mass"][0, 0], np.inf)
    assert D.host_sha256(dataclasses.replace(host, arrays=arrays)) != dev.sha256


def _edited(host: D.IonNuclearHostPack, i: int) -> D.IonNuclearHostPack:
    arrays = dict(host.arrays)
    arrays["sigma_mass"] = host.arrays["sigma_mass"].copy()
    arrays["sigma_mass"][0, 0] = arrays["sigma_mass"][0, 0] + float(i + 1)
    return dataclasses.replace(host, arrays=arrays)


def test_t3_device_cache_hit_miss_and_eviction(eff: Any, host: D.IonNuclearHostPack) -> None:
    D.clear_ion_nuclear_device_cache()
    it = eff.ion_nuclear
    first = D.cached_ion_nuclear_device(it, eff, device="cpu", host=host)
    assert D.cached_ion_nuclear_device(it, eff, device="cpu", host=host) is first  # hit
    assert D.cached_ion_nuclear_device(it, eff, device="cpu") is first  # rebuilt host, same key
    assert len(D._ION_DEVICE_CACHE) == 1
    assert D.ion_nuclear_device_key(host, "cpu") != D.ion_nuclear_device_key(
        _edited(host, 0), "cpu"
    )
    others = [
        D.cached_ion_nuclear_device(it, eff, device="cpu", host=_edited(host, i)) for i in range(4)
    ]
    assert len(D._ION_DEVICE_CACHE) == 4  # at most four entries
    assert all(o is not first for o in others)
    again = D.cached_ion_nuclear_device(it, eff, device="cpu", host=host)  # first was evicted
    assert again is not first and again.sha256 == first.sha256
    assert D.cached_ion_nuclear_device(it, eff, device="cpu", host=_edited(host, 3)) is others[3]
    assert len(D._ION_DEVICE_CACHE) == 4
    D.clear_ion_nuclear_device_cache()
    assert not D._ION_DEVICE_CACHE


def test_t4_slot_map_and_padding_guard(eff: Any, host: D.IonNuclearHostPack) -> None:
    it = eff.ion_nuclear
    s = host.arrays["slot_of_sid"]
    assert s.size == max(it.species) + 1
    for sid in range(s.size):
        if sid in it.species:
            assert host.slot_of(sid) == int(s[sid]) and host.sid_list[int(s[sid])] == sid
        else:
            assert int(s[sid]) == -1
            with pytest.raises(KeyError):
                host.slot_of(sid)
    with pytest.raises(KeyError):
        host.slot_of(s.size + 5)
    # padding: a species with fewer columns has its own n_e / n_r, padded with its last value
    cut_sid = host.sid_list[-1]
    t = it.tables[cut_sid]
    short = dataclasses.replace(
        t,
        ln_s_mass=t.ln_s_mass[:, :-7], ln_r_mass=t.ln_r_mass[:, :-7], r_mass=t.r_mass[:, :-7],
        f_mass=t.f_mass[:, :-7], d_f=t.d_f[:, :-7], ln_e_of_r=t.ln_e_of_r[:, :-5],
    )  # fmt: skip
    it2 = dataclasses.replace(it, tables={**it.tables, cut_sid: short})
    h2 = D.build_host_pack(it2, eff)
    k = h2.slot_of(cut_sid)
    a = h2.arrays
    assert int(a["n_e"][k]) == t.n_e - 7 and int(a["n_r"][k]) == t.n_r - 5
    assert a["ln_s_mass"].shape[1] == int(a["n_e"].max()) and a["ln_e_of_r"].shape[1] == int(
        a["n_r"].max()
    )
    for m in range(h2.n_mat):
        row = int(a["tab_off"][k]) + m
        for name in ("ln_s_mass", "r_mass", "f_mass", "d_f"):
            tail = a[name][row, int(a["n_e"][k]) :]
            assert tail.size >= 7 and bool(np.all(tail == a[name][row, int(a["n_e"][k]) - 1]))
        tail_r = a["ln_e_of_r"][row, int(a["n_r"][k]) :]
        assert tail_r.size >= 5 and bool(
            np.all(tail_r == a["ln_e_of_r"][row, int(a["n_r"][k]) - 1])
        )
    # the other slots are unchanged
    for k2, sid in enumerate(h2.sid_list):
        if sid != cut_sid:
            assert int(a["n_e"][k2]) == it.tables[sid].n_e
    # a table whose materials differ from the geometry is refused
    renamed = tuple(dataclasses.replace(m, name=m.name + "-x") for m in t.materials)
    bad = dataclasses.replace(t, materials=renamed)
    with pytest.raises(ValueError, match="materials differ"):
        D.build_host_pack(dataclasses.replace(it, tables={**it.tables, cut_sid: bad}), eff)


def test_t4_sigma_grid_mismatch_is_refused(eff: Any) -> None:
    it = eff.ion_nuclear
    sid = next(iter(it.rows))
    rows = list(it.rows[sid])
    g = np.array(rows[0].grid_e_per_u)
    g[1] = np.nextafter(g[1], np.inf)
    rows[0] = dataclasses.replace(rows[0], grid_e_per_u=g)
    it2 = dataclasses.replace(it, rows={**it.rows, sid: tuple(rows)})
    with pytest.raises(ValueError, match="shared E/A grid"):
        D.build_host_pack(it2, eff)


def test_t5_mapping_failure_is_deferred_until_the_slot_is_needed(eff_mcs: Any) -> None:
    it = eff_mcs.ion_nuclear
    im0 = eff_mcs.ion_mapping
    assert im0 is not None and not im0.unused
    sid_list = tuple(sorted(it.species))
    z2 = [s for s in sid_list if it.species[s].z >= 2 and s != it.primary_id]
    bad = z2[0]
    calls: list[int] = []

    def fake(it_: Any, eff_: Any, sid: int) -> Any:
        calls.append(sid)
        if sid == bad:
            raise RuntimeError(f"mapping build failed for species {sid}")
        return im0  # a shape-compatible stand-in: the real build takes seconds per species

    D.clear_ion_nuclear_device_cache()
    try:
        _t5_body(eff_mcs, it, im0, bad, calls, fake)
    finally:
        D.clear_ion_nuclear_device_cache()  # the stand-in must not stay in the mapping cache


def _t5_body(eff_mcs: Any, it: Any, im0: Any, bad: int, calls: list[int], fake: Any) -> None:
    z2 = [s for s in sorted(it.species) if it.species[s].z >= 2 and s != it.primary_id]
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(D, "species_mapping_data", fake)
        h = D.build_host_pack(it, eff_mcs)  # does not raise
        assert sorted(calls) == sorted(z2)
        kb = h.slot_of(bad)
        ok = h.arrays["map_ok"]
        assert int(ok[kb]) == 0 and int(ok.sum()) == h.n_slots - 1
        assert list(h.errors) == [kb]
        with pytest.raises(RuntimeError, match=f"species {bad}"):
            h.require_slot(kb)
        for k in range(h.n_slots):
            if k != kb:
                h.require_slot(k)
        # packs: failed slot and Z = 1 slots hold zero rows, the others the primary's rows
        n = h.n_mat
        w = im0.ion.shape[1]
        kp = h.slot_of(it.primary_id)
        assert h.arrays["map_ion"][kp * n : (kp + 1) * n, :w].tobytes() == im0.ion.tobytes()
        assert h.arrays["map_pro"][kp * n : (kp + 1) * n, : im0.proton.shape[1]].tobytes() == (
            im0.proton.tobytes()
        )
        assert h.arrays["map_quad"].tobytes() == im0.quad.tobytes() and h.map_eval == im0.evaluation
        if im0.table is not None:
            wt = im0.table.shape[1]
            assert h.arrays["map_tab"][kp * n : (kp + 1) * n, :wt].tobytes() == im0.table.tobytes()
        assert not np.any(h.arrays["map_ion"][kb * n : (kb + 1) * n])
        for k, sid in enumerate(h.sid_list):
            if it.species[sid].z < 2:
                assert not np.any(h.arrays["map_ion"][k * n : (k + 1) * n])
        # the device pack carries the same failure and re-raises it lazily
        dev = D.upload(h, "cpu")
        with pytest.raises(RuntimeError, match=f"species {bad}"):
            dev.require_slot(kb)
        dev.require_slot(kp)
        # the fragment mapping is memoised in process (failures are not)
        n_calls = len(calls)
        D.build_host_pack(it, eff_mcs)
        assert len(calls) == n_calls + 1 and calls[-1] == bad


def _pin_module() -> Any:
    if "v3009_pyref_pin_dev" in sys.modules:
        return sys.modules["v3009_pyref_pin_dev"]
    p = Path(__file__).resolve().parent / "_v3_009_pyref_pin.py"
    spec = importlib.util.spec_from_file_location("v3009_pyref_pin_dev", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_pyref_pin_dev"] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("name", ["P1", "P2"])
def test_species_mapping_data_equals_the_reference_load_mapping(name: str) -> None:
    """``species_mapping_data`` returns exactly what ``_Reference._load_mapping`` stores (He 220 and
    C 290 of the PY-REF configurations, multiple scattering on).  A mapping build takes about a
    second per species: two species in CI, every tabulated Z >= 2 species under IONMC_LV_TIER=1."""
    pin = _pin_module()
    _desc, n, _seed, _build = pin.CONFIGS[name]
    kw = {"P1": ("alpha", 220.0), "P2": ("carbon12", 290.0)}[name]
    with pytest.MonkeyPatch.context() as mp:
        eff = pin._eff(W.get_world(), mp, proj=kw[0], n=n, e_per_u=kw[1], multiple_scattering=True)
        it = eff.ion_nuclear
        runner = ref._Reference(eff)
        sids = [s for s in sorted(it.species) if it.species[s].z >= 2 and s != it.primary_id]
        if os.environ.get("IONMC_LV_TIER") != "1":
            sids = sids[:2]
        assert sids
        for sid in sids:
            runner._load_mapping(sid)
            want = runner._sp_mapping[sid]
            got = D.species_mapping_data(it, eff, sid)
            assert got.evaluation == want.evaluation
            for attr in ("ion", "proton", "comp", "quad"):
                assert np.array_equal(getattr(got, attr), getattr(want, attr)), (sid, attr)
            assert (got.table is None) == (want.table is None)
            if want.table is not None:
                assert np.array_equal(got.table, want.table), (sid, "table")


def _identity(it: Any, eff: Any, device: str = "cpu") -> str:
    return D.ion_nuclear_identity_sha256(it, eff, device)


def _edit_cut(it: Any) -> Any:
    sid = sorted(it.species)[-1]
    return dataclasses.replace(it, e_cut_mev={**it.e_cut_mev, sid: float(it.e_cut_mev[sid]) * 1.5})


def _edit_table_digest(it: Any) -> Any:
    sid = sorted(it.species)[-1]
    t = dataclasses.replace(it.tables[sid], sha256="0" * 64)
    return dataclasses.replace(it, tables={**it.tables, sid: t})


def _edit_row(it: Any) -> Any:
    sid = next(iter(it.rows))
    rows = list(it.rows[sid])
    s = np.array(rows[0].sigma_mass_cm2_g)
    s[0] = np.nextafter(s[0], np.inf)
    rows[0] = dataclasses.replace(rows[0], sigma_mass_cm2_g=s)
    return dataclasses.replace(it, rows={**it.rows, sid: tuple(rows)})


def _edit_kappa(it: Any) -> Any:
    return dataclasses.replace(it, kappa_z1=float(it.kappa_z1) * 1.01)


@pytest.mark.parametrize("edit", [_edit_cut, _edit_table_digest, _edit_row, _edit_kappa])
def test_identity_key_changes_with_every_validated_input(eff: Any, edit: Any) -> None:
    it = eff.ion_nuclear
    base = _identity(it, eff)
    assert _identity(it, eff) == base  # deterministic, builds nothing
    assert _identity(edit(it), eff) != base
    assert _identity(it, eff, "cuda:0") != base
    assert D.ion_nuclear_identity_sha256(it, eff, "cpu", "float32") != base


def test_identity_key_changes_with_physics_options_and_energy_envelope(eff: Any) -> None:
    ids = {_identity(eff.ion_nuclear, eff)}
    for kw in (
        {"multiple_scattering": True},
        {"straggling": False},
        {"e_per_u": 250.0},
        {"proj": "alpha", "e_per_u": 220.0},
    ):
        args = {"proj": "carbon12", "e_per_u": 290.0, "n": 4, "multiple_scattering": False}
        args.update(kw)
        with pytest.MonkeyPatch.context() as mp:
            W.get_world().patch(mp)
            e2 = cfg.validate(W.make_config(**args))
        ids.add(_identity(e2.ion_nuclear, e2))
    assert len(ids) == 5  # no two different validated inputs collide


def test_cached_device_hit_builds_nothing(eff: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    D.clear_ion_nuclear_device_cache()
    it = eff.ion_nuclear
    first = D.cached_ion_nuclear_device(it, eff, device="cpu")
    calls: list[int] = []
    real = D.build_host_pack
    monkeypatch.setattr(D, "build_host_pack", lambda *a, **k: calls.append(1) or real(*a, **k))
    assert D.cached_ion_nuclear_device(it, eff, device="cpu") is first and not calls
    other = D.cached_ion_nuclear_device(_edit_row(it), eff, device="cpu")
    assert other is not first and len(calls) == 1
    assert D.cached_ion_nuclear_device(it, eff, device="cpu") is first and len(calls) == 1
    D.clear_ion_nuclear_device_cache()


def _mcs_cache_scenario(mp: pytest.MonkeyPatch, eff_m: Any, *, real: bool) -> tuple[Any, Any, int]:
    """Counting wrapper on ``ionmc.config._ion_mapping_data`` (delegating when ``real``, else a
    shape-compatible stand-in); returns the first and second cached device and the count after
    the first call."""
    counter: list[int] = []
    real_fn = cfg._ion_mapping_data
    stand_in = eff_m.ion_mapping

    def counting(*a: Any, **k: Any) -> Any:
        counter.append(1)
        return real_fn(*a, **k) if real else stand_in

    mp.setattr(cfg, "_ion_mapping_data", counting)
    D.clear_ion_nuclear_device_cache()
    it = eff_m.ion_nuclear
    n_frag = sum(1 for s in it.species if it.species[s].z >= 2 and s != it.primary_id)
    t0 = time.perf_counter()
    d1 = D.cached_ion_nuclear_device(it, eff_m, device="cpu")
    t1 = time.perf_counter()
    n1 = len(counter)
    d2 = D.cached_ion_nuclear_device(it, eff_m, device="cpu")
    t2 = time.perf_counter()
    assert n1 == n_frag > 0
    assert len(counter) == n1, "second cached get rebuilt a mapping"
    assert d2 is d1
    _mcs_cache_scenario.times = (t1 - t0, t2 - t1)  # type: ignore[attr-defined]
    return d1, d2, n1


def test_cached_device_mcs_on_second_get_rebuilds_no_mapping(
    eff_mcs: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """CI tier (12C, mapping builder faked): zero mapping rebuilds on the second get, and the
    mapping memo holds the 27 fragment species of a supported 16O configuration."""
    assert D._MAX_CACHED_MAPPINGS >= 27
    try:
        _mcs_cache_scenario(monkeypatch, eff_mcs, real=False)
    finally:
        D.clear_ion_nuclear_device_cache()


@pytest.mark.skipif(os.environ.get("IONMC_LV_TIER") != "1", reason="LV tier (IONMC_LV_TIER=1)")
def test_lv_16o_mcs_on_second_cached_get_is_instant(monkeypatch: pytest.MonkeyPatch) -> None:
    pin = _pin_module()
    with pytest.MonkeyPatch.context() as mp:
        eff16 = pin._eff(
            W.get_world(), mp, proj="oxygen16", n=4, e_per_u=300.0, multiple_scattering=True
        )
        try:
            _mcs_cache_scenario(monkeypatch, eff16, real=True)
        finally:
            D.clear_ion_nuclear_device_cache()
    t_first, t_second = _mcs_cache_scenario.times  # type: ignore[attr-defined]
    msg = f"16O MCS-on cached get: first {t_first:.2f} s, second {t_second:.4f} s"
    print(msg)
    assert t_second < 0.5, msg

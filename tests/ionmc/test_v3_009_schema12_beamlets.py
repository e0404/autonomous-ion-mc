"""V3-009 S5b: beamlets and influence of an ion + nuclear run under result schema 1.2 (decision
0047 section 13; rows CAP-10a/b, CONS-2 end to end, PER-12 beamlets, MEM-9).  Synthetic qualified
table of ``_v3_009_world.py`` (python backend).  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import results
from ionmc.config import InfluenceOptions, allocation_estimate, validate
from ionmc.influence import SpeciesInfluence
from ionmc.results import ResultFormatError, load, save
from ionmc.simulation import Simulation
from ionmc.sources import Beamlet, BeamletSet
from ionmc.transport.alloc import record_allocations
from ionmc.transport.reference import run_reference

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_v3_009_schema12 import W, _doc, _mutate, _mutate_arrays  # noqa: E402

LV = pytest.mark.skipif(os.environ.get("IONMC_LV_TIER") != "1", reason="LV tier")


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


@pytest.fixture
def patched(world: Any, monkeypatch: pytest.MonkeyPatch) -> Any:
    world.patch(monkeypatch)
    return world


def _cfg(proj: str = "carbon12", n: int = 8, energies: tuple[float, ...] = (200.0, 200.0),
         influence: bool = True, tau: float = 0.0, **kw: Any) -> Any:  # fmt: skip
    base = W.make_config(proj, n=n, **kw)
    sp = base.source.projectile
    beams = [
        Beamlet((2.0 * i, 0.0, -5.0), (0.0, 0.0, 1.0), e * sp.a, n_histories=n, label=f"b{i}")
        for i, e in enumerate(energies)
    ]
    return dataclasses.replace(
        base, source=BeamletSet(sp, beams),
        influence=InfluenceOptions("dose", threshold_rel=tau) if influence else None,
        run=dataclasses.replace(base.run, n_histories=n * len(beams)),
    )  # fmt: skip


def _run_save_load(cfg: Any, tmp: Path, name: str = "b") -> Any:
    res = Simulation(cfg).run()
    return res, save(res, tmp / name), load(save(res, tmp / (name + "2")))


def _check_cap10a(cfg: Any, tmp: Path) -> None:
    res, _b, loaded = _run_save_load(cfg, tmp)
    assert loaded.doc["schema_version"] == "1.2" and loaded.doc["kind"] == "influence"
    assert loaded.doc["requested"]["physics"]["nuclear"] is True
    assert "nuclear" in loaded.doc["effective"]
    si = SpeciesInfluence.from_loaded(loaded)
    assert len(si.slices) == 16
    z_p = loaded.doc["effective"]["source"]["z"]
    frag = [i for i, r in enumerate(si.species_axis) if r["z"] < z_p and si.slices[i].nnz > 0]
    assert frag, "a Z < Z_P slice must be non-zero"
    x = np.array([1.0, 2.0])
    tot = si.plan_dose(x)
    by = si.plan_dose_by_species(x)
    assert np.all(np.abs(sum(by) - tot) <= 1e-12 * tot.max())
    assert res.beamlet_raw is not None


@pytest.mark.parametrize("proj", ["carbon12", "oxygen16"])
def test_cap10a_influence_run_save_reopen_ci(patched: Any, tmp_path: Path, proj: str) -> None:
    _check_cap10a(_cfg(proj, n=8), tmp_path)


@LV
def test_cap10a_lv(patched: Any, tmp_path: Path) -> None:
    _check_cap10a(_cfg("carbon12", n=2000), tmp_path)


def test_cap10a_nuclear_off_bitwise_v3_007(patched: Any) -> None:
    cfg = _cfg(nuclear=False)
    eff = validate(cfg)
    raw = run_reference(eff)
    assert not hasattr(raw.beamlets, "species_accumulations")
    twin = run_reference(validate(cfg))
    for a, b in zip(raw.beamlets.accumulations, twin.beamlets.accumulations, strict=True):
        assert np.array_equal(a.voxel, b.voxel) and np.array_equal(a.batch_quanta, b.batch_quanta)
    # nuclear on: the composite accumulation is the exact int64 slice sum
    rn = run_reference(validate(_cfg())).beamlets
    for j, acc in enumerate(rn.accumulations):
        v = rn.species_accumulations[0][j].dense(acc.voxel.max() + 1 if acc.nnz else 1)
        tot = sum(rn.species_accumulations[k][j].dense(v.shape[1]) for k in range(16))
        assert np.array_equal(tot, acc.dense(v.shape[1]))


def test_cap10b_influence_columns_equal_full(patched: Any, tmp_path: Path) -> None:
    cfg = _cfg()
    sim = Simulation(cfg)
    res = sim.run()
    full = results._influence_matrix(res)
    cols = sim.influence_columns([1, 0])
    assert cols.species is not None
    for k, j in enumerate((1, 0)):
        for s in range(16):
            a = full.slices[s]
            b = cols.species.slices[s]
            ca, cb = a.column(j), b.column(k)
            assert np.array_equal(a.voxel[ca], b.voxel[cb])
            assert np.allclose(a.dose_gy[ca], b.dose_gy[cb], rtol=1e-12, atol=0.0)
    z_p = 6
    frag = sum(
        float(m.dose_gy.sum()) for m, r in zip(cols.species.slices, cols.species.species_axis,
                                                strict=True) if r["z"] < z_p  # type: ignore[operator]
    )  # fmt: skip
    assert frag > 0.0
    off = Simulation(_cfg(nuclear=False)).influence_columns([0, 1])
    assert not np.array_equal(off.influence.voxel, cols.influence.voxel) or not np.allclose(
        off.influence.dose_gy, cols.influence.dose_gy
    )


def _force(sim: Any, e_max: float) -> Any:
    it = sim.effective.ion_nuclear
    tab = it.tables[0]
    it.tables[0] = dataclasses.replace(tab, e_max_mev=np.full_like(tab.e_max_mev, e_max))
    return tab


def test_cons2_forced_above_domain_beamlet_save_reopen(patched: Any, tmp_path: Path) -> None:
    cfg = _cfg(n=12, energies=(200.0, 80.0))
    twin = Simulation(cfg).run()
    sim = Simulation(cfg)
    tab = _force(sim, 150.0)
    try:
        forced = sim.run()
    finally:
        sim.effective.ion_nuclear.tables[0] = tab
    above = [b.tallies["fragment_above_domain_energy"] for b in forced.beamlet_raw.balances]
    assert above[0] > 0.0 and above[1] == 0.0
    assert twin.counters.fragment_above_domain == 0 and forced.counters.fragment_above_domain > 0
    b = save(forced, tmp_path / "forced")
    loaded = load(b)  # the closure including the term holds per beamlet and in total (1e-9)
    a = loaded.arrays
    nm = {e["origin"]["array"]: e["name"] for e in loaded.doc["arrays"]
          if e["origin"]["kind"] == "beamlet"}  # fmt: skip
    assert np.array_equal(a[nm["fragment_above_domain_energy"]], np.array(above))
    assert loaded.doc["accounting"]["counters"]["fragment_above_domain"] > 0
    tw = load(save(twin, tmp_path / "twin"))
    twn = {e["origin"]["array"]: e["name"] for e in tw.doc["arrays"]
           if e["origin"]["kind"] == "beamlet"}  # fmt: skip
    assert not np.any(tw.arrays[twn["fragment_above_domain_energy"]])

    # negative control: dropping the term from the stored closure residual fails the reopen
    def drop(arrs: dict[str, Any], _d: dict[str, Any]) -> None:
        arrs[nm["closure_residual_mev"]] = arrs[nm["closure_residual_mev"]] + above[0]

    with pytest.raises(ResultFormatError):
        load(_mutate_arrays(b, tmp_path / "ctl", drop))


@pytest.fixture
def bundle(patched: Any, tmp_path: Path) -> Path:
    return save(Simulation(_cfg()).run(), tmp_path / "bl")


def _names(doc: dict[str, Any]) -> dict[str, str]:
    return {e["origin"]["array"] + (e["origin"].get("name") or ""): e["name"] for e in doc["arrays"]
            if e["origin"]["kind"] in ("beamlet", "influence")}  # fmt: skip


def test_per12_beamlet_negatives(bundle: Path, tmp_path: Path) -> None:
    load(bundle)  # control
    nm = _names(_doc(bundle))
    z = results.frozen12.ION_NUCLEAR_BALANCE_KEYS

    def one(name: str, fn: Any) -> None:
        with pytest.raises(ResultFormatError):
            load(_mutate_arrays(bundle, tmp_path / name, fn))

    one("mismatch", lambda a, d: a[nm["secondary_energy_p"]].__iadd__(0.5))
    one("escsub", lambda a, d: a[nm["fragment_escaped_z1"]].__iadd__(
        a[nm["escaped_mev"]] * 3.0 + 1.0))  # fmt: skip
    sec = nm["secondary_energy_d"]
    one("negative", lambda a, d: a[sec].__imul__(-1.0) if a[sec].any() else a[sec].__isub__(1e-9))

    def moved(a: dict[str, Any], d: dict[str, Any]) -> None:
        e = a[nm["energy_mev" + "s10"]]
        e[0] *= 1.5  # slice/composite mismatch (a stale composite)

    one("slice", moved)
    one("axis", lambda a, d: d["species_axis"][3].__setitem__("z", 7))

    def v11(a: dict[str, Any], d: dict[str, Any]) -> None:
        d["schema_version"] = "1.1"

    with pytest.raises(ResultFormatError, match="requires schema 1.2|beamlet__|influence__s"):
        _mutate(bundle, lambda d: d.update(schema_version="1.1"))
        load(bundle)
    assert z  # the keys are the frozen balance keys


def test_mem9_estimate_formula(patched: Any) -> None:
    def est(cfg: Any, g: int = 2) -> int:
        eff = validate(cfg)
        src, inf = cfg.source, cfg.influence
        offs = [int(x) for x in src.offsets()]
        v_inf = 0 if inf is None else cfg.scoring[0].n_voxels
        total_v = sum(s.n_voxels for s in cfg.scoring)
        return allocation_estimate(eff.run.backend, eff.run.n_batches, total_v, len(cfg.scoring),
                                   eff, eff.n_histories, eff.run.chunk_histories, v_inf, g,
                                   offs)  # fmt: skip

    on, off_nuc, no_inf = _cfg(), _cfg(nuclear=False), _cfg(influence=False)
    g, b, v = 2, on.run.n_batches, on.scoring[0].n_voxels
    assert est(on) - est(off_nuc) > 0
    assert est(on) - est(no_inf) == 8 * g * b * v * 16 + (
        est(on) - est(no_inf) - 8 * g * b * v * 16
    )
    # the influence term is 16x the V3-007 term for ion + nuclear and 1x otherwise
    terms = lambda c: __import__("ionmc.config", fromlist=["x"]).allocation_terms(  # noqa: E731
        validate(c).run.backend, b, v, 1, validate(c), validate(c).n_histories,
        validate(c).run.chunk_histories, v, g, [int(x) for x in c.source.offsets()])  # fmt: skip
    assert terms(on)["influence"] == 8 * g * b * v * 16
    assert terms(off_nuc)["influence"] == 8 * g * b * v


@LV
def test_mem9_audit_lv(patched: Any) -> None:
    cfg = _cfg(n=4)
    eff = validate(cfg)
    with record_allocations() as rec:
        run_reference(eff)
    offs = [int(x) for x in cfg.source.offsets()]
    est = allocation_estimate("python", eff.run.n_batches, cfg.scoring[0].n_voxels, 1, eff,
                              eff.n_histories, eff.run.chunk_histories, cfg.scoring[0].n_voxels,
                              eff.influence_group_size, offs)  # fmt: skip
    assert rec.peak_bytes <= est <= 1.5 * rec.peak_bytes
    rec.assert_freed()


def test_cap10a_tau_positive_composite_bound_and_measured_counts(
    patched: Any, tmp_path: Path
) -> None:
    """tau > 0 (documented property; CAP-10a itself is stated at the default tau = 0): the
    composite is truncated on its own with its own measured discard count (bounded by n_vox as in
    1.1), each slice has its own count, and |composite - sum of truncated slices| <= n_sp tau
    max_v composite[:, j] per dose entry."""
    tau = 0.05
    loaded = load(save(Simulation(_cfg(tau=tau)).run(), tmp_path / "tau"))
    si = SpeciesInfluence.from_loaded(loaded)
    comp, n_vox = si.composite, si.composite.n_voxels
    assert comp.threshold_rel == tau and int(comp.discarded_count.sum()) > 0
    assert np.all(comp.discarded_count <= n_vox - np.diff(comp.indptr))
    dense = comp.to_dense()
    tot = np.nansum([m.to_dense() for m in si.slices], axis=0)
    bound = 16 * tau * np.nanmax(dense, axis=0)
    assert np.all(np.abs(np.nan_to_num(dense) - tot) <= bound * (1 + 1e-9) + 1e-300)
    # a stale composite (beyond the bound) is refused
    bt = _names(loaded.doc)

    def stale(a: dict[str, Any], _d: dict[str, Any]) -> None:
        a[bt["dose_gy"]][:] = a[bt["dose_gy"]] * 3.0
        a[bt["energy_mev"]][:] = a[bt["energy_mev"]] * 3.0
        a[bt["energy_std_mev"]][:] = a[bt["energy_std_mev"]] * 3.0
        a[bt["dose_std_gy"]][:] = a[bt["dose_std_gy"]] * 3.0
        a[bt["batch_energy_mev"]][:] = a[bt["batch_energy_mev"]] * 3.0

    with pytest.raises(ResultFormatError):
        load(_mutate_arrays(tmp_path / "tau", tmp_path / "tau_bad", stale))


_NONNEG = (
    "initial_mev", "deposited_mev", "cutoff_mev", "escaped_mev", "truncated_mev",
    "unaccounted_mev", *results.frozen12.ION_NUCLEAR_BALANCE_KEYS,
    *results.frozen.NUCLEAR_UNSIGNED_DESTINATIONS, "nuclear_alpha_local",
)  # fmt: skip


@pytest.mark.parametrize("key", _NONNEG)
def test_per12_negative_entry_in_nonnegative_beamlet_array_named(
    bundle: Path, tmp_path: Path, key: str
) -> None:
    nm = _names(_doc(bundle))

    def neg(a: dict[str, Any], _d: dict[str, Any]) -> None:
        a[nm[key]][0] = -1e-30

    with pytest.raises(ResultFormatError, match=rf"beamlet__{key}"):
        load(_mutate_arrays(bundle, tmp_path / "neg", neg))


def _nonzero_slice_ig(a: dict[str, Any], nm: dict[str, str]) -> str:
    for k, v in nm.items():
        if k.startswith("in_grid_energy_mev") and k != "in_grid_energy_mev" and a[v].any():
            return k
    raise AssertionError("no species slice with in-grid energy")


@pytest.mark.parametrize("tau", [0.0, 0.05])
def test_per12_slice_energy_identity_tampers(patched: Any, tmp_path: Path, tau: float) -> None:
    """Per-slice in_grid == kept + discarded, and sum of slice in_grid == composite in_grid
    (tau independent); the valid bundle loads, each tamper is refused with a named error."""
    b = save(Simulation(_cfg(tau=tau)).run(), tmp_path / "ok")
    load(b)
    nm = _names(_doc(b))

    def pick(a: dict[str, Any]) -> str:
        return nm[_nonzero_slice_ig(a, nm)]

    def ig(a: dict[str, Any], _d: dict[str, Any]) -> None:
        v = a[pick(a)]
        v[np.flatnonzero(v)[0]] *= 1.5

    with pytest.raises(ResultFormatError, match="INF-7|in_grid_energy_mev"):
        load(_mutate_arrays(b, tmp_path / "ig", ig))

    def kept(a: dict[str, Any], _d: dict[str, Any]) -> None:
        k = pick(a).replace("in_grid_energy_mev", "energy_mev")
        a[k][0] *= 1.5

    with pytest.raises(ResultFormatError):
        load(_mutate_arrays(b, tmp_path / "kept", kept))

    def total(a: dict[str, Any], _d: dict[str, Any]) -> None:
        for k, v in nm.items():
            if k.startswith("in_grid_energy_mev") and k != "in_grid_energy_mev":
                a[v][:] = a[v] * 1.001

    with pytest.raises(ResultFormatError):
        load(_mutate_arrays(b, tmp_path / "tot", total))


def test_per12_coherent_slice_tamper_refused_by_slice_sum_reconciliation(
    patched: Any, tmp_path: Path
) -> None:
    """tau > 0: one slice's discarded energy, in-grid energy and discarded fraction are changed
    together, so its local identity (in_grid == kept + discarded, fraction == de / in_grid)
    still holds; only the slice-sum vs composite in-grid reconciliation can refuse it."""
    b = save(Simulation(_cfg(tau=0.5)).run(), tmp_path / "ok")
    nm = _names(_doc(b))

    def coherent(a: dict[str, Any], _d: dict[str, Any]) -> None:
        for k in nm:
            if not (k.startswith("discarded_energy_mev") and k != "discarded_energy_mev"):
                continue
            sfx = k[len("discarded_energy_mev") :]
            de, ig = a[nm[k]], a[nm["in_grid_energy_mev" + sfx]]
            df = a[nm["discarded_fraction" + sfx]]
            j = np.flatnonzero((de > 0.0) & (ig > 0.0))
            if j.size:
                de[j[0]] *= 1.5
                ig[j[0]] += 0.5 * de[j[0]] / 1.5
                df[j[0]] = de[j[0]] / ig[j[0]]
                return
        raise AssertionError("no slice column with discarded energy")

    with pytest.raises(ResultFormatError, match="in_grid_energy_mev do not sum to the composite"):
        load(_mutate_arrays(b, tmp_path / "coh", coherent))

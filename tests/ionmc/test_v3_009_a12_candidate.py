"""V3-009 A-12 candidate table K: calibration extension, candidate build/loader opt-in, regressions.

Synthetic tests run everywhere; the real-table tests need ``IONMC_LV_TIER=1`` and the cached data
(``IONMC_REQUIRE_DATA=1`` turns a missing cache into a failure).  K is a CANDIDATE only: the default
table (d882c587...) and every default code path stay bitwise identical.  Not a clinical claim.
"""

from __future__ import annotations

import importlib.util
import json
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.data import cache
from ionmc.nuclear import ion_a12_candidate as ac
from ionmc.nuclear import ion_build as ib
from ionmc.nuclear import ion_calibration as ic
from ionmc.nuclear import ion_partition as ipart
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.nuclear.tables import NuclearTableMissingError, NuclearTableStaleError

DEFAULT_ID = "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"
A12_K_ID = "d89fb4213fd1bfdb78f5b6d662fa7b2a5877002ce60c2b75fca3202d95587f8a"
MINI = Path(__file__).parent / "data" / "v3_009_o1044_subentries_mini.txt"
LV = os.environ.get("IONMC_LV_TIER") == "1"


# --- synthetic world ---------------------------------------------------------------------------
def _node(zp: int, ap: int, zt: int, at: int, e: float) -> ic.NodeChannels:
    """12C-like channels (Z_F = 6 ... 0), smooth in E; sigma_R fixed, dropped = 5 %."""
    zf = np.array([6, 5, 5, 4, 3, 2, 1, 0])
    af = np.array([12, 11, 10, 9, 7, 4, 1, 0])
    base = np.array([300.0, 90.0, 60.0, 40.0, 25.0, 30.0, 20.0, 15.0])
    scale = 1.0 + 0.1 * np.log(e / 100.0) + 0.05 * at / 16.0
    sig_r = (600.0 + 20.0 * at) * (1.0 + 0.02 * np.log(e / 100.0))
    s = base * scale
    dropped = 0.05 * sig_r
    s = s * ((sig_r - dropped) / s.sum())
    return ic.NodeChannels(
        np.stack([zf, af], axis=1).astype(np.int64),
        np.stack([zf, af], axis=1).astype(np.int64),
        s, float(sig_r), float(dropped), 1.0,
        np.zeros((8, 6), dtype=np.int64), np.ones((8, 1)),
    )  # fmt: skip


def _points(with_c: bool = True) -> list[ic.DataPoint | ac.A12Point]:
    w = "toshito-2007-arxiv Table III"
    pts: list[ic.DataPoint | ac.A12Point] = [
        ic.DataPoint(1, "water", 255.0, 200.0, 10.0, w),
        ic.DataPoint(1, "water", 113.0, 210.0, 12.0, w),
        ic.DataPoint(2, "water", 255.0, 150.0, 9.0, w),
        ic.DataPoint(3, "water", 364.0, 100.0, 8.0, w),
    ]
    pts += ac.o1044_tcc_points(MINI.read_text(encoding="ascii"))
    return pts if with_c else [p for p in pts if p.family != "C"]


GRID = np.exp(np.linspace(np.log(10.0), np.log(1000.0), 30))


def _derive(pts: list[ic.DataPoint | ac.A12Point] | None = None) -> ic.Calibration:
    return ac.derive_calibration_a12(6, 12, pts or _points(), GRID, _node)


def test_parser_returns_exactly_the_002_and_004_rows() -> None:
    rows = ac.o1044_tcc_points(MINI.read_text(encoding="ascii"))
    assert [(p.family, p.group, p.e_per_u, p.sigma_mb, p.delta_mb) for p in rows] == [
        ("C", "tot", 254.0, 785.0, 43.0),
        ("C", "tot", 212.0, 813.0, 47.0),
        ("C", "tot", 174.0, 804.0, 32.0),
        ("C", "tot", 112.0, 835.0, 51.0),
        ("water", "rem", 241.0, 1191.0, 35.0),
        ("water", "rem", 175.0, 1285.0, 37.0),
        ("water", "rem", 113.0, 1376.0, 52.0),
    ]
    assert {p.role for p in rows} == {"calibration"}
    assert all(p.dataset_id.startswith("exfor-o1044 (Golovchenko 2002) subentry 00") for p in rows)
    assert len(ic.o1044_points(MINI.read_text(encoding="ascii"))) == 5  # subentry 007 unchanged


def test_default_derivation_is_unchanged_and_has_no_candidate_keys() -> None:
    pts = [p for p in _points() if isinstance(p, ic.DataPoint)]
    d = ic.derive_calibration(6, 12, pts, GRID, _node)
    doc = d.to_json()
    assert not hasattr(d, "candidate") and "candidate" not in doc and "domains" not in doc
    assert set(doc) == {"status", "reason", "factors", "groups", "points", "q_range",
                        "e_lo_mev_u", "ramp"}  # fmt: skip
    assert ic.missing_calibration(d) == []
    # the candidate function without A-12 points is the frozen derivation
    assert ac.derive_calibration_a12(6, 12, pts, GRID, _node).to_json() == doc


def test_candidate_keeps_existing_groups_bitwise_and_appends_points() -> None:
    old = ic.derive_calibration(
        6, 12, [p for p in _points() if isinstance(p, ic.DataPoint)], GRID, _node
    )
    new = _derive()
    assert new.status == "calibrated" and ac.missing_calibration_a12(new) == []
    for sym in ("H", "O"):
        assert new.factors[sym][1:4] == old.factors[sym][1:4]  # bitwise
        assert new.factors[sym][0] == 1.0 and new.factors[sym][7:] == [1.0, 1.0]
    assert new.points[: len(old.points)] == old.points  # existing points: bitwise prefix
    assert new.groups[: len(old.groups)] == old.groups
    extra = new.points[len(old.points) :]
    assert len(extra) == 7 and {p["role"] for p in extra} == {"calibration"}
    assert all("source" not in p and "dataset" in p for p in extra)
    assert new.groups[len(old.groups) :][0]["group"] == "rem"
    assert new.groups[-1]["group"] == "tot" and new.groups[-1]["family"] == "C"


def test_rem_and_tot_estimator_closed_form() -> None:
    cal = _derive()
    assert isinstance(cal, ac.A12Calibration)
    pts = _points()
    # C family: f = sum W s/d^2 / sum W^2/d^2, W = kept Delta Z 1-6 sum of the C row
    num = den = 0.0
    for p in (q for q in pts if q.family == "C"):
        w = float(ic.group_sums(_node(6, 12, 6, 12, p.e_per_u), 6)[1:7].sum())
        num += w * p.sigma_mb / p.delta_mb**2
        den += w * w / p.delta_mb**2
    assert cal.factors["C"][1:7] == [num / den] * 6 and cal.factors["C"][0] == 1.0
    # water remainder: data minus the frozen Delta Z 1-3 terms; molecule 2 H + O
    f = cal.factors["H"]
    num = den = 0.0
    for p in (q for q in pts if q.group == "rem"):
        gs = {s: ic.group_sums(_node(6, 12, z, a, p.e_per_u), 6) for s, z, a, m in
              (("H", 1, 1, 2), ("O", 8, 16, 1))}  # fmt: skip
        mult = {"H": 2, "O": 1}
        w = sum(m * float(gs[s][4:7].sum()) for s, m in mult.items())
        fixed = sum(m * float(sum(f[d] * gs[s][d] for d in (1, 2, 3))) for s, m in mult.items())
        num += w * (p.sigma_mb - fixed) / p.delta_mb**2
        den += w * w / p.delta_mb**2
    assert f[4:7] == [num / den] * 3 and cal.factors["O"] == f
    # domains and per-family ramp edge
    dom = {
        (d["family"], d["group"]): (d["e_min_mev_u"], d["e_max_mev_u"]) for d in cal.domains or []
    }
    assert dom[("water", "rem")] == (113.0, 241.0) and dom[("C", "tot")] == (112.0, 254.0)
    assert cal.e_lo_by_symbol == {"H": 113.0, "O": 113.0, "C": 112.0}
    assert cal.f_for("C", 112.0) == cal.factors["C"] and cal.f_for("C", 56.0) == [1.0] * ic.NDZ
    assert cal.f_for("H", 112.0) != cal.factors["H"]  # water ramp edge stays at 113


def test_sum_identity_and_q_below_one_on_c_row() -> None:
    cal = _derive()
    assert cal.status == "calibrated" and cal.to_json()["candidate"] == "a12"
    for e in GRID:
        nd = _node(6, 12, 6, 12, float(e))
        f = cal.f_for("C", float(e))
        s = ic.apply_factors(nd, 6, f)
        assert abs(s.sum() - (nd.sigma_r_mb - nd.dropped_mb)) <= 1e-9 * nd.sigma_r_mb
        assert ic.q_value(nd, 6, f) < 1.0
    assert 0.0 < cal.q_range["C"][1] < 1.0


def test_candidate_build_fails_without_the_c_points() -> None:
    cal = _derive(_points(with_c=False))
    miss = ac.missing_calibration_a12(cal)
    assert any("missing C group tot" in m for m in miss)
    full = _derive()
    assert ac.missing_calibration_a12(full) == []


def test_projectiles_outside_the_extension_are_untouched() -> None:
    pts4 = [
        ic.DataPoint(1, "H", 100.0, 300.0, 20.0, "x"),
        ic.DataPoint(1, "O", 80.0, 700.0, 30.0, "y"),
    ]
    a = ic.derive_calibration(2, 4, pts4, GRID, _node)
    b = ac.derive_calibration_a12(2, 4, pts4, GRID, _node)
    assert a.to_json() == b.to_json() and not isinstance(b, ac.A12Calibration)


def _fake_candidate(tmp: Path, extra: dict[str, Any], prefix: str = ac.FILE_PREFIX) -> str:
    d = tmp / "derived"
    d.mkdir(exist_ok=True)
    (d / f"{prefix}abc.npz").write_bytes(b"not an npz")
    (d / f"{prefix}abc.json").write_text(json.dumps({"npz_sha256": "0" * 64, **extra}))
    return "abc"


def test_loader_refuses_without_opt_in_and_without_marker(tmp_path: Path) -> None:
    tid = _fake_candidate(tmp_path, {"a12_candidate": True})
    with pytest.raises(NuclearTableStaleError, match="a12_candidate"):
        ac.load_candidate_a12(tmp_path, tid, allow_a12_candidate=False)
    with pytest.raises(NuclearTableStaleError, match="npz bytes changed"):  # opt-in: past the gate
        ac.load_candidate_a12(tmp_path, tid, allow_a12_candidate=True)
    other = tmp_path / "x"
    other.mkdir()
    tid2 = _fake_candidate(other, {})  # sidecar without the marker
    with pytest.raises(NuclearTableStaleError, match="lacks a12_candidate"):
        ac.load_candidate_a12(other, tid2, allow_a12_candidate=True)


def test_default_loader_cannot_resolve_a_candidate(tmp_path: Path) -> None:
    tid = _fake_candidate(tmp_path, {"a12_candidate": True})
    with pytest.raises(NuclearTableMissingError):
        NuclearIonTable.load(tid, tmp_path)


# --- real tables (LV tier) ---------------------------------------------------------------------
def _info_stub() -> dict[str, Any]:
    return {"schema": "s", "builder_version": "b", "options": {"x": 1}, "sources": {"a": 1}}


def test_baseline_with_permuted_element_order_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Synthetic: the default-table scan finds one table; the (stubbed) frozen loader returns it
    with the element order permuted: the build refuses before any dropped_share_change block."""
    d = tmp_path / "derived"
    d.mkdir()
    (d / "nuclear-ion-base.json").write_text(json.dumps({**_info_stub(), "table_id": "base"}))
    projs = [(2, 4), (6, 12)]
    elems = [("H", 1, 1), ("C", 6, 12), ("O", 8, 16)]

    class _Stub:
        table_id = "base"
        projectiles = projs
        arrays: dict[str, Any] = {}

        def __init__(self, els: list[str]) -> None:
            self.elements = els

    monkeypatch.setattr(ac.NuclearIonTable, "load", lambda *a, **k: _Stub(["H", "O", "C"]))
    with pytest.raises(ac.BuildError, match="element order"):
        ac._default_table_arrays(_info_stub(), tmp_path, projs, elems)
    monkeypatch.setattr(ac.NuclearIonTable, "load", lambda *a, **k: _Stub(["H", "C", "O"]))
    assert ac._default_table_arrays(_info_stub(), tmp_path, projs, elems)[0] == "base"
    monkeypatch.setattr(ac.NuclearIonTable, "load", lambda *a, **k: _Stub(["H", "C", "O"]))
    with pytest.raises(ac.BuildError, match="projectile order"):
        ac._default_table_arrays(_info_stub(), tmp_path, projs[::-1], elems)


def test_baseline_with_sidecar_hash_mismatch_is_refused(tmp_path: Path) -> None:
    """Synthetic: the real frozen loader checks the npz hash against the sidecar; the mismatch
    propagates and no block is produced."""
    d = tmp_path / "derived"
    d.mkdir()
    (d / "nuclear-ion-base.npz").write_bytes(b"not an npz")
    (d / "nuclear-ion-base.json").write_text(
        json.dumps({**_info_stub(), "table_id": "base", "npz_sha256": "0" * 64})
    )
    with pytest.raises(NuclearTableStaleError, match="stale"):
        ac._default_table_arrays(_info_stub(), tmp_path, [(2, 4)], [("H", 1, 1)])


def _cdir() -> Path:
    return cache.resolve_cache_dir(None)


def _need(path: Path) -> None:
    if not path.is_file():
        msg = f"{path.name} not in the cache"
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but " + msg)
        pytest.skip(msg)


def _paths(tid: str) -> tuple[Path, Path]:
    d = _cdir() / "derived"
    return d / f"nuclear-ion-{tid}.npz", d / f"nuclear-ion-{tid}.json"


lv = pytest.mark.skipif(not LV, reason="real tables (LV tier, cache)")


@lv
def test_lv_default_build_id_and_bytes_unchanged(tmp_path: Path) -> None:  # pragma: no cover
    npz, js = _paths(DEFAULT_ID)
    _need(npz)
    cdir = _cdir()
    from ionmc.data.ame import load_ame2020  # noqa: PLC0415
    from ionmc.data.registry import DATASETS  # noqa: PLC0415

    ame = load_ame2020(cache.verify("ame2020-mass", cdir).read_text(encoding="ascii"))
    projs = ib.registry_projectiles()
    srcs = {s: {"sha256": DATASETS[s].sha256, "version": DATASETS[s].version,
                "role": DATASETS[s].role} for s in ib.SOURCE_IDS}  # fmt: skip
    arrays, meta = ib.build_ion_arrays(
        projs,
        ic.ELEMENTS,
        ib.IonBuildOptions(),
        ame,
        ib.load_calibration_points(cdir),
        frozenset(projs),
    )
    res = ib.write_ion_table(tmp_path, arrays, meta, projs, ic.ELEMENTS, ib.IonBuildOptions(), srcs)
    assert res.table_id == DEFAULT_ID
    assert res.npz_path.read_bytes() == npz.read_bytes()
    assert res.json_path.read_bytes() == js.read_bytes()


@lv
def test_lv_candidate_table_inside_checks() -> None:  # pragma: no cover
    d = _cdir() / "derived"
    npz = d / f"{ac.FILE_PREFIX}{A12_K_ID}.npz"
    _need(npz)
    with pytest.raises(NuclearTableStaleError, match="a12_candidate"):
        ac.load_candidate_a12(None, A12_K_ID, allow_a12_candidate=False)
    k = ac.load_candidate_a12(None, A12_K_ID, allow_a12_candidate=True)
    b = NuclearIonTable.load(DEFAULT_ID)
    assert k.info["a12_candidate"] is True and "a12_candidate" not in b.info
    assert k.table_id != b.table_id
    ip = k.projectiles.index((2, 4))
    assert b.projectiles.index((2, 4)) == ip
    for name, arr in k.arrays.items():  # 4He block bitwise (grids and z1 arrays are global)
        if arr.ndim and arr.shape[0] == len(k.projectiles) and name != "qualification":
            assert np.array_equal(arr[ip], b.arrays[name][ip]), name
    assert k.info["calibration"]["2-4"] == b.info["calibration"]["2-4"]
    for name in ("sigma_r_mb", "grid_e_per_u", "n_r"):
        assert np.array_equal(k.arrays[name], b.arrays[name]), name  # sigma_R: everywhere

    def fixed_dropped(t: NuclearIonTable) -> Any:
        """The calibration-fixed (NUCFRG2 A = 8/9) dropped share: the stored array minus the
        build-time unregistered and partition-excluded shares, which follow the calibrated sigma."""
        a = t.arrays
        return a["dropped_sigma_mb"] - a["partition_excluded_mb"] - a["unregistered_dropped_mb"]

    assert np.allclose(fixed_dropped(k), fixed_dropped(b), rtol=0.0, atol=1e-12)  # rounding only
    dsc = k.info["dropped_share_change"]  # reproduces from the two tables
    assert dsc["baseline_table_id"] == b.table_id
    exp = ac.dropped_share_change(k.arrays, b.arrays, k.projectiles, k.elements)
    for sym, blk in exp["12C"].items():
        for key, v in blk.items():
            assert abs(dsc["12C"][sym][key] - v) <= 1e-12, (sym, key)
    assert dsc["12C"]["C"]["sigma_eff"] > 0.0 and dsc["12C"]["H"]["sigma_eff"] >= 0.0
    for proj, blk in dsc["other_projectiles"].items():  # unchanged projectiles: zero change
        assert blk == {"dropped": 0.0, "dropped_fixed": 0.0, "sigma_eff": 0.0}, proj
    assert set(dsc["other_projectiles"]) == {
        f"{z}-{a}" for z, a in k.projectiles if (z, a) != (6, 12)
    }
    assert "dropped fixed" not in str(k.info["candidate"])
    assert "NUCFRG2 dropped share fixed bitwise" in k.info["candidate"]["dropped_share"]
    assert np.array_equal(  # every row other than 12C + {H, O, C} bitwise, stored arrays included
        np.delete(k.arrays["dropped_sigma_mb"], k.projectiles.index((6, 12)), axis=0),
        np.delete(b.arrays["dropped_sigma_mb"], k.projectiles.index((6, 12)), axis=0),
    )
    ic12 = k.projectiles.index((6, 12))
    el = k.elements
    kf, bf = k.arrays["calib_factor"][ic12], b.arrays["calib_factor"][ic12]
    for sym in ("H", "O"):
        assert np.array_equal(kf[el.index(sym), 1:4], bf[el.index(sym), 1:4])
    assert np.array_equal(kf[el.index("C"), 1:7], np.full(6, kf[el.index("C"), 1]))
    assert kf[el.index("C"), 1] < 1.0 and np.all(bf[el.index("C")] == 1.0)
    cal = k.info["calibration"]["6-12"]
    ocal = b.info["calibration"]["6-12"]
    assert cal["points"][: len(ocal["points"])] == ocal["points"] and len(cal["points"]) == 21
    assert [list(x) for x in k.info["calibrated_rows"] if x[0] == "6-12"] == [
        ["6-12", "C"], ["6-12", "H"], ["6-12", "O"]]  # fmt: skip
    dom = {(d["family"], d["group"]): (d["e_min_mev_u"], d["e_max_mev_u"]) for d in cal["domains"]}
    assert dom[("water", "rem")] == (113.0, 241.0) and dom[("C", "tot")] == (112.0, 254.0)
    # sum identity and Q < 1 on 12C + C, every node
    ie = el.index("C")
    sig = k.arrays["chan_sigma_mb"][ic12, ie]
    eff = k.arrays["sigma_r_mb"][ic12, ie] - k.arrays["dropped_sigma_mb"][ic12, ie]
    assert np.all(np.abs(sig.sum(-1) - k.arrays["sigma_eff_mb"][ic12, ie]) <= 1e-9)
    assert cal["q_range"]["C"][1] < 1.0
    assert eff.min() >= 0.0
    # N4 (S14): the 12C H and O rows at 168 MeV/u through the ordinary interpolation
    for sym in ("H", "O"):
        assert k.sigma_rate(6, 12, sym, 168.0) > 0.0 and k.sigma_r(6, 12, sym, 168.0) > 0.0


def _patched_partition(tmp: Path) -> Any:
    """Test-only: ion_partition with the max(Delta S, 0) step of eq. (15) removed (source edit in a
    private module copy; there is no runtime switch)."""
    src = Path(ipart.__file__).read_text(encoding="utf-8")
    old = "SURFACE_COEF * np.maximum(ds, 0.0) * f_corr"
    assert src.count(old) == 1
    path = tmp / "ion_partition_noclamp.py"
    path.write_text(src.replace(old, "SURFACE_COEF * ds * f_corr"), encoding="utf-8")
    spec = importlib.util.spec_from_file_location("ion_partition_noclamp", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["ion_partition_noclamp"] = mod
    spec.loader.exec_module(mod)
    return mod


def _clamp_effect(tmp: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[float, float, Any, Any]:
    """Worst (Delta Z share change, relative sigma_cc change, node of each) when the eq. (15)
    clamp is removed, on EVERY node of the default table (no subsampling), 12C/16O/4He on all six
    targets, uncalibrated."""
    _, js = _paths(DEFAULT_ID)
    _need(js)
    info = json.loads(js.read_text(encoding="utf-8"))
    cdir = _cdir()
    from ionmc.data.ame import load_ame2020  # noqa: PLC0415

    ame = load_ame2020(cache.verify("ame2020-mass", cdir).read_text(encoding="ascii"))
    o = info["options"]
    grid = ib.log_grid(o["e_min_per_u"], o["e_max_per_u"], o["n_grid"])

    def shares(zp: int, ap: int, zt: int, at: int, e: float) -> tuple[Any, float]:
        nd = ic.channel_node(zp, ap, zt, at, e, ame)
        g = ic.group_sums(nd, zp)
        eff = nd.sigma_r_mb - nd.dropped_mb
        return (g / eff if eff > 0 else g), float(g[1:].sum())

    keys = [(p, t, float(e)) for p in [(2, 4), (6, 12), (8, 16)] for t in ic.ELEMENTS for e in grid]
    ref = {k: shares(*k[0], k[1][1], k[1][2], k[2]) for k in keys}
    monkeypatch.setattr(ic, "nucfrg2_channels", _patched_partition(tmp).nucfrg2_channels)
    worst_share = worst_cc = 0.0
    node_share = node_cc = None
    for k, (sh0, cc0) in ref.items():
        sh1, cc1 = shares(*k[0], k[1][1], k[1][2], k[2])
        d_share = float(np.max(np.abs(sh1 - sh0)))
        if d_share > worst_share:
            worst_share, node_share = d_share, k
        if cc0 > 0.0 and abs(cc1 - cc0) / cc0 > worst_cc:
            worst_cc, node_cc = abs(cc1 - cc0) / cc0, k
    return worst_share, worst_cc, node_share, node_cc


@lv
def test_lv_eq15_clamp_bound_sigma_cc(  # pragma: no cover
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Plan A-12 (1): removing the clamp moves no sigma_cc by more than 0.1 %.

    Measured on the full grid, every node: worst 4.294e-4 (0.0429 %), 4He + C at 1000 MeV/u.
    """
    share, cc, node_share, node_cc = _clamp_effect(tmp_path, monkeypatch)
    assert cc <= 1.0e-3
    # regression pins of the recorded extrema and their nodes (node = (projectile, element, E))
    assert cc == pytest.approx(4.294e-4, rel=1e-3)
    assert (node_cc[0], node_cc[1][0], node_cc[2]) == ((2, 4), "C", 1000.0)
    assert share == pytest.approx(0.005727, rel=1e-3)
    assert (node_share[0], node_share[1][0], node_share[2]) == ((8, 16), "Ca", 1000.0)


@lv
@pytest.mark.xfail(
    strict=True,
    reason="MEASURED 0.005727 > 0.002 (full grid, every node; worst: 16O + Ca, 1000 MeV/u); "
    "plan A-12 (1) share bound "
    "not met as worded: reported to the orchestrator, bound NOT weakened here",
)
def test_lv_eq15_clamp_bound_dz_shares(  # pragma: no cover
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert _clamp_effect(tmp_path, monkeypatch)[0] <= 0.002


@lv
def test_lv_default_loader_cannot_resolve_the_real_candidate() -> None:  # pragma: no cover
    """Real cache: the frozen default loader has no file for the candidate id (separate
    namespace), so no backend can load K through the ordinary path (A-12 clarification 3)."""
    cdir = _cdir()
    _need(cdir / "derived" / f"nuclear-ion-a12cand-{A12_K_ID}.json")
    with pytest.raises(NuclearTableMissingError):
        NuclearIonTable.load(A12_K_ID, cdir)

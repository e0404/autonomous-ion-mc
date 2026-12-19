"""V3-009 S2c: nuclear-ion table (QUAL-2, QUAL-3, QUAL-4, QUAL-5, QUAL-7). The mini-build tests
need AME2020 (cache; skip without it, fail under IONMC_REQUIRE_DATA=1 as the partition tests do).
Not a clinical claim."""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.data import ame as ame_mod
from ionmc.data import cache
from ionmc.data.registry import DATASETS
from ionmc.errors import UnsupportedCombinationError
from ionmc.nuclear import ion_build as B
from ionmc.nuclear import ion_calibration as ic
from ionmc.nuclear import ion_xs
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.nuclear.tables import (
    NuclearTableMissingError,
    NuclearTableStaleError,
    NuclearTableUnqualifiedError,
)

REPO = Path(__file__).resolve().parents[2]
ELEMS = (("H", 1, 1), ("O", 8, 16))
# test-local literals (EXFOR O2441 subentries 12 (H) and 14 (O): E [MeV/A], sigma, delta [mb];
# H delta at 71 MeV/A = (57 + 22)/2) and O1044007 (E total/12)
# SECOND transcription of Toshito et al. 2007 Table III (own measurements), typed from the
# independent visual re-reading (scratchpad v3-009/toshito-check.md, 9 of 9 rows AGREE with the
# committed JSON): (dZ, E [MeV/u], sigma [mb], uncertainty [mb]).
TOSHITO2 = [
    (1, 364.0, 221.0, 14.0), (1, 312.0, 218.0, 15.0), (1, 255.0, 210.0, 17.0),
    (2, 364.0, 89.0, 9.0), (2, 312.0, 95.0, 10.0), (2, 255.0, 93.0, 11.0),
    (3, 364.0, 120.0, 10.0), (3, 312.0, 115.0, 11.0), (3, 255.0, 128.0, 13.0),
]  # fmt: skip
O2441 = {"H": [(71.0, 22.0, 39.5), (119.0, 60.0, 31.0), (213.0, 49.0, 30.0)],
         "O": [(71.0, 251.0, 108.0), (119.0, 377.0, 63.0), (213.0, 472.0, 64.0)]}  # fmt: skip
O1044 = [(1, 2892 / 12, 210.0, 6.0), (2, 2892 / 12, 84.0, 4.0), (1, 2100 / 12, 225.0, 10.0),
         (2, 2100 / 12, 76.0, 6.0), (1, 1356 / 12, 231.0, 17.0)]  # fmt: skip


@pytest.fixture(scope="module")
def ame() -> dict[tuple[int, int], Any]:
    cdir = cache.resolve_cache_dir()
    try:
        path = cache.verify("ame2020-mass", cdir)
    except (FileNotFoundError, cache.IntegrityError):
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but ame2020-mass is not cached")
        pytest.skip("AME2020 not in the cache")
    return ame_mod.load_ame2020(Path(path).read_text())


def _points() -> dict[tuple[int, int], list[ic.DataPoint]]:
    tosh = json.loads(B.TOSHITO_JSON.read_text())
    p12 = ic.toshito_points(tosh) + [
        ic.DataPoint(dz, "water", e, s, d, "o1044") for dz, e, s, d in O1044
    ]
    p4 = [ic.DataPoint(1, f, e, s, d, "o2441") for f, rows in O2441.items() for e, s, d in rows]
    return {(6, 12): p12, (2, 4): p4}


@pytest.fixture(scope="module")
def mini(
    ame: dict[tuple[int, int], Any],
) -> tuple[dict[str, Any], dict[str, Any], B.IonBuildOptions]:
    opts = B.IonBuildOptions(n_grid=5, z1_n_grid=8, require_closure=False)
    arrays, meta = B.build_ion_arrays([(6, 12), (2, 4)], ELEMS, opts, ame, _points())
    return arrays, meta, opts


def _write(tmp: Path, arrays: Any, meta: Any, opts: B.IonBuildOptions) -> Any:
    # [2026-12-01, V3-009 S5c fix 2: loader requires the complete source set]
    src = {
        s: {"sha256": DATASETS[s].sha256, "version": DATASETS[s].version, "role": DATASETS[s].role}
        for s in B.SOURCE_IDS
    }
    return B.write_ion_table(tmp / "derived", arrays, meta, [(6, 12), (2, 4)], ELEMS, opts, src)


def test_qual2_sum_identity(mini: Any) -> None:
    a, _, _ = mini
    tot = a["chan_sigma_mb"].sum(axis=-1)
    eff = a["sigma_r_mb"] - a["dropped_sigma_mb"]
    assert np.all(a["sigma_r_mb"] > 0.0) or np.any(a["sigma_r_mb"] == 0.0)
    assert np.max(np.abs(tot - eff) / np.where(a["sigma_r_mb"] > 0, a["sigma_r_mb"], 1.0)) <= 1e-12
    live = a["sigma_eff_mb"] > 0.0  # a fully excluded node (A-7(ii)) is a zero row
    assert np.all(a["chan_cdf"][..., -1][live] == 1.0) and np.all(
        np.diff(a["chan_cdf"], axis=-1) >= 0
    )


def test_qual3_exact_z_a_conservation(mini: Any) -> None:
    a, meta, _ = mini
    assert meta["flags"]["za_conservation"] and meta["flags"]["partition_weights_normalised"]
    proj = [(6, 12), (2, 4)]
    n = 0
    for ip, (zp, ap) in enumerate(proj):
        for c in range(a["chan_za"].shape[1]):
            zf, af = (int(x) for x in a["chan_za"][ip, c])
            if zf < 0:
                continue
            for cnt, w, s in zip(
                a["part_counts"][ip, :, :, c].reshape(-1, 4, 6),
                a["part_w"][ip, :, :, c].reshape(-1, 4),
                a["chan_sigma_mb"][ip, :, :, c].reshape(-1),
                strict=True,
            ):
                if s <= 0.0:
                    continue
                for k in np.nonzero(w > 0)[0]:
                    nn, p, d, t, h3, al = (int(x) for x in cnt[k])
                    assert zp == zf + p + d + t + 2 * h3 + 2 * al
                    assert ap == af + nn + p + 2 * d + 3 * t + 3 * h3 + 4 * al
                    n += 1
    assert n > 0


def test_qual4_id_and_three_refusals(mini: Any, tmp_path: Path) -> None:
    a, meta, opts = mini
    res = _write(tmp_path, a, meta, opts)
    tab = NuclearIonTable.load(res.table_id, tmp_path)
    assert tab.table_id == res.table_id and tab.sigma_r(6, 12, "O", 100.0) > 0.0
    node, za, cnt = tab.sample_event_channel(6, 12, "O", 100.0, 0.5, 0.5, 0.3)
    assert za[0] >= 0 and sum(cnt) >= 0 and 0 <= node < 5
    with pytest.raises(NuclearTableMissingError):
        NuclearIonTable.load("0" * 64, tmp_path)
    # (1) one flipped npz byte
    bad = tmp_path / "bad1"
    shutil.copytree(tmp_path / "derived", bad / "derived")
    f = bad / "derived" / f"nuclear-ion-{res.table_id}.npz"
    raw = bytearray(f.read_bytes())
    raw[len(raw) // 2] ^= 1
    f.write_bytes(bytes(raw))
    with pytest.raises(NuclearTableStaleError):
        NuclearIonTable.load(res.table_id, bad)
    # (2) one edited sidecar field
    bad = tmp_path / "bad2"
    shutil.copytree(tmp_path / "derived", bad / "derived")
    jf = bad / "derived" / f"nuclear-ion-{res.table_id}.json"
    doc = json.loads(jf.read_text())
    doc["kappa_z1"] = 1.4
    jf.write_text(json.dumps(doc))
    with pytest.raises(NuclearTableStaleError):
        NuclearIonTable.load(res.table_id, bad)
    # (3) a false qualification flag (consistent id): refused as unqualified
    arrays = dict(a)
    arrays["qualification"] = a["qualification"].copy()
    arrays["qualification"][1] = 0
    meta2 = dict(meta)
    meta2["flags"] = {**meta["flags"], "za_conservation": False}
    r2 = _write(tmp_path / "f", arrays, meta2, opts)
    with pytest.raises(NuclearTableUnqualifiedError):
        NuclearIonTable.load(r2.table_id, tmp_path / "f")


def test_sidecar_content(mini: Any, tmp_path: Path) -> None:
    a, meta, opts = mini
    info = _write(tmp_path, a, meta, opts).info
    assert info["kappa_z1"] == 1.3 and info["n_r_applied"] is False
    assert info["nucfrg2"]["construction"] == "nucfrg2-type-transcribed-not-reproduced"
    assert info["calibration"]["6-12"]["e_lo_mev_u"] == 113.0
    assert info["calibration"]["2-4"]["e_lo_mev_u"] == 71.0
    assert info["kinematics"]["sigma0_mev_c"] == ion_xs.SIGMA0_MEV_C


def test_qual7e_ramp() -> None:
    assert ic.ramp(113.0, 113.0) == 1.0 and ic.ramp(300.0, 113.0) == 1.0
    assert ic.ramp(56.5, 113.0) == 0.0 and ic.ramp(10.0, 113.0) == 0.0
    assert ic.ramp(84.75, 113.0) == pytest.approx(0.5, abs=1e-15)


def _node(ame: Any, zp: int, ap: int, zt: int, at: int, e: float) -> tuple[Any, float, float]:
    """Test-local node: normalised channel sigma by Delta Z and sigma_R, from the primitives."""
    from ionmc.nuclear.ion_partition import nucfrg2_channels  # noqa: PLC0415

    ch = nucfrg2_channels(zp, ap, zt, at, e, ame=ame)
    sr = float(
        ion_xs.sigma_r_tripathi(
            e, zp, ap, zt, at,
            m_p_mev=ame_mod.nuclear_mass_mev(ame, zp, ap),
            m_t_mev=ame_mod.nuclear_mass_mev(ame, zt, at),
        )
    )  # fmt: skip
    s = ch.sigma_mb * ((sr - ch.dropped_sigma_mb) / ch.sigma_mb.sum())
    return {zp - int(z): float(s[ch.za[:, 0] == z].sum()) for z in set(ch.za[:, 0])}, sr, 0.0


def _f_independent(
    ame: Any,
    zp: int,
    ap: int,
    pts: list[tuple[float, float, float]],
    dzs: tuple[int, ...],
    mult: dict[str, int],
) -> float:
    nuc = {"H": (1, 1), "O": (8, 16)}
    num = den = 0.0
    for e, sig, dlt in pts:
        parts = {s: _node(ame, zp, ap, *nuc[s], e) for s in mult}
        srm = sum(m * parts[s][1] for s, m in mult.items())
        w = sum(m * sum(parts[s][0].get(dz, 0.0) for dz in dzs) for s, m in mult.items()) / srm
        r, d = (sig / srm) / w, dlt / (srm * w)
        num += r / d**2
        den += 1.0 / d**2
    return num / den


def test_qual7_factors_rederived_and_reproduced(ame: Any) -> None:
    grid = B.log_grid(10.0, 500.0, 120)
    pts = _points()

    def node_fn(zp: int, ap: int, zt: int, at: int, e: float) -> ic.NodeChannels:
        return ic.channel_node(zp, ap, zt, at, e, ame)

    msgs = []
    cal12 = ic.derive_calibration(6, 12, pts[(6, 12)], grid, node_fn)
    for dz in (1, 2, 3):
        data = [(e, s, d) for g, e, s, d in TOSHITO2 if g == dz]  # second transcription, literals
        data += [(e, s, d) for g, e, s, d in O1044 if g == dz]
        f = _f_independent(ame, 6, 12, data, (dz,), {"H": 2, "O": 1})
        got = next(g["factor"] for g in cal12.groups if g["group"] == dz)
        assert abs(got / f - 1.0) <= 1e-12
        msgs.append(f"12C dZ={dz}: 1.0 -> {f:.4f}")
    cal4 = ic.derive_calibration(2, 4, pts[(2, 4)], grid, node_fn)
    for fam in ("H", "O"):
        f = _f_independent(ame, 2, 4, O2441[fam], (1, 2), {fam: 1})
        got = next(g["factor"] for g in cal4.groups if g["family"] == fam)
        assert abs(got / f - 1.0) <= 1e-12
        msgs.append(f"4He {fam}: 1.0 -> {f:.4f}")
    for cal in (cal12, cal4):
        assert cal.status == "calibrated"
        bad = [p for p in cal.points if not p["within_tolerance"]]
        assert not bad, f"points outside max(2 delta, 10 %): {bad}; " + "; ".join(msgs)
        assert all(q[1] < 1.0 for q in cal.q_range.values())
    print("\nQUAL-7 (d) uncalibrated -> calibrated:", "; ".join(msgs))


def test_exfor_points_match_literals() -> None:
    cdir = cache.resolve_cache_dir()
    try:
        t1 = cache.verify("exfor-o1044", cdir).read_text()
        t2 = cache.verify("exfor-o2441", cdir).read_text()
    except (FileNotFoundError, cache.IntegrityError):
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but the EXFOR entries are not cached")
        pytest.skip("EXFOR entries not cached")
    got = sorted((p.group, p.e_per_u, p.sigma_mb, p.delta_mb) for p in ic.o1044_points(t1))
    assert got == sorted(O1044)
    got2 = sorted((p.family, p.e_per_u, p.sigma_mb, p.delta_mb) for p in ic.o2441_points(t2))
    assert got2 == sorted((f, e, s, d) for f, rows in O2441.items() for e, s, d in rows)


def test_toshito_json_matches_pdf_text() -> None:
    cdir = cache.resolve_cache_dir()
    try:
        pdf = cache.verify("toshito-2007-arxiv", cdir)
    except (FileNotFoundError, cache.IntegrityError):
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but the Toshito PDF is not cached")
        pytest.skip("Toshito PDF not cached")
    if shutil.which("mutool") is None:
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but mutool is not installed (PDF text extraction)")
        pytest.skip("mutool not installed")
    txt = subprocess.run(
        ["mutool", "draw", "-F", "txt", str(pdf)], capture_output=True, text=True, check=True
    ).stdout
    t3 = txt[txt.index("TABLE III") : txt.index("TABLE IV")]
    toks = [x.strip() for x in t3.replace("±", "\n").splitlines() if x.strip()]
    doc = json.loads(B.TOSHITO_JSON.read_text())
    for r in doc["own_measurements"]:
        for v in (r["e_mev_u"], r["e_unc"], r["sigma_mb"], r["unc_mb"]):
            assert f"{v:g}" in " ".join(toks), (r, v)
    # order check per dZ: values appear in the printed sequence
    flat = [int(x) for x in " ".join(toks).replace("∆Z", " ").split() if x.isdigit()]
    for dz in (1, 2, 3):
        rows = [r for r in doc["own_measurements"] if r["dz"] == dz]
        seq = [v for r in rows for v in (r["e_mev_u"], r["e_unc"], r["sigma_mb"], r["unc_mb"])]
        it = iter(flat)
        assert all(any(int(v) == x for x in it) for v in seq), dz


def test_appended_masses_equal_ame(ame: Any) -> None:
    from ionmc.nuclear.ion_build import check_registry_masses  # noqa: PLC0415

    check_registry_masses(ame)


def test_full_table_build_and_load() -> None:
    """Data-gated (about 1 minute): the full table builds, qualifies, loads, QUAL-2/3 hold."""
    cdir = cache.resolve_cache_dir()
    try:
        for sid in B.SOURCE_IDS:
            cache.verify(sid, cdir)
    except (FileNotFoundError, cache.IntegrityError):
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but the nuclear-ion sources are not cached")
        pytest.skip("nuclear-ion sources not cached")
    res = B.build_nuclear_ion(cdir)
    print(f"\nnuclear-ion table {res.table_id} built in {res.info['timing_s']:.1f} s")
    tab = NuclearIonTable.load(res.table_id, cdir)
    a = tab.arrays
    assert all(res.info["qualification"].values())
    eff = a["sigma_r_mb"] - a["dropped_sigma_mb"]
    assert (
        np.max(np.abs(a["chan_sigma_mb"].sum(axis=-1) - eff) / np.maximum(a["sigma_r_mb"], 1e-300))
        <= 1e-12
    )
    for cal in tab.info["calibration"].values():
        assert cal["status"] in ("calibrated", "uncalibrated")
    # every channel is registered (loader-asserted); forced sweep through the PRODUCTION mass path
    assert (a["unregistered_dropped_mb"] <= a["dropped_sigma_mb"] + 1e-12).all()
    print("unregistered nuclides dropped:", tab.info["unregistered_dropped"]["nuclides"])
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "_s3a_events_sweep", Path(__file__).with_name("test_v3_009_ion_events.py")
    )
    assert spec is not None and spec.loader is not None
    ev_tests = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ev_tests)

    assert ev_tests.production_mass_sweep(tab, "O", 200) > 100


def test_qual5_report_script_runs(capsys: pytest.CaptureFixture[str]) -> None:
    n_h2o = 3.3428e22
    for z, a, e, ref in ((6, 12, 200.0, 20.2), (8, 16, 400.0, 17.3)):
        sh = float(
            ion_xs.sigma_r_tripathi(
                e,
                z,
                a,
                1,
                1,
                m_p_mev=ion_xs.nuclear_mass_mev(z, a),
                m_t_mev=ion_xs.nuclear_mass_mev(1, 1),
            )
        )
        so = float(
            ion_xs.sigma_r_tripathi(
                e,
                z,
                a,
                8,
                16,
                m_p_mev=ion_xs.nuclear_mass_mev(z, a),
                m_t_mev=ion_xs.nuclear_mass_mev(8, 16),
            )
        )
        lam = 1.0 / (n_h2o * (2 * sh + so) * 1e-27)
        with capsys.disabled():
            print(f"\nQUAL-5 lambda_water {z}-{a} {e} MeV/u: {lam:.2f} cm (research note {ref} cm)")
        assert math.isfinite(lam)


def test_builder_sigma_r_uses_ame_masses(mini: Any, ame: Any, tmp_path: Path) -> None:
    """Regression: the builder's sigma_R for 7Li + 14N at 200 MeV/u uses the AME2020 nuclear masses
    (not the A u - Z m_e fallback)."""
    nd = ic.channel_node(3, 7, 7, 14, 200.0, ame)
    m_p, m_t = ame_mod.nuclear_mass_mev(ame, 3, 7), ame_mod.nuclear_mass_mev(ame, 7, 14)
    direct = float(ion_xs.sigma_r_tripathi(200.0, 3, 7, 7, 14, m_p_mev=m_p, m_t_mev=m_t))
    fallback = float(
        ion_xs.sigma_r_tripathi(
            200.0, 3, 7, 7, 14,
            m_p_mev=ion_xs.nuclear_mass_mev(3, 7), m_t_mev=ion_xs.nuclear_mass_mev(7, 14),
        )
    )  # fmt: skip
    print(
        f"\nAME vs fallback masses, 7Li + 14N at 200 MeV/u: rel. diff {direct / fallback - 1:.3e}"
    )
    assert abs(nd.sigma_r_mb / direct - 1.0) <= 1e-12
    assert nd.sigma_r_mb != fallback and abs(direct / fallback - 1.0) > 1e-12
    from ionmc.nuclear.ion_partition import nucfrg2_channels  # noqa: PLC0415

    ch = nucfrg2_channels(3, 7, 7, 14, 200.0, ame=ame)  # the ChannelTable's sigma_abs path
    assert abs(ch.sigma_abs_mb / direct - 1.0) <= 1e-12
    # the Z = 1 estimate rows of the mini-build use AME masses too
    a, _, _ = mini
    g = a["z1_grid"]
    ref = ion_xs.sigma_r_tripathi(
        g, 1, 2, 8, 16,
        m_p_mev=ame_mod.nuclear_mass_mev(ame, 1, 2), m_t_mev=ame_mod.nuclear_mass_mev(ame, 8, 16),
    )  # fmt: skip
    assert np.array_equal(a["z1_sigma_r_mb"][1, 1], ref)


def test_incomplete_calibration_refuses_to_build(ame: Any) -> None:
    opts = B.IonBuildOptions(n_grid=3, z1_n_grid=4, require_closure=False)
    pts = _points()
    from ionmc.nuclear.build import BuildError  # noqa: PLC0415

    for drop in ((2, 4), (6, 12)):  # a missing data set for a projectile of the calibrated set
        sets = {k: v for k, v in pts.items() if k != drop}
        with pytest.raises(BuildError, match="incomplete"):
            B.build_ion_arrays([(6, 12), (2, 4)], ELEMS, opts, ame, sets)
    short = {**pts, (6, 12): [p for p in pts[(6, 12)] if p.group != 3]}  # a missing group
    with pytest.raises(BuildError, match="missing water group 3"):
        B.build_ion_arrays([(6, 12), (2, 4)], ELEMS, opts, ame, short)


def test_sigma_eff_is_the_retained_sum_and_the_rate(mini: Any, tmp_path: Path) -> None:
    a, meta, opts = mini
    eff = a["sigma_eff_mb"]
    assert np.max(np.abs(a["chan_sigma_mb"].sum(axis=-1) - eff)) <= 1e-12 * np.max(eff)
    assert np.all(eff <= a["sigma_r_mb"] + 1e-12) and np.all(eff >= 0.0)
    rel = np.abs(eff - (a["sigma_r_mb"] - a["dropped_sigma_mb"])) / np.maximum(
        a["sigma_r_mb"], 1e-300
    )
    assert np.max(rel) <= 1e-12
    res = _write(tmp_path, a, meta, opts)
    assert "excluded, not redistributed" in res.info["rate_definition"]
    tab = NuclearIonTable.load(res.table_id, tmp_path)
    g = a["grid_e_per_u"]
    for ig in (0, 2, 4):
        assert abs(tab.sigma_rate(6, 12, "O", float(g[ig])) / eff[0, 1, ig] - 1.0) <= 1e-12
        assert tab.sigma_rate(6, 12, "O", float(g[ig])) <= tab.sigma_r(6, 12, "O", float(g[ig]))


def _synthetic(eff: tuple[float, float]) -> NuclearIonTable:
    """Synthetic two-node table, channel 1 exists only at the upper node: 1e4 draws at an
    off-grid energy never give a non-conserving partition, node and channel frequencies match."""
    cnt = np.zeros((1, 1, 2, 2, 4, 6), dtype=np.int16)
    cnt[0, 0, :, 0, 0] = (0, 1, 0, 0, 0, 0)  # (5, 11) + p
    cnt[0, 0, 1, 1, 0] = (1, 1, 0, 0, 0, 0)  # (5, 10) + n + p
    w = np.zeros((1, 1, 2, 2, 4))
    w[0, 0, :, 0, 0] = 1.0
    w[0, 0, 1, 1, 0] = 1.0  # channel 1 absent at node 0: weight 0, not "one"
    cdf = np.array([[[[1.0, 1.0], [0.5, 1.0]]]])
    arrays = {
        "grid_e_per_u": np.array([100.0, 400.0]),
        "chan_za": np.array([[[5, 11], [5, 10]]], dtype=np.int16),
        "chan_cdf": cdf,
        "part_counts": cnt,
        "part_w": w,
        "sigma_r_mb": np.array([[eff]]),
        "sigma_eff_mb": np.array([[eff]]),
    }
    info = {"table_id": "x", "projectiles": [[6, 12]], "elements": [{"symbol": "H"}]}
    tab = NuclearIonTable(info, arrays, Path("x"))
    return tab


def test_stochastic_node_interpolation_is_consistent_and_unbiased() -> None:
    tab = _synthetic((1.0, 3.0))  # unequal bracket rates
    e = 150.0
    wn = math.log(e / 100.0) / math.log(4.0)
    pu = wn * 3.0 / ((1 - wn) * 1.0 + wn * 3.0)
    assert abs(tab.sigma_rate(6, 12, "H", e) - ((1 - wn) * 1.0 + wn * 3.0)) <= 1e-12
    rng = np.random.default_rng(12345)
    n = 10_000
    nodes = np.zeros(n)
    ch1 = np.zeros(n)
    for i in range(n):
        node, za, c = tab.sample_event_channel(6, 12, "H", e, *rng.random(3))
        assert 6 == za[0] + c[1] + c[2] + c[3] + 2 * c[4] + 2 * c[5]
        assert 12 == za[1] + c[0] + c[1] + 2 * c[2] + 3 * c[3] + 3 * c[4] + 4 * c[5]
        nodes[i], ch1[i] = node, za[1] == 10
    assert abs(nodes.mean() - pu) <= 3 * math.sqrt(pu * (1 - pu) / n)
    p1 = pu * 0.5  # channel 1 exists only at the upper node, with probability 1/2 there
    assert abs(ch1.mean() - p1) <= 3 * math.sqrt(p1 * (1 - p1) / n)


def test_zero_rate_node_is_never_selected_and_zero_rate_raises() -> None:
    tab = _synthetic((0.0, 2.0))
    rng = np.random.default_rng(7)
    for _ in range(10_000):
        node, za, c = tab.sample_event_channel(6, 12, "H", 200.0, *rng.random(3))
        assert node == 1 and 12 == za[1] + c[0] + c[1] + 2 * c[2] + 3 * c[3] + 3 * c[4] + 4 * c[5]
    zero = _synthetic((0.0, 0.0))
    assert zero.sigma_rate(6, 12, "H", 200.0) == 0.0
    with pytest.raises(UnsupportedCombinationError):
        zero.sample_event_channel(6, 12, "H", 200.0, 0.5, 0.5, 0.5)


def test_old_format_tables_are_refused(mini: Any, tmp_path: Path) -> None:
    a, meta, opts = mini
    res = _write(tmp_path, a, meta, opts)
    # (1) old schema string: refused (format mismatch, whatever the id)
    old = tmp_path / "old"
    shutil.copytree(tmp_path / "derived", old / "derived")
    jf = old / "derived" / f"nuclear-ion-{res.table_id}.json"
    doc = json.loads(jf.read_text())
    doc["schema"] = "ionmc-nuclear-ion-table-1"
    jf.write_text(json.dumps(doc))
    with pytest.raises(NuclearTableStaleError, match="format mismatch"):
        NuclearIonTable.load(res.table_id, old)
    # (2) sigma_eff_mb missing from the npz (consistent id): refused
    arrays = {k: v for k, v in a.items() if k != "sigma_eff_mb"}
    r2 = _write(tmp_path / "noeff", arrays, meta, opts)
    with pytest.raises(NuclearTableStaleError, match="sigma_eff_mb"):
        NuclearIonTable.load(r2.table_id, tmp_path / "noeff")

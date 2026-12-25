"""V3-009 S8a: the TOPAS output reader on synthetic files (units, observables, null serialisation,
fail-closed refusals).  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]


def _mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


IO = _mod("_v3009_topas_io_test", ROOT / "validation/scripts/nuclear/v3009_topas_io.py")
GEN = _mod("_gen_v3009_for_io_test", ROOT / "validation/scripts/nuclear/gen_v3009_topas_bundles.py")


def csv_text(
    quantity: str, unit: str, nz: int, vals: dict[int, float], pitch: float = 2.0,
    xy: str = "100 mm", zunit: str = "mm", scorer: str = "S", component: str = "Water",
) -> str:  # fmt: skip
    rows = [
        f"# Results for scorer: {scorer}",
        f"# Scored in component: {component}",
        f"# X in 1 bin of {xy}",
        f"# Y in 1 bin of {xy}",
        f"# Z in {nz} bins of {pitch} {zunit}",
        f"# {quantity} ( {unit} ) : Sum",
    ]
    rows += [f"0,0,{i},{v!r}" for i, v in sorted(vals.items())]
    return "\n".join(rows) + "\n"


def bin_pair(
    path: Path, arr: np.ndarray, quantity: str = "Fluence", unit: str = "/mm2",
    xy: str = "5 mm", z: str = "2 mm", scorer: str = "S", component: str = "Water",
) -> None:  # fmt: skip
    nx, ny, nz = arr.shape
    path.with_suffix(".binheader").write_text(
        f"# Results for scorer: {scorer}\n# Scored in component: {component}\n"
        f"# X in {nx} bins of {xy}\n# Y in {ny} bins of {xy}\n# Z in {nz} bins of {z}\n"
        f"# {quantity} ( {unit} ) : Sum\n"
    )
    path.write_bytes(np.asarray(arr, dtype="<f8").ravel(order="F").tobytes())


def test_fluence_unit_conversion_on_synthetic_file(tmp_path: Path) -> None:
    """TOPAS Fluence Sum (run total, already per mm^2: step length / bin volume) over the number of
    histories is the fluence per primary per mm^2; no second division by the bin volume."""
    p = tmp_path / "flu.csv"
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 200.0, 1: 100.0}))  # bin 2 not written: zero
    out = IO.read_fluence_curve(p, 3, 100, "S")
    assert np.array_equal(out.values, [2.0, 1.0, 0.0]) and out.widths_mm == (100.0, 100.0, 2.0)


def test_idd_unit_conversion_on_synthetic_file(tmp_path: Path) -> None:
    p = tmp_path / "idd.csv"
    p.write_text(csv_text("EnergyDeposit", "MeV", 2, {0: 5.0e4, 1: 2.5e4}, 1.0, scorer="IDD"))
    assert np.array_equal(IO.read_idd(p, 2, 500).values, [100.0, 50.0])


def test_lateral_binary_x_fastest_and_per_primary(tmp_path: Path) -> None:
    a = np.zeros((20, 20, 4))
    a[3, 5, 2] = 50.0
    bin_pair(tmp_path / "lat_z1.bin", a)
    out = IO.read_lateral(tmp_path / "lat_z1.bin", 4, 10, "S").values
    assert out[3, 5, 2] == 5.0 and out.sum() == 5.0


@pytest.mark.parametrize(
    ("text", "match"),
    [
        (csv_text("Fluence", "/mm2", 3, {0: float("nan")}), "non-finite"),
        (csv_text("Fluence", "/mm2", 3, {0: -1.0}), "negative"),
        (csv_text("Fluence", "/cm2", 3, {0: 1.0}), "unit"),
        (csv_text("DoseToMedium", "Gy", 3, {0: 1.0}), "quantity"),
        (csv_text("Fluence", "/mm2", 4, {0: 1.0}), "bins"),
    ],
)
def test_fluence_refusals(tmp_path: Path, text: str, match: str) -> None:
    p = tmp_path / "f.csv"
    p.write_text(text.replace("nan", "NaN"))
    with pytest.raises(IO.TopasIoError, match=match):
        IO.read_fluence_curve(p, 3, 10, "S")


def test_axis_metadata_validated_and_cm_units_converted(tmp_path: Path) -> None:
    """Axis units as TOPAS writes them (cm) convert to mm; width, unit, count mismatches refuse."""
    p = tmp_path / "f.csv"
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, pitch=0.2, xy="10 cm", zunit="cm"))
    assert IO.read_fluence_curve(p, 3, 1, "S").widths_mm == pytest.approx((100.0, 100.0, 2.0))
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, pitch=3.0))  # wrong depth pitch
    with pytest.raises(IO.TopasIoError, match="axis Z bin width"):
        IO.read_fluence_curve(p, 3, 1, "S")
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, xy="50 mm"))  # wrong lateral width
    with pytest.raises(IO.TopasIoError, match="axis X bin width"):
        IO.read_fluence_curve(p, 3, 1, "S")
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, zunit="um"))
    with pytest.raises(IO.TopasIoError, match="bin unit"):
        IO.read_fluence_curve(p, 3, 1, "S")
    p.write_text(csv_text("Fluence", "/mm2", 4, {0: 1.0}))
    with pytest.raises(IO.TopasIoError, match="bins"):
        IO.read_fluence_curve(p, 3, 1, "S")
    p.write_text(
        csv_text("EnergyDeposit", "MeV", 2, {0: 1.0}, pitch=2.0, scorer="IDD")
    )  # IDD expects 1 mm
    with pytest.raises(IO.TopasIoError, match="axis Z bin width"):
        IO.read_idd(p, 2, 1)
    bin_pair(tmp_path / "l.bin", np.zeros((20, 20, 3)), xy="10 mm")
    with pytest.raises(IO.TopasIoError, match="axis X bin width"):
        IO.read_lateral(tmp_path / "l.bin", 3, 1, "S")
    bin_pair(tmp_path / "m.bin", np.zeros((20, 20, 3)), xy="0.5 cm", z="0.2 cm")
    assert IO.read_lateral(tmp_path / "m.bin", 3, 1, "S").widths_mm == pytest.approx(
        (5.0, 5.0, 2.0)
    )


def test_refuses_zero_histories_missing_file_and_bad_binary(tmp_path: Path) -> None:
    p = tmp_path / "f.csv"
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}))
    with pytest.raises(IO.TopasIoError):
        IO.read_fluence_curve(p, 3, 0, "S")
    with pytest.raises(IO.TopasIoError):
        IO.read_fluence_curve(tmp_path / "nope.csv", 3, 1, "S")
    bin_pair(tmp_path / "l.bin", np.zeros((20, 20, 3)))
    (tmp_path / "l.bin").write_bytes(b"\0" * 7)
    with pytest.raises(IO.TopasIoError):
        IO.read_lateral(tmp_path / "l.bin", 3, 1, "S")
    bin_pair(tmp_path / "m.bin", np.zeros((20, 20, 3)), unit="/cm2")
    with pytest.raises(IO.TopasIoError, match="unit"):
        IO.read_lateral(tmp_path / "m.bin", 3, 1, "S")


def _write_part(d: Path, case: dict, z_p: int, thin: bool, scale: float, histories: int) -> None:
    nz_i, nz_f = (20, 10) if thin else (400, 200)
    d.mkdir(parents=True)
    z = np.arange(nz_i) + 0.5
    idd = np.where(z < 150.0, 1.0 + 0.01 * z, 0.0) * 1000.0 * scale
    (d / "idd_edep.csv").write_text(
        csv_text(
            "EnergyDeposit",
            "MeV",
            nz_i,
            {i: float(v) for i, v in enumerate(idd)},
            1.0,
            scorer="IDD",
        )
    )
    for zz in range(1, z_p + 1):
        v = (zz * 10.0 + np.arange(nz_f)) * 100.0 * scale
        (d / f"flu_z{zz}.csv").write_text(
            csv_text(
                "Fluence", "/mm2", nz_f, {i: float(x) for i, x in enumerate(v)}, scorer=f"FluZ{zz}"
            )
        )
    v = np.full(nz_f, 100.0 * scale)
    (d / f"flu_prim_z{z_p}.csv").write_text(
        csv_text(
            "Fluence", "/mm2", nz_f, {i: float(x) for i, x in enumerate(v)}, scorer=f"FluPrimZ{z_p}"
        )
    )
    lat = np.zeros((20, 20, nz_f))
    lat[10, 10, :] = 100.0 * scale
    lat[12, 10, :] = 100.0 * scale
    for zz in (1, 2):
        bin_pair(d / f"lat_z{zz}.bin", lat, scorer=f"LatZ{zz}")


def _case_for(case: int, part: int) -> dict:
    return json.loads(
        (
            ROOT / "validation/reference_cases/topas" / f"v3009-{case}-p{part}" / "case.json"
        ).read_text()
    )


def test_parts_observables_and_combination(tmp_path: Path) -> None:
    case = _case_for(1, 0)
    parts = []
    for k in range(4):
        d = tmp_path / f"p{k}"
        _write_part(d, case, 2, False, 1.0 + 0.01 * k, 5000)
        parts.append(IO.part_curves(d, case, 2, False))
    obs = IO.observables(parts[0], 2, False)
    assert obs["r80_t_mm"] == pytest.approx(OBS_R80(parts[0]), rel=0)
    res = IO.combine_parts(parts, 2, False)
    assert res["k_parts"] == 4
    assert res["point"]["r80_t_mm"] == pytest.approx(obs["r80_t_mm"], abs=0.5)
    assert len(res["point"]["tail_fractions"]) == 10
    assert len(res["point"]["plane_values"]["z2"]) == 4
    lm = res["point"]["lateral_second_moment_mm2"]["z1"]
    # lateral second moment: two equal spots at x = 2.5 and 12.5 mm, y = 2.5 mm
    exp = 0.5 * (2.5**2 + 2.5**2) + 0.5 * (12.5**2 + 2.5**2)
    assert lm[0] == pytest.approx(exp)
    json.loads(IO.dumps(res))  # strict JSON, no NaN
    with pytest.raises(IO.TopasIoError):
        IO.combine_parts(parts[:3], 2, False)


def OBS_R80(cur) -> float:
    z = IO.OBS.centres(cur["idd"].size, 1.0)
    return IO.OBS.r80_r20(z, cur["idd"])[0]


def test_undefined_values_serialise_as_null(tmp_path: Path) -> None:
    """An IDD that never falls below 80 % of its peak gives no R80: dependent entries are null."""
    case = _case_for(1, 0)
    parts = []
    for k in range(4):
        d = tmp_path / f"p{k}"
        _write_part(d, case, 2, False, 1.0, 5000)
        (d / "idd_edep.csv").write_text(
            csv_text("EnergyDeposit", "MeV", 400, {i: 10.0 for i in range(400)}, 1.0, scorer="IDD")
        )
        parts.append(IO.part_curves(d, case, 2, False))
    res = IO.combine_parts(parts, 2, False)
    assert res["point"]["r80_t_mm"] is None and res["se_part_to_part"]["r80_t_mm"] is None
    text = IO.dumps(res)
    assert "NaN" not in text and "null" in text
    with pytest.raises(ValueError):
        json.dumps({"x": float("nan")}, allow_nan=False)
    assert IO.jsonable(float("inf")) is None and IO.jsonable(np.float64("nan")) is None


def test_thin_partials(tmp_path: Path) -> None:
    case = _case_for(12, 0)
    parts = []
    for k in range(4):
        d = tmp_path / f"p{k}"
        _write_part(d, case, 6, True, 1.0, 5000)
        parts.append(IO.part_curves(d, case, 6, True))
    cur = parts[0]
    ent = float(np.mean(cur["flu"][6][:3]))
    res = IO.combine_parts(parts, 6, True)
    assert res["point"]["thin_partial"]["z5"] == pytest.approx(cur["flu"][5][-1] / ent)
    assert res["point"]["thin_partial"]["z4"] == pytest.approx(cur["flu"][4][-1] / ent)


def test_thin_partials_helium_has_no_z0_key(tmp_path: Path) -> None:
    """Z_P - 2 = 0 is not a scored species: only z1 for He; point, SE and per-part keys agree."""
    case = _case_for(11, 0)
    parts = []
    for k in range(4):
        d = tmp_path / f"p{k}"
        _write_part(d, case, 2, True, 1.0 + 0.01 * k, 5000)
        parts.append(IO.part_curves(d, case, 2, True))
    res = IO.combine_parts(parts, 2, True)
    assert list(res["point"]["thin_partial"]) == ["z1"]
    assert list(res["se_part_to_part"]["thin_partial"]) == ["z1"]
    assert all(list(p["thin_partial"]) == ["z1"] for p in res["per_part"])
    ent = float(np.mean(parts[0]["flu"][2][:3]))
    assert IO.observables(parts[0], 2, True)["thin_partial"]["z1"] == pytest.approx(
        parts[0]["flu"][1][-1] / ent
    )
    json.loads(IO.dumps(res))


def _case_c2(case: int, part: int) -> dict:
    return json.loads(
        (
            ROOT / "validation/reference_cases/topas" / f"v3009c2-{case}-p{part}" / "case.json"
        ).read_text()
    )


def write_pa_pv(d: Path, z_p: int, scale: float, pa: float = 1.0, pv: float = 0.6) -> None:
    """THIN-PA / THIN-PV files next to the ``_write_part`` ones: PA = ``pa`` x FluZ, PV = ``pv`` x
    FluZ (for Z = 1 split 50 / 30 / 20 % over p, d, t)."""
    nz = 10
    for z in (z for z in (z_p - 1, z_p - 2) if z >= 1):
        base = (z * 10.0 + np.arange(nz)) * 100.0 * scale

        def put(name: str, factor: float, scorer: str, base: np.ndarray = base) -> None:
            vals = {i: float(x * factor) for i, x in enumerate(base)}
            (d / name).write_text(csv_text("Fluence", "/mm2", nz, vals, scorer=scorer))

        put(f"flu_pa_z{z}.csv", pa, f"FluPAZ{z}")
        if z == 1:
            for tag, fr in (("p", 0.5), ("d", 0.3), ("t", 0.2)):
                put(f"flu_pv_z1{tag}.csv", pv * fr, f"FluPV1{tag}")
        else:
            isos = IO.PV_ISOTOPES[z]
            for i, a in enumerate(
                isos
            ):  # a dominant isotope plus lighter shares, total ``pv`` x FluZ
                put(
                    f"flu_pv_z{z}a{a}.csv",
                    pv * (0.5 if i == 0 else 0.5 / (len(isos) - 1)),
                    f"FluPV{z}A{a}",
                )


def test_thin_pa_pv_partials_and_diagnostics(tmp_path: Path) -> None:
    case = _case_c2(12, 4)
    parts = []
    for k in range(4):
        d = tmp_path / f"p{k}"
        _write_part(d, case, 6, True, 1.0 + 0.01 * k, 5000)
        write_pa_pv(d, 6, 1.0 + 0.01 * k, pa=1.1, pv=0.6)
        parts.append(IO.part_curves(d, case, 6, True, pa=True, pv=True))
    assert sorted(parts[0]["flu_pa"]) == [4, 5] and sorted(parts[0]["flu_pv"]) == [4, 5]
    res = IO.combine_parts(parts, 6, True)
    pt = res["point"]
    for z in ("z5", "z4"):
        assert pt["thin_partial_pa"][z] == pytest.approx(1.1 * pt["thin_partial"][z])
        assert pt["thin_partial_pv"][z] == pytest.approx(0.6 * pt["thin_partial"][z])
        assert pt["pv_removed_fraction"][z] == pytest.approx(0.4)
    assert pt["pa_equals_thin_max_rel"] == pytest.approx(0.1)
    assert all("pa_equals_thin_max_rel" in p for p in res["per_part"])
    assert list(res["se_part_to_part"]["thin_partial_pv"]) == ["z5", "z4"]
    json.loads(IO.dumps(res))
    # no PA / PV requested: the campaign-1 observables carry none of the new keys
    d0 = tmp_path / "plain"
    _write_part(d0, _case_for(12, 0), 6, True, 1.0, 5000)
    obs = IO.observables(IO.part_curves(d0, _case_for(12, 0), 6, True), 6, True)
    assert set(obs) == {"thin_partial", "entrance_fluence_zp"}
    # THIN is zero in the last plane: the diagnostics are undefined (None), never NaN in a record
    cur = parts[0]
    cur["flu"][5] = cur["flu"][5].copy()
    cur["flu"][5][-1] = 0.0
    o = IO.observables(cur, 6, True)
    assert np.isnan(o["pa_equals_thin_max_rel"]) and np.isnan(o["pv_removed_fraction"]["z5"])
    assert IO.jsonable(o)["pa_equals_thin_max_rel"] is None


def test_pv_z1_sums_p_d_t(tmp_path: Path) -> None:
    case = _case_c2(11, 4)
    d = tmp_path / "he"
    _write_part(d, case, 2, True, 1.0, 5000)
    write_pa_pv(d, 2, 1.0, pa=1.0, pv=0.5)
    cur = IO.part_curves(d, case, 2, True, pa=True, pv=True)
    assert list(cur["flu_pa"]) == [1] and list(cur["flu_pv"]) == [1]  # He: no Z = 0
    ps = [
        IO.read_fluence_curve(d / f"flu_pv_z1{t}.csv", 10, 5000, f"FluPV1{t}").values for t in "pdt"
    ]
    assert np.array_equal(cur["flu_pv"][1], ps[0] + ps[1] + ps[2])
    assert cur["flu_pv"][1] == pytest.approx(0.5 * cur["flu"][1])
    obs = IO.observables(cur, 2, True)
    assert list(obs["thin_partial_pa"]) == ["z1"] and obs["pa_equals_thin_max_rel"] == 0.0
    assert obs["pv_removed_fraction"]["z1"] == pytest.approx(0.5)


def test_pa_pv_scorer_names_validated(tmp_path: Path) -> None:
    case = _case_c2(11, 4)
    d = tmp_path / "he"
    _write_part(d, case, 2, True, 1.0, 5000)
    write_pa_pv(d, 2, 1.0)
    # PA read as FluZ1 (the plain scorer under the PA file name)
    (d / "flu_pa_z1.csv").write_text(csv_text("Fluence", "/mm2", 10, {0: 1.0}, scorer="FluZ1"))
    with pytest.raises(IO.TopasIoError, match="scorer"):
        IO.part_curves(d, case, 2, True, pa=True)
    write_pa_pv(d, 2, 1.0)
    (d / "flu_pv_z1d.csv").write_text(csv_text("Fluence", "/mm2", 10, {0: 1.0}, scorer="FluPV1p"))
    with pytest.raises(IO.TopasIoError, match="scorer"):
        IO.part_curves(d, case, 2, True, pv=True)
    write_pa_pv(d, 2, 1.0)
    (d / "flu_pv_z1t.csv").write_text(csv_text("Fluence", "/mm2", 9, {0: 1.0}, scorer="FluPV1t"))
    with pytest.raises(IO.TopasIoError, match="bins"):  # 9 planes
        IO.part_curves(d, case, 2, True, pv=True)
    write_pa_pv(d, 2, 1.0)
    (d / "flu_pv_z1p.csv").unlink()
    with pytest.raises(IO.TopasIoError, match="missing"):
        IO.part_curves(d, case, 2, True, pv=True)
    # PA / PV exist only on THIN bundles
    dm = tmp_path / "main"
    _write_part(dm, _case_for(1, 0), 2, False, 1.0, 5000)
    with pytest.raises(IO.TopasIoError, match="THIN"):
        IO.part_curves(dm, _case_for(1, 0), 2, False, pa=True)
    # the c2 manifest schema is its own
    man = json.loads(
        (ROOT / "validation/results/nuclear/v3-009/topas-frozen-bundles-c2.json").read_text()
    )
    b = ROOT / "validation/reference_cases/topas/v3009c2-11-p4"
    assert IO.read_bundle(b, man, IO.MANIFEST_SCHEMA_C2)["histories"] == 5000
    with pytest.raises(IO.TopasIoError, match="schema"):
        IO.read_bundle(b, man)


def test_part_curves_refuse_missing_output(tmp_path: Path) -> None:
    case = _case_for(1, 0)
    d = tmp_path / "p"
    _write_part(d, case, 2, False, 1.0, 5000)
    (d / "flu_z1.csv").unlink()
    with pytest.raises(IO.TopasIoError, match="missing"):
        IO.part_curves(d, case, 2, False)


def test_bundle_binding_to_frozen_manifest(tmp_path: Path) -> None:
    man = json.loads(
        (ROOT / "validation/results/nuclear/v3-009/topas-frozen-bundles.json").read_text()
    )
    b = ROOT / "validation/reference_cases/topas/v3009-1-p0"
    assert IO.read_bundle(b, man)["histories"] == 5000
    bad = tmp_path / "v3009-1-p0"
    bad.mkdir()
    (bad / "case.json").write_text((b / "case.json").read_text())
    (bad / "input.txt").write_text((b / "input.txt").read_text() + "# x\n")
    with pytest.raises(IO.TopasIoError, match="frozen manifest"):
        IO.read_bundle(bad, man)
    man2 = dict(man, schema="x")
    with pytest.raises(IO.TopasIoError, match="schema"):
        IO.read_bundle(b, man2)
    with pytest.raises(IO.TopasIoError, match="missing"):
        IO.read_bundle(tmp_path, man)


def test_scorer_and_component_names_validated(tmp_path: Path) -> None:
    f1 = tmp_path / "flu_z1.csv"
    f1.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, scorer="FluZ1"))
    assert IO.read_fluence_curve(f1, 3, 1, "FluZ1").values[0] == 1.0
    with pytest.raises(IO.TopasIoError, match="scorer"):  # flu_z1 read as flu_z2
        IO.read_fluence_curve(f1, 3, 1, "FluZ2")
    f1.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, scorer="FluPrimZ6"))
    with pytest.raises(IO.TopasIoError, match="scorer"):  # primary swapped for all generations
        IO.read_fluence_curve(f1, 3, 1, "FluZ6")
    f1.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, scorer="FluZ1", component="Air"))
    with pytest.raises(IO.TopasIoError, match="component"):
        IO.read_fluence_curve(f1, 3, 1, "FluZ1")
    bin_pair(tmp_path / "l.bin", np.zeros((20, 20, 3)), scorer="LatZ2")
    with pytest.raises(IO.TopasIoError, match="scorer"):
        IO.read_lateral(tmp_path / "l.bin", 3, 1, "LatZ1")
    bin_pair(tmp_path / "m.bin", np.zeros((20, 20, 3)), scorer="LatZ1", component="Air")
    with pytest.raises(IO.TopasIoError, match="component"):
        IO.read_lateral(tmp_path / "m.bin", 3, 1, "LatZ1")


def _write_filt(d: Path, zp: int, nz: int, scale_charged: float = 1.0, prim: float = 1.0,
                anc: float = 1.0, n: int = 1000, f: float = 1.0e-3) -> None:  # fmt: skip
    """Run totals chosen so the per-primary fluences are f_Z = 1e-3 (Z = 1..zp), charged =
    scale_charged * zp * 1e-3, primary-only Z_P = prim * f, ancestor = anc * f."""
    d.mkdir(parents=True, exist_ok=True)

    def w(name: str, scorer: str, per_primary: float) -> None:
        vals = {i: per_primary * n for i in range(nz)}
        (d / name).write_text(csv_text("Fluence", "/mm2", nz, vals, scorer=scorer))

    for z in range(1, zp + 1):
        w(f"flu_z{z}.csv", f"FluZ{z}", f)
    w("flu_charged_all.csv", "FluChargedAll", scale_charged * zp * f)
    w(f"flu_prim_z{zp}.csv", f"FluPrimZ{zp}", prim * f)
    w("flu_ancestor.csv", "FluAncestor", anc * f)
    ev = {i: 5.0 * n for i in range(nz)}
    (d / "eflu_zp.csv").write_text(csv_text("EnergyFluence", "MeV/mm2", nz, ev, scorer="EFluZP"))


def test_filter_consistency_pass_and_failures(tmp_path: Path) -> None:
    n = 1000
    _write_filt(tmp_path / "ok", 2, 4, scale_charged=1.01, prim=0.9, anc=1.2, n=n)
    r = IO.filter_consistency(tmp_path / "ok", n, 2, 4)
    assert r["all_pass"] is True and r["n_bins_evaluated"] == 4
    assert r["criteria"]["b_residual_le_2pct"]["max_rel_difference"] == pytest.approx(1 - 1 / 1.01)
    assert "per_bin" not in r  # aggregates only (REG-4): no per-bin arrays in the record
    assert r["entrance_bin"]["charged"] == pytest.approx(2 * 1e-3 * 1.01)
    assert r["entrance_bin"]["sum_z"] == pytest.approx(2e-3)
    assert r["criteria"]["a_sum_z_within_charged"]["n_bins_failing"] == 0
    assert r["criteria"]["b_residual_le_2pct"]["bin_of_max"] in range(4)
    json.loads(IO.dumps(r))
    # sum over Z far above the charged fluence (3 sigma_rel ~ 0.1)
    _write_filt(tmp_path / "over", 2, 4, scale_charged=0.5, n=n)
    r = IO.filter_consistency(tmp_path / "over", n, 2, 4)
    assert r["criteria"]["a_sum_z_within_charged"]["pass"] is False and r["all_pass"] is False
    assert r["criteria"]["a_sum_z_within_charged"]["n_bins_failing"] == 4
    assert r["criteria"]["a_sum_z_within_charged"]["max_excess_over_3sigma"] > 0.0
    # 5 % residual: charged exceeds sum over Z by 5 %
    _write_filt(tmp_path / "res", 2, 4, scale_charged=1.0 / 0.95, n=n)
    r = IO.filter_consistency(tmp_path / "res", n, 2, 4)
    assert r["criteria"]["b_residual_le_2pct"]["pass"] is False and r["all_pass"] is False
    assert r["criteria"]["a_sum_z_within_charged"]["pass"] is True
    _write_filt(tmp_path / "prim", 2, 4, prim=1.5, n=n)
    assert IO.filter_consistency(tmp_path / "prim", n, 2, 4)["criteria"][
        "c_primary_le_all_generations"]["pass"] is False  # fmt: skip
    _write_filt(tmp_path / "anc", 2, 4, anc=0.5, n=n)
    assert IO.filter_consistency(tmp_path / "anc", n, 2, 4)["criteria"][
        "d_ancestor_ge_zp"]["pass"] is False  # fmt: skip
    _write_filt(tmp_path / "tiny", 2, 4, n=n, f=1.0e-9)
    with pytest.raises(IO.TopasIoError, match="charged fluence"):
        IO.filter_consistency(tmp_path / "tiny", n, 2, 4)
    (tmp_path / "ok" / "flu_ancestor.csv").unlink()
    with pytest.raises(IO.TopasIoError):
        IO.filter_consistency(tmp_path / "ok", n, 2, 4)


def test_energy_fluence_validated_and_criterion_e(tmp_path: Path) -> None:
    n = 1000
    d = tmp_path / "e"
    _write_filt(d, 2, 4, n=n)
    r = IO.filter_consistency(d, n, 2, 4)
    crit = r["criteria"]["e_energy_fluence_zp_nonneg_and_zero_where_fluence_zero"]
    assert crit["pass"] is True and crit["n_bins_failing"] == 0
    assert r["entrance_bin"]["energy_fluence_zp_mev_mm2"] == 5.0
    ef = d / "eflu_zp.csv"
    good = csv_text("EnergyFluence", "MeV/mm2", 4, {0: 1.0}, scorer="EFluZP")
    ef.write_text(good)  # bins 1..3 zero while the Z_P fluence is non-zero: still fine
    assert IO.filter_consistency(d, n, 2, 4)["criteria"][
        "e_energy_fluence_zp_nonneg_and_zero_where_fluence_zero"]["pass"] is True  # fmt: skip
    ef.write_text(csv_text("EnergyFluence", "MeV/mm2", 4, {0: 1.0}, scorer="FluZ2"))
    with pytest.raises(IO.TopasIoError, match="scorer"):
        IO.filter_consistency(d, n, 2, 4)
    ef.write_text(csv_text("Fluence", "/mm2", 4, {0: 1.0}, scorer="EFluZP"))
    with pytest.raises(IO.TopasIoError, match="quantity"):
        IO.filter_consistency(d, n, 2, 4)
    ef.write_text(csv_text("EnergyFluence", "MeV/mm2", 5, {0: 1.0}, scorer="EFluZP"))
    with pytest.raises(IO.TopasIoError, match="bins"):
        IO.filter_consistency(d, n, 2, 4)
    ef.write_text(csv_text("EnergyFluence", "MeV/mm2", 4, {0: 1.0}, pitch=3.0, scorer="EFluZP"))
    with pytest.raises(IO.TopasIoError, match="bin width"):
        IO.filter_consistency(d, n, 2, 4)
    ef.write_text(csv_text("EnergyFluence", "MeV/cm2", 4, {0: 1.0}, scorer="EFluZP"))
    with pytest.raises(IO.TopasIoError, match="unit"):
        IO.filter_consistency(d, n, 2, 4)
    ef.unlink()
    with pytest.raises(IO.TopasIoError):
        IO.filter_consistency(d, n, 2, 4)
    # energy fluence in a bin where the Z_P fluence is zero fails (e)
    _write_filt(tmp_path / "z", 2, 4, n=n)
    (tmp_path / "z" / "flu_z2.csv").write_text(
        csv_text("Fluence", "/mm2", 4, {i: 0.0 for i in range(4)}, scorer="FluZ2")
    )
    (tmp_path / "z" / "flu_charged_all.csv").write_text(
        csv_text("Fluence", "/mm2", 4, {i: 1.0 for i in range(4)}, scorer="FluChargedAll")
    )
    r = IO.filter_consistency(tmp_path / "z", n, 2, 4)
    assert r["criteria"]["e_energy_fluence_zp_nonneg_and_zero_where_fluence_zero"]["pass"] is False


def test_filter_consistency_record_has_no_long_arrays(tmp_path: Path) -> None:
    n = 1000
    _write_filt(tmp_path / "f", 2, 200, n=n)
    r = IO.filter_consistency(tmp_path / "f", n, 2, 200)

    def longest(o: Any) -> int:
        if isinstance(o, list):
            return max([len(o), *(longest(x) for x in o)], default=0)
        if isinstance(o, dict):
            return max((longest(v) for v in o.values()), default=0)
        return 0

    assert longest(r) <= 4 and r["n_bins"] == 200 and r["n_bins_evaluated"] == 200


def test_idd_peak_fraction_and_total_flow_through_combination(tmp_path: Path) -> None:
    """The DIST absolute branch needs max(1 mm IDD bin) / IDD total of the (part-mean) IDD."""
    case = _case_for(1, 0)
    parts = []
    for k in range(4):
        d = tmp_path / f"p{k}"
        _write_part(d, case, 2, False, 1.0 + 0.1 * k, 5000)
        parts.append(IO.part_curves(d, case, 2, False))
    obs = IO.observables(parts[0], 2, False)
    idd = parts[0]["idd"]
    assert obs["idd_total_mev_per_primary"] == pytest.approx(float(idd.sum()))
    assert obs["idd_peak_fraction"] == pytest.approx(float(idd.max() / idd.sum()))
    res = IO.combine_parts(parts, 2, False)
    mean = np.mean([p["idd"] for p in parts], axis=0)
    assert res["point"]["idd_total_mev_per_primary"] == pytest.approx(float(mean.sum()))
    assert res["point"]["idd_peak_fraction"] == pytest.approx(float(mean.max() / mean.sum()))
    # the scale differs between the parts (total), the shape does not (peak fraction)
    assert res["se_part_to_part"]["idd_total_mev_per_primary"] > 0.0
    assert res["se_part_to_part"]["idd_peak_fraction"] == pytest.approx(0.0, abs=1e-12)
    assert len(res["per_part"]) == 4 and "idd_peak_fraction" in res["per_part"][0]
    thin = {**parts[0], "idd": np.ones(20), "flu": {1: np.ones(10), 2: np.ones(10)}}
    assert "idd_peak_fraction" not in IO.observables(thin, 2, True)  # THIN records do not carry it


def test_pv_z_ge_3_sums_over_isotope_files_and_table_matches_generator(tmp_path: Path) -> None:
    assert IO.PV_ISOTOPES == GEN.PV_ISOTOPES
    case = _case_c2(12, 4)
    d = tmp_path / "p"
    _write_part(d, case, 6, True, 1.0, 5000)
    write_pa_pv(d, 6, 1.0, pa=1.0, pv=0.6)
    cur = IO.part_curves(d, case, 6, True, pa=True, pv=True)
    for z in (5, 4):
        parts = [
            IO.read_fluence_curve(d / f"flu_pv_z{z}a{a}.csv", 10, 5000, f"FluPV{z}A{a}").values
            for a in IO.PV_ISOTOPES[z]
        ]
        assert np.array_equal(cur["flu_pv"][z], np.sum(parts, axis=0))
        assert cur["flu_pv"][z] == pytest.approx(0.6 * cur["flu"][z])
    # a missing isotope file is refused
    (d / "flu_pv_z5a11.csv").unlink()
    with pytest.raises(IO.TopasIoError, match="missing"):
        IO.part_curves(d, case, 6, True, pv=True)

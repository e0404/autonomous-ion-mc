"""V3-009 S8a: the TOPAS output reader on synthetic files (units, observables, null serialisation,
fail-closed refusals).  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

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
    xy: str = "100 mm", zunit: str = "mm",
) -> str:  # fmt: skip
    rows = [
        f"# X in 1 bin of {xy}",
        f"# Y in 1 bin of {xy}",
        f"# Z in {nz} bins of {pitch} {zunit}",
        f"# {quantity} ( {unit} ) : Sum",
    ]
    rows += [f"0,0,{i},{v!r}" for i, v in sorted(vals.items())]
    return "\n".join(rows) + "\n"


def bin_pair(
    path: Path, arr: np.ndarray, quantity: str = "Fluence", unit: str = "/mm2",
    xy: str = "5 mm", z: str = "2 mm",
) -> None:  # fmt: skip
    nx, ny, nz = arr.shape
    path.with_suffix(".binheader").write_text(
        f"# X in {nx} bins of {xy}\n# Y in {ny} bins of {xy}\n# Z in {nz} bins of {z}\n"
        f"# {quantity} ( {unit} ) : Sum\n"
    )
    path.write_bytes(np.asarray(arr, dtype="<f8").ravel(order="F").tobytes())


def test_fluence_unit_conversion_on_synthetic_file(tmp_path: Path) -> None:
    """TOPAS Fluence Sum (run total, already per mm^2: step length / bin volume) over the number of
    histories is the fluence per primary per mm^2; no second division by the bin volume."""
    p = tmp_path / "flu.csv"
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 200.0, 1: 100.0}))  # bin 2 not written: zero
    out = IO.read_fluence_curve(p, 3, 100)
    assert np.array_equal(out.values, [2.0, 1.0, 0.0]) and out.widths_mm == (100.0, 100.0, 2.0)


def test_idd_unit_conversion_on_synthetic_file(tmp_path: Path) -> None:
    p = tmp_path / "idd.csv"
    p.write_text(csv_text("EnergyDeposit", "MeV", 2, {0: 5.0e4, 1: 2.5e4}, 1.0))
    assert np.array_equal(IO.read_idd(p, 2, 500).values, [100.0, 50.0])


def test_lateral_binary_x_fastest_and_per_primary(tmp_path: Path) -> None:
    a = np.zeros((20, 20, 4))
    a[3, 5, 2] = 50.0
    bin_pair(tmp_path / "lat_z1.bin", a)
    out = IO.read_lateral(tmp_path / "lat_z1.bin", 4, 10).values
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
        IO.read_fluence_curve(p, 3, 10)


def test_axis_metadata_validated_and_cm_units_converted(tmp_path: Path) -> None:
    """Axis units as TOPAS writes them (cm) convert to mm; width, unit, count mismatches refuse."""
    p = tmp_path / "f.csv"
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, pitch=0.2, xy="10 cm", zunit="cm"))
    assert IO.read_fluence_curve(p, 3, 1).widths_mm == pytest.approx((100.0, 100.0, 2.0))
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, pitch=3.0))  # wrong depth pitch
    with pytest.raises(IO.TopasIoError, match="axis Z bin width"):
        IO.read_fluence_curve(p, 3, 1)
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, xy="50 mm"))  # wrong lateral width
    with pytest.raises(IO.TopasIoError, match="axis X bin width"):
        IO.read_fluence_curve(p, 3, 1)
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}, zunit="um"))
    with pytest.raises(IO.TopasIoError, match="bin unit"):
        IO.read_fluence_curve(p, 3, 1)
    p.write_text(csv_text("Fluence", "/mm2", 4, {0: 1.0}))
    with pytest.raises(IO.TopasIoError, match="bins"):
        IO.read_fluence_curve(p, 3, 1)
    p.write_text(csv_text("EnergyDeposit", "MeV", 2, {0: 1.0}, pitch=2.0))  # IDD expects 1 mm
    with pytest.raises(IO.TopasIoError, match="axis Z bin width"):
        IO.read_idd(p, 2, 1)
    bin_pair(tmp_path / "l.bin", np.zeros((20, 20, 3)), xy="10 mm")
    with pytest.raises(IO.TopasIoError, match="axis X bin width"):
        IO.read_lateral(tmp_path / "l.bin", 3, 1)
    bin_pair(tmp_path / "m.bin", np.zeros((20, 20, 3)), xy="0.5 cm", z="0.2 cm")
    assert IO.read_lateral(tmp_path / "m.bin", 3, 1).widths_mm == pytest.approx((5.0, 5.0, 2.0))


def test_refuses_zero_histories_missing_file_and_bad_binary(tmp_path: Path) -> None:
    p = tmp_path / "f.csv"
    p.write_text(csv_text("Fluence", "/mm2", 3, {0: 1.0}))
    with pytest.raises(IO.TopasIoError):
        IO.read_fluence_curve(p, 3, 0)
    with pytest.raises(IO.TopasIoError):
        IO.read_fluence_curve(tmp_path / "nope.csv", 3, 1)
    bin_pair(tmp_path / "l.bin", np.zeros((20, 20, 3)))
    (tmp_path / "l.bin").write_bytes(b"\0" * 7)
    with pytest.raises(IO.TopasIoError):
        IO.read_lateral(tmp_path / "l.bin", 3, 1)
    bin_pair(tmp_path / "m.bin", np.zeros((20, 20, 3)), unit="/cm2")
    with pytest.raises(IO.TopasIoError, match="unit"):
        IO.read_lateral(tmp_path / "m.bin", 3, 1)


def _write_part(d: Path, case: dict, z_p: int, thin: bool, scale: float, histories: int) -> None:
    nz_i, nz_f = (20, 10) if thin else (400, 200)
    d.mkdir(parents=True)
    z = np.arange(nz_i) + 0.5
    idd = np.where(z < 150.0, 1.0 + 0.01 * z, 0.0) * 1000.0 * scale
    (d / "idd_edep.csv").write_text(
        csv_text("EnergyDeposit", "MeV", nz_i, {i: float(v) for i, v in enumerate(idd)}, 1.0)
    )
    for zz in range(1, z_p + 1):
        v = (zz * 10.0 + np.arange(nz_f)) * 100.0 * scale
        (d / f"flu_z{zz}.csv").write_text(
            csv_text("Fluence", "/mm2", nz_f, {i: float(x) for i, x in enumerate(v)})
        )
    v = np.full(nz_f, 100.0 * scale)
    (d / f"flu_prim_z{z_p}.csv").write_text(
        csv_text("Fluence", "/mm2", nz_f, {i: float(x) for i, x in enumerate(v)})
    )
    lat = np.zeros((20, 20, nz_f))
    lat[10, 10, :] = 100.0 * scale
    lat[12, 10, :] = 100.0 * scale
    for zz in (1, 2):
        bin_pair(d / f"lat_z{zz}.bin", lat)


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
            csv_text("EnergyDeposit", "MeV", 400, {i: 10.0 for i in range(400)}, 1.0)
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

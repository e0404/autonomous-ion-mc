"""V3-009 S5c: ``ionmc run/verify/report`` on schema-1.2 bundles (ion + nuclear pencil and
beamlet/influence), the species report sections and SVGs, the 1.0/1.1 goldens unchanged and the
docs key list.  Synthetic qualified table of ``_v3_009_world.py`` (python backend, tiny runs, no
data or cache dependency).  Not a clinical claim."""

from __future__ import annotations

import json
import shutil
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import _result_schema_1_2 as f12
from ionmc import results
from ionmc.cli import main
from ionmc.report import regenerate_report

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_v3_009_schema12 import W, _mutate_arrays  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SECTIONS = ("## Species axis", "## Ion-nuclear energy block", "## Omitted-interaction estimate",
            "## CONS-5 summary")  # fmt: skip

PENCIL = """schema = "ionmc.config"
schema_version = "1.0"

[source]
projectile = "carbon12"
position_mm = [0.0, 0.0, -5.0]
direction = [0.0, 0.0, 1.0]
kinetic_energy_mev = 2400.0

[geometry]
type = "box"
lower_mm = [-30.0, -30.0, 0.0]
size_mm = [60.0, 60.0, 50.0]
material = "water"

[[scoring]]
name = "dose"
origin_mm = [-30.0, -30.0, 0.0]
spacing_mm = [10.0, 10.0, 10.0]
shape = [6, 6, 5]

[physics]
nuclear = true
nuclear_table_id = "synthetic-ion-s3b"
stopping_model = "bethe-ionmc-v3"
multiple_scattering = false

[run]
backend = "python"
precision = "float64"
seed = 11
n_histories = 16
n_batches = 4
"""
BEAMLETS = (
    PENCIL.split("[source]")[0]
    + """[source]
type = "beamlets"
projectile = "carbon12"
"""
    + "".join(
        f"""
[[source.beamlets]]
position_mm = [{2.0 * i}, 0.0, -5.0]
direction = [0.0, 0.0, 1.0]
kinetic_energy_mev = 2400.0
energy_sigma_mev = 0.0
lateral_sigma_mm = 0.0
n_histories = 8
label = "b{i}"
"""
        for i in range(2)
    )
    + "\n[geometry]"
    + PENCIL.split("[geometry]")[1].split("[run]")[0]
    + """[run]
backend = "python"
precision = "float64"
seed = 11
n_batches = 4

[influence]
grid = "dose"
threshold_rel = 0.0
"""
)


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


@pytest.fixture
def patched(world: Any, monkeypatch: pytest.MonkeyPatch) -> Any:
    import ionmc.configio as configio

    world.patch(monkeypatch)
    # the synthetic table is in no cache: the cache pre-check of the TOML loader is a no-op
    monkeypatch.setattr(configio, "_dataset_ids", lambda *a, **k: ())
    return world


def _doc(b: Path) -> dict[str, Any]:
    out: dict[str, Any] = json.loads((b / "result.json").read_text(encoding="utf-8"))
    return out


def _run(tmp: Path, text: str, name: str) -> Path:
    cfg = tmp / f"{name}.toml"
    cfg.write_text(text, encoding="utf-8")
    assert main(["run", str(cfg), "--out", str(tmp / name)]) == 0
    return tmp / name


@pytest.fixture
def pencil(patched: Any, tmp_path: Path) -> Path:
    return _run(tmp_path, PENCIL, "pencil")


@pytest.fixture
def influence(patched: Any, tmp_path: Path) -> Path:
    return _run(tmp_path, BEAMLETS, "infl")


def test_run_writes_1_2_ion_nuclear_pencil(pencil: Path) -> None:
    doc = _doc(pencil)
    assert doc["schema_version"] == "1.2" and doc["kind"] == "transport"
    assert doc["requested"]["physics"]["nuclear"] is True
    assert len(doc["species_axis"]) == 16


def test_verify_and_report_ion_nuclear_pencil(
    pencil: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert main(["verify", str(pencil)]) == 0
    assert '"tier1":"ok"' in capsys.readouterr().out.replace(" ", "")
    assert main(["report", str(pencil)]) == 0
    text = capsys.readouterr().out
    for s in SECTIONS:
        assert s in text, s
    assert "fragment_above_domain_energy" in text and "not an error bound" in text
    assert "within_bounds: true" in text and "kappa_z1" in text
    assert text.rstrip("\n").endswith("Not a clinical claim.")
    assert text.encode() == (pencil / "report.md").read_bytes()
    assert main(["report", str(pencil), "--check"]) == 0
    assert "Influence species slices" not in text


def test_report_species_svgs(pencil: Path) -> None:
    doc = _doc(pencil)
    sp_e = next(
        e["name"] for e in doc["arrays"] if e["origin"].get("array") == "species_energy_mev"
    )
    arr = np.load(pencil / "arrays.npz")[sp_e]
    n_slices = int(sum(1 for i in range(16) if float(np.nanmax(arr[..., i])) > 0.0))
    for name in ("species__dose_depth", "species__distal"):
        root = ET.fromstring((pencil / "plots" / f"{name}.svg").read_text(encoding="utf-8"))
        assert root.tag.endswith("svg")
    depth = (pencil / "plots" / "species__dose_depth.svg").read_text(encoding="utf-8")
    assert depth.count("<polyline") == n_slices + 1
    assert "composite" in depth


def test_verify_and_report_ion_nuclear_influence(influence: Path) -> None:
    assert _doc(influence)["schema_version"] == "1.2" and _doc(influence)["kind"] == "influence"
    assert main(["verify", str(influence)]) == 0
    text = regenerate_report(influence)["report.md"].decode("utf-8")
    for s in (*SECTIONS, "## Influence species slices", "## Influence matrix"):
        assert s in text, s
    assert "plan_dose identity" in text and "| index | Z | class | nnz |" in text
    assert text.encode() == (influence / "report.md").read_bytes()
    assert main(["report", str(influence), "--check"]) == 0
    assert (influence / "plots" / "species__distal.svg").is_file()


def test_verify_tampered_1_2_fails(
    pencil: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert main(["verify", str(pencil)]) == 0
    capsys.readouterr()
    by = {e["origin"]["array"]: e["name"] for e in _doc(pencil)["arrays"]
          if e["origin"]["kind"] == "grid"}  # fmt: skip

    def moved(a: dict[str, Any], _d: dict[str, Any]) -> None:
        e = a[by["species_energy_mev"]]
        k = np.unravel_index(np.argmax(e.sum(axis=-1)), e.shape[:-1])
        i = int(np.argmax(e[k]))
        j = 1 if i != 1 else 0
        t = 0.5 * e[(*k, i)]
        e[(*k, i)] -= t  # the sum over the slices is unchanged: only the slice binding can see it
        e[(*k, j)] += t

    bad = _mutate_arrays(pencil, tmp_path / "bad", moved)
    assert main(["verify", str(bad)]) == 6
    assert "ResultFormatError" in capsys.readouterr().err
    assert main(["report", str(bad)]) == 6


@pytest.mark.parametrize("golden", ["v3_006", "v3_007"])
def test_golden_1_0_1_1_report_unchanged(golden: str, tmp_path: Path) -> None:
    src = HERE / "data" / golden / "golden"
    dst = tmp_path / "g"
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("arrays"))
    doc = _doc(dst)
    arrs = []
    for e in doc["arrays"]:
        a = np.load(src / "arrays" / f"{e['name']}.npy", allow_pickle=False)
        arrs.append(results._Arr(e["name"], a, tuple(e["axes"]), e["grid"], e["units"],
                                 e["definition"], e["origin"]))  # fmt: skip
    results.write_npz(dst / "arrays.npz", arrs, 0)
    sha, size = results._sha256_path(dst / "arrays.npz")
    doc["files"]["arrays.npz"] = {"sha256": sha, "size": size}
    (dst / "result.json").write_bytes(results.canonical_bytes(doc))
    assert doc["schema_version"] in ("1.0", "1.1")
    files = regenerate_report(dst)
    assert "## Species axis" not in files["report.md"].decode("utf-8")
    for name, data in files.items():
        assert data == (src / name).read_bytes(), name
    assert not any("species__" in n for n in files)


def test_docs_format_lists_1_2_keys() -> None:
    text = (ROOT / "docs" / "results" / "format.md").read_text(encoding="utf-8")
    keys = [*f12.ION_NUCLEAR_BALANCE_KEYS, *f12.ION_NUCLEAR_ACCOUNTING_KEYS,
            *f12.ION_NUCLEAR_COUNTER_KEYS, *f12.TOP_KEYS_1_2]  # fmt: skip
    missing = [k for k in keys if k not in text]
    assert not missing, missing
    cli = (ROOT / "docs" / "cli.md").read_text(encoding="utf-8")
    for s in ("species__dose_depth.svg", "species__distal.svg", *(x[3:] for x in SECTIONS)):
        assert s in cli, s


def test_oblique_source_names_the_profile_axis(patched: Any, tmp_path: Path) -> None:
    text = PENCIL.replace("direction = [0.0, 0.0, 1.0]", "direction = [0.6, 0.0, 0.8]")
    b = _run(tmp_path, text, "oblique")
    assert _doc(b)["effective_extra"]["profile_axis"] == 2
    for name in ("species__dose_depth", "species__distal"):
        svg = (b / "plots" / f"{name}.svg").read_text(encoding="utf-8")
        assert "z (mm), profile axis" in svg and "beam axis" not in svg
    assert "largest source-direction component" in (
        b / "plots" / "species__dose_depth.svg"
    ).read_text(encoding="utf-8")


def _distal(b: Path) -> tuple[str, float, int]:
    """The svg text, the R80 of its note [mm] and the number of points of its first line."""
    import re

    t = (b / "plots" / "species__distal.svg").read_text(encoding="utf-8")
    m = re.search(r"R80 = ([-0-9.e+]+) mm", t)
    assert m is not None, "R80 undefined"
    pts = re.findall(r'points="([^"]*)"', t)
    return t, float(m.group(1)), len(pts[0].split()) if pts else 0


@pytest.mark.parametrize(
    ("pos", "direction", "mirror_pos", "mirror_dir", "axis"),
    [("0.0, 0.0, 55.0", "0.0, 0.0, -1.0", "0.0, 0.0, -5.0", "0.0, 0.0, 1.0", 2),
     ("0.0, 0.0, 55.0", "-0.6, 0.0, -0.8", "0.0, 0.0, -5.0", "0.6, 0.0, 0.8", 2)],
)  # fmt: skip
def test_negative_direction_distal_is_downstream(
    patched: Any,
    tmp_path: Path,
    pos: str,
    direction: str,
    mirror_pos: str,
    mirror_dir: str,
    axis: int,
) -> None:
    """A beam along -z (or an oblique with a negative dominant component): R80 is defined and the
    distal side is the downstream side; the mirrored positive-direction run is the control."""
    low = PENCIL.replace(
        "kinetic_energy_mev = 2400.0", "kinetic_energy_mev = 1200.0"
    )  # stops in the box
    # 128 histories: at 16 a run can have zero nuclear events (undefined voxel beyond the range)
    low = low.replace("n_histories = 16", "n_histories = 128")
    neg = low.replace("position_mm = [0.0, 0.0, -5.0]", f"position_mm = [{pos}]")
    neg = neg.replace("direction = [0.0, 0.0, 1.0]", f"direction = [{direction}]")
    ctl = low.replace("direction = [0.0, 0.0, 1.0]", f"direction = [{mirror_dir}]")
    bn, bc = _run(tmp_path, neg, "neg"), _run(tmp_path, ctl, "ctl")
    assert _doc(bn)["effective_extra"]["profile_axis"] == axis
    tn, r_neg, n_neg = _distal(bn)
    _tc, r_pos, n_pos = _distal(bc)
    assert "downstream (along the source direction) of the composite R80" in tn
    # the grid is symmetric about z = 25 mm: the mirrored run has R80' = 50 - R80 (one voxel) and
    # keeps the same downstream voxels (the wrong, proximal side would keep the complement)
    assert abs(r_neg - (50.0 - r_pos)) <= 10.0
    assert abs(n_neg - n_pos) <= 1


def test_nuclear_ion_refuses_the_proton_build_options(capsys: pytest.CaptureFixture[str]) -> None:
    for opt in (["--points-per-decade", "10"], ["--diagnostic-events", "5"], ["--strict"]):
        assert main(["data", "build", "nuclear-ion", *opt]) == 2
        err = capsys.readouterr().err
        assert opt[0] in err and "nuclear-proton only" in err


def test_nuclear_ion_build_accepts_cache_dir_only(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Smoke: the documented option reaches the builder (an empty cache: exit 1, no build)."""
    assert main(["data", "build", "nuclear-ion", "--cache-dir", str(tmp_path)]) == 1
    assert "error:" in capsys.readouterr().err

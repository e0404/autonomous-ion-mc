"""Rows CLI-1, CLI-2 and CLI-3 of plan V3-007 (step S6a): beamlet TOML configurations (inline rows
and a spot file) through ``ionmc run/check/verify/report``, the descriptor-bound spot-file reader
with its adversarial controls, and the beamlet report content. Python backend, 2 beamlets x 8
histories (CI cost). Not a clinical claim.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Any

import pytest

from ionmc import configio
from ionmc.cli import main
from ionmc.configio import ConfigError, load_toml_full, read_spot_file
from ionmc.results import ResultFormatError, canonical_bytes, load

HEADER = (
    "x_mm,y_mm,z_mm,dx,dy,dz,kinetic_energy_mev,energy_sigma_mev,lateral_sigma_mm,"
    "n_histories,weight,label"
)
ROW_A = "-20.0,0.0,-5.0,0,0,1,20.0,0.0,0.0,8,1.5,spot-a"
ROW_B = "10.0,0.0,-5.0,0,0,1,20.0,0.0,0.0,8,,spot-b"  # x = +10 mm: outside the influence grid
INLINE = """
[[source.beamlets]]
position_mm = [-20.0, 0.0, -5.0]
direction = [0.0, 0.0, 1.0]
kinetic_energy_mev = 20.0
energy_sigma_mev = 0.0
lateral_sigma_mm = 0.0
n_histories = 8
weight = 1.5
label = "spot-a"

[[source.beamlets]]
position_mm = [10.0, 0.0, -5.0]
direction = [0.0, 0.0, 1.0]
kinetic_energy_mev = 20.0
energy_sigma_mev = 0.0
lateral_sigma_mm = 0.0
n_histories = 8
label = "spot-b"
"""
TAIL = """
[geometry]
type = "box"
lower_mm = [-30.0, -10.0, 0.0]
size_mm = [60.0, 20.0, 20.0]
material = "water"

[[scoring]]
name = "dose"
origin_mm = [-30.0, -10.0, 0.0]
spacing_mm = [4.0, 4.0, 4.0]
shape = [5, 5, 5]

[physics]
nuclear = false
stopping_model = "bethe-ionmc-v1"
max_step_mm = 0.5

[run]
backend = "python"
precision = "float64"
seed = 11
n_batches = 4

[influence]
grid = "dose"
threshold_rel = {tau}
"""


def _sha(p: Path) -> str:
    import hashlib

    return hashlib.sha256(p.read_bytes()).hexdigest()


def _toml(
    d: Path,
    *,
    spots: Path | str | None = None,
    sha: str | None = None,
    tau: float = 0.0,
    name: str = "cfg.toml",
) -> Path:
    head = 'schema = "ionmc.config"\nschema_version = "1.0"\n\n[source]\ntype = "beamlets"\n'
    head += 'projectile = "proton"\n'
    if spots is None:
        head += INLINE
    else:
        s = str(spots)
        head += f'spots = {{ file = "{s}", sha256 = "{sha or _sha(d / s)}" }}\n'
    p = d / name
    p.write_text(head + TAIL.replace("{tau}", repr(tau)), encoding="utf-8")
    return p


def _csv(d: Path, rows: tuple[str, ...] = (ROW_A, ROW_B), name: str = "spots.csv") -> Path:
    p = d / name
    p.write_text("\n".join((HEADER, *rows)) + "\n", encoding="utf-8")
    return p


def _run(cfg: Path, out: Path) -> int:
    return main(["run", str(cfg), "--out", str(out)])


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    """Bundles: inline tau = 0, spot file tau = 0, spot file tau = 0.1 (R-INF-Z: beamlet 1 is
    aimed outside the influence grid, so its column is empty at every tau)."""
    d = tmp_path_factory.mktemp("cli7")
    csv = _csv(d)
    out: dict[str, Path] = {"csv": csv, "dir": d}
    for key, cfg in (
        ("inline", _toml(d, name="inline.toml")),
        ("spots", _toml(d, spots=csv.name, name="spots.toml")),
        ("spots_tau", _toml(d, spots=csv.name, tau=0.1, name="tau.toml")),
    ):
        out[key] = d / f"{key}_bundle"
        assert _run(cfg, out[key]) == 0
    return out


# ---- CLI-1 ------------------------------------------------------------------------------------


def test_cli1_inline_and_spot_file_runs_verify_and_report_check(
    runs: dict[str, Path], capsys: pytest.CaptureFixture[str]
) -> None:
    for key in ("inline", "spots", "spots_tau"):
        assert main(["verify", str(runs[key])]) == 0
        assert main(["report", str(runs[key]), "--check"]) == 0
    a, b = load(runs["inline"]), load(runs["spots"])
    for name in ("influence__dose_gy", "influence__indptr", "influence__voxel"):
        assert (a.arrays[name] == b.arrays[name]).all(), name  # same beamlets, same transport
    assert a.doc["requested"]["source"] == b.doc["requested"]["source"]
    assert a.doc["run"]["n_histories"] == 16 and b.doc["run"]["n_histories"] == 16
    roles_a = {f["role"] for f in a.doc["input_manifest"]["files"]}
    roles_b = {f["role"] for f in b.doc["input_manifest"]["files"]}
    assert "spots" not in roles_a and roles_b == {"spots"}
    capsys.readouterr()


def test_cli1_check_reports_the_spot_file_in_the_manifest(runs: dict[str, Path]) -> None:
    d = runs["dir"]
    csv = runs["csv"]
    cfg = _toml(d, spots=csv.name, name="m.toml")
    loaded = load_toml_full(cfg)
    entry = loaded.manifest.file("spots")
    assert entry is not None and entry.sha256 == _sha(csv) and entry.bytes == csv.stat().st_size
    assert Path(entry.path or "").name == "spots.csv"
    loaded.manifest.verify(loaded.config)
    assert main(["check", str(cfg)]) == 0


# ---- CLI-2 ------------------------------------------------------------------------------------


def _check(d: Path, csv: Path | str, sha: str | None = None) -> int:
    return main(["check", str(_toml(d, spots=csv, sha=sha))])


def test_cli2_sha256_mismatch_exit_2(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    csv = _csv(tmp_path)
    assert _check(tmp_path, csv.name, "0" * 64) == 2
    assert "sha256" in capsys.readouterr().err


@pytest.mark.parametrize(
    ("text", "line"),
    [
        ("x_mm,y_mm\n" + ROW_A + "\n", "line 1"),  # header
        (HEADER + "\n" + ROW_A + "\n" + "1,2,3\n", "line 3"),  # field count
        (
            HEADER + "\n" + ROW_A + "\n" + ROW_B.replace("20.0,0.0,0.0,8", "abc,0.0,0.0,8") + "\n",
            "line 3",
        ),
        (HEADER + "\n" + ROW_A.replace(",8,", ",8.5,") + "\n", "line 2"),  # integer column
        (HEADER + "\n" + ROW_A + "\n\n" + ROW_B + "\n", "line 3"),  # empty line
        (HEADER + "\n", "no beamlet rows"),
    ],
)
def test_cli2_malformed_header_or_row_names_the_line(
    tmp_path: Path, text: str, line: str, capsys: pytest.CaptureFixture[str]
) -> None:
    p = tmp_path / "bad.csv"
    p.write_text(text, encoding="utf-8")
    assert _check(tmp_path, p.name) == 2
    assert line in capsys.readouterr().err


@pytest.mark.parametrize("label", ["a b", "a<b", "a[1]", "a(1)", "a|b", "café", "x" * 65])
def test_cli2_label_grammar_violations(
    tmp_path: Path, label: str, capsys: pytest.CaptureFixture[str]
) -> None:
    p = _csv(tmp_path, (ROW_A.replace("spot-a", label),), "lab.csv")
    assert _check(tmp_path, p.name) == 2
    err = capsys.readouterr().err
    assert "line 2" in err and "label" in err


def test_cli2_size_and_line_bounds_before_parsing(tmp_path: Path, monkeypatch: Any) -> None:
    big = tmp_path / "big.csv"
    with big.open("wb") as f:  # sparse regular file above 1 MiB: nothing may be read
        f.truncate((1 << 20) + 1)
    calls: list[int] = []
    monkeypatch.setattr(configio, "_read_spot_bytes", lambda fd, n: calls.append(n) or b"")
    with pytest.raises(ConfigError, match="above the bound"):
        read_spot_file(str(big), "0" * 64)
    assert calls == []  # refused by fstat before any read
    monkeypatch.undo()
    many = _csv(tmp_path, (ROW_A,) * 4097, "many.csv")  # 4 098 lines
    assert many.stat().st_size < (1 << 20)
    with pytest.raises(ConfigError, match="4097"):
        read_spot_file(str(many), _sha(many))
    assert _check(tmp_path, many.name) == 2


def test_cli2_symlink_refused(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    real = _csv(tmp_path)
    link = tmp_path / "link.csv"
    link.symlink_to(real)
    assert _check(tmp_path, link.name) == 2
    assert "symbolic link" in capsys.readouterr().err


def test_cli2_replacement_between_open_and_read_uses_the_opened_descriptor(
    tmp_path: Path, monkeypatch: Any
) -> None:
    csv = _csv(tmp_path)
    want = _sha(csv)
    real_open = configio._open_spot_file

    def swap(path: str) -> int:
        fd = real_open(path)
        os.rename(path, path + ".old")  # another file now owns the name
        Path(path).write_text(HEADER + "\n" + ROW_B + "\n", encoding="utf-8")
        return fd

    monkeypatch.setattr(configio, "_open_spot_file", swap)
    beams, size = read_spot_file(str(csv), want)  # sha256 and bytes of the OPENED descriptor
    assert [b.label for b in beams] == ["spot-a", "spot-b"] and size == len(
        (tmp_path / "spots.csv.old").read_bytes()
    )


def test_cli2_growth_after_the_first_fstat_is_refused(tmp_path: Path, monkeypatch: Any) -> None:
    csv = _csv(tmp_path)
    real_read = configio._read_spot_bytes

    def grow(fd: int, size: int) -> bytes:
        raw = real_read(fd, size)
        with csv.open("ab") as f:
            f.write(ROW_A.encode() + b"\n")
        return raw

    monkeypatch.setattr(configio, "_read_spot_bytes", grow)
    with pytest.raises(ConfigError, match="spot file changed while being read"):
        read_spot_file(str(csv), _sha(csv))  # the prefix is never accepted


def test_cli2_spots_exclusive_with_inline_beamlets(tmp_path: Path) -> None:
    csv = _csv(tmp_path)
    cfg = _toml(tmp_path)
    text = cfg.read_text(encoding="utf-8").replace(
        "[[source.beamlets]]",
        f'spots = {{ file = "{csv.name}", sha256 = "{_sha(csv)}" }}\n[[source.beamlets]]',
        1,
    )
    cfg.write_text(text, encoding="utf-8")
    assert main(["check", str(cfg)]) == 2


def test_cli2_manifest_entry_is_bound_by_tier_1(runs: dict[str, Path], tmp_path: Path) -> None:
    import shutil

    dst = tmp_path / "b"
    shutil.copytree(runs["spots"], dst)
    doc = json.loads((dst / "result.json").read_text(encoding="utf-8"))
    for f in doc["input_manifest"]["files"]:
        if f["role"] == "spots":
            f["content_sha256"] = "1" * 64
    (dst / "result.json").write_bytes(canonical_bytes(doc))
    with pytest.raises(ResultFormatError):
        load(dst)


# ---- CLI-3 ------------------------------------------------------------------------------------


def _report(bundle: Path) -> str:
    return (bundle / "report.md").read_text(encoding="utf-8")


@pytest.mark.parametrize("key", ["spots", "spots_tau"])
def test_cli3_report_content(runs: dict[str, Path], key: str) -> None:
    text = _report(runs[key])
    assert text.endswith("Not a clinical claim.\n")
    assert "undefined (no deposition in the influence grid)" in text
    assert "undefined (no entries)" in text  # the empty column of beamlet 1, tau = 0 and 0.1
    assert "median relative uncertainty" in text
    assert "- threshold line: threshold_rel = " in text and "- discarded summary:" in text
    assert re.search(r"\bvalidated\b", text) is None
    assert "spots.csv" in text and str(runs["dir"]) not in text  # basename only
    rows = [ln for ln in text.splitlines() if re.match(r"\| [01] \| spot-", ln)]
    assert len(rows) == 2
    for ln in rows:
        cells = [c.strip() for c in ln.strip("|").split(" | ")]
        assert re.fullmatch(r"[A-Za-z0-9_.-]{1,64}", cells[1]), cells[1]
    assert "<" not in text and "](" not in text
    plots = sorted(p.name for p in (runs[key] / "plots").glob("*.svg"))
    assert "influence_nnz.svg" in plots and "influence_discarded_fraction.svg" in plots
    gap = (runs[key] / "plots" / "influence_discarded_fraction.svg").read_text(encoding="utf-8")
    assert "are gaps" in gap and "beamlet 0" in (runs[key] / "plots" / "dose__dose.svg").read_text()
    tau = load(runs[key]).doc["influence"]["threshold_rel"]
    assert (tau == 0.0) == (key == "spots")


def test_cli3_edited_label_fails_load_and_no_report_is_produced(
    runs: dict[str, Path], tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    import shutil

    dst = tmp_path / "evil"
    shutil.copytree(runs["spots"], dst)
    doc = json.loads((dst / "result.json").read_text(encoding="utf-8"))
    doc["requested"]["source"]["beamlets"][0]["label"] = "<img src=x>"
    (dst / "result.json").write_bytes(canonical_bytes(doc))
    with pytest.raises(ResultFormatError):
        load(dst)
    capsys.readouterr()
    assert main(["report", str(dst)]) == 6
    out = capsys.readouterr()
    assert out.out == "" and "<img" not in out.out


def test_cli3_regeneration_is_byte_identical(runs: dict[str, Path]) -> None:
    from ionmc.report import regenerate_report

    for key in ("spots", "spots_tau"):
        got = regenerate_report(runs[key])
        for name, data in got.items():
            assert (runs[key] / name).read_bytes() == data, name

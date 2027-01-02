"""Rows OUT-0-INF, PER-1..PER-10 (CI parts), WGT-1 (bundle part) and REG-5 of plan v3-007 (step S5):
``ionmc.result`` schema 1.1, the persisted influence bundle (writer, reader tier 1 and 2, golden
fixture, minimal beamlet report). Python backend, at most 4 beamlets x 600 histories (CI cost),
plus the warp-cpu cases: PER-10 (J = 4 096 x 2 histories, float32 and float64), the float32 and
float64 closure controls and the maximum-scoring_pieces boundary control (plan section D, CI budget
sentence). Fixed small seeds, not evidence. Not a clinical claim."""

from __future__ import annotations

import copy
import dataclasses
import hashlib
import importlib.util
import json
import os
import resource
import shutil
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_v3_007_influence as inf7  # noqa: E402

from ionmc import _result_schema_1_1 as frozen11  # noqa: E402
from ionmc import config, configio, report, results  # noqa: E402
from ionmc.config import InfluenceOptions  # noqa: E402
from ionmc.configio import array_content_sha256  # noqa: E402
from ionmc.errors import UnsupportedCombinationError  # noqa: E402
from ionmc.results import ResultFormatError, load, save  # noqa: E402
from ionmc.scoring import ScoringGrid  # noqa: E402
from ionmc.simulation import Result, Simulation  # noqa: E402
from ionmc.sources import Beamlet, BeamletSet, PencilBeamSource  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
GOLDEN11 = DATA / "v3_007" / "golden"
GOLDEN10 = DATA / "v3_006" / "golden"
SRC = Path(__file__).resolve().parents[2] / "src"
GRID_S = ScoringGrid((-30.0, -30.0, 0.0), (4.0, 4.0, 4.0), (15, 15, 50))
GRID_ZS = ScoringGrid((-30.0, -30.0, 0.0), (4.0, 4.0, 4.0), (5, 15, 50))  # x in [-30, -10]
PER_ENTRY = frozen11.INFLUENCE_PER_ENTRY


def _cfg(ns: tuple[int, ...], tau: float = 0.0, persist: bool = True, **kw: Any) -> Any:
    kw.setdefault("grid", GRID_S)
    c = inf7.make_cfg(ns, **kw)
    return dataclasses.replace(
        c, influence=InfluenceOptions("dose", threshold_rel=tau, persist_batches=persist)
    )


def _gen() -> Any:
    spec = importlib.util.spec_from_file_location("gen11", DATA / "v3_007" / "gen_golden.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class Case(NamedTuple):
    result: Result
    bundle: Path
    loaded: results.LoadedResult


def roundtrip(res: Result, dest: Path) -> results.LoadedResult:
    """PER-1: ``load(save(r))``: arrays bitwise (dtype included), JSON equal."""
    save(res, dest)
    loaded = load(dest)
    arrays = results._collect_arrays(res, True)
    assert {a.name for a in arrays} == set(loaded.arrays)
    for a in arrays:
        got = loaded.arrays[a.name]
        assert got.dtype == a.data.dtype and got.shape == a.data.shape, a.name
        assert np.array_equal(got, a.data, equal_nan=True), a.name
    want = results.build_document(res, None, arrays, True, str(dest))
    want["files"] = loaded.doc["files"]
    assert results.canonical_bytes(want) == results.canonical_bytes(loaded.doc)
    return loaded


@pytest.fixture(scope="module")
def made(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Case]:
    runs: dict[str, Result] = {
        # R-INF: stored weights, derived N (n_histories None), tau = 0, batches persisted
        "base": Simulation(_cfg((100,) * 4, weights=(1.5, 0.0, 2.0, 0.5))).run(),
        # unequal n_j, tau = 1e-2, batches persisted
        "uneq": Simulation(_cfg((100, 200, 100, 200), tau=1e-2)).run(),
        # batches not persisted
        "off": Simulation(_cfg((100, 100), persist=False, pos=inf7.POS[:2])).run(),
        # R-INF-Z: a zero-deposition column at tau = 0 and 0.1
        "z0": Simulation(
            _cfg((100, 100), pos=((-20.0, 0.0), (10.0, 0.0)), grid=GRID_ZS, sigma_lat=0.0)
        ).run(),
        "z1": Simulation(
            _cfg((100, 100), tau=0.1, pos=((-20.0, 0.0), (10.0, 0.0)), grid=GRID_ZS, sigma_lat=0.0)
        ).run(),
        "tiny": Simulation(_gen().config()).run(),
        "tinyc": Simulation(dataclasses.replace(_gen().config(), influence=None)).run(),
    }
    out = {}
    for k, r in runs.items():
        d = tmp_path_factory.mktemp(k) / "bundle"
        out[k] = Case(r, d, roundtrip(r, d))
    return out


# ---- mutation helpers -------------------------------------------------------------------------


def mutate_doc(src: Path, dst: Path, fn: Callable[[dict[str, Any]], None]) -> Path:
    shutil.copytree(src, dst)
    d = json.loads((dst / "result.json").read_text(encoding="utf-8"))
    fn(d)
    (dst / "result.json").write_bytes(results.canonical_bytes(d))
    return dst


def mutate(
    src: Path, dst: Path, fn: Callable[[dict[str, np.ndarray[Any, Any]], dict[str, Any]], None]
) -> Path:
    """Edit arrays (and the document) and recompute every digest: the defect is then caught only
    by a semantic tier-1 binding, never by a hash."""
    loaded = load(src)
    d = copy.deepcopy(loaded.doc)
    arrays = {k: np.array(v) for k, v in loaded.arrays.items()}
    fn(arrays, d)
    d["arrays"] = [e for e in d["arrays"] if e["name"] in arrays]
    arrs = []
    for e in d["arrays"]:
        a = arrays[e["name"]]
        e["shape"], e["dtype"], e["content_sha256"] = (
            list(a.shape),
            a.dtype.str,
            array_content_sha256(a),
        )
        arrs.append(results._Arr(e["name"], a, tuple(e["axes"]), e["grid"], e["units"],
                                 e["definition"], e["origin"]))  # fmt: skip
    shutil.copytree(src, dst)
    results.write_npz(dst / "arrays.npz", arrs)
    sha, size = results._sha256_path(dst / "arrays.npz")
    d["files"]["arrays.npz"] = {"sha256": sha, "size": size}
    (dst / "result.json").write_bytes(results.canonical_bytes(d))
    return dst


def resolve(doc: Any, pointer: str) -> Any:
    cur = doc
    for part in pointer.strip("/").split("/"):
        cur = cur[int(part)] if isinstance(cur, list) else cur[part]
    return cur


# ---- OUT-0-INF ------------------------------------------------------------------------------


def test_out0_inf_clause_map_every_clause_resolves(made: dict[str, Case]) -> None:
    """V2-OUTPUT: "Influence matrices must retain geometry, beamlet mapping, units, history and
    normalization metadata" (+ threshold, discarded accounting, uncertainty definition)."""
    c = made["uneq"]
    doc, arrays = c.loaded.doc, c.loaded.arrays
    clauses: dict[str, tuple[list[str], list[str]]] = {
        "geometry": (
            [
                "/effective/geometry/origin_mm",
                "/requested/geometry",
                "/influence/shape",
                "/effective/scoring/0/spacing_mm",
            ],
            ["grid__dose__mass_g"],
        ),
        "beamlet mapping: offsets": (["/beamlets/offsets"], ["beamlet__offsets"]),
        "beamlet mapping: parameters": (
            [
                "/beamlets/rows/0/position_mm",
                "/beamlets/rows/0/kinetic_energy_mev",
                "/beamlets/table_sha256",
            ],
            ["beamlet__direction"],
        ),
        "beamlet mapping: labels": (
            ["/beamlets/rows/0/label", "/effective/source/beamlets_sha256"],
            [],
        ),
        "units": (["/influence/units", "/units/dose"], ["influence__dose_gy"]),
        "histories per beamlet": (
            ["/beamlets/rows/1/n_histories", "/run/n_histories"],
            ["beamlet__histories"],
        ),
        "normalisation": (["/influence/normalisation", "/statistics/normalisation"], []),
        "threshold": (["/influence/threshold_rel", "/requested/influence/threshold_rel"], []),
        "discarded accounting": (
            ["/influence/discarded/total_count"],
            [
                "influence__discarded_energy_mev",
                "influence__discarded_count",
                "influence__discarded_fraction",
                "influence__discarded_fraction_defined",
            ],
        ),
        "uncertainty definition": (
            ["/statistics/uncertainty"],
            ["influence__energy_std_mev", "influence__dose_std_gy", "influence__batch_energy_mev"],
        ),
        "balance per beamlet": (
            [],
            [
                "beamlet__initial_mev",
                "beamlet__in_grid_mev",
                "beamlet__quantization_mev",
                "beamlet__closure_residual_mev",
            ],
        ),
    }
    assert (
        doc["kind"] == "influence" and doc["schema_version"] == "1.2"
    )  # [2026-12-01, V3-009 S5a: schema 1.2]
    for clause, (pointers, names) in clauses.items():
        for ptr in pointers:
            assert resolve(doc, ptr) is not None or ptr.endswith("label"), (clause, ptr)
        for n in names:
            assert n in arrays, (clause, n)
    assert resolve(doc, "/influence/units") == "MeV and Gy per primary of beamlet j"
    assert resolve(doc, "/influence/normalisation") == "per primary of beamlet j"


# ---- PER-1 ------------------------------------------------------------------------------------


@pytest.mark.parametrize("key", ["base", "uneq", "off", "z0", "z1", "tiny", "tinyc"])
def test_per1_round_trip_cases(made: dict[str, Case], key: str) -> None:
    c = made[key]  # the fixture already asserted bitwise arrays and equal JSON
    doc = c.loaded.doc
    assert doc["schema_version"] == "1.2"  # [2026-12-01, V3-009 S5a: schema 1.2]
    assert doc["kind"] == ("transport" if key == "tinyc" else "influence")
    if key == "tinyc":  # a composite run: no influence block, no influence array, same beamlets
        assert "influence" not in doc and "beamlets" in doc
        assert not [n for n in c.loaded.arrays if n.startswith("influence__")]
        assert "beamlet__initial_mev" in c.loaded.arrays
        return
    m = results._influence_matrix(c.result)
    for k in (
        "indptr",
        "voxel",
        "energy_mev",
        "dose_gy",
        "dose_std_gy",
        "n_nonzero_batches",
        "discarded_count",
        "in_grid_energy_mev",
        "weights",
        "weights_defined",
    ):
        assert np.array_equal(
            c.loaded.arrays[
                f"influence__{k}" if k not in ("weights", "weights_defined") else f"beamlet__{k}"
            ],
            getattr(m, k),
            equal_nan=True,
        ), k
    assert doc["influence"]["threshold_rel"] == (
        0.1 if key == "z1" else 1e-2 if key == "uneq" else 0.0
    )
    if key == "off":
        assert doc["influence"]["batches"]["status"] == "not-persisted"
        assert "influence__batch_energy_mev" not in c.loaded.arrays
    else:
        assert doc["influence"]["batches"] == {"status": "persisted"}
        assert c.loaded.arrays["influence__batch_energy_mev"].shape[0] == 4
    if key in ("base", "uneq", "off"):  # derived N = sum of the beamlet histories
        assert doc["requested"]["run"]["n_histories"] is None
        assert doc["run"]["n_histories"] == sum(
            r["n_histories"] for r in doc["requested"]["source"]["beamlets"]
        )
    if key == "base":
        assert c.loaded.arrays["beamlet__weights"].tolist() == [1.5, 0.0, 2.0, 0.5]
    if key in ("z0", "z1"):  # a zero-deposition column
        ptr = c.loaded.arrays["influence__indptr"]
        assert ptr[2] == ptr[1]
        assert not bool(c.loaded.arrays["influence__discarded_fraction_defined"][1])
        assert np.isnan(c.loaded.arrays["influence__discarded_fraction"][1])


def test_per1_warp_cpu_float64_round_trip(tmp_path: Path) -> None:
    cfg = _gen().config()
    cfg = dataclasses.replace(cfg, run=dataclasses.replace(cfg.run, backend="warp-cpu"))
    res = Simulation(cfg).run()  # any execution error fails (warp-cpu is mandatory in CI)
    loaded = roundtrip(res, tmp_path / "b")
    assert loaded.doc["run"]["backend"] == "warp-cpu" and loaded.doc["kind"] == "influence"


def test_writer_refuses_a_beamlet_result_without_per_beamlet_output(
    made: dict[str, Case], tmp_path: Path
) -> None:
    res = dataclasses.replace(made["tiny"].result, beamlet_raw=None)
    with pytest.raises(ResultFormatError, match="one balance per beamlet"):
        save(res, tmp_path / "b")
    assert not (tmp_path / "b").exists()


# ---- PER-2 (CI part) --------------------------------------------------------------------------

_CHILD = r"""
import hashlib, json, sys, zipfile
sys.path.insert(0, sys.argv[1])
import numpy as np
from ionmc import results
from ionmc.configio import array_content_sha256
loaded = results.load(sys.argv[2])
doc = loaded.doc
for name, rec in doc["files"].items():
    assert hashlib.sha256(open(sys.argv[2] + "/" + name, "rb").read()).hexdigest() == rec["sha256"]
with zipfile.ZipFile(sys.argv[2] + "/arrays.npz") as zf:
    for e in doc["arrays"]:
        with zf.open(e["name"] + ".npy") as fh:
            a = np.lib.format.read_array(fh, allow_pickle=False)
        assert array_content_sha256(a) == e["content_sha256"], e["name"]
print("DUMP:" + json.dumps(results.canonical_bytes(loaded.dump()).decode("utf-8")))
"""


def test_per2_clean_process_round_trip(made: dict[str, Case]) -> None:
    c = made["uneq"]
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env.update(IONMC_SINGLE_PROCESS="1", OMP_NUM_THREADS="1")
    p = subprocess.run([sys.executable, "-I", "-c", _CHILD, str(SRC), str(c.bundle)],
                       capture_output=True, text=True, timeout=300, env=env, check=False,
                       cwd=c.bundle)  # fmt: skip
    assert p.returncode == 0, p.stderr[-2000:]
    lines = [ln for ln in p.stdout.splitlines() if ln.startswith("DUMP:")]
    assert len(lines) == 1
    assert json.loads(lines[0][5:]) == results.canonical_bytes(c.loaded.dump()).decode("utf-8")


# ---- PER-3 ------------------------------------------------------------------------------------


def _assemble(golden: Path, dst: Path) -> Path:
    shutil.copytree(golden, dst, ignore=shutil.ignore_patterns("arrays"))
    doc = json.loads((dst / "result.json").read_text(encoding="utf-8"))
    arrs = []
    for e in doc["arrays"]:
        a = np.load(golden / "arrays" / f"{e['name']}.npy", allow_pickle=False)
        arrs.append(results._Arr(e["name"], a, tuple(e["axes"]), e["grid"], e["units"],
                                 e["definition"], e["origin"]))  # fmt: skip
    results.write_npz(dst / "arrays.npz", arrs, 0)
    sha, size = results._sha256_path(dst / "arrays.npz")
    if doc["files"]["arrays.npz"] != {"sha256": sha, "size": size}:
        doc["files"]["arrays.npz"] = {"sha256": sha, "size": size}
        (dst / "result.json").write_bytes(results.canonical_bytes(doc))
    return dst


def test_per3_golden_1_1_loads_and_regenerates_its_report(tmp_path: Path) -> None:
    b = _assemble(GOLDEN11, tmp_path / "g11")
    loaded = load(b)
    assert loaded.doc["schema_version"] == "1.1" and loaded.doc["kind"] == "influence"
    assert loaded.doc["beamlets"]["n_beamlets"] == 2 and loaded.doc["influence"]["shape"] == [
        2,
        2,
        2,
    ]
    assert loaded.doc["influence"]["threshold_rel"] == 0.0
    out = report.regenerate_report(b)
    want = ["report.md", *sorted(f"plots/{p.name}" for p in (GOLDEN11 / "plots").glob("*.svg"))]
    assert sorted(out) == sorted(want) and len(want) > 1  # S6: report plus the SVG plots
    for name in want:
        assert out[name] == (GOLDEN11 / name).read_bytes(), name
    assert not list(GOLDEN11.rglob("*.npz"))  # no committed archive
    assert sum(p.stat().st_size for p in GOLDEN11.rglob("*") if p.is_file()) < 200_000
    text = out["report.md"].decode("utf-8")
    assert text.endswith("Not a clinical claim.\n") and "spot-a" in text and "spot-b" in text


def test_per3_frozen_1_0_golden_still_loads_and_regenerates(tmp_path: Path) -> None:
    b = _assemble(GOLDEN10, tmp_path / "g10")
    loaded = load(b)
    assert loaded.doc["schema_version"] == "1.0" and loaded.doc["kind"] == "transport"
    for name, data in report.regenerate_report(b).items():
        assert data == (GOLDEN10 / name).read_bytes()


@pytest.mark.parametrize(
    ("edit", "needle"),
    [
        # V3-009 S5a: "1.2" -> "1.3" (1.2 is the written version; plan v3-009 REG-3; dated note in
        # plan v3-006/v3-007)
        (lambda d: d.update(schema_version="1.3"), "unknown schema_version"),
        (lambda d: d.update(schema_version="2.0"), "unknown schema_version"),
        (lambda d: d.update(schema_version="1.0"), "requires schema_version 1.1"),  # influence kind
    ],
)
def test_per3_versions_and_kind_refused(
    made: dict[str, Case], tmp_path: Path, edit: Callable[[dict[str, Any]], None], needle: str
) -> None:
    with pytest.raises(ResultFormatError, match=needle):
        load(mutate_doc(made["tiny"].bundle, tmp_path / "b", edit))


def test_per3_other_kind_version_combinations_refused(
    made: dict[str, Case], tmp_path: Path
) -> None:
    def pencil_1_1(d: dict[str, Any]) -> None:
        d["requested"]["source"] = {
            "type": "pencil",
            **{k: v for k, v in d["requested"]["source"].items() if k != "type"},
        }

    with pytest.raises(ResultFormatError):
        load(mutate_doc(made["tiny"].bundle, tmp_path / "a", pencil_1_1))
    with pytest.raises(ResultFormatError, match="unknown kind"):
        load(mutate_doc(made["tiny"].bundle, tmp_path / "b", lambda d: d.update(kind="x")))
    with pytest.raises(ResultFormatError, match="influence block present"):
        load(
            mutate_doc(
                made["tinyc"].bundle, tmp_path / "c", lambda d: d.update(influence={"grid": "dose"})
            )
        )


# ---- PER-4 ------------------------------------------------------------------------------------


def _swap_columns(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
    ptr = a["influence__indptr"]
    n = len(ptr) - 1
    cols = [np.arange(int(ptr[j]), int(ptr[j + 1])) for j in range(n)]
    order = [1, 0, *range(2, n)]
    idx = np.concatenate([cols[j] for j in order])
    for k in PER_ENTRY:
        a[f"influence__{k}"] = a[f"influence__{k}"][idx]
    a["influence__batch_energy_mev"] = np.ascontiguousarray(
        a["influence__batch_energy_mev"][:, idx]
    )
    a["influence__indptr"] = np.concatenate([[0], np.cumsum([len(cols[j]) for j in order])]).astype(
        np.int64
    )


def _swap_columns_and_discards(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
    """Swap columns 0 and 1 AND their per-beamlet discarded arrays; the balances stay."""
    _swap_columns(a, d)
    for k in frozen11.INFLUENCE_PER_BEAMLET:
        v = a[f"influence__{k}"]
        v[[0, 1]] = v[[1, 0]]


def _set(
    name: str, index: Any, value: Any
) -> Callable[[dict[str, np.ndarray[Any, Any]], dict[str, Any]], None]:
    def f(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        a[name][index] = value

    return f


def _scale(name: str, index: Any, factor: float) -> Callable[..., None]:
    def f(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        a[name][index] *= factor

    return f


def _short(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
    a["influence__dose_gy"] = a["influence__dose_gy"][:-1]


def _nnz_edit(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
    a["influence__indptr"][-1] -= 1


ARRAY_CONTROLS: list[tuple[str, Callable[..., None], str]] = [
    (
        "indptr-non-monotone",
        lambda a, d: a["influence__indptr"].__setitem__(2, a["influence__indptr"][1] - 1),
        "not monotone",
    ),
    ("indptr-not-nnz", _nnz_edit, "end at nnz"),
    ("voxel-out-of-range", _set("influence__voxel", 0, 90_000), "outside the influence grid"),
    (
        "voxel-unsorted",
        lambda a, d: a["influence__voxel"].__setitem__(slice(0, 2), a["influence__voxel"][[1, 0]]),
        "strictly increasing",
    ),
    (
        "voxel-duplicate",
        lambda a, d: a["influence__voxel"].__setitem__(1, a["influence__voxel"][0]),
        "strictly increasing",
    ),
    ("unequal-nnz-lengths", _short, "unequal lengths"),
    (
        "negative-std",
        _set("influence__energy_std_mev", 0, -1.0),
        "negative or non-finite standard error",
    ),
    (
        "batch-values-mean",
        _scale("influence__batch_energy_mev", (slice(None), 0), 1.5),
        "batch mean",
    ),
    ("discarded-count", _set("influence__discarded_count", 0, 3), "discarded accounting"),
    ("discarded-fraction", _set("influence__discarded_fraction", 0, 0.5), "discarded accounting"),
    ("columns-swapped", _swap_columns, "INF-7"),
    ("offsets-array", _scale("beamlet__offsets", 1, 2), "beamlet__offsets"),
    ("weights-nan", _set("beamlet__weights", 0, np.nan), "weights"),
    (
        "balance-initial",
        _scale("beamlet__initial_mev", 0, 1.1),
        "closure_residual|sum to the composite",
    ),
    ("in-grid-balance", _scale("beamlet__in_grid_mev", 0, 1.001), "INF-7"),
]


@pytest.mark.parametrize(
    ("name", "fn", "needle"), ARRAY_CONTROLS, ids=[c[0] for c in ARRAY_CONTROLS]
)
def test_per4_array_control(
    made: dict[str, Case], tmp_path: Path, name: str, fn: Any, needle: str
) -> None:
    with pytest.raises(ResultFormatError, match=needle):
        load(mutate(made["base"].bundle, tmp_path / "b", fn))


def _label(d: dict[str, Any]) -> None:
    d["requested"]["source"]["beamlets"][0]["label"] = "<img src=x>"
    d["beamlets"]["rows"][0]["label"] = "<img src=x>"
    d["input_manifest"]["config_sha256"] = configio.sha256_canonical(d["requested"])


def _weight(value: Any) -> Callable[[dict[str, Any]], None]:
    def f(d: dict[str, Any]) -> None:
        d["requested"]["source"]["beamlets"][0]["weight"] = value
        d["beamlets"]["rows"][0]["weight"] = value
        d["input_manifest"]["config_sha256"] = configio.sha256_canonical(d["requested"])

    return f


def _row_energy(d: dict[str, Any]) -> None:
    d["beamlets"]["rows"][0]["kinetic_energy_mev"] += 1.0


def _offsets(d: dict[str, Any]) -> None:
    d["beamlets"]["offsets"][1] += 1


DOC_CONTROLS: list[tuple[str, Callable[[dict[str, Any]], None], str]] = [
    ("beamlet-table-not-requested", _row_energy, "beamlets.rows differ"),
    ("offsets-not-cumulative", _offsets, "offsets"),
    ("influence-block-missing", lambda d: d.pop("influence"), "influence block is missing"),
    ("beamlets-block-missing", lambda d: d.pop("beamlets"), "beamlets block is missing"),
    ("label-grammar", _label, "label"),
    ("weight-negative", _weight(-1.0), "weight"),
    ("weight-string", _weight("NaN"), "weight"),
    ("nnz-summary", lambda d: d["influence"].update(nnz=1), "nnz"),
    ("discarded-summary", lambda d: d["influence"]["discarded"].update(total_count=9), "discarded"),
    (
        "threshold-not-requested",
        lambda d: d["influence"].update(threshold_rel=0.5),
        "threshold_rel",
    ),
]


@pytest.mark.parametrize(("name", "fn", "needle"), DOC_CONTROLS, ids=[c[0] for c in DOC_CONTROLS])
def test_per4_document_control(
    made: dict[str, Case], tmp_path: Path, name: str, fn: Any, needle: str
) -> None:
    with pytest.raises(ResultFormatError, match=needle):
        load(mutate_doc(made["base"].bundle, tmp_path / "b", fn))


def test_per4_thresholded_unequal_n_j_bundle_discards_per_beamlet_and_loads(
    made: dict[str, Case], tmp_path: Path
) -> None:
    """tau = 1e-2 and n_j = (100, 200, 100, 200): every beamlet drops entries (A-5 item 4), the
    honest bundle satisfies the n_j/N weighted composite identity, a column swap fails."""
    c = made["uneq"]
    a = c.loaded.arrays
    assert c.loaded.doc["influence"]["threshold_rel"] == 1e-2
    assert a["beamlet__histories"].tolist() == [100, 200, 100, 200]
    assert bool(np.all(a["influence__discarded_count"] >= 1))
    assert bool(np.all(a["influence__discarded_energy_mev"] > 0.0))
    assert bool(np.all(a["influence__discarded_fraction_defined"]))
    by = results._check_catalogue(c.loaded.doc)
    n_j = a["beamlet__histories"]
    ig = a["influence__in_grid_energy_mev"]
    results._check_composite_identity(c.loaded.doc, a, by, n_j, ig)  # honest: passes
    with pytest.raises(ResultFormatError, match="composite identity"):
        results._check_composite_identity(c.loaded.doc, a, by, np.ones(4, dtype=np.int64), ig)
    with pytest.raises(ResultFormatError, match="composite identity"):
        results._check_composite_identity(c.loaded.doc, a, by, n_j, ig * (1.0 + 1e-6))
    with pytest.raises(ResultFormatError, match="INF-7"):  # discards swapped too: balances bind
        load(mutate(c.bundle, tmp_path / "s", _swap_columns_and_discards))
    with pytest.raises(ResultFormatError, match="discarded dose"):  # discarded-accounting binding
        load(mutate(c.bundle, tmp_path / "t", _swap_columns))


def test_per4_zero_column_controls(made: dict[str, Case], tmp_path: Path) -> None:
    for key in ("z0", "z1"):
        a = made[key].loaded.arrays
        assert a["influence__discarded_count"][1] == 0
    with pytest.raises(ResultFormatError, match="zero column with a nonzero discarded count"):
        load(mutate(made["z1"].bundle, tmp_path / "a", _set("influence__discarded_count", 1, 1)))
    with pytest.raises(ResultFormatError, match="zero column with a defined discarded fraction"):
        load(
            mutate(
                made["z0"].bundle,
                tmp_path / "b",
                _set("influence__discarded_fraction_defined", 1, True),
            )
        )
    with pytest.raises(ResultFormatError, match="zero column with in-grid energy"):
        load(
            mutate(made["z0"].bundle, tmp_path / "c", _set("influence__in_grid_energy_mev", 1, 1.0))
        )


def test_per4_masked_weight_must_be_zero_in_the_bundle(
    made: dict[str, Case], tmp_path: Path
) -> None:
    with pytest.raises(ResultFormatError, match="masked"):
        load(mutate(made["off"].bundle, tmp_path / "b", _set("beamlet__weights", 0, 2.0)))
    assert not made["off"].loaded.arrays["beamlet__weights_defined"].any()


# ---- PER-5 ------------------------------------------------------------------------------------


def test_per5_budgets_refuse_before_allocation(made: dict[str, Case], tmp_path: Path) -> None:
    def huge(name: str, shape: list[int]) -> Callable[[dict[str, Any]], None]:
        def f(d: dict[str, Any]) -> None:
            for e in d["arrays"]:
                if e["name"] == name:
                    e["shape"] = shape

        return f

    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    with pytest.raises(ResultFormatError, match="influence__voxel.*max_array_bytes"):
        load(mutate_doc(made["base"].bundle, tmp_path / "a", huge("influence__voxel", [2**40])))
    with pytest.raises(ResultFormatError, match="influence__batch_energy_mev.*max_array_bytes"):
        load(
            mutate_doc(
                made["base"].bundle, tmp_path / "b", huge("influence__batch_energy_mev", [4, 2**36])
            )
        )
    assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - before < 64 * 1024  # KiB
    with pytest.raises(ResultFormatError, match="max_array_bytes"):
        load(made["base"].bundle, max_array_bytes=1000)
    load(made["base"].bundle)  # positive control at the default budgets


# ---- PER-6 (CI) -------------------------------------------------------------------------------


def test_per6_reproduction_from_the_bundle(made: dict[str, Case], tmp_path: Path) -> None:
    c = made["tiny"]
    cfg = configio.from_dict(copy.deepcopy(c.loaded.doc["requested"]))
    again = load(save(Simulation(cfg).run(), tmp_path / "again"))
    assert set(again.arrays) == set(c.loaded.arrays)
    for n, a in c.loaded.arrays.items():
        assert array_content_sha256(again.arrays[n]) == array_content_sha256(a), n
    assert [e["content_sha256"] for e in again.doc["arrays"]] == [
        e["content_sha256"] for e in c.loaded.doc["arrays"]
    ]


# ---- PER-7 ------------------------------------------------------------------------------------


def test_per7_verify_effective_rederives_a_beamlet_bundle(
    made: dict[str, Case], tmp_path: Path
) -> None:
    for key in ("base", "tinyc"):
        rep = results.verify_effective(made[key].bundle)
        assert rep.ok and rep.status == "reproduced", rep.differences

    def other_threshold(d: dict[str, Any]) -> None:
        d["effective"]["influence"]["group_size"] += 1

    with pytest.raises(ResultFormatError):  # tier 1 already binds the effective influence record
        load(mutate_doc(made["base"].bundle, tmp_path / "b", other_threshold))
    d = copy.deepcopy(made["base"].loaded.doc)
    d["effective"]["max_steps"] += 1
    mod = dataclasses.replace(made["base"].loaded, doc=d)
    assert not results.verify_effective(mod).ok


# ---- PER-8 ------------------------------------------------------------------------------------


def test_per8_no_table_values_allowlist_extended_only_by_the_two_prefixes(
    made: dict[str, Case],
) -> None:
    prefixes = {n.split("__")[0] for n in made["base"].loaded.arrays}
    assert prefixes <= {"grid", "geometry", "influence", "beamlet"}
    entries = made["base"].loaded.doc["arrays"]
    results.check_allowlist(entries)
    for name, origin in (
        ("influence__stopping_table", {"kind": "influence", "array": "stopping_table"}),
        ("beamlet__table_values", {"kind": "beamlet", "array": "table_values"}),
        ("table__stopping", {"kind": "influence", "array": "voxel"}),
        ("influence__energy_mev", {"kind": "grid", "array": "energy_mev"}),
    ):
        bad = [{"name": name, "origin": origin, "units": "MeV"}]
        with pytest.raises(ResultFormatError, match="allowlist"):
            results.check_allowlist(bad)
    row_keys = set(made["base"].loaded.doc["beamlets"]["rows"][0])
    assert row_keys == {
        "position_mm",
        "direction",
        "kinetic_energy_mev",
        "energy_sigma_mev",
        "lateral_sigma_mm",
        "n_histories",
        "weight",
        "label",
    }


# ---- PER-9 ------------------------------------------------------------------------------------


def test_per9_honoured_influence_request_leaves_arrays_and_absence_leaves_none(
    made: dict[str, Case], tmp_path: Path
) -> None:
    inf_arrays = results._collect_arrays(made["tiny"].result, True)
    cfg = made["tiny"].result.requested_config
    results._honoured_influence(cfg, inf_arrays)  # positive control
    with pytest.raises(ResultFormatError, match="influence arrays"):
        results._honoured_influence(cfg, [a for a in inf_arrays if a.name != "influence__voxel"])
    ccfg = made["tinyc"].result.requested_config
    with pytest.raises(ResultFormatError, match="influence arrays"):
        results._honoured_influence(ccfg, inf_arrays)

    # reader: arrays dropped, or the request edited away while the arrays stay
    def drop(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        del a["influence__sparse"]

    with pytest.raises(ResultFormatError, match="array inventory differs"):
        load(mutate(made["tiny"].bundle, tmp_path / "a", drop))

    def unrequest(d: dict[str, Any]) -> None:
        d["requested"]["influence"] = None
        d["kind"] = "transport"
        d["input_manifest"]["config_sha256"] = configio.sha256_canonical(d["requested"])

    with pytest.raises(ResultFormatError, match="influence"):
        load(mutate_doc(made["tiny"].bundle, tmp_path / "b", unrequest))
    assert not [n for n in made["tinyc"].loaded.arrays if n.startswith("influence__")]


# ---- PER-10 (analytic JSON size; no J = 4 096 transport in CI) -------------------------------


def test_per10_limit_json_size_is_computed_analytically_with_64_character_labels() -> None:
    j = frozen11.MAX_BEAMLETS
    beams = tuple(
        Beamlet((float(i % 64), float(i // 64), -5.0), (0.0, 0.0, 1.0), 100.123456789 + i / 7.0,
                0.5, 3.0, 2, 1.0 + i / 3.0, f"L{i:063d}") for i in range(j))  # fmt: skip
    base = inf7.make_cfg((2, 2))
    cfg = dataclasses.replace(
        base,
        source=BeamletSet(base.source.projectile, beams),
        run=dataclasses.replace(base.run, n_batches=2),
    )
    req = configio.to_dict(cfg)
    doc = {"requested": req, "beamlets": results._beamlets_block(cfg, req)}
    data = results.canonical_bytes(doc)
    rest = (
        512 * 1024
    )  # every other block of a bundle (effective, provenance, catalogue) is far smaller
    assert len(data) + rest < results.MAX_JSON_BYTES
    results.prescan_json(data, results.MAX_JSON_TOKENS, results.MAX_JSON_DEPTH)
    assert len(req["source"]["beamlets"][0]["label"]) == 64
    row = {
        "requested": {"source": {"beamlets": [req["source"]["beamlets"][0]] * (j + 1)}},
        "run": {"n_batches": 2},
    }  # J + 1 refused
    with pytest.raises(ResultFormatError, match="more than"):
        results._beamlet_rows(row)


def _per10_cfg(j: int, precision: str = "float32") -> Any:
    """J beamlets, n_j = B = 2, 64-character labels, a small box and influence grid, warp-cpu.

    float32 is the frozen row; its closure holds at the n_p-dependent tolerance (Amendment A-9),
    float64 at 1e-12."""
    from ionmc.config import PhysicsOptions, RunOptions, SimulationConfig
    from ionmc.geometry import BoxPhantom
    from ionmc.materials import WATER
    from ionmc.physics.projectiles import PROTON

    beams = tuple(
        Beamlet((-28.0 + 0.9 * (i % 64), -28.0 + 0.9 * ((i // 64) % 64), -1.0), (0.0, 0.0, 1.0),
                15.0 + (i % 5), 0.0, 0.0, 2, None, f"L{i:063d}") for i in range(j))  # fmt: skip
    grid = ScoringGrid((-30.0, -30.0, 0.0), (7.5, 7.5, 1.0), (8, 8, 5))
    box = BoxPhantom((-30.0, -30.0, 0.0), (60.0, 60.0, 10.0), WATER)
    ph = PhysicsOptions(nuclear=False, stopping_model="bethe-ionmc-v1", multiple_scattering=False)
    run = RunOptions(
        backend="warp-cpu", precision=precision, seed=11, n_histories=None, n_batches=2
    )
    return SimulationConfig(
        BeamletSet(PROTON, beams), box, (grid,), ph, run, influence=InfluenceOptions("dose")
    )


@pytest.mark.parametrize("precision", ["float32", "float64"])
def test_per10_j4096_warp_cpu_round_trip_under_default_budgets(
    tmp_path: Path, precision: str
) -> None:
    """The frozen PER-10 row executed: J = 4 096, n_j = B = 2, 64-character labels, tau = 0: save,
    load and the tier-2 check under the default budgets; J + 1 is refused by ``validate``."""
    from ionmc.config import validate

    j = frozen11.MAX_BEAMLETS
    cfg = _per10_cfg(j, precision)
    res = Simulation(cfg).run()  # any execution error fails (warp-cpu is mandatory in CI)
    dest = save(res, tmp_path / "b")
    loaded = load(dest)  # default budgets
    assert len(loaded.doc["beamlets"]["rows"]) == j
    assert len(loaded.doc["requested"]["source"]["beamlets"][0]["label"]) == 64
    jb = len(results.canonical_bytes({"requested": loaded.doc["requested"],
                                      "beamlets": loaded.doc["beamlets"]}))  # fmt: skip
    assert jb < results.MAX_JSON_BYTES
    assert (dest / "result.json").stat().st_size < results.MAX_JSON_BYTES
    data = (dest / "result.json").read_bytes()
    results.prescan_json(data, results.MAX_JSON_TOKENS, results.MAX_JSON_DEPTH)
    rep = results.verify_effective(loaded)
    assert rep.ok, rep.differences
    with pytest.raises(UnsupportedCombinationError):
        validate(_per10_cfg(j + 1, precision))
    if precision == "float32":  # A-9: the closure residual of the honest bundle and the controls
        a = loaded.arrays
        dep = a["beamlet__deposited_mev"]
        closure = a["beamlet__in_grid_mev"] + a["beamlet__outside_mev"][:, 0]
        closure = closure + a["beamlet__quantization_mev"][:, 0]
        resid = np.abs(closure - dep) / np.maximum(1.0, dep)
        print("per10 f32 closure residual max (relative):", float(resid.max()))
        tol = _tol(loaded)
        assert 1e-12 < float(resid.max()) < tol  # above the f64 tolerance, below the f32 one
        _closure_controls(dest, tmp_path, loaded)


def _tol(loaded: results.LoadedResult) -> float:
    """INF-7 tolerance of the bundle under test: from its persisted precision and n_p (A-9)."""
    return frozen11.rtol_inf7(
        loaded.doc["run"]["precision"], loaded.doc["effective"]["scoring_pieces"]
    )


def _closure_controls(bundle: Path, tmp_path: Path, loaded: results.LoadedResult) -> None:
    """An accumulator-row error: beamlet 0 gains 100 x the bundle's INF-7 tolerance times its
    deposit as quantization energy while beamlet 1 loses it (every sum identity and the composite
    stay intact), so only the per-beamlet closure can detect it; and the permuted columns with the
    balances unchanged. The shift is sized relative to the tolerance because the tolerance grows
    with the bundle's n_p (A-9)."""
    rel = 100.0 * _tol(loaded)

    def off_by_one(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        delta = rel * float(a["beamlet__deposited_mev"][0])
        a["beamlet__quantization_mev"][0, 0] += delta  # signed: outside is non-negative
        a["beamlet__quantization_mev"][1, 0] -= delta

    with pytest.raises(ResultFormatError, match="INF-7"):
        load(mutate(bundle, tmp_path / "off", off_by_one))
    with pytest.raises(ResultFormatError, match="INF-7"):
        load(mutate(bundle, tmp_path / "perm", _swap_columns))


# ---- WGT-1 (bundle part), report, writer gate -------------------------------------------------


def test_wgt1_bundle_weights_are_metadata_and_nan_fails_to_load(
    made: dict[str, Case], tmp_path: Path
) -> None:
    a = made["base"].loaded.arrays
    assert (
        a["beamlet__weights"].tolist() == [1.5, 0.0, 2.0, 0.5]
        and a["beamlet__weights_defined"].all()
    )
    assert made["base"].loaded.doc["beamlets"]["rows"][0]["weight"] == 1.5
    with pytest.raises(ResultFormatError):
        load(mutate(made["base"].bundle, tmp_path / "b", _set("beamlet__weights", 2, np.nan)))
    with pytest.raises(ResultFormatError):
        load(
            mutate(made["base"].bundle, tmp_path / "c", _set("beamlet__weights_defined", 1, False))
        )


def test_beamlet_report_and_plots_are_written_and_regenerate(made: dict[str, Case]) -> None:
    c = made["tiny"]
    files = sorted(c.loaded.doc["files"])
    assert "plots/dose__dose.svg" in files
    assert "plots/influence_nnz.svg" in files
    assert "plots/influence_discarded_fraction.svg" in files and "report.md" in files
    text = (c.bundle / "report.md").read_text(encoding="utf-8")
    assert text.endswith("Not a clinical claim.\n")
    for needle in (
        "## Identity",
        "## Beamlet set",
        "## Influence matrix",
        "spot-a",
        "undefined",
        "profile axis taken from beamlet 0",
        "csc-by-beamlet",
    ):
        assert needle in text, needle
    assert hashlib.sha256(text.encode()).hexdigest() == c.loaded.doc["files"]["report.md"]["sha256"]
    again = report.regenerate_report(c.bundle)
    assert again["report.md"] == text.encode()
    assert set(again) == {n for n in c.loaded.doc["files"] if n != "arrays.npz"}
    assert set(report.render_plots(c.loaded.doc, c.loaded.arrays)) == {
        n for n in files if n.startswith("plots/")
    }


# ---- S5 fix 1 (Codex REVIEW-fde35081) ---------------------------------------------------------


def _nuclear_table_id() -> str:
    """Id of the newest cached nuclear table carrying the path-bound terms. Skips ONLY when no
    current-generation candidate exists (no sidecar with builder_version == BUILDER_VERSION);
    IONMC_REQUIRE_DATA=1 never skips; every error of loading a discovered candidate propagates."""
    from ionmc.data import cache
    from ionmc.nuclear.tables import BUILDER_VERSION, NuclearTable

    cdir = cache.resolve_cache_dir(None)
    found: list[tuple[bool, str]] = []
    for p in sorted((cdir / "derived").glob("nuclear-proton-*.json")):
        tid = p.stem.removeprefix("nuclear-proton-")
        # sidecars of earlier builder generations are retained evidence, not candidates; once a
        # current-generation candidate is discovered, ANY error of loading it (including
        # NuclearTableMissingError of a missing paired file) propagates and fails the test
        if json.loads(p.read_text(encoding="utf-8")).get("builder_version") != BUILDER_VERSION:
            continue
        info = NuclearTable.load(None, tid).info
        if "transport_path_bound_terms" in info:
            found.append((info["options"]["diagnostic_nodes_mev"] is None, tid))
    if found:
        return max(found)[1]
    if os.environ.get("IONMC_REQUIRE_DATA") == "1":
        pytest.fail("no cached nuclear table (IONMC_REQUIRE_DATA=1)")
    pytest.skip("nuclear table not cached (IONMC_CACHE_DIR)")


def test_s5fix3_nuclear_fixture_skips_only_without_candidate(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Controls of the fixture: a discovered current-generation candidate whose paired file is
    missing (NuclearTableMissingError) or corrupt RAISES (the fixture would FAIL); no candidate
    (empty cache, or only an earlier builder generation) skips; under IONMC_REQUIRE_DATA=1 the
    absence of a candidate fails, never skips."""
    from ionmc.nuclear.tables import (
        BUILDER_VERSION,
        NuclearTable,
        NuclearTableError,
        NuclearTableMissingError,
    )

    derived = tmp_path / "derived"
    derived.mkdir()
    monkeypatch.setenv("IONMC_CACHE_DIR", str(tmp_path))
    monkeypatch.delenv("IONMC_REQUIRE_DATA", raising=False)
    # no candidate: empty cache, then a sidecar of an earlier builder generation
    with pytest.raises(pytest.skip.Exception):
        _nuclear_table_id()
    (derived / "nuclear-proton-old.json").write_text(json.dumps({"builder_version": "old-gen"}))
    with pytest.raises(pytest.skip.Exception):
        _nuclear_table_id()
    monkeypatch.setenv("IONMC_REQUIRE_DATA", "1")
    with pytest.raises(pytest.fail.Exception, match="no cached nuclear table"):
        _nuclear_table_id()
    monkeypatch.delenv("IONMC_REQUIRE_DATA")
    # a current-generation candidate (its npz absent / the loader failing) never skips
    (derived / "nuclear-proton-deadbeef.json").write_text(
        json.dumps({"builder_version": BUILDER_VERSION})
    )
    with pytest.raises(NuclearTableMissingError):  # the real loader: paired file missing
        _nuclear_table_id()

    def corrupt(cls: Any, cache_dir: Any, table_id: str) -> Any:
        raise NuclearTableError("corrupt table")

    monkeypatch.setattr(NuclearTable, "load", classmethod(corrupt))
    with pytest.raises(NuclearTableError, match="corrupt"):
        _nuclear_table_id()
    monkeypatch.setenv("IONMC_REQUIRE_DATA", "1")
    with pytest.raises(NuclearTableError, match="corrupt"):
        _nuclear_table_id()


@pytest.fixture(scope="module")
def nuc_case(tmp_path_factory: pytest.TempPathFactory) -> Case:
    # the only admissible skip: no current-generation candidate exists in the cache; it fails
    # under IONMC_REQUIRE_DATA=1 and every error of loading a discovered candidate propagates
    tid = _nuclear_table_id()
    assert tid, "empty nuclear table id"
    base = _cfg((20, 20))
    ph = dataclasses.replace(base.physics, nuclear=True, nuclear_table_id=tid)
    beams = tuple(
        dataclasses.replace(b, kinetic_energy_mev=e)
        for b, e in zip(base.source.beamlets[:2], (150.0, 200.0), strict=True)
    )
    cfg = dataclasses.replace(
        base, physics=ph, source=BeamletSet(base.source.projectile, beams),
        run=dataclasses.replace(base.run, seed=70001, n_batches=2), influence=None,
    )  # fmt: skip
    cfg = dataclasses.replace(cfg, influence=InfluenceOptions("dose"))
    res = Simulation(cfg).run()
    d = tmp_path_factory.mktemp("nuc") / "bundle"
    return Case(res, d, roundtrip(res, d))


def test_s5fix1_nuclear_tally_bindings(nuc_case: Case, tmp_path: Path) -> None:
    a = nuc_case.loaded.arrays
    assert float(a["beamlet__nuclear_local"].sum()) > 0.0  # positive control: loads (fixture)
    with pytest.raises(ResultFormatError, match="beamlet__nuclear_local"):
        load(mutate(nuc_case.bundle, tmp_path / "a", _set("beamlet__nuclear_local", 0, np.nan)))
    with pytest.raises(ResultFormatError, match="beamlet__nuclear_local"):
        load(mutate(nuc_case.bundle, tmp_path / "b", _set("beamlet__nuclear_local", 0, -1e-3)))
    with pytest.raises(ResultFormatError, match="beamlet__nuclear_binding"):
        load(mutate(nuc_case.bundle, tmp_path / "c", _set("beamlet__nuclear_binding", 1, np.inf)))
    for name in ("nuclear_alpha_local", "nuclear_escaped_neutron", "nuclear_binding"):
        with pytest.raises(ResultFormatError, match=f"beamlet__{name}"):
            load(mutate(nuc_case.bundle, tmp_path / f"s_{name}", _shift(f"beamlet__{name}", 0.5)))


def _shift(name: str, delta: float) -> Callable[..., None]:
    def f(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        a[name][0] += delta

    return f


def test_s5fix1_batch_energy_domain_and_nonzero_count(
    made: dict[str, Case], tmp_path: Path
) -> None:
    c = made["base"]
    key = "influence__batch_energy_mev"
    with pytest.raises(ResultFormatError, match="finite and non-negative"):
        load(mutate(c.bundle, tmp_path / "n", _set(key, (0, 0), np.nan)))

    def negative(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        a[key][0, 0] = -abs(a[key][0, 0]) - 1.0
        # the count a writer using `x > 0` would store: unreachable, the domain error comes first
        a["influence__n_nonzero_batches"] = (a[key] > 0).sum(axis=0).astype(np.int32)

    with pytest.raises(ResultFormatError, match="batch_energy_mev must be finite and non-neg"):
        load(mutate(c.bundle, tmp_path / "neg", negative))
    x = c.loaded.arrays[key]  # positive control: the honest count is x != 0
    assert np.array_equal((x != 0).sum(axis=0), c.loaded.arrays["influence__n_nonzero_batches"])


def test_s5fix1_discarded_count_bound_and_overflow_safe_summary(
    made: dict[str, Case], tmp_path: Path
) -> None:
    c = made["base"]
    n_vox = int(c.loaded.doc["influence"]["n_voxels"])

    def many(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        a["influence__discarded_count"][0] = n_vox  # more than the grid minus the kept entries
        a["influence__discarded_energy_mev"][0] = 1.0
        cnt = a["influence__discarded_count"]
        d["influence"]["discarded"] = results._discarded_summary(
            cnt, a["influence__discarded_fraction"], a["influence__discarded_fraction_defined"]
        )

    with pytest.raises(ResultFormatError, match="more discarded entries than the influence grid"):
        load(mutate(c.bundle, tmp_path / "m", many))
    big = np.array([2**62, 2**62, 5], dtype=np.int64)  # an int64 sum would wrap negative
    summ = results._discarded_summary(big, np.zeros(3), np.zeros(3, dtype=bool))
    assert summ["total_count"] == 2**63 + 5


def test_s5fix1_closure_float64_keeps_1e_12(made: dict[str, Case], tmp_path: Path) -> None:
    """A-9: a float64 bundle keeps rel 1e-12: a 1e-10 (100 x tol) accumulator-row error, invisible
    at any float32 tolerance, still fails; the permuted columns fail too."""
    assert made["base"].loaded.doc["run"]["precision"] == "float64"
    assert _tol(made["base"].loaded) == 1e-12
    _closure_controls(made["base"].bundle, tmp_path, made["base"].loaded)


# ---- S5 fix 2 (Codex REVIEW-bdf404d5) ---------------------------------------------------------


def test_s5fix2_negative_beamlet_outside_energy_fails_to_load(
    made: dict[str, Case], tmp_path: Path
) -> None:
    """Energy outside a grid is non-negative per beamlet; moving outside energy from beamlet 1 to
    beamlet 0 until beamlet 1 is negative keeps the composite sum and every digest valid."""
    a = made["base"].loaded.arrays["beamlet__outside_mev"]
    assert bool(np.all(a >= 0.0))  # positive control: the honest bundle loads (fixture)

    def move(arr: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        delta = float(arr["beamlet__outside_mev"][1, 0]) + 1.0
        arr["beamlet__outside_mev"][0, 0] += delta
        arr["beamlet__outside_mev"][1, 0] -= delta

    with pytest.raises(ResultFormatError, match=r"beamlet 1: beamlet__outside_mev"):
        load(mutate(made["base"].bundle, tmp_path / "neg", move))


def test_s5fix2_float32_rinf_closure_and_controls(tmp_path: Path) -> None:
    """R-INF on warp-cpu float32 (A-9): the closure residual is above the float64 tolerance
    and below the float32 one; the off-by-one (100 x tolerance) and permuted-column controls
    fail."""
    cfg = _cfg((100,) * 4, weights=(1.5, 0.0, 2.0, 0.5))
    cfg = dataclasses.replace(
        cfg, run=dataclasses.replace(cfg.run, backend="warp-cpu", precision="float32")
    )
    res = Simulation(cfg).run()
    loaded = roundtrip(res, tmp_path / "b")
    a = loaded.arrays
    dep = a["beamlet__deposited_mev"]
    closure = a["beamlet__in_grid_mev"] + a["beamlet__outside_mev"][:, 0]
    closure = closure + a["beamlet__quantization_mev"][:, 0]
    resid = float((np.abs(closure - dep) / np.maximum(1.0, dep)).max())
    assert 1e-12 < resid < _tol(loaded)
    _closure_controls(tmp_path / "b", tmp_path, loaded)


# ---- S5 fix 3 (Codex REVIEW-d50c3f73): the float32 tolerance follows the bundle's n_p ------------


def test_s5fix3_rtol_inf7_formula_and_refusals() -> None:
    """rtol = 1e-12 (float64), S c (2 n_p + m) 2^-24 (float32, A-9 current rule: S = 2, c = 2,
    m = 2); unknown inputs and an n_p above the frozen maximum are refused."""
    from ionmc import _result_schema_1_0 as frozen10
    from ionmc.config import MAX_SCORING_PIECES

    assert (frozen11.INF7_SAFETY, frozen11.INF7_RAMP_FACTOR, frozen11.INF7_ROUNDINGS) == (
        2.0, 2.0, 2,
    )  # fmt: skip
    # Writer compatibility (asserted HERE, never in the reader): the reader's frozen maxima must
    # equal the live writer constant; a future writer change needs a schema version bump.
    assert MAX_SCORING_PIECES == frozen11.MAX_SCORING_PIECES == frozen10.MAX_SCORING_PIECES == 4096
    assert frozen11.rtol_inf7("float64", 5) == frozen11.rtol_inf7("float64", 4096) == 1e-12
    for n_p, want in ((5, 2.86e-6), (7, 3.815e-6), (100, 4.82e-5), (4096, 1.954e-3)):
        assert frozen11.rtol_inf7("float32", n_p) == pytest.approx(want, rel=1e-3)
        assert frozen11.rtol_inf7("float32", n_p) == 4.0 * (2 * n_p + 2) * 2.0**-24
    bad_inputs: list[tuple[Any, Any]] = [
        ("float16", 5), (None, 5), ("float32", None), ("float32", 0), ("float32", 1.5),
        ("float32", True), ("float32", frozen11.MAX_SCORING_PIECES + 1), ("float64", 10**9),
    ]  # fmt: skip
    for prec, bad in bad_inputs:
        with pytest.raises(ValueError):
            frozen11.rtol_inf7(prec, bad)


def _f32_cfg(
    grid: ScoringGrid, max_step_mm: float, direction: tuple[float, float, float],
    energy_mev: float, pos: tuple[tuple[float, float], ...], n_hist: int,
    backend: str = "warp-cpu",
) -> Any:  # fmt: skip
    """float32 two-beamlet configuration (``backend``, default warp-cpu) with the given grid, step
    bound and direction."""
    cfg = inf7.make_cfg((n_hist,) * len(pos), pos=pos, grid=grid)
    assert isinstance(cfg.source, BeamletSet)
    beams = tuple(
        dataclasses.replace(b, kinetic_energy_mev=energy_mev, direction=direction)
        for b in cfg.source.beamlets
    )
    return dataclasses.replace(
        cfg,
        source=BeamletSet(cfg.source.projectile, beams),
        physics=dataclasses.replace(cfg.physics, max_step_mm=max_step_mm),
        run=dataclasses.replace(cfg.run, backend=backend, precision="float32", n_batches=2),
    )


def _resid_max(loaded: results.LoadedResult) -> float:
    a = loaded.arrays
    dep = a["beamlet__deposited_mev"]
    closure = a["beamlet__in_grid_mev"] + a["beamlet__outside_mev"][:, 0]
    closure = closure + a["beamlet__quantization_mev"][:, 0]
    return float((np.abs(closure - dep) / np.maximum(1.0, dep)).max())


def test_s5fix3_boundary_control_max_scoring_pieces_float32(tmp_path: Path) -> None:
    """CI control of the persisted MAXIMUM n_p = 4 096 (the tolerance formula's input), NOT a
    high-crossing transport (1 mm spacing, max_step 1 364 mm: a step crosses at most the 60 voxels
    of the box). The bundle saves and loads at its formula tolerance (1.95e-3); a shift of 100 x
    that tolerance and permuted columns still fail; n_p above the frozen maximum (4 097, 10^9;
    every digest recomputed) is refused by ``load`` naming ``effective.scoring_pieces``."""
    MAX_SCORING_PIECES = frozen11.MAX_SCORING_PIECES

    cfg = inf7.make_cfg(
        (8, 8), pos=((-3.0, 0.0), (3.0, 0.0)),
        grid=ScoringGrid((-6.0, -6.0, 0.0), (1.0, 1.0, 1.0), (12, 12, 30)),
    )  # fmt: skip
    cfg = dataclasses.replace(
        cfg,
        physics=dataclasses.replace(cfg.physics, max_step_mm=1364.0),
        run=dataclasses.replace(cfg.run, backend="warp-cpu", precision="float32", n_batches=2),
    )
    loaded = roundtrip(Simulation(cfg).run(), tmp_path / "b")
    assert loaded.doc["effective"]["scoring_pieces"] == MAX_SCORING_PIECES == 4096
    tol = _tol(loaded)
    assert tol == pytest.approx(4.0 * (2 * 4096 + 2) * 2.0**-24)
    resid = _resid_max(loaded)
    print("boundary control residual max:", resid, "tolerance:", tol)
    assert resid < tol
    _closure_controls(tmp_path / "b", tmp_path, loaded)
    for n, bad in enumerate((MAX_SCORING_PIECES + 1, 10**9)):

        def cap(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any], bad: int = bad) -> None:
            d["effective"]["scoring_pieces"] = bad

        with pytest.raises(ResultFormatError, match="effective.scoring_pieces"):
            load(mutate(tmp_path / "b", tmp_path / f"cap{n}", cap))


def _set_pieces(value: int) -> Callable[[dict[str, np.ndarray[Any, Any]], dict[str, Any]], None]:
    def edit(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        d["effective"]["scoring_pieces"] = value

    return edit


def test_s5fix5_common_scoring_pieces_cap_schema_1_0_and_float64_1_1(
    made: dict[str, Case], tmp_path: Path
) -> None:
    """Tier-1 common binding (every bundle, either schema, any precision): 1 <= scoring_pieces <=
    the frozen maximum of the document's schema version. Digests recomputed; ``load`` fails naming
    ``effective.scoring_pieces`` for the schema-1.0 golden fixture edited to 4 097 and 10^9 and for
    a schema-1.1 float64 transport bundle (beamlets, no influence) edited to 4 097."""
    g10 = _assemble(GOLDEN10, tmp_path / "g10")
    assert load(g10).doc["schema_version"] == "1.0"
    for n, bad in enumerate((4097, 10**9, 0)):
        with pytest.raises(ResultFormatError, match="effective.scoring_pieces"):
            load(mutate(g10, tmp_path / f"g10bad{n}", _set_pieces(bad)))
    b11, loaded = made["tinyc"].bundle, made["tinyc"].loaded  # beamlets, influence=None
    assert loaded.doc["schema_version"] == "1.2" and loaded.doc["run"]["precision"] == "float64"
    assert loaded.doc["kind"] != "influence"
    with pytest.raises(ResultFormatError, match="effective.scoring_pieces"):
        load(mutate(b11, tmp_path / "b11bad", _set_pieces(4097)))


def _grid_resid(doc: dict[str, Any]) -> float:
    """Grid-level energy identity residual of grid 0, relative to max(1, grid_total):
    |in_grid + quantization + outside - (step_deposit + cutoff + nuclear_local)|."""
    eb = doc["accounting"]["energy_balance"]
    total = (
        eb["step_deposit_mev"]
        + eb["cutoff_mev"]
        + eb.get("nuclear_mev", {}).get("nuclear_local", 0.0)
    )
    quant = eb["quantization_mev"][0] if eb["quantization_mev"] else 0.0
    got = eb["in_grid_mev"][0] + quant + eb["outside_mev"][0]
    return float(abs(got - total) / max(1.0, abs(total)))


def _shift_in_grid(rel: float) -> Callable[[dict[str, np.ndarray[Any, Any]], dict[str, Any]], None]:
    """Break the grid-level identity of grid 0 by ``rel * max(1, grid_total)`` in the direction
    that increases |residual|. Every term of the identity is bound to an array at 1e-9 by the
    array tier (``in_grid_mev`` to the energy array, ``step_deposit_mev`` and ``outside_mev`` to
    the per-beamlet sums), so the shift is applied CONSISTENTLY to ``outside_mev[0]`` of the
    composite and to the ``beamlet__outside_mev[0, 0]`` array (digests recomputed): only the
    grid-level identity of ``_check_energy_structure`` can see it."""

    def edit(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        eb = d["accounting"]["energy_balance"]
        total = (
            eb["step_deposit_mev"]
            + eb["cutoff_mev"]
            + eb.get("nuclear_mev", {}).get("nuclear_local", 0.0)
        )
        quant = eb["quantization_mev"][0] if eb["quantization_mev"] else 0.0
        signed = eb["in_grid_mev"][0] + quant + eb["outside_mev"][0] - total
        delta = (1.0 if signed >= 0 else -1.0) * rel * max(1.0, abs(total))
        assert eb["outside_mev"][0] + delta >= 0.0 and a["beamlet__outside_mev"][0, 0] + delta >= 0
        eb["outside_mev"][0] += delta
        a["beamlet__outside_mev"][0, 0] += delta

    return edit


@pytest.mark.parametrize(
    "backend",
    [
        "warp-cpu",
        pytest.param(
            "warp-cuda",
            marks=pytest.mark.skipif(not config.cuda_available(), reason="no CUDA device"),
            id="cuda",
        ),
    ],
)
def test_s5fix4_high_crossing_float32_control(tmp_path: Path, backend: str) -> None:
    """CI ADVERSARIAL control (not a graded row): 200 MeV protons along (1, 1, 1)/sqrt(3) with
    max_step 60 mm on a 0.25 mm influence grid: n_p = 3 ceil(60 / 0.25) + 4 = 724 persisted and
    about 60 (|ux| + |uy| + |uz|) / 0.25 = 415 plane crossings per full-length leg (estimated from
    the step bound and the spacing; no per-step counter is exposed). 2 beamlets x 16 histories.
    The configuration (spacing, max_step, histories) was CHOSEN so that the grid-level energy
    identity residual measured on it exceeds 3 x 1e-9 (the pre-S5-fix-4 threshold), i.e. the
    relaxed float32 identity of ``_check_energy_structure`` is discriminated, while staying far
    below the formula bound. The same beams on a 30 mm grid (n_p = 7) are the scaling reference
    (printed, not asserted). Mutations (digests recomputed): a relative 5e-9 shift of
    the grid-level identity (``outside_mev[0]``, see ``_shift_in_grid``) loads (float32 tolerance);
    a shift of 2 x rtol fails naming the identity;
    the same shift on a float64 twin of the coarse configuration fails (1e-9 applies)."""
    c = 1.0 / 3.0**0.5
    pos = ((-5.0, -5.0), (-3.0, -5.0))
    fine = ScoringGrid((-5.0, -5.0, 0.0), (0.25, 0.25, 0.25), (80, 80, 120))
    coarse = ScoringGrid((-5.0, -5.0, 0.0), (30.0, 30.0, 30.0), (3, 3, 3))
    out = {}
    bundles = {}
    for name, grid, ms, n_want in (("fine", fine, 60.0, 724), ("coarse", coarse, 30.0, 7)):
        cfg = _f32_cfg(grid, ms, (c, c, c), 200.0, pos, 16, backend)
        loaded = roundtrip(Simulation(cfg).run(), tmp_path / name)
        assert loaded.doc["run"]["backend"] == backend  # the LOADED bundle, not the request
        dev = loaded.doc["run"]["device"]
        assert ("cuda" in dev.lower()) == (backend == "warp-cuda"), dev
        print(f"A9-PERSISTED {name} backend={loaded.doc['run']['backend']} device={dev!r}")
        n_p = loaded.doc["effective"]["scoring_pieces"]
        assert n_p == n_want
        resid, tol = _resid_max(loaded), _tol(loaded)
        print(f"S5fix5 {name}: n_p={n_p} beamlet residual max {resid:.3e} tolerance {tol:.3e}")
        assert resid < tol
        out[name] = resid
        bundles[name] = loaded
    fl = bundles["fine"]
    rtol = _tol(fl)
    g = _grid_resid(fl.doc)
    print(f"S5fix5 grid-level residual {g:.3e}: > 3e-9 by x{g / 1e-9:.2f}; "
          f"below rtol_f32(n_p) {rtol:.3e} by x{rtol / g:.3g}")  # fmt: skip
    assert g > 3e-9  # exceeds the pre-S5-fix-4 threshold (1e-9) by a factor of at least 3
    assert g < rtol / 10.0
    fine_b = tmp_path / "fine"
    # +5e-9: the float32 tolerance applies, the bundle still loads
    load(mutate(fine_b, tmp_path / "m_pass", _shift_in_grid(5e-9)))
    with pytest.raises(ResultFormatError, match="in_grid \\+ quantization \\+ outside"):
        load(mutate(fine_b, tmp_path / "m_fail", _shift_in_grid(2.0 * rtol)))
    # float64 twin of the coarse configuration: the 1e-9 tolerance applies
    base = _f32_cfg(coarse, 30.0, (c, c, c), 200.0, pos, 16)  # warp-cpu: the 1e-9 twin is CPU
    cfg64 = dataclasses.replace(
        base, influence=None, run=dataclasses.replace(base.run, precision="float64")
    )  # no influence: the per-beamlet INF-7 (1e-12) is not what this control exercises
    twin = roundtrip(Simulation(cfg64).run(), tmp_path / "twin")
    assert twin.doc["run"]["precision"] == "float64"
    print(f"S5fix5 float64 twin grid-level residual {_grid_resid(twin.doc):.3e}")
    with pytest.raises(ResultFormatError, match="in_grid \\+ quantization \\+ outside"):
        load(mutate(tmp_path / "twin", tmp_path / "m_twin", _shift_in_grid(5e-9)))
    ratio = out["fine"] / out["coarse"] if out["coarse"] > 0 else float("inf")
    print(f"S5fix5 beamlet residual ratio fine(n_p=724) / coarse(n_p=7): {ratio:.3g}")


def _shift_outside_1_0(
    rel: float,
) -> Callable[[dict[str, np.ndarray[Any, Any]], dict[str, Any]], None]:
    """Schema-1.0 twin of ``_shift_in_grid``: a pencil bundle has no per-beamlet arrays, so the
    grid-level identity of grid 0 is broken through the composite ``outside_mev[0]`` alone."""

    def edit(a: dict[str, np.ndarray[Any, Any]], d: dict[str, Any]) -> None:
        eb = d["accounting"]["energy_balance"]
        total = eb["step_deposit_mev"] + eb["cutoff_mev"]
        quant = eb["quantization_mev"][0] if eb["quantization_mev"] else 0.0
        signed = eb["in_grid_mev"][0] + quant + eb["outside_mev"][0] - total
        delta = (1.0 if signed >= 0 else -1.0) * rel * max(1.0, abs(total))
        assert eb["outside_mev"][0] + delta >= 0.0
        eb["outside_mev"][0] += delta

    return edit


def test_s6afix1_schema_1_0_float32_keeps_the_frozen_1e_9(tmp_path: Path) -> None:
    """Version stability (Codex REVIEW-3ba84f81): the float32 relaxation of the grid-level
    identity is a schema-1.1 rule; a schema-1.0 bundle (every pencil run) keeps the frozen 1e-9
    for every precision. Since S6a fix 2 the writer emits 1.1, so the 1.0 document is built by
    rewriting ``schema_version`` (digests recomputed). Control: a warp-cpu float32 PENCIL run
    (200 MeV, the default max_step 1 mm, n_p = 7; measured residual about 1e-10) rewritten to
    1.0 loads; the same bundle with the
    identity shifted by a relative 5e-9 (digests recomputed) FAILS ``load`` naming the identity,
    although 5e-9 is far below rtol_f32(7) (which would admit it under the schema-1.1 rule).
    The historical limitation (decision 0045: 1.44e-9 at max_step 30 mm / 16 histories) is
    tested by ``test_s6afix2_float32_pencil_few_steps_round_trips_as_1_1``."""
    c = 1.0 / 3.0**0.5
    coarse = ScoringGrid((-5.0, -5.0, 0.0), (30.0, 30.0, 30.0), (3, 3, 3))
    base = _f32_cfg(coarse, 1.0, (c, c, c), 200.0, ((-5.0, -5.0),), 16)  # the default step bound
    assert isinstance(base.source, BeamletSet)
    pencil = PencilBeamSource(base.source.projectile, (-5.0, -5.0, 0.0), (c, c, c), 200.0)
    cfg = dataclasses.replace(
        base, source=pencil, influence=None,
        run=dataclasses.replace(base.run, n_histories=16),  # a pencil source needs it explicit
    )  # fmt: skip
    roundtrip(Simulation(cfg).run(), tmp_path / "p11")
    assert (
        load(tmp_path / "p11").doc["schema_version"] == "1.2"
    )  # what the writer emits [2026-12-01, V3-009 S5a: schema 1.2]
    mutate(tmp_path / "p11", tmp_path / "p10", lambda a, d: d.update(schema_version="1.0"))
    loaded = load(tmp_path / "p10")  # the rewritten 1.0 document loads at ~1e-10
    assert loaded.doc["schema_version"] == "1.0"
    assert loaded.doc["run"]["precision"] == "float32"
    n_p = loaded.doc["effective"]["scoring_pieces"]
    assert 5e-9 < frozen11.rtol_inf7("float32", n_p)  # the 1.1 rule would admit the shift
    print(f"S6afix1 schema-1.0 float32 grid-level residual {_grid_resid(loaded.doc):.3e}")
    with pytest.raises(ResultFormatError, match="in_grid \\+ quantization \\+ outside"):
        load(mutate(tmp_path / "p10", tmp_path / "p10_shift", _shift_outside_1_0(5e-9)))


def _pencil_f32_few_steps() -> Any:
    """The documented failing 1.0 configuration: 200 MeV, max_step 30 mm, 16 histories."""
    c = 1.0 / 3.0**0.5
    coarse = ScoringGrid((-5.0, -5.0, 0.0), (30.0, 30.0, 30.0), (3, 3, 3))
    base = _f32_cfg(coarse, 30.0, (c, c, c), 200.0, ((-5.0, -5.0),), 16)
    assert isinstance(base.source, BeamletSet)
    pencil = PencilBeamSource(base.source.projectile, (-5.0, -5.0, 0.0), (c, c, c), 200.0)
    return dataclasses.replace(
        base, source=pencil, influence=None, run=dataclasses.replace(base.run, n_histories=16)
    )


def test_s6afix2_float32_pencil_few_steps_round_trips_as_1_1(tmp_path: Path) -> None:
    """Codex REVIEW-ae1b5d8f: the writer emits schema 1.1 for every run, so the supported float32
    pencil configuration whose grid-level residual exceeds 1e-9 (about 1.44e-9) round-trips
    (save, load, verify_effective); the same bundle rewritten to 1.0 fails the frozen 1e-9."""
    loaded = roundtrip(Simulation(_pencil_f32_few_steps()).run(), tmp_path / "p")
    doc = loaded.doc
    assert (
        doc["schema_version"] == "1.2" and doc["kind"] == "transport"
    )  # [2026-12-01, V3-009 S5a: schema 1.2]
    assert "beamlets" not in doc and "influence" not in doc
    assert not [n for n in loaded.arrays if n.startswith(("beamlet__", "influence__"))]
    resid = _grid_resid(doc)
    print(f"S6afix2 float32 pencil grid-level residual {resid:.3e}")
    assert resid > 1e-9  # discriminating: the frozen 1.0 rule would refuse this bundle
    rep = results.verify_effective(loaded)
    assert rep.ok, rep.differences
    mutate(tmp_path / "p", tmp_path / "p10", lambda a, d: d.update(schema_version="1.0"))
    with pytest.raises(ResultFormatError, match="in_grid \\+ quantization \\+ outside"):
        load(tmp_path / "p10")


def test_s6afix2_pencil_1_1_refusals(tmp_path: Path) -> None:
    """A 1.1 pencil document admits kind transport and none of the optional blocks / arrays."""
    cfg = _pencil_f32_few_steps()
    roundtrip(Simulation(cfg).run(), tmp_path / "p")
    with pytest.raises(ResultFormatError, match="beamlets"):
        load(mutate_doc(tmp_path / "p", tmp_path / "a", lambda d: d.update(beamlets={"j": 1})))
    with pytest.raises(ResultFormatError, match="influence"):
        load(mutate_doc(tmp_path / "p", tmp_path / "b", lambda d: d.update(influence={"g": 1})))
    with pytest.raises(ResultFormatError, match="requires a beamlet-set source"):
        load(mutate_doc(tmp_path / "p", tmp_path / "c", lambda d: d.update(kind="influence")))

    def add_array(d: dict[str, Any]) -> None:
        d["arrays"].append({**d["arrays"][0], "name": "influence__x"})

    with pytest.raises(ResultFormatError, match="influence__x"):
        load(mutate_doc(tmp_path / "p", tmp_path / "d", add_array))


@pytest.mark.skipif(
    os.environ.get("IONMC_LV_TIER") != "1", reason="LV tier: set IONMC_LV_TIER=1 (about 15 s)"
)
def test_a9_float32_closure_residuals_within_bound(tmp_path: Path) -> None:
    """LV tier: the five float32 configurations of Amendment A-9 on warp-cpu (PER-10 J = 4 096;
    R-INF; R-INF-Z; 1 mm on-axis; 1 mm tilted (0.6, 0, 0.8)): every per-beamlet closure residual
    is at most the formula bound for the bundle's own scoring_pieces. The maxima are printed."""

    def f32(c: Any) -> Any:
        return dataclasses.replace(
            c, run=dataclasses.replace(c.run, backend="warp-cpu", precision="float32")
        )

    fine = ScoringGrid((-12.0, -12.0, 0.0), (1.0, 1.0, 1.0), (24, 24, 60))
    axis = f32(inf7.make_cfg((100,) * 4, grid=fine))
    tilt_src = BeamletSet(
        axis.source.projectile,
        tuple(dataclasses.replace(b, direction=(0.6, 0.0, 0.8)) for b in axis.source.beamlets),
    )
    cases = {
        "PER-10 J=4096": _per10_cfg(frozen11.MAX_BEAMLETS, "float32"),
        "R-INF": f32(_cfg((100,) * 4, weights=(1.5, 0.0, 2.0, 0.5))),
        "R-INF-Z": f32(_cfg((100, 100), pos=((-20.0, 0.0), (10.0, 0.0)), grid=GRID_ZS,
                            sigma_lat=0.0)),
        "1mm axis": axis,
        "1mm tilted": dataclasses.replace(axis, source=tilt_src),
    }  # fmt: skip
    for name, cfg in cases.items():
        loaded = roundtrip(Simulation(cfg).run(), tmp_path / name.replace(" ", "_"))
        a = loaded.arrays
        dep = a["beamlet__deposited_mev"]
        closure = a["beamlet__in_grid_mev"] + a["beamlet__outside_mev"][:, 0]
        closure = closure + a["beamlet__quantization_mev"][:, 0]
        resid = np.abs(closure - dep) / np.maximum(1.0, dep)
        n_p = loaded.doc["effective"]["scoring_pieces"]
        print(f"A-9 {name}: n_p={n_p} residual min/median/max "
              f"{resid.min():.2e}/{np.median(resid):.2e}/{resid.max():.2e} "
              f"bound {_tol(loaded):.2e}")  # fmt: skip
        assert float(resid.max()) <= _tol(loaded), name


def test_s6afix2_writer_option_schema_1_0(tmp_path: Path) -> None:
    """The writer option ``schema_version``: "1.0" only for a float64 pencil run (loads as 1.0,
    kind transport); float32, beamlet-set and unknown versions are refused before any write."""
    f64 = dataclasses.replace(
        _pencil_f32_few_steps(), run=dataclasses.replace(_pencil_f32_few_steps().run,
                                                         precision="float64")
    )  # fmt: skip
    save(Simulation(f64).run(), tmp_path / "a", schema_version="1.0")
    doc = load(tmp_path / "a").doc
    assert doc["schema_version"] == "1.0" and doc["kind"] == "transport"
    res32 = Simulation(_pencil_f32_few_steps()).run()
    with pytest.raises(UnsupportedCombinationError, match="float32"):
        save(res32, tmp_path / "b", schema_version="1.0")
    with pytest.raises(UnsupportedCombinationError, match="beamlet"):
        save(Simulation(inf7.make_cfg((4, 4))).run(), tmp_path / "c", schema_version="1.0")
    # V3-009 S5a: "1.2" -> "1.3" (plan v3-009 REG-3; dated note in plan v3-006/v3-007)
    with pytest.raises(UnsupportedCombinationError, match="1.3"):
        save(res32, tmp_path / "d", schema_version="1.3")
    assert not any((tmp_path / n).exists() for n in "bcd")

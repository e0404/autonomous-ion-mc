"""Unit tests of the ``inf7`` evidence driver of plan v3-007 (step S8): the case table and seeds,
the summary binding, the pointer-diff allowed list, the coverage and scaling statistics on
synthetic data (power control, INCONCLUSIVE path), zero-skip parsing, RESULT lines and absolute
paths. Tiny runs only; not evidence. Not a clinical claim."""

from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "validation" / "scripts" / "influence"
sys.path.insert(0, str(SCRIPTS))
import inf7_cases as cases  # noqa: E402
import inf7_run as drv  # noqa: E402

# ---- case table and seeds ----


def test_seed_family_and_every_planned_seed_is_drawn_once() -> None:
    assert cases.INF7_BASE == 20800000
    seeds = [cases.seed_of(r, k) for r, k in cases.planned_draws()]
    assert len(seeds) == len(set(seeds)) == len(cases.planned_draws())
    assert all(20800000 <= s <= 20804999 for s in seeds)
    assert cases.seed_of(3, 7) == 20800000 + 300 + 7
    for r, k in ((50, 0), (0, 100), (-1, 0), (0, -1)):
        with pytest.raises(ValueError):
            cases.seed_of(r, k)
    assert set(cases.SAME_SEED_TWINS) <= set(cases.planned_draws())  # the one declared reuse


def test_r_assignments_and_perf_modes() -> None:
    assert [(c.backend, c.precision) for c in map(cases.CASES.get, range(4))] == [
        ("python", "float64"), ("warp-cpu", "float64"), ("warp-cpu", "float32"),
        ("warp-cuda", "float32"),
    ]  # fmt: skip
    assert cases.CASES[5].backend == "warp-cuda" and cases.CASES[4].backend == "warp-cpu"
    assert cases.CASES[8].projectile == "carbon12" and cases.CASES[7].nuclear
    assert cases.perf_decode(cases.perf_k(2, 4)) == (2, 4)
    assert {cases.PERF_MODES[m][1] for m in (2, 3, 4)} == {2, 10, 40}
    assert {cases.PERF_MODES[m][0] for m in (0, 5, 6)} == {100, 1, 10}
    assert cases.PERF_MODES[1][2] == 1
    with pytest.raises(ValueError):
        cases.perf_k(3, 0)
    assert cases.default_nj(6, 0) == 4000 and cases.default_nj(6, 1) == 16000
    assert len(cases.beamlet_rows(9, 10, 10)) == 10 and len(cases.beamlet_rows(4, 10)) == 16


def test_templates_equal_the_generator_and_load(tmp_path: Path) -> None:
    from ionmc import configio

    for r in cases.CASES:
        assert cases.template_path(r).read_text(encoding="utf-8") == cases.render(r, 0)
        assert cases.template_path(r).read_text(encoding="utf-8").endswith("\n")
        if r == 7:  # needs the cache's nuclear table id
            continue
        p = cases.write_config(r, 0, tmp_path / f"c{r}", tmp_path)
        cfg, manifest = configio.load_toml(p)
        assert cfg.run.seed == cases.seed_of(r, 0)
        if r == 10:
            assert any(e.role == "spots" for e in manifest.files)  # the file form
    assert "@TABLE_ID@" in cases.render(7, 0)
    assert 'nuclear_table_id = "abc"' in cases.render(7, 0, table_id="abc")


# ---- statistics on synthetic data ----


class FakeMatrix:
    """The attributes of ``InfluenceMatrix`` that the statistics read."""

    def __init__(self, mu: np.ndarray, rng: Any, b: int, *, se_scale: float = 1.0,
                 sigma_rel: float = 0.3, sigma_scale: float = 1.0) -> None:  # fmt: skip
        j, n = mu.shape
        self.n_beamlets, self.n_batches = j, b
        self.indptr = np.arange(0, (j + 1) * n, n)
        self.voxel = np.tile(np.arange(n), j)
        batch = mu[None] + sigma_rel * sigma_scale * mu[None] * rng.standard_normal((b, j, n))
        self.energy_mev = batch.mean(axis=0).ravel()
        self.energy_std_mev = se_scale * (batch.std(axis=0, ddof=1) / math.sqrt(b)).ravel()
        self.n_nonzero_batches = np.full(j * n, b)
        self.defined = np.ones(j * n, dtype=bool)

    def column(self, j: int) -> slice:
        return slice(int(self.indptr[j]), int(self.indptr[j + 1]))


def _trio(se_scale: float = 1.0, sigma_scale: tuple[float, float] = (1.0, 1.0)) -> Any:
    rng = np.random.default_rng(5)
    b, j, n = 20, 16, 60
    mu = 10.0 + rng.random((j, n))
    pilot = FakeMatrix(mu, rng, b, sigma_rel=0.1)
    a = FakeMatrix(mu, rng, b, se_scale=se_scale, sigma_scale=sigma_scale[0], sigma_rel=0.1)
    c = FakeMatrix(mu, rng, b, se_scale=se_scale, sigma_scale=sigma_scale[1], sigma_rel=0.1)
    return pilot, a, c


def test_student_reference_probability() -> None:
    for level in (1.0, 2.0):
        assert drv.student_central_probability(level, 2) == pytest.approx(
            level / math.sqrt(level**2 + 2), abs=1e-7
        )
    assert drv.student_central_probability(1.0, 10**6) == pytest.approx(
        math.erf(1 / math.sqrt(2)), abs=1e-4
    )  # noqa: E501


def test_coverage_passes_and_the_power_control_fails() -> None:
    rec = drv.coverage_stats(*_trio())
    assert rec["verdict"] == "PASS", rec
    assert rec["nu"] == 38 and rec["J_used"] == 16 and rec["excluded_beamlets"] == []
    assert rec["criterion"]["pass"] and not rec["power_control"]["pass"]
    assert rec["power_control"]["scale"] == 0.8


def test_coverage_fails_on_underestimated_errors_and_is_inconclusive_without_power() -> None:
    assert drv.coverage_stats(*_trio(se_scale=0.5))["verdict"] == "FAIL"
    # a margin so wide that even the 0.8-scaled errors satisfy the criterion: no power
    assert drv.coverage_stats(*_trio(), margin=0.9)["verdict"] == "INCONCLUSIVE"


def test_coverage_excludes_beamlets_without_pilot_entries() -> None:
    pilot, a, b = _trio()
    pilot.n_nonzero_batches[pilot.column(3)] = 5  # no entry of beamlet 3 has n_nonzero = B
    rec = drv.coverage_stats(pilot, a, b)
    assert rec["excluded_beamlets"] == [3] and rec["J_used"] == 15


def test_scaling_statistic() -> None:
    pilot, a, b = _trio()
    b.energy_std_mev = 0.5 * a.energy_std_mev
    rec = drv.scaling_stats(pilot, a, b)
    assert rec["verdict"] == "PASS" and rec["median_ratio"] == pytest.approx(0.5)
    b.energy_std_mev = a.energy_std_mev
    assert drv.scaling_stats(pilot, a, b)["verdict"] == "FAIL"


def _facts(energy: list[float], se: list[float]) -> dict[str, Any]:
    return {"influence_facts": {"beamlet_in_grid": {"energy_mev": energy, "se_mev": se}}}


def test_par_energy_z() -> None:
    ok = drv.par_energy(_facts([1.0, 2.0], [0.1, 0.1]), _facts([1.1, 1.9], [0.1, 0.1]))
    assert ok["verdict"] == "PASS" and ok["max_abs_z"] == pytest.approx(0.1 / math.hypot(0.1, 0.1))
    bad = drv.par_energy(_facts([1.0], [0.1]), _facts([2.0], [0.1]))
    assert bad["verdict"] == "FAIL" and bad["z_max"] == 4.0
    assert drv.par_energy(_facts([1.0], [0.0]), _facts([1.0], [0.0]))["verdict"] == "FAIL"


def test_compare_identity_and_allowed_pointers() -> None:
    sm = [{"r_index": r, "k": 0, "result_json_sha256": str(r), "backend": b, "precision": p}
          for r, (b, p) in drv.CLI5_CASES.items()]  # fmt: skip
    assert drv.compare_identity_failures(sm, "hr") == []
    assert drv.compare_identity_failures(sm[:3], "lv") == []
    assert drv.compare_identity_failures(sm[:3], "hr")  # CUDA case missing
    assert drv.compare_identity_failures(sm, "x")
    allowed = lambda p: any(a.match(p) for a in drv._ALLOWED)  # noqa: E731
    assert allowed("/run/backend") and allowed("/influence/arrays/0/sha256")
    assert not allowed("/requested/source/beamlets/0/kinetic_energy_mev")
    assert not allowed("/influence/shape/0")
    d = drv.compare_docs([{"effective_extra": {"resolutions": []}, "a": 1},
                          {"effective_extra": {"resolutions": []}, "a": 2}])  # fmt: skip
    assert d["verdict"] == "FAIL" and d["pairs"][0]["not_allowed"] == ["/a"]


def test_zero_skip_parsing_and_result_line(capsys: pytest.CaptureFixture[str]) -> None:
    ok = "...\n==== 12 passed, 1 deselected in 3.21s ====\n"
    sk = "...\n==== 12 passed, 2 skipped in 3.21s ====\n"
    assert drv.o6.pytest_ok(0, drv.o6.parse_pytest_summary(ok))
    assert not drv.o6.pytest_ok(0, drv.o6.parse_pytest_summary(sk))
    assert not drv.o6.pytest_ok(1, drv.o6.parse_pytest_summary(ok))
    assert not drv.o6.pytest_ok(0, drv.o6.parse_pytest_summary("no summary"))
    drv.o6._result("PAR-1", True, Path("x.json"))
    assert re.fullmatch(r"RESULT PAR-1 PASS x\.json\n", capsys.readouterr().out)


# ---- a tiny real run: summary binding, reproduction, clean process ----


@pytest.fixture(scope="module")
def tiny(tmp_path_factory: pytest.TempPathFactory) -> Path:
    out = tmp_path_factory.mktemp("inf7")
    cache = Path(os.environ.get("IONMC_CACHE_DIR", str(out / "cache")))
    return drv.run_case(8, 0, out, cache, backend="python", precision="float64", nj=8, nb=4)


def test_summary_binding_and_library_tolerance(tiny: Path) -> None:
    from ionmc._result_schema_1_1 import rtol_inf7

    sm = json.loads(tiny.read_text(encoding="utf-8"))
    assert sm["exit_codes"] == {"run": 0, "verify": 0, "report_check": 0}
    f = sm["influence_facts"]
    assert f["closure_rtol"] == rtol_inf7("float64", f["scoring_pieces"]) == 1e-12
    assert f["kept_plus_discarded_vs_in_grid_max_rel"] <= f["closure_rtol"]
    assert sm["seed"] == cases.seed_of(8, 0) and sm["code"]["source"]
    bundle = drv.o6._bundle_of(tiny)
    assert drv.summary_binding_failures(sm, bundle) == []
    assert drv.summary_binding_failures({**sm, "seed": 1}, bundle)
    assert drv.summary_binding_failures(
        {**sm, "influence_facts": {**f, "nnz": f["nnz"] + 1}}, bundle
    )  # noqa: E501
    assert drv.summary_binding_failures(
        {**sm, "exit_codes": {**sm["exit_codes"], "run": 1}}, bundle
    )  # noqa: E501
    assert "/home/" not in tiny.read_text(encoding="utf-8")


def test_reproduce_and_clean_process_with_absolute_bundle(tiny: Path) -> None:
    bundle = drv.o6._bundle_of(tiny)
    rep = drv.cmd_reproduce(bundle, tiny.parent / "repro", tiny.parent / "cache")
    assert json.loads(rep.read_text(encoding="utf-8"))["verdict"] == "PASS"
    cp = drv.cmd_clean_process(bundle)
    rec = json.loads(cp.read_text(encoding="utf-8"))
    assert rec["verdict"] == "PASS" and rec["child_sha256"] == [rec["canonical_sha256"]]


def test_mem1_child_on_warp_cpu(tmp_path: Path) -> None:
    cache = Path(os.environ.get("IONMC_CACHE_DIR", str(tmp_path)))
    assert drv._mem1_child("warp-cpu", tmp_path / "mem1.json", cache) == 0
    rec = json.loads((tmp_path / "mem1.json").read_text(encoding="utf-8"))
    assert rec["verdict"] == "PASS" and [g["g"] for g in rec["groups"]] == [1, 2, 4]


def test_mem1_child_argv_is_absolute_and_runs_from_the_out_cwd(tmp_path: Path) -> None:
    """HR part-2 path bug of RUN-20261128T215257Z-ddd3488c: the child runs with the out directory
    as cwd, so a relative --out resolved twice. The argv now carries absolute paths and the record
    is written where the parent expects it, also for a RELATIVE out from another cwd."""
    out = tmp_path / "inf7-hr"
    out.mkdir()
    cache = Path(os.environ.get("IONMC_CACHE_DIR", str(tmp_path)))
    mem, argv = drv.mem1_child_argv(out, cache, "warp-cpu")
    assert mem.is_absolute() and Path(argv[argv.index("--out") + 1]).is_absolute()
    assert Path(argv[argv.index("--cache-dir") + 1]).is_absolute()
    # the same call with a relative out (as the host driver passes it) from a different cwd
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        mem2, argv2 = drv.mem1_child_argv(Path("inf7-hr"), cache, "warp-cpu")
    finally:
        os.chdir(cwd)
    assert mem2 == mem and argv2[argv2.index("--out") + 1] == str(mem)
    code, _ = subprocess.run(argv2, cwd=out, capture_output=True, text=True).returncode, None
    assert code == 0, "mem1 child failed"
    rec = json.loads(mem.read_text(encoding="utf-8"))
    assert rec["verdict"] == "PASS" and rec["backend"] == "warp-cpu"


# ---- S8 fix 1: sparse pointers, PAR-3 quanta, PERF metrics, host fail-closed, A9 persisted ----


def _doc(nnz: int, n_vox: int = 7) -> dict[str, Any]:
    arrays = [{"name": "beamlet__histories", "shape": [2]},
              {"name": "influence__voxel", "shape": [nnz]},
              {"name": "influence__indptr", "shape": [3]},
              {"name": "influence__batch_energy_mev", "shape": [4, nnz]}]  # fmt: skip
    return {"influence": {"nnz": nnz, "n_voxels": n_vox}, "arrays": arrays,
            "effective_extra": {"resolutions": []}}  # fmt: skip


def test_cli5_sparse_pointers_are_explicit_and_nothing_else_is_allowed() -> None:
    a, b = _doc(10), _doc(12)
    sp = drv.sparse_pointers([a, b])
    assert sp == ["/arrays/1/shape/0", "/arrays/3/shape/1", "/influence/nnz"]
    d = drv.compare_docs([a, b])
    assert d["verdict"] == "PASS" and d["allowed_sparse_pointers"] == sp
    assert d["pairs"][0]["allowed_sparse"] == sp and d["pairs"][0]["not_allowed"] == []
    c = _doc(12)
    c["arrays"][0]["shape"] = [3]  # a non-influence array shape is NOT allowed to differ
    assert drv.compare_docs([a, c])["pairs"][0]["not_allowed"] == ["/arrays/0/shape/0"]
    e = _doc(12)
    e["arrays"][2]["shape"] = [4]  # the indptr (not nnz-sized) is not allowed to differ
    assert drv.compare_docs([a, e])["pairs"][0]["not_allowed"] == ["/arrays/2/shape/0"]


class _M:
    """A synthetic persisted influence matrix: columns, voxels, per-primary batch energies."""

    def __init__(self, cols: list[tuple[list[int], list[list[int]]]], hpb: int, b: int) -> None:
        from ionmc.transport.tally import QUANTUM_MEV

        self.n_beamlets, self.n_batches = len(cols), b
        self.histories_per_beamlet = np.full(len(cols), hpb * b, dtype=np.int64)
        self.indptr = np.cumsum([0] + [len(v) for v, _ in cols])
        self.voxel = np.array([x for v, _ in cols for x in v], dtype=np.int64)
        q = np.concatenate([np.array(qs, dtype=np.int64).reshape(b, -1) for _, qs in cols], axis=1)
        self.batch_energy_mev = q * QUANTUM_MEV / hpb

    def column(self, j: int) -> slice:
        return slice(int(self.indptr[j]), int(self.indptr[j + 1]))


def test_par3_integer_quanta_reconstruction_and_union_comparison() -> None:
    a = _M([([1, 3], [[5, 7], [6, 8]])], hpb=4, b=2)
    b = _M([([1, 2], [[5, 9], [6, 9]])], hpb=4, b=2)  # voxel 1 equal, 2 only b, 3 only a
    v, q = drv.persisted_quanta(a, 0)
    assert list(v) == [1, 3] and q.tolist() == [[5, 7], [6, 8]]  # exact int64 round trip
    r = drv.par3_quanta_compare(a, b)
    assert r["cells"] == 6 and r["equal_int64_cells"] == 2  # voxel 1 in both batches
    assert r["max_abs_delta_quanta"] == 9 and r["fraction_equal"] == pytest.approx(2 / 6)
    assert r["beamlets"][0]["only_a"] == 1 and r["beamlets"][0]["only_b"] == 1
    same = drv.par3_quanta_compare(a, a)
    assert same["fraction_equal"] == 1.0 and same["max_abs_delta_quanta"] == 0
    a.batch_energy_mev = None
    assert drv.par3_quanta_compare(a, b)["verdict"] == "not computable"


def _perf_child_doc(kernel: float | None = 4.0) -> dict[str, float | str | None]:
    return {"wall_seconds": 10.0, "transport_seconds": 6.0, "save_seconds": 0.5,
            "assembly_seconds": 0.5, "compile_seconds": 0.25,
            "gpu_kernel_seconds": kernel,
            "kernel_timing_method": "cuda-events"}  # fmt: skip


def _perf_rec(**over: object) -> dict[str, object]:
    meas = {"host_peak_mib": 500.0, "gpu_peak_mib": 900, "wall_s": 10.0}
    cold = {"wall_s": 30.0, "child": {"compile_seconds": 20.0}}
    m = drv.perf_metrics(_perf_child_doc(), meas, cold, 1_000_000, 4096)
    rec: dict[str, object] = {"exit_code": 0, "cold_exit_code": 0, "bundle_verified": True,
                              "metrics": m}  # fmt: skip
    rec.update(over)
    return rec


def test_perf_metrics_cover_performance_json_and_never_guess() -> None:
    import json as _json

    want = _json.loads((SCRIPTS.parents[2] / "experiment/v3/performance.json").read_text())
    meas = {"host_peak_mib": 500.0, "gpu_peak_mib": None, "wall_s": 10.0}
    cold = {"wall_s": 30.0, "child": {"compile_seconds": 20.0}}
    m = drv.perf_metrics(_perf_child_doc(), meas, cold, 1_000_000, 4096)
    assert set(want["metrics"]) <= set(m)
    assert m["histories_per_second"] == 1_000_000 / 10.0 and m["host_seconds"] == 6.0
    assert m["gpu_kernel_seconds"] == 4.0 and m["save_seconds"] == 0.5
    assert m["compilation_seconds"] == 20.0 and m["compilation_seconds_warm"] == 0.25
    assert m["cold_start_seconds"] == 30.0 and m["bundle_bytes"] == 4096
    nulls = {k for k, v in m.items() if v is None}
    assert nulls == {"gpu_peak_mib"} and nulls <= set(m["null_reasons"])
    assert set(drv.REQUIRED_METRICS) <= set(m["definitions"]) | {"bundle_bytes"}
    nk = drv.perf_metrics(_perf_child_doc(None), meas, None, 1_000_000, 4096)
    nulls = {k for k, v in nk.items() if v is None}
    assert {"gpu_kernel_seconds", "host_seconds", "cold_start_seconds",
            "compilation_seconds"} <= nulls  # fmt: skip
    assert nulls <= set(nk["null_reasons"])  # every null carries its reason


def test_perf_wall_metrics_use_the_external_process_wall() -> None:
    child = {**_perf_child_doc(), "wall_seconds": 8.0}  # internal wall < external wall
    meas = {"host_peak_mib": 500.0, "gpu_peak_mib": 900, "wall_s": 12.5}
    m = drv.perf_metrics(child, meas, None, 1_000_000, 4096)
    assert m["wall_seconds"] == 12.5 and m["child_internal_wall_seconds"] == 8.0
    assert m["histories_per_second"] == 1_000_000 / 12.5
    assert m["transport_histories_per_second"] == 1_000_000 / 6.0
    assert m["host_seconds"] == 12.5 - 4.0


def test_perf_missing_requires_cuda_event_kernel_timing() -> None:
    rec = _perf_rec()
    rec["metrics"] = {**rec["metrics"], "kernel_timing_method": "cpu-synchronized-wall"}  # type: ignore[dict-item]
    assert len(drv.perf_missing(rec)) == 1 and "cuda-events" in drv.perf_missing(rec)[0]


@pytest.mark.parametrize("prepopulated", [False, True])
def test_perf_cold_child_gets_a_unique_empty_cache_dir(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, prepopulated: bool
) -> None:
    seen: list[dict[str, object]] = []
    dirs: list[Path] = []
    real_mkdtemp = drv.tempfile.mkdtemp

    def mkdtemp(*a: object, **kw: object) -> str:
        d = real_mkdtemp(*a, **kw)
        dirs.append(Path(d))
        if prepopulated:
            (Path(d) / "stale.o").write_text("x")
        return d

    def child(argv: object, cwd: Path, log: Path, cache: Path, timeout: float,
              extra_env: dict[str, str] | None = None) -> dict[str, object]:  # fmt: skip
        env = extra_env or {}
        seen.append(env)
        cold = "WARP_CACHE_PATH" in env
        if cold:
            d = Path(env["WARP_CACHE_PATH"])
            assert d.is_dir() and d == dirs[-1] and list(d.iterdir()) == []
            (d / "kernel.cache").write_text("compiled")  # the "compile" happened there
        return {"code": 1, "wall_s": 1.0, "host_peak_mib": 1.0, "gpu_peak_mib": None,
                "gpu_baseline_mib": None}  # fmt: skip

    monkeypatch.setattr(drv, "tempfile", drv.tempfile)
    monkeypatch.setattr(drv.tempfile, "mkdtemp", mkdtemp)
    monkeypatch.setattr(drv, "_measured_child", child)
    (tmp_path / "logs").mkdir()
    p = drv.perf_case(0, tmp_path, tmp_path / "cache")
    rec = json.loads(p.read_text()) if p.is_file() else None
    cold_launched = any("WARP_CACHE_PATH" in e for e in seen)
    assert cold_launched is (not prepopulated)
    assert len(dirs) == 1 and not dirs[0].exists()  # removed afterwards
    if rec is not None:
        assert rec["cold_cache"]["entries_before"] == (1 if prepopulated else 0)
        assert rec["cold_cache"]["entries_after"] == 1
        assert rec["cold_exit_code"] != 0


def test_perf_missing_rules() -> None:
    assert drv.perf_missing(_perf_rec()) == []
    assert drv.perf_missing(_perf_rec(cold_exit_code=1)) == ["cold child failed"]
    assert drv.perf_missing(_perf_rec(bundle_verified=False)) == ["bundle not verified"]
    rec = _perf_rec()
    rec["metrics"] = {**rec["metrics"], "gpu_peak_mib": None}  # type: ignore[dict-item]
    assert drv.perf_missing(rec) == ["null metric gpu_peak_mib"]


def _fake_perf(tmp: Path, monkeypatch: pytest.MonkeyPatch, **over: object) -> None:
    def perf_case(k: int, out: Path, cache: Path, timeout: float = 0.0,
                  partial: bool = False) -> Path:  # fmt: skip
        rec = {**_perf_rec(**over), "partial": partial}
        rec["missing"] = drv.perf_missing(rec)
        p = out / f"perf-r9k{k}.json"
        p.write_text(json.dumps(rec))
        return p

    monkeypatch.setattr(drv, "_gpu_name", lambda: None)
    monkeypatch.setattr(drv, "perf_case", perf_case)


def _host3(tmp: Path, repeats: int, allow: bool = False) -> tuple[int, dict[str, object]]:
    code = 0
    try:
        drv.cmd_host(tmp, tmp / "c", "abc", "def", "3", repeats, allow)
    except SystemExit as exc:
        code = int(exc.code or 0)
    return code, json.loads((tmp / "host-summary-part3.json").read_text())


def test_host_part3_pass_partial_and_fail_rules(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _fake_perf(tmp_path, monkeypatch)
    (tmp_path / "a").mkdir()
    code, rec = _host3(tmp_path / "a", 3)
    assert code == 0 and rec["verdict"] == "PASS" and rec["partial"] is False
    (tmp_path / "b").mkdir()
    code, rec = _host3(tmp_path / "b", 2, allow=True)  # two repeats: recorded, never PASS
    assert code == 3 and rec["verdict"] == "PARTIAL" and rec["partial"] is True
    for tag, over in (("c", {"cold_exit_code": 1}), ("d", {"bundle_verified": False})):
        (tmp_path / tag).mkdir()
        _fake_perf(tmp_path, monkeypatch, **over)
        code, rec = _host3(tmp_path / tag, 3)
        assert code == 1 and rec["verdict"] == "FAIL" and rec["failures"]
    (tmp_path / "e").mkdir()
    null = _perf_rec()
    null["metrics"] = {**null["metrics"], "host_peak_mib": None}  # type: ignore[dict-item]
    _fake_perf(tmp_path, monkeypatch, metrics=null["metrics"])
    code, rec = _host3(tmp_path / "e", 3)
    assert code == 1 and rec["verdict"] == "FAIL"  # a null required metric fails


def test_a9_persisted_backend_is_parsed_from_the_test_output(tmp_path: Path) -> None:
    assert drv.a9_persisted(tmp_path) is None
    (tmp_path / "logs").mkdir()
    (tmp_path / "logs" / "pytest-A9_HR.log").write_text(
        "A9-PERSISTED fine backend=warp-cuda device='cuda:0'\n"
        "A9-PERSISTED coarse backend=warp-cuda device='cuda:0'\n"
    )
    assert drv.a9_persisted(tmp_path) == {"backend": "warp-cuda", "device": "cuda:0",
                                          "bundles": "2"}  # fmt: skip
    assert "high_crossing and cuda" in drv.HIGH_CROSSING and "-s" in drv.HIGH_CROSSING


def test_host_fails_closed_on_a_failed_row_and_refuses_bad_repeats(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(drv, "_gpu_name", lambda: None)
    monkeypatch.setattr(drv.o6, "_child", lambda *a, **k: (0, 0.0))
    monkeypatch.setattr(drv, "_pytest_row", lambda row, t, o, c: row != "REG-1-HR")  # injected
    with pytest.raises(SystemExit) as ei:
        drv.cmd_host(tmp_path, tmp_path / "c", "abc", "def", "2", 3)
    assert ei.value.code == 1
    rec = json.loads((tmp_path / "host-summary-part2.json").read_text())
    assert rec["verdict"] == "FAIL" and rec["expected_rows"] == list(drv.EXPECTED_PART2)
    assert set(rec["rows"]) == set(drv.EXPECTED_PART2)  # every expected row is listed
    assert (
        rec["rows"]["REG-1-HR"]["outcome"] == "FAIL"
        and rec["rows"]["MEM-1-HR"]["outcome"] == "PASS"
    )
    assert rec["rows"]["A9-HR"]["outcome"] == "FAIL"  # no persisted backend was printed
    assert "RESULT HOST-2 FAIL" in capsys.readouterr().out
    assert drv.host_outcome({"A": {"outcome": "PASS"}}, ["A", "B"]) == ["B: MISSING"]
    for repeats, allow in ((0, True), (-1, False), (2, False)):
        with pytest.raises(SystemExit):
            drv.cmd_host(tmp_path, tmp_path / "c", "abc", "def", "3", repeats, allow)
    assert len(drv.expected_part3(3)) == 3 * len(cases.PERF_MODES)

"""Unit tests of the ``inf7`` evidence driver of plan v3-007 (step S8): the case table and seeds,
the summary binding, the pointer-diff allowed list, the coverage and scaling statistics on
synthetic data (power control, INCONCLUSIVE path), zero-skip parsing, RESULT lines and absolute
paths. Tiny runs only; not evidence. Not a clinical claim."""

from __future__ import annotations

import json
import math
import os
import re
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

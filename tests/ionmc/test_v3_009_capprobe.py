"""V3-009 A-7(iii) cap probe: exact-cap override, choice rule, seed plan, readiness gate, binding.

Pure python (no transport run); the probe itself is a host job.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

_P = Path(__file__).resolve().parents[2] / "validation/scripts/nuclear/v3009_driver.py"
if "v3009_driver_capprobe" in sys.modules:
    D = sys.modules["v3009_driver_capprobe"]
else:
    _s = importlib.util.spec_from_file_location("v3009_driver_capprobe", _P)
    assert _s is not None and _s.loader is not None
    D = importlib.util.module_from_spec(_s)
    sys.modules["v3009_driver_capprobe"] = D
    _s.loader.exec_module(D)


def test_probe_override_refused_outside_capprobe() -> None:
    from ionmc.transport import reference

    with pytest.raises(SystemExit, match="capprobe"), D.forced_cap_override(6):
        pass
    # the engine carries the candidate cap; the sealed campaign-1 records are cap 3 (override)
    assert reference.ION_GENERATION_CAP == 6 and D.FROZEN_GENERATION_CAP == 3
    assert D.CAMPAIGN == 2
    with pytest.raises(SystemExit, match="capprobe"), D.forced_cap_override(3):
        pass  # the cap-3 override is refused on every campaign-2 path


def test_run_shard_refuses_a_nonfrozen_cap(monkeypatch: pytest.MonkeyPatch) -> None:
    from ionmc.transport import reference

    monkeypatch.setattr(D, "A7_FROZEN_CAP", 3)
    assert reference.ION_GENERATION_CAP == 6
    with pytest.raises(SystemExit, match="frozen"):
        D.run_shard({})


def test_override_sets_the_requested_candidate_and_restores(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from ionmc.transport import reference

    monkeypatch.setattr(D, "_CAPPROBE_ACTIVE", True)
    for cap in D.CAPPROBE_CHOICES:
        with D.forced_cap_override(cap):
            assert reference.ION_GENERATION_CAP == cap
        assert reference.ION_GENERATION_CAP == 6


def test_candidates_and_bound() -> None:
    from ionmc.transport.run import CONS5_BOUNDS

    assert D.CAPPROBE_CHOICES == (6,)
    assert D.CAPPROBE_BOUND == CONS5_BOUNDS["generation_cap_overflow"] == 1e-3
    assert D.CAPPROBE_POINT_MARGIN == 5e-4
    assert not hasattr(D, "CAPPROBE_CLT_Z")


def _hist(n: int, **counts: int) -> dict[int, int]:
    """``_hist(10_000, c1=3, c2=1)``: 3 histories with one overflow, 1 with two, the rest 0."""
    h = {int(k[1:]): v for k, v in counts.items()}
    h[0] = n - sum(h.values())
    return dict(sorted(h.items()))


def _cases(h6: list[dict[int, int]]) -> dict:
    return {6: {f"case{i}": h for i, h in enumerate(h6)}}


def test_hist_stats_multiplicity_greater_than_one() -> None:
    import math

    st = D.hist_stats(_hist(10_000, c1=3, c2=2, c4=1))  # total 3 + 4 + 4 = 11
    assert st["n"] == 10_000 and st["total"] == 11 and st["max_count"] == 4
    assert st["mean"] == 11 / 10_000
    m = 11 / 10_000
    var = ((10_000 - 6) * m**2 + 3 * (1 - m) ** 2 + 2 * (2 - m) ** 2 + (4 - m) ** 2) / 9_999
    assert st["sample_sd"] == pytest.approx(math.sqrt(var), rel=1e-12)
    assert st["n_affected"] == 6 and "clt_upper95" not in st
    assert st["p_any_upper95"] == pytest.approx(D.binom_upper(6, 10_000))
    assert st["m_times_p_upper"] == pytest.approx(4 * st["p_any_upper95"])
    z = D.hist_stats(_hist(10_000))  # all-zero: the exact bound is 1 - 0.05**(1/n)
    assert z["n_affected"] == 0 and z["max_count"] == 0
    assert z["p_any_upper95"] == pytest.approx(1 - 0.05 ** (1 / 10_000), rel=1e-6)


def test_choice_rule_all_zero_and_small_mean_meet() -> None:
    ch = D.capprobe_choice(_cases([_hist(10_000), _hist(10_000, c1=2)]))
    assert ch["n_cap"] == 6 and not ch["stop"] and ch["by_cap"]["6"]["meets_bound"]
    assert ch["by_cap"]["6"]["cases"]["case0"]["histogram"] == {"0": 10_000}
    assert ch["coverage_claim"] is None and ch["rule"] == D.CAPPROBE_RULE
    assert "clt" not in str(ch).lower()


def test_choice_rule_margin_exceeded_stops() -> None:
    h = _hist(100_000, c1=60)  # mean 6e-4 > 5e-4
    ch = D.capprobe_choice(_cases([_hist(100_000), h]))
    assert ch["stop"] and ch["n_cap"] is None
    assert ch["by_cap"]["6"]["cases"]["case1"]["meets_point"] is False


def test_choice_rule_counts_multiplicity_in_the_mean() -> None:
    # 3 histories with 2 overflows each + 1 with 4: mean 1e-3 at N = 1e4 > 5e-4 (not 4e-4)
    ch = D.capprobe_choice(_cases([_hist(10_000, c2=3, c4=1)]))
    assert ch["stop"] and ch["by_cap"]["6"]["cases"]["case0"]["mean"] == 10 / 10_000
    # one history with 4 overflows: mean 4e-4 meets the margin (no tail penalty: a margin rule)
    assert D.capprobe_choice(_cases([_hist(10_000, c4=1)]))["n_cap"] == 6


def test_choice_rule_refuses_small_n() -> None:
    with pytest.raises(SystemExit, match="n = 9999"):
        D.capprobe_choice(_cases([_hist(9_999)]))


def test_choice_rule_stop_when_both_fail() -> None:
    ch = D.capprobe_choice(_cases([_hist(10_000, c1=60, c2=10), _hist(10_000)]))
    assert ch["n_cap"] is None and ch["stop"] is True


def test_sizing_is_deterministic_and_picks_the_smallest_n() -> None:
    hists = {"case0": _hist(10_000), "case1": _hist(10_000, c1=1)}
    a, b = D.capprobe_sizing(hists), D.capprobe_sizing(hists)
    assert a == b and a["generator_seed"] == 20901300 and a["replicates"] == 2000
    assert set(a["failure_probability"]) == {"3000", "5000", "10000", "20000"}
    assert a["kind"] == "projection" and "Monte-Carlo error p_fail_se" in a["caveats"]
    assert a["failure_probability"]["3000"]["case0"] == {"p_fail": 0.0, "p_fail_se": 0.0}
    p = a["failure_probability"]["10000"]["case1"]
    assert p["p_fail_se"] == pytest.approx((p["p_fail"] * (1 - p["p_fail"]) / 2000) ** 0.5)
    # one overflow in 1e4 histories: P(sum > 1e-3 N) is the P(at least N/1000 + 1 events): small
    assert a["n_per_unit"] == 3000
    bad = D.capprobe_sizing({"case0": _hist(10_000, c1=40)})  # mean 4e-3 > 1e-3: always fails
    assert bad["n_per_unit"] is None
    assert all(v["case0"]["p_fail"] > 0.9 for v in bad["failure_probability"].values())


def test_seed_plan_row13_layout_and_ledger() -> None:
    from tests.ionmc import test_v3_009_seed_families as SF

    plan = D.capprobe_plan()
    cases = [c[0] for c in D.CAPPROBE_CASES]
    assert cases == [*range(1, 14), *range(16, 22)]
    for p in plan:
        i = cases.index(p["case"])
        assert p["k"] == 20 + i + 20 * p["shard"] and p["shard"] in range(4)
        assert p["seed"] == 20901300 + p["k"]
        assert p["n"] == 2500 and p["batches"] == 50 and p["control"] == "none" and p["nuclear"]
    assert len(plan) == 19 * 4 and {p["shard"] for p in plan} == {0, 1, 2, 3}
    assert D.CAPPROBE_SHARDS * D.CAPPROBE_N_SHARD == D.CAPPROBE_N == 10_000
    assert {p["cap"] for p in plan} == {6}
    assert {p["case"] for p in plan if p["thin"]} == {11, 12, 13, 19, 20, 21}
    led = D.capprobe_ledger()
    assert len(led["entries"]) == 76
    seeds = [e["seed"] for e in led["entries"]]
    assert len(seeds) == len(set(seeds))
    assert max(e["k"] for e in led["entries"]) == 18 + 20 + 60 == 98 < 100 <= SF.FRAG9_K_MAX + 1
    assert set(seeds) <= SF.frag9_seeds()
    assert not {s["seed"] for s in D.ledger()["entries"]} & set(seeds)  # evidence ledger
    assert not set(seeds) & {7, 12345}  # the attribution probes use fixed seeds 7 and 12345
    assert {e["status"] for e in led["entries"]} == {"planned"}
    s1 = D.capprobe_entry(3, 6, 1)
    assert s1["k"] == D.capprobe_entry(3, 6, 0)["k"] + 20 and s1["shard"] == 1
    assert s1["seed"] == 20900000 + 1300 + s1["k"]


def test_committed_ledger_equals_the_generated_one_byte_for_byte() -> None:
    import json

    on_disk = (D.ROOT / D.CAPPROBE_LEDGER_REL).read_bytes()
    assert on_disk == (json.dumps(D.capprobe_ledger(), indent=1) + "\n").encode()


def test_canonical_argv() -> None:
    p = D.capprobe_entry(13, 6, 1)
    assert D.capprobe_argv(p) == [D.HOST_PYTHON, D.DRIVER_REL, "capprobe", "--case", "13",
                                  "--cap", "6", "--shard", "1"]  # fmt: skip


def test_cli_capprobe_arguments() -> None:
    for argv in (
        ["capprobe", "--case", "14", "--cap", "6"],  # P-CUT case: not in the probe
        ["capprobe", "--case", "1", "--cap", "5"],  # 5 is no longer a candidate
        ["capprobe", "--case", "1"],
        ["capprobe", "--case", "1", "--cap", "6"],  # the shard is required
        ["capprobe", "--case", "1", "--cap", "6", "--shard", "4"],  # shards are 0..3
    ):  # the cap is required
        with pytest.raises(SystemExit) as e:
            D.main(argv)
        assert e.value.code == 2, argv


# ---- readiness gate (fail closed) ---------------------------------------------------------------
def test_a7ii_builder_is_pinned_and_the_cap_is_unset() -> None:
    from ionmc.nuclear import ion_build

    assert (
        D.A7_PARTITION_FEASIBILITY_BUILDER
        == ion_build.BUILDER_VERSION
        == "ionmc-nuclear-ion-builder-5"
    )


def test_a7_freeze_constants_are_pinned_and_bind_at_head() -> None:
    import hashlib
    import json
    import os
    import subprocess

    from ionmc.transport import reference

    if D.A7_FROZEN_REBIND_SHA256 is None and not (D.ROOT / D.REBIND_REL).exists():
        pytest.skip("the A-7 re-binding is pending (chain record regenerated at the next commit)")
    assert D.A7_FROZEN_CAP == 6 == reference.ION_GENERATION_CAP
    assert D.A7_FROZEN_SRC_TREE == "2bcd4b15918a8fb567dbc4c53e5b6c338983b793"
    assert (
        D.A7_FROZEN_PROBE_SHA256
        == "d4aab598687c8e47fe145ac923aca1a71ba8ff7cf3e8b96d4ef72a1273c638a1"
    )
    # re-bound on 2026-12-09 (campaign-2 seed rows / blind units): the probe record keeps the
    # original inputs digest; the committed rebinding chain links it to the frozen one
    # (re-bound rounds 4 to 7 on 2026-12-14 and round 8 on 2026-12-15, driver rounds 4-8; six links,
    # schema 2; link 6 starts at the evidence SHA 7313726e)
    assert (
        D.A7_FROZEN_INPUTS_SHA256
        == "773a0554a4543426d79713b460c0efff15c770b332d6a630c28b38affe0c02a5"
    )
    path = D.ROOT / D.CAPPROBE_SUMMARY_REL
    assert hashlib.sha256(path.read_bytes()).hexdigest() == D.A7_FROZEN_PROBE_SHA256
    doc = json.loads(path.read_text())
    assert doc["n_cap"] == 6
    assert (
        doc["inputs_digest"] == "696a2d53ff5e5612555fdecd70138daf8daab98d069648455d201b69593fcf41"
    )
    assert doc["src_ionmc_tree"] == D.A7_FROZEN_SRC_TREE
    rpath = D.ROOT / D.REBIND_REL
    # the committed record is pinned by the (orchestrator re-entered) driver constant; the six
    # legacy schema-2 links are additionally pinned byte-for-byte (A-8 addendum 1: later links
    # are schema-3 source transitions)
    assert hashlib.sha256(rpath.read_bytes()).hexdigest() == D.A7_FROZEN_REBIND_SHA256
    chain = json.loads(rpath.read_text())["chain"]
    legacy = chain[:6]
    assert (
        hashlib.sha256(json.dumps(legacy, sort_keys=True).encode()).hexdigest()
        == "de479d1a51cae825423d3bf891d65b8156df595c7886bc39a8e8fd22c9dfa862"
    )
    assert all(ln.get("kind") != "source-transition" for ln in legacy)
    assert all(ln["schema"] == 3 and ln["kind"] == "source-transition" for ln in chain[6:])
    assert all(legacy[i]["evidence_units"]["added"] == [] for i in (1, 2, 3, 4, 5))
    assert legacy[5]["evidence_units"]["added_entries"] == 0 and legacy[5]["schema"] == 2
    assert legacy[5]["from_sha"] == "7313726e"  # the sealed campaign-2 evidence SHA
    assert legacy[5]["to_seed_maps_sha256"] == D.CANONICAL_SEED_MAPS_SHA256
    assert legacy[0]["from_inputs_digest"] == doc["inputs_digest"]
    assert legacy[-1]["to_inputs_digest"] == D.A7_FROZEN_INPUTS_SHA256
    frozen_core = "ab74985cd506c97d6e93ef98537a274a194a5d0fd6e1a1c7d3db169268ba80e5"
    assert all(ln["core_physics_digest"] == frozen_core for ln in legacy)
    trans = chain[6:]
    last_tree = trans[-1]["to_src_ionmc_tree"] if trans else D.A7_FROZEN_SRC_TREE
    try:
        cmd = ["git", "rev-parse", "HEAD:src/ionmc"]
        tree = subprocess.run(cmd, cwd=D.ROOT, capture_output=True, text=True, check=True)
        tree = tree.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("git HEAD:src/ionmc unavailable")
    if tree != last_tree:  # (before any digest assert; a pending transition FAILS)
        pytest.fail(
            "source transition pending: capprobe-source-transition at this clean commit "
            "(A-8 addendum 1)"
        )
    if "to_physics_digest" not in chain[-1]:
        pytest.skip(
            "the committed re-binding record predates round 2 (no to_physics_digest): the "
            "orchestrator regenerates it and re-enters the freeze constants"
        )
    assert chain[-1]["to_physics_digest"] == D.physics_inputs_digest()
    assert chain[-1]["to_inputs_digest"] == D.driver_inputs_digest()
    if not trans:
        assert all(link["core_physics_digest"] == D.core_physics_digest() for link in chain)
        assert D.driver_inputs_digest() == D.A7_FROZEN_INPUTS_SHA256
        assert tree == D.A7_FROZEN_SRC_TREE
        D.require_a7_probe_binding("check", 6)
        return
    # the schema-3 continuity walk: from_* == the previous to_*, the core digest in force
    # before the first transition is the frozen one, the last link ends at HEAD
    prev = legacy[-1]
    in_force, in_tree = frozen_core, D.A7_FROZEN_SRC_TREE
    for link in trans:
        assert link["from_inputs_digest"] == prev["to_inputs_digest"]
        assert link["from_physics_digest"] == prev["to_physics_digest"]
        assert link["from_core_physics_digest"] == in_force
        assert link["from_src_ionmc_tree"] == in_tree
        assert link["core_physics_digest"] == link["to_core_physics_digest"]
        assert link["pyref"]["exit_code"] == 0 and link["pyref"]["log_commit"] == link["to_sha"]
        prev, in_force, in_tree = link, link["to_core_physics_digest"], link["to_src_ionmc_tree"]
    assert prev["to_core_physics_digest"] == D.core_physics_digest()
    assert prev["to_src_ionmc_tree"] == tree
    D._require_rebind_chain("check", doc["inputs_digest"], D.driver_inputs_digest(), None)
    # mutations of a temporary copy of the committed record (re-hashed) are rejected
    import tempfile

    rec = json.loads(rpath.read_text())
    saved = D.A7_FROZEN_REBIND_SHA256
    nodes = D.expected_pyref_nodes()
    assert prev["pyref"]["nodes"] == nodes and prev["pyref"]["n_passed"] == len(nodes) == 19

    def mutated(mut: object) -> None:
        d = json.loads(json.dumps(rec))
        mut(d["chain"][-1]["pyref"])  # type: ignore[operator]
        with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as td:
            f = Path(td) / "r.json"
            f.write_text(json.dumps(d))
            vars(D)["A7_FROZEN_REBIND_SHA256"] = hashlib.sha256(f.read_bytes()).hexdigest()
            try:
                with pytest.raises(SystemExit):
                    D._require_rebind_chain("c", doc["inputs_digest"], D.driver_inputs_digest(), f)
            finally:
                vars(D)["A7_FROZEN_REBIND_SHA256"] = saved

    mutated(lambda p: p.pop("nodes"))
    mutated(lambda p: p.update(nodes=p["nodes"][:18]))
    mutated(lambda p: p["nodes"].append("tests/x.py::extra"))
    mutated(lambda p: p.update(n_passed=18))
    mutated(lambda p: p.update(exit_code=1))
    mutated(lambda p: [p.pop(k) for k in ("nodes", "n_passed")])

    def mutated_link(i: int, mut: object, ok: bool = False) -> None:
        d = json.loads(json.dumps(rec))
        mut(d["chain"][i])  # type: ignore[operator]
        with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as td:
            f = Path(td) / "r.json"
            f.write_text(json.dumps(d))
            vars(D)["A7_FROZEN_REBIND_SHA256"] = hashlib.sha256(f.read_bytes()).hexdigest()
            try:
                if ok:
                    D._require_rebind_chain("c", doc["inputs_digest"], D.driver_inputs_digest(), f)
                else:
                    with pytest.raises(SystemExit):
                        D._require_rebind_chain(
                            "c", doc["inputs_digest"], D.driver_inputs_digest(), f
                        )
            finally:
                vars(D)["A7_FROZEN_REBIND_SHA256"] = saved

    last = len(rec["chain"]) - 1
    mutated_link(last, lambda ln: ln["pyref"].update(summary_line="18 passed, 1 skipped in 1.0s"))
    mutated_link(last, lambda ln: ln["pyref"].update(summary_line="19 passed, 1 warning in 1.0s"))
    mutated_link(last, lambda ln: ln["pyref"].update(summary_line="19 passed in 1.0s, 1 xfailed"))
    mutated_link(last, lambda ln: ln["pyref"].update(summary_line="19 passed in 48.90s"), ok=True)
    mutated_link(last, lambda ln: ln["pyref"].pop("command"))
    mutated_link(6, lambda ln: ln["pyref"].update(summary_line="19 passed in 49.48s"))
    mutated_link(6, lambda ln: ln.update(written_at_utc="x"))
    mutated_link(6, lambda ln: None, ok=True)  # the pinned legacy link 7, byte for byte
    legacy7 = json.dumps(rec["chain"][6], sort_keys=True, separators=(",", ":"))
    assert hashlib.sha256(legacy7.encode()).hexdigest() == D.A8_LEGACY_TRANSITION_SHA256
    assert "command" not in rec["chain"][6]["pyref"]


@pytest.mark.parametrize("argv", [["capprobe", "--case", "1", "--cap", "6", "--shard", "0"],
                                  ["env-probe", "capprobe"]])  # fmt: skip
def test_capprobe_refused_until_a7_partition_feasibility_is_committed(
    argv: list[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    from ionmc.nuclear import ion_build

    monkeypatch.setattr(D, "CAMPAIGN", 2)
    D.require_capprobe_ready()  # the pinned builder equals ion_build.BUILDER_VERSION: ready
    monkeypatch.setattr(D, "A7_PARTITION_FEASIBILITY_BUILDER", None)
    with pytest.raises(SystemExit, match="A-7.ii. partition feasibility is not committed"):
        D.main(argv)
    monkeypatch.setattr(D, "A7_PARTITION_FEASIBILITY_BUILDER", "ionmc-nuclear-ion-builder-3")
    assert ion_build.BUILDER_VERSION != "ionmc-nuclear-ion-builder-3"
    with pytest.raises(SystemExit, match="partition feasibility is not committed"):
        D.main(argv)


@pytest.mark.parametrize("argv", [["shard", "--unit", "case3"], ["prof1"],
                                  ["shard", "--unit", "case3", "--rehearsal"],
                                  ["prof1", "--rehearsal"]])  # fmt: skip
def test_campaign2_shard_and_prof1_refused_until_the_cap_is_frozen(
    argv: list[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    from ionmc.transport import reference

    monkeypatch.setattr(D, "CAMPAIGN", 2)
    monkeypatch.setattr(D, "A7_FROZEN_CAP", None)
    with pytest.raises(SystemExit, match=r"A-7 is not frozen \(cap\)"):
        D.main(argv)
    monkeypatch.setattr(D, "A7_FROZEN_CAP", 3)  # frozen at 3 but the engine runs at 6
    assert reference.ION_GENERATION_CAP == 6
    with pytest.raises(SystemExit, match=r"A-7 is not frozen \(cap\)"):
        D.main(argv)


def test_campaign2_refused_unless_the_src_tree_is_frozen_and_unchanged(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from ionmc.transport import reference

    monkeypatch.setattr(D, "CAMPAIGN", 2)
    monkeypatch.setattr(D, "A7_FROZEN_CAP", 6)  # the engine's own cap: only the tree is missing
    monkeypatch.setattr(D, "A7_FROZEN_SRC_TREE", None)
    assert reference.ION_GENERATION_CAP == 6
    with pytest.raises(SystemExit, match=r"A-7 is not frozen \(src/ionmc tree\)"):
        D.require_a7_frozen("shard")
    monkeypatch.setattr(D, "A7_FROZEN_SRC_TREE", "0" * 40)
    monkeypatch.setattr(D, "git_src_tree", lambda: "1" * 40)
    with pytest.raises(SystemExit, match=r"src/ionmc changed since the cap probe \(A-7 freeze\)"):
        D.require_a7_frozen("shard")
    with pytest.raises(SystemExit, match=r"src/ionmc changed since the cap probe"):
        D.run_shard({})
    monkeypatch.setattr(D, "git_src_tree", lambda: "0" * 40)
    monkeypatch.setattr(D, "A7_FROZEN_PROBE_SHA256", None)
    with pytest.raises(SystemExit, match=r"A-7 is not frozen \(probe summary / inputs digest\)"):
        D.require_a7_frozen("shard")  # cap and tree are set; the probe binding is not


def _freeze(mp: pytest.MonkeyPatch, tmp_path: Path, **over: object) -> Path:
    """All four constants set against a synthetic cap-probe.json (engine cap 3, tree 0 * 40)."""
    import hashlib
    import json

    mp.setattr(D, "CAMPAIGN", 2)
    mp.setattr(D, "A7_FROZEN_CAP", 3)
    mp.setattr(D, "A7_FROZEN_SRC_TREE", "0" * 40)
    mp.setattr(D, "git_src_tree", lambda: "0" * 40)
    doc = {"n_cap": 3, "inputs_digest": D.driver_inputs_digest(), "src_ionmc_tree": "0" * 40}
    doc.update(over)  # type: ignore[arg-type]
    path = tmp_path / "cap-probe.json"
    path.write_text(json.dumps(doc))
    mp.setattr(D, "A7_FROZEN_PROBE_SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
    mp.setattr(D, "A7_FROZEN_INPUTS_SHA256", D.driver_inputs_digest())
    return path


def test_probe_binding_passes_and_pins_every_refusal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = _freeze(monkeypatch, tmp_path)
    D.require_a7_probe_binding("shard", 3, path)  # all four set, everything consistent
    with pytest.raises(SystemExit, match="missing"):
        D.require_a7_probe_binding("shard", 3, tmp_path / "none.json")
    path.write_text(path.read_text() + " ")  # the committed file changed
    with pytest.raises(SystemExit, match="frozen sha256"):
        D.require_a7_probe_binding("shard", 3, path)
    for over, msg in (({"n_cap": 6}, "n_cap"), ({"inputs_digest": "x"}, "driver inputs"),
                      ({"src_ionmc_tree": "9" * 40}, "src/ionmc tree")):  # fmt: skip
        path = _freeze(monkeypatch, tmp_path, **over)
        with pytest.raises(SystemExit, match=msg):
            D.require_a7_probe_binding("shard", 3, path)
    path = _freeze(monkeypatch, tmp_path)
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", "0" * 64)  # frozen digest != recomputed
    with pytest.raises(SystemExit, match="driver inputs"):
        D.require_a7_probe_binding("shard", 3, path)
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", None)
    with pytest.raises(SystemExit, match="probe summary / inputs digest"):
        D.require_a7_probe_binding("shard", 3, path)
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", D.driver_inputs_digest())
    monkeypatch.setattr(D, "A7_FROZEN_PROBE_SHA256", None)
    with pytest.raises(SystemExit, match="probe summary / inputs digest"):
        D.require_a7_probe_binding("shard", 3, path)
    monkeypatch.setattr(D, "CAMPAIGN", 1)
    D.require_a7_probe_binding("shard", 3, path)  # campaign 1 is verification only


def test_normalized_driver_source_ignores_only_the_freeze_constants(tmp_path: Path) -> None:
    import re

    text = _P.read_text(encoding="utf-8")
    frozen = text
    for name, val in (("A7_FROZEN_CAP: int | None", "6"), ("A7_FROZEN_SRC_TREE: str | None", "'a'"),
                      ("A7_FROZEN_PROBE_SHA256: str | None", "'b'"),
                      ("A7_FROZEN_INPUTS_SHA256: str | None", "'c'")):  # fmt: skip
        pat = re.compile(rf"^{re.escape(name)} = .*$", re.M)
        assert len(pat.findall(frozen)) == 1
        frozen = pat.sub(f"{name} = {val}", frozen)
    assert frozen != text
    (tmp_path / "copy.py").write_text(frozen, encoding="utf-8")
    assert D.normalized_driver_source(frozen) == D.normalized_driver_source(text)
    other = text.replace("def driver_inputs_digest", "# x\ndef driver_inputs_digest")
    assert other != text
    assert D.normalized_driver_source(other) != D.normalized_driver_source(text)


def test_driver_inputs_digest_changes_with_driver_source_plans_and_inputs(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    base = D.driver_inputs_digest()
    assert base == D.driver_inputs_digest()
    text = _P.read_text(encoding="utf-8")
    with monkeypatch.context() as m:
        m.setattr(D.Path, "read_text", lambda self, *a, **k: text + "\n# changed\n")
        assert D.driver_inputs_digest() != base
    with monkeypatch.context() as m:  # freeze constants entered: digest unchanged
        frozen = text.replace("\nA7_FROZEN_CAP: int | None = 6\n",
                              "\nA7_FROZEN_CAP: int | None = 7\n")  # fmt: skip
        assert frozen != text
        m.setattr(D.Path, "read_text", lambda self, *a, **k: frozen)
        assert D.driver_inputs_digest() == base
    plan = D.shard_plan()
    for key, val in (("control", "other"), ("n", plan[0]["n"] + 1), ("seed", plan[0]["seed"] + 1)):
        mod = [dict(plan[0], **{key: val}), *plan[1:]]
        with monkeypatch.context() as m:
            m.setattr(D, "shard_plan", lambda mod=mod: mod)
            assert D.driver_inputs_digest() != base, key
    for name, val in (("EVIDENCE_TABLE_ID", "f" * 64), ("EVIDENCE_PHYSICS_EXTRA", {"x": 1})):
        with monkeypatch.context() as m:
            m.setattr(D, name, val)
            assert D.driver_inputs_digest() != base, name


def test_git_src_tree_is_the_head_tree_of_src_ionmc() -> None:
    import subprocess

    want = subprocess.run(["git", "rev-parse", "HEAD:src/ionmc"], cwd=D.ROOT,
                          capture_output=True, text=True, check=True).stdout.strip()  # fmt: skip
    assert D.git_src_tree() == want and len(want) == 40


def test_frozen_cap_is_campaign_aware(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "CAMPAIGN", 1)
    assert D.frozen_cap() == D.FROZEN_GENERATION_CAP == 3
    monkeypatch.setattr(D, "CAMPAIGN", 2)
    monkeypatch.setattr(D, "A7_FROZEN_CAP", None)
    assert D.frozen_cap() is None
    monkeypatch.setattr(D, "A7_FROZEN_CAP", 6)
    assert D.frozen_cap() == 6


@pytest.mark.parametrize("name", ["A7_FROZEN_CAP", "A7_FROZEN_SRC_TREE",
                                  "A7_FROZEN_PROBE_SHA256", "A7_FROZEN_INPUTS_SHA256",
                                  "A7_FROZEN_REBIND_SHA256"])  # fmt: skip
def test_summary_refused_once_any_freeze_constant_is_set(
    name: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(D, name, 6 if name == "A7_FROZEN_CAP" else "0" * 40)
    with pytest.raises(SystemExit, match="already frozen"):
        D.capprobe_summary()


# ---- summary binding with synthetic records -----------------------------------------------------
SHA = "a" * 40


def _record(case: int, cap: int, shard: int, k: int = 0, n: int = 2_500) -> dict:
    p = D.capprobe_entry(case, cap, shard)
    hist = {"0": n - k, "1": k} if k else {"0": n}  # k histories with one overflow each
    return {
        "schema": 3, "kind": "cap-probe", "plan": p, "case": case, "cap": cap, "shard": shard,
        "n": n, "seed": p["seed"], "valid": True,
        "counters": {"generation_cap_overflow": k, "fragment_above_domain": 0,
                     "secondary_proton_above_250": 3, "partition_failure": 0,
                     "fragment_untabulated": 0, "partition_lambda_fallback": 0,
                     "genealogy_overflow": 0, "queue_overflow": 0},
        "per_history_overflow_histogram": hist,
        "overflow": k / n, "inputs_digest": D.driver_inputs_digest(), "code_sha": SHA,
        "dirty": False,
        "table_request": D.EVIDENCE_TABLE_ID, "table_id": D.CAMPAIGN2_TABLE_ID,
        "stopping_model": "bethe-ionmc-v3", "wall_s": 1.0, "hist_per_s": 1.0,
        "host_env": dict(D.HOST_ENV), "host_env_before_numpy": True,
        "thread_probe": dict(D.FROZEN_THREAD_PROBE),
    }  # fmt: skip


class _Tree:
    """Synthetic published tree + a fake ``verify_host_run`` (records the argv it was handed)."""

    def __init__(self, tmp: Path, mp: pytest.MonkeyPatch) -> None:
        self.gen = tmp / "generated"
        self.calls: list[tuple[str, list[str]]] = []
        self.bad_argv: dict[str, list[str]] = {}
        mp.setattr(D, "verify_host_run", self._verify)
        mp.setattr(D, "git_state", lambda: (SHA, False))
        mp.setattr(D, "git_src_tree", lambda: "7" * 40)
        for name in ("A7_FROZEN_CAP", "A7_FROZEN_SRC_TREE", "A7_FROZEN_PROBE_SHA256",
                     "A7_FROZEN_INPUTS_SHA256", "A7_FROZEN_REBIND_SHA256"):  # fmt: skip
            mp.setattr(D, name, None)  # the summary runs before the freeze

    def put(self, rec: dict, name: str | None = None, rid: str | None = None) -> Path:
        import json

        name = name or D.capprobe_file_name(rec["case"], rec["cap"], rec["shard"])
        d = self.gen / (rid or f"RUN-{name[:-5]}") / "v3009" / "capprobe"
        d.mkdir(parents=True, exist_ok=True)
        (d / name).write_text(json.dumps(rec, indent=1) + "\n")
        return d / name

    def full(self, k: dict[tuple[int, int], int] | None = None) -> None:
        for cap in D.CAPPROBE_CHOICES:
            for c, *_ in D.CAPPROBE_CASES:
                for s in range(D.CAPPROBE_SHARDS):  # the case's overflow k sits in shard 0
                    self.put(_record(c, cap, s, (k or {}).get((c, cap), 0) if s == 0 else 0))

    def _verify(self, rid: str, generated: Path, host_records: Path, sha: str, argv: list[str]):
        if self.bad_argv.get(rid, argv) != argv:
            raise SystemExit(f"refused: host run {rid} did not execute the planned command")
        self.calls.append((rid, argv))
        files = {f"validation/generated/v3009/capprobe/{f.name}": D._sha(f)
                 for f in (generated / rid / "v3009" / "capprobe").glob("*.json")}  # fmt: skip
        return files, "digest"


@pytest.fixture
def tree(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> _Tree:
    return _Tree(tmp_path, monkeypatch)


def _summ(t: _Tree) -> dict:
    return D.capprobe_summary(t.gen, t.gen / "hr")


def test_summary_binds_every_record_and_chooses(tree: _Tree) -> None:
    tree.full({(4, 6): 9})  # case 4: mean 9e-4 > 5e-4 (the point margin fails): STOP
    doc = _summ(tree)
    assert doc["n_cap"] is None and doc["stop"] and doc["code_sha"] == SHA
    assert doc["src_ionmc_tree"] == "7" * 40 and "sizing" in doc
    assert doc["inputs_digest"] == D.driver_inputs_digest()
    assert len(tree.calls) == 76
    rid, argv = next(c for c in tree.calls if c[0] == "RUN-case4-cap6-s0")
    assert argv == D.capprobe_argv(D.capprobe_entry(4, 6, 0))
    row = doc["records"]["case4-cap6"][0]
    assert row["run_id"] == "RUN-case4-cap6-s0" and row["seed"] == D.capprobe_entry(4, 6)["seed"]
    assert row["counters"]["secondary_proton_above_250"] == 3 and row["n"] == 2_500
    assert row["overflow"] == 9 / 2_500 and row["code_sha"] == SHA and row["valid"] is True


def test_summary_refuses_a_record_with_a_different_inputs_digest(tree: _Tree) -> None:
    tree.full()
    rec = _record(2, 6, 0)
    rec["inputs_digest"] = "0" * 64
    tree.put(rec)
    with pytest.raises(SystemExit, match="inputs_digest"):
        _summ(tree)


def test_summary_chooses_cap6_on_clean_records(tree: _Tree) -> None:
    tree.full({(4, 6): 3})  # mean 3e-4: both criteria pass
    doc = _summ(tree)
    assert doc["n_cap"] == 6 and not doc["stop"]
    assert doc["sizing"]["n_per_unit"] in (3000, 5000, 10000, 20000, None)


def test_summary_sums_the_four_shards(tree: _Tree) -> None:
    tree.full()
    tree.put(_record(1, 6, 1, k=1))  # replaces shard 1 of case 1 (one overflow history)
    doc = _summ(tree)
    c = doc["by_cap"]["6"]["cases"]["case1"]
    assert c["n"] == 10_000 and c["total"] == 1 and c["histogram"] == {"0": 9_999, "1": 1}


def test_summary_refuses_a_missing_shard(tree: _Tree) -> None:
    tree.full()
    next(tree.gen.glob("RUN-case7-cap6-s2/v3009/capprobe/*.json")).unlink()
    _refuse(tree, "missing")


def _refuse(tree: _Tree, match: str) -> None:
    with pytest.raises(SystemExit, match=match):
        _summ(tree)


def test_summary_refuses_a_missing_record(tree: _Tree) -> None:
    tree.full()
    next(tree.gen.glob("RUN-case7-cap6-s0/v3009/capprobe/*.json")).unlink()
    _refuse(tree, "missing")


def test_summary_refuses_an_ambiguous_record(tree: _Tree) -> None:
    tree.full()
    tree.put(_record(7, 6, 0), rid="RUN-other")
    _refuse(tree, "ambiguous")


@pytest.mark.parametrize(
    ("mutate", "match"),
    [
        (lambda r: r.update(seed=r["seed"] + 1), "seed differs from the ledger"),
        (lambda r: r.update(dirty=True), "dirty"),
        (lambda r: r.update(code_sha="b" * 40), "missing at the aggregation HEAD"),
        (lambda r: r.update(table_id="0" * 64), "campaign 2"),
        (lambda r: r.update(table_request="0" * 64), "campaign 2"),
        (lambda r: r.update(stopping_model="bethe-ionmc-v2"), "campaign 2"),
        (lambda r: r.update(host_env_before_numpy=False), "campaign 2"),
        (lambda r: r.update(cap=4), "not a planned"),
        (lambda r: r.update(cap=5), "not a planned"),  # the file is case7-cap6.json
        (lambda r: r.update(valid=False), "not valid"),
        (lambda r: r.pop("valid"), "not valid"),
        (lambda r: r["counters"].update(genealogy_overflow=1), "overflow"),
        (lambda r: r["counters"].update(queue_overflow=2), "overflow"),
        (lambda r: r["per_history_overflow_histogram"].update({"0": 9_000}), "histogram"),
        (lambda r: r.pop("per_history_overflow_histogram"), "histogram"),
        (lambda r: r["plan"].update(thin=not r["plan"]["thin"]), "plan differs"),
        (lambda r: r["plan"].update(n=20_000), "plan differs"),
        (lambda r: r.update(shard=1), "not a planned"),
    ],
)
def test_summary_refuses_altered_records(tree: _Tree, mutate: object, match: str) -> None:
    tree.full()
    rec = _record(7, 6, 0)
    mutate(rec)  # type: ignore[operator]
    tree.put(rec, name=D.capprobe_file_name(7, 6, 0), rid="RUN-case7-cap6-s0")
    _refuse(tree, match)


def test_summary_refuses_a_duplicate_seed(tree: _Tree) -> None:
    tree.full()
    other = _record(8, 6, 0)
    other["seed"] = D.capprobe_entry(7, 6)["seed"]
    tree.put(other)
    _refuse(tree, "seed")  # the ledger check fires first; the seed is never accepted twice


def test_summary_refuses_a_too_small_sample(tree: _Tree) -> None:
    tree.full()
    tree.put(_record(7, 6, 0, n=2_499), rid="RUN-case7-cap6-s0")
    _refuse(tree, "plan differs|n = ")


def test_summary_refuses_records_at_a_commit_other_than_head(
    tree: _Tree, monkeypatch: pytest.MonkeyPatch
) -> None:
    tree.full()
    monkeypatch.setattr(D, "git_state", lambda: ("c" * 40, False))  # an ancestor is not enough
    _refuse(tree, "missing at the aggregation HEAD")


def test_summary_refuses_a_dirty_aggregation_tree(
    tree: _Tree, monkeypatch: pytest.MonkeyPatch
) -> None:
    tree.full()
    monkeypatch.setattr(D, "git_state", lambda: (SHA, True))
    _refuse(tree, "dirty")


def test_summary_refuses_a_wrong_host_command(tree: _Tree) -> None:
    tree.full()
    tree.bad_argv["RUN-case7-cap6-s0"] = [*D.capprobe_argv(D.capprobe_entry(7, 6)), "--n", "1"]
    _refuse(tree, "planned command")


def test_summary_refuses_a_record_altered_after_publication(tree: _Tree) -> None:
    tree.full()
    f = next(tree.gen.glob("RUN-case7-cap6-s0/v3009/capprobe/*.json"))
    orig_verify = tree._verify

    def stale(rid: str, *a: object):  # manifest taken BEFORE the record was altered
        files, d = orig_verify(rid, *a)  # type: ignore[arg-type]
        return {k: "0" * 64 for k in files}, d

    import pytest as _p

    mp = _p.MonkeyPatch()
    mp.setattr(D, "verify_host_run", stale)
    try:
        _refuse(tree, "differs from the published manifest")
    finally:
        mp.undo()
    assert f.is_file()


def test_run_capprobe_end_to_end_on_the_synthetic_table(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import json

    from ionmc.transport import reference

    wp = Path(__file__).resolve().parent / "_v3_009_world.py"
    if "v3009_world" in sys.modules:
        W = sys.modules["v3009_world"]
    else:
        ws = importlib.util.spec_from_file_location("v3009_world", wp)
        assert ws is not None and ws.loader is not None
        W = importlib.util.module_from_spec(ws)
        sys.modules["v3009_world"] = W
        ws.loader.exec_module(W)
    W.get_world().patch(monkeypatch)
    monkeypatch.setattr(D, "EVIDENCE_TABLE_ID", W.TABLE_ID)
    from ionmc.physics.stopping_models import BETHE_V3_ID

    monkeypatch.setattr(
        D, "EVIDENCE_PHYSICS_EXTRA", {"multiple_scattering": False, "stopping_model": BETHE_V3_ID}
    )
    monkeypatch.setattr(D, "git_state", lambda: ("a" * 40, False))
    caps: list[int] = []
    from ionmc.transport import run as run_mod

    real = run_mod.run_range

    def spy(*a: object, **k: object):
        caps.append(reference.ION_GENERATION_CAP)
        return real(*a, **k)  # type: ignore[arg-type]

    monkeypatch.setattr(run_mod, "run_range", spy)
    from ionmc.transport import ion_path_terms as IPT

    seen: list[tuple[int, dict]] = []
    real_terms = IPT.ion_nuclear_path_terms

    def terms_spy(*a: object, **k: object):
        out = real_terms(*a, **k)  # type: ignore[arg-type]
        seen.append((IPT.generation_cap(), dict(out)))
        return out

    monkeypatch.setattr(IPT, "ion_nuclear_path_terms", terms_spy)
    p = {**D.capprobe_entry(3, 6), "n": 6, "batches": 2}
    f = D.run_capprobe(p, tmp_path)
    rec = json.loads(f.read_text())
    assert f.name == "case3-cap6-s0.json" and rec["cap"] == 6 and rec["seed"] == 20901322
    assert caps == [6]  # the requested candidate, exactly
    # validation ran under the candidate cap: the path terms derive from it (!= the cap-3 ones)
    from ionmc.config import validate

    cfg = D.build_config(p, p["n"], p["batches"], p["seed"], D.EVIDENCE_TABLE_ID,
                         D.EVIDENCE_PHYSICS_EXTRA)  # fmt: skip
    assert [c for c, _ in seen] == [6]
    with monkeypatch.context() as mc:  # the cap-3 terms for comparison
        mc.setattr(reference, "ION_GENERATION_CAP", 3)
        validate(cfg)
    assert [c for c, _ in seen] == [6, 3]
    t6, t3 = seen[0][1], seen[1][1]
    assert t6 != t3 and all(t6[k][0] >= t3[k][0] for k in t3)  # N_s,max grows with the cap
    assert (
        rec["valid"] is True and rec["overflow"] == rec["counters"]["generation_cap_overflow"] / 6
    )
    assert {"genealogy_overflow", "queue_overflow", "generation_cap_overflow",
            "partition_lambda_fallback"} <= set(rec["counters"])  # fmt: skip
    hist = {int(c): m for c, m in rec["per_history_overflow_histogram"].items()}
    assert sum(hist.values()) == 6
    assert sum(c * m for c, m in hist.items()) == rec["counters"]["generation_cap_overflow"]
    assert rec["mean"] == rec["counters"]["generation_cap_overflow"] / 6
    assert rec["max_count"] == max(c for c, m in hist.items() if m)
    assert reference.ION_GENERATION_CAP == 6 and D._CAPPROBE_ACTIVE is False
    from ionmc.transport.reference import _Reference

    assert _Reference._candidate.__name__ == "_candidate"  # the diagnostic wrapper is removed


# ---- A-7 verification-only campaign 1 (sealed pair) ---------------------------------------------
def _sealed_cfg(model: str, table: str, nuclear: bool = True) -> object:
    import dataclasses

    from tests.ionmc import _v3_009_world as W

    c = W.make_config("carbon12", 200.0, n=4)
    return dataclasses.replace(
        c,
        physics=dataclasses.replace(
            c.physics, stopping_model=model, nuclear=nuclear,
            nuclear_table_id=table if nuclear else None,
        ),
    )  # fmt: skip


def test_campaign_constants_agree_with_the_contract() -> None:
    from ionmc import config as cfg

    assert D.CAMPAIGN1_TABLE_ID == cfg.SEALED_CAMPAIGN1_TABLE_ID
    assert D.CAMPAIGN1_STOPPING_ID == "bethe-ionmc-v2"
    assert D.CAMPAIGN2_TABLE_ID == D.EVIDENCE_TABLE_ID
    assert D.CAMPAIGN2_TABLE_ID.startswith("d882c587")


@pytest.mark.parametrize("cmd", ["shard", "prof1", "capprobe"])
def test_run_commands_refuse_campaign_1(cmd: str, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "CAMPAIGN", 2)
    argv = [cmd, "--campaign", "1"] + (
        ["--case", str(D.CAPPROBE_CASES[0][0]), "--cap", "6", "--shard", "0"]
        if cmd == "capprobe"
        else []
    )
    with pytest.raises(SystemExit, match="campaign 1 is verification-only"):
        D.main(argv)
    monkeypatch.setattr(D, "CAMPAIGN", 1)
    with pytest.raises(SystemExit, match="verification-only"):
        D.run_shard({})


@pytest.mark.parametrize(
    ("model", "table", "nuclear"),
    [
        ("bethe-ionmc-v3", None, True),  # right table, wrong stopping id
        (
            "bethe-ionmc-v2",
            "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095",
            True,
        ),
        ("bethe-ionmc-v2", "synthetic-ion-s3b", True),
        ("bethe-ionmc-v2", None, False),  # nuclear off is never the sealed pair
    ],
)
def test_verify_sealed_accepts_only_the_frozen_pair(
    model: str, table: str | None, nuclear: bool
) -> None:
    from ionmc import config as cfg
    from ionmc.errors import UnsupportedCombinationError

    c = _sealed_cfg(model, table or cfg.SEALED_CAMPAIGN1_TABLE_ID, nuclear)
    with pytest.raises(UnsupportedCombinationError, match="verify-sealed"):
        cfg.validate(c, purpose="verify-sealed")  # type: ignore[arg-type]
    with pytest.raises(UnsupportedCombinationError, match="purpose"):
        cfg.validate(c, purpose="verify")  # type: ignore[arg-type]


def test_run_purpose_still_refuses_explicit_v2_with_the_sealed_table() -> None:
    from ionmc import config as cfg
    from ionmc.errors import UnsupportedCombinationError

    c = _sealed_cfg("bethe-ionmc-v2", cfg.SEALED_CAMPAIGN1_TABLE_ID)
    with pytest.raises(UnsupportedCombinationError, match="ends at 500 MeV/u"):
        cfg.validate(c)  # type: ignore[arg-type]


def _cache_has(tid: str) -> bool:
    import os

    cache = os.environ.get("IONMC_CACHE_DIR")
    return bool(cache) and (Path(cache) / "derived" / f"nuclear-ion-{tid}.json").is_file()


_SEALED = "ca653279b480d10806985603705784b31a602298be45d8557dd56238bbc74706"


@pytest.mark.skipif(
    not _cache_has(_SEALED), reason="the sealed campaign-1 table is not in IONMC_CACHE_DIR"
)
def test_legacy_loader_only_with_the_explicit_keyword_and_digests_reproduce() -> None:
    import json

    from ionmc import config as cfg
    from ionmc.nuclear.ion_tables import NuclearIonTable, NuclearTableStaleError

    tid = cfg.SEALED_CAMPAIGN1_TABLE_ID
    with pytest.raises(NuclearTableStaleError, match="format mismatch"):
        NuclearIonTable.load(tid)
    assert (
        NuclearIonTable.load(tid, legacy_builders=(cfg.SEALED_CAMPAIGN1_BUILDER,)).table_id == tid
    )
    # the campaign-1 sealed summary's eff digest and table id reproduce through the verification
    # path; the tree holds the campaign-2 summaries since seal 2 (2026-12-15), so the campaign-1
    # blob is read at the campaign-1 sealing head 14497245 (plan section C seal note)
    import subprocess

    repo = Path(__file__).resolve().parents[2]
    summ = json.loads(subprocess.run(
        ["git", "-C", str(repo), "show", "144972451bc470278ee158c7237e710f9f9dfec2:"
         "validation/results/nuclear/v3-009/summary-att-He.json"],
        check=True, capture_output=True, text=True).stdout)  # fmt: skip
    monkey = pytest.MonkeyPatch()
    try:
        monkey.setattr(D, "CAMPAIGN", 1)
        plan = next(p for p in D.shard_plan() if p["unit"] == "att-He")  # sealed 5 batches
        cfg_ = D.build_config(
            plan, plan["n"], plan["batches"], plan["seed"], D._evidence_table(), {}
        )
        eff = D._validate(cfg_)
    finally:
        monkey.undo()
    assert not eff.runnable
    assert D.eff_digest(eff) == summ["eff_digest"] and D._loaded_table_id(eff) == tid


def test_probe_cap_must_equal_the_engine_cap(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from ionmc.transport import reference

    monkeypatch.setattr(reference, "ION_GENERATION_CAP", 3)
    with pytest.raises(SystemExit, match="must equal the engine cap"):
        D.run_capprobe({**D.capprobe_entry(3, 6), "n": 2, "batches": 1}, tmp_path)


def test_override_allowed_only_for_the_sealed_cap_on_campaign_1(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from ionmc.transport import reference

    monkeypatch.setattr(D, "CAMPAIGN", 1)
    with D.forced_cap_override(D.FROZEN_GENERATION_CAP):
        assert reference.ION_GENERATION_CAP == 3
    assert reference.ION_GENERATION_CAP == 6
    with pytest.raises(SystemExit), D.forced_cap_override(6):
        pass


def test_philox_genealogy_ids_at_cap_6_stay_below_2_30() -> None:
    from ionmc.rng.philox import MAX_GENEALOGY_ID, MAX_PARENT_GENERATION, child_genealogy_id
    from ionmc.transport import reference

    last = 0
    for g in range(reference.ION_GENERATION_CAP - 1):  # the deepest id: 31 at every generation
        last = child_genealogy_id(last, g, 31)
    assert last < MAX_GENEALOGY_ID and reference.ION_GENERATION_CAP - 1 <= MAX_PARENT_GENERATION


def test_campaign1_verification_digests_reproduce_under_the_cap_3_override(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Sealed campaign-1 shard records (cap 3) verify under the override while the engine is 6."""
    import json
    import os

    if os.environ.get("IONMC_LV_TIER") != "1":
        pytest.skip("LV tier and the local cache only")
    from ionmc.transport import reference

    monkeypatch.setattr(D, "CAMPAIGN", 1)
    recs = sorted(D.generated_dir().glob("*/v3009/evidence/*-s0.json"))
    if not recs:
        pytest.skip("no campaign-1 shard record in the local cache")
    rec = json.loads(recs[0].read_text())
    p = rec["plan"]
    eff = D._validate(D.build_config(p, p["n"], p["batches"], p["seed"], D._evidence_table(),
                                     D.EVIDENCE_PHYSICS_EXTRA))  # fmt: skip
    assert reference.ION_GENERATION_CAP == 6
    assert D.eff_digest(eff) == rec["eff_digest"]


# ---- planned-configuration validation under the engine cap 6 ------------------------------------
def _planned_configs() -> list[tuple[str, dict, int, int]]:
    """(label, plan entry, n, batches) of the heaviest planned configurations: the deepest
    full-depth probe shard, a main evidence shard, a THIN evidence shard, and the largest shard of
    the largest sizing-grid N (20 000) per unit as sharded by ``campaign2_shards``."""
    probe = next(p for p in D.capprobe_plan() if p["case"] == 7 and p["shard"] == 0)
    assert probe["ion"] == "O" and probe["e_per_u"] == 400.0 and not probe["thin"]
    main = next(p for p in D.shard_plan() if p["unit"] == "case1" and p["shard"] == 0)
    thin = next(p for p in D.shard_plan() if p["unit"] == "case11" and p["shard"] == 0)
    nmax = max(D.CAPPROBE_SIZING_NS)
    out = [("probe shard (O 400, full depth)", probe, probe["n"], probe["batches"]),
           ("main evidence shard", main, main["n"], main["batches"]),
           ("THIN evidence shard", thin, thin["n"], thin["batches"])]  # fmt: skip
    for lab, p in (("sizing N=20000 main/held-out (O 400)", probe), ("sizing N=20000 THIN", thin)):
        sizes = D.campaign2_shards(nmax, p["thin"])
        assert sum(sizes) == nmax
        for n in sorted(set(sizes)):  # the full shards and the remainder shard
            out.append((f"{lab}, shard of {n}", p, n, D.campaign2_batches(n)))
    return out


def _accumulator_bytes(cfg: object, n_batches: int) -> int:
    """The per-batch tally bytes ``validate`` compares with the memory budget (config.py)."""
    from ionmc.config import N_SPECIES

    return n_batches * sum(g.n_voxels for g in cfg.scoring) * 8 * (1 + N_SPECIES)  # type: ignore[attr-defined]


def _validate_planned(table_id: str, extra: dict) -> list[str]:
    from ionmc.config import validate
    from ionmc.transport import reference

    assert reference.ION_GENERATION_CAP == 6
    figs = []
    for lab, p, n, b in _planned_configs():
        assert n // b == D.CAMPAIGN2_HISTORIES_PER_BATCH
        cfg = D.build_config(p, n, b, p["seed"], table_id, extra)
        validate(cfg)  # no memory-budget or LS2-floor refusal under the engine cap 6
        mem = _accumulator_bytes(cfg, b)
        assert mem <= cfg.run.memory_budget_bytes  # type: ignore[attr-defined]
        figs.append(f"{lab}: n={n} batches={b} accumulators={mem / 2**30:.3f} GiB")
    return figs


def test_planned_configurations_validate_under_cap_6_synthetic_table(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The memory budget and the LS2 floor depend on geometry, tallies and batches, not on the
    table contents: the synthetic table validates every heaviest planned configuration."""
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import _v3_009_world as W  # type: ignore[import-not-found]

    tid = W.get_world().patch(monkeypatch)
    figs = _validate_planned(tid, {"multiple_scattering": False})
    assert len(figs) == 6, figs
    # why the probe is sharded: 10 000 histories at 50 per batch (200 batches) exceed 2^31 B
    from ionmc.config import validate

    p = next(q for q in D.capprobe_plan() if q["case"] == 7)
    cfg = D.build_config(p, 10_000, 200, p["seed"], tid, {"multiple_scattering": False})
    assert _accumulator_bytes(cfg, 200) > cfg.run.memory_budget_bytes
    with pytest.raises(Exception, match="memory budget"):
        validate(cfg)


def test_planned_configurations_validate_under_cap_6_real_table() -> None:
    import os

    if os.environ.get("IONMC_LV_TIER") != "1" or not _cache_has(D.CAMPAIGN2_TABLE_ID):
        pytest.skip("LV tier and the campaign-2 table in IONMC_CACHE_DIR only")
    figs = _validate_planned(D.EVIDENCE_TABLE_ID, D.EVIDENCE_PHYSICS_EXTRA)
    print("\n".join(figs))
    assert len(figs) == 6, figs


# ---- superseded records (A-7(iii): records at a code SHA other than the aggregation HEAD) -------
def test_summary_uses_the_head_record_and_lists_the_superseded_one(tree: _Tree) -> None:
    tree.full()
    old = _record(1, 6, 1, k=5)
    old["code_sha"] = "b" * 40
    f = tree.put(old, rid="RUN-old")
    doc = _summ(tree)
    assert doc["by_cap"]["6"]["cases"]["case1"]["total"] == 0  # the superseded k = 5 is unused
    assert f.exists() and len(tree.calls) == 76
    assert doc["superseded_records"] == [{
        "file": "RUN-old/v3009/capprobe/" + f.name, "run_id": "RUN-old", "code_sha": "b" * 40,
        "case": 1, "cap": 6, "shard": 1, "seed": old["seed"]}]  # fmt: skip


def test_summary_refuses_two_records_at_head(tree: _Tree) -> None:
    tree.full()
    tree.put(_record(1, 6, 1), rid="RUN-again")
    _refuse(tree, "ambiguous")


def test_summary_refuses_when_only_superseded_records_exist(tree: _Tree) -> None:
    tree.full()
    next(tree.gen.glob("RUN-case1-cap6-s1/v3009/capprobe/*.json")).unlink()
    old = _record(1, 6, 1)
    old["code_sha"] = "b" * 40
    tree.put(old, rid="RUN-old")
    _refuse(tree, "missing")


# ---- A-7 re-binding transition: physics digest, capprobe-rebind, the chain acceptance ----------
def _plan_patch(m: pytest.MonkeyPatch, which: str, edit: object) -> None:
    orig = getattr(D, which)
    m.setattr(D, which, lambda: [edit(dict(p)) for p in orig()])  # type: ignore[operator]


def test_physics_digest_ignores_seeds_rows_k_but_sees_physics_and_blind_units(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    base, inputs0 = D.physics_inputs_digest(), D.driver_inputs_digest()
    assert base == D.physics_inputs_digest() and base != inputs0
    for which in ("shard_plan", "rehearsal_plan"):  # seed / row / k changes: the same digest
        with monkeypatch.context() as m:
            _plan_patch(m, which, lambda p: {**p, "seed": 1, "r": 9, "k": 3})
            assert D.physics_inputs_digest() == base, which
    with monkeypatch.context() as m:  # campaign-1 rows instead of 21-32
        m.setattr(D, "R2", dict(D.R1))
        assert D.physics_inputs_digest() == base and D.driver_inputs_digest() != inputs0
    with monkeypatch.context() as m:  # the blind units ARE part of the digest
        orig = D.shard_plan
        m.setattr(D, "shard_plan", lambda: [p for p in orig() if p["unit"] not in D.BLIND_UNITS])
        assert D.physics_inputs_digest() != base
    for key, val in (
        ("n", 1550),
        ("batches", 7),
        ("e_per_u", 151.0),
        ("control", "ATT"),
        ("nuclear", False),
        ("thin", True),
    ):  # a blind unit's tuple changes
        for which in ("shard_plan", "rehearsal_plan"):
            with monkeypatch.context() as m:
                _plan_patch(
                    m, which, lambda p, k=key, v=val: {**p, k: v} if p["unit"] == "case16" else p
                )
                assert D.physics_inputs_digest() != base, (which, key)
    with monkeypatch.context() as m:  # blind seeds / rows / k do not
        _plan_patch(
            m,
            "shard_plan",
            lambda p: {**p, "seed": 5, "r": 40, "k": 1} if p["unit"] in D.BLIND_UNITS else p,
        )
        assert D.physics_inputs_digest() == base
    for which in ("shard_plan", "rehearsal_plan"):
        for key, val in (("control", "other"), ("n", 12345), ("batches", 7), ("thin", True),
                         ("nuclear", False), ("e_per_u", 1.5), ("ion", "O")):  # fmt: skip
            with monkeypatch.context() as m:
                orig = getattr(D, which)
                first = orig()[0]
                if first[key] == val:
                    continue
                m.setattr(D, which, lambda o=orig, k=key, v=val: [{**o()[0], k: v}, *o()[1:]])
                assert D.physics_inputs_digest() != base, (which, key)
    for name, val in (("EVIDENCE_TABLE_ID", "f" * 64), ("EVIDENCE_PHYSICS_EXTRA", {"x": 1}),
                      ("N_SHARD_MAIN", 1550)):  # fmt: skip
        with monkeypatch.context() as m:
            m.setattr(D, name, val)
            assert D.physics_inputs_digest() != base, name
    with monkeypatch.context() as m:
        m.setattr(D, "git_src_tree", lambda: "7" * 40)
        assert D.physics_inputs_digest() != base
    with monkeypatch.context() as m:
        _plan_patch(m, "capprobe_plan", lambda p: {**p, "n": p["n"] + 50})
        assert D.physics_inputs_digest() != base
    with monkeypatch.context() as m:  # build_config source (physics options / geometry literals)
        real = D.inspect.getsource
        m.setattr(D.inspect, "getsource", lambda f: real(f) + "# x\n")
        assert D.physics_inputs_digest() != base


class _Rebind:
    """A synthetic 'old' driver (the current one without the campaign-2 rows and blind units)."""

    def __init__(self, tmp: Path, mp: pytest.MonkeyPatch, old_text: str | None = None) -> None:
        import json

        text = D.Path(D.__file__).read_text(encoding="utf-8")
        self.text = (
            old_text
            if old_text is not None
            else (
                text.replace("    if CAMPAIGN == 2:  # blind units", "    if False:  # blind units")
            )
        )
        assert self.text != text
        f = tmp / "old_driver.py"
        f.write_text(self.text, encoding="utf-8")
        spec = importlib.util.spec_from_file_location("_old_driver_for_test", f)
        assert spec is not None and spec.loader is not None
        self.old = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.old)
        self.old.CAMPAIGN = 2
        mp.setattr(D, "git_src_tree", lambda: "0" * 40)  # (before any digest)
        self.digest = D.driver_inputs_digest(self.old)
        self.out = tmp / "rebinding.json"
        mp.setattr(D, "ROOT", tmp)
        (tmp / D.CAPPROBE_SUMMARY_REL).parent.mkdir(parents=True, exist_ok=True)
        (tmp / D.CAPPROBE_SUMMARY_REL).write_text(
            json.dumps({"inputs_digest": self.digest, "src_ionmc_tree": "0" * 40})
        )
        mp.setattr(D, "A7_FROZEN_INPUTS_SHA256", self.digest)
        mp.setattr(D, "A7_FROZEN_SRC_TREE", "0" * 40)
        mp.setattr(D, "git_src_tree", lambda: "0" * 40)
        mp.setattr(D, "git_state", lambda: ("c" * 40, False))
        cur = D.Path(D.__file__).read_text(encoding="utf-8")
        # the new sha (HEAD) is the current driver; every other sha is the old one
        mp.setattr(D, "_driver_source_at", lambda sha: {"c" * 40: cur}.get(sha, self.text))


def test_rebind_accepts_equal_physics_and_records_the_chain(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rb = _Rebind(tmp_path, monkeypatch)
    assert rb.digest != D.driver_inputs_digest()  # the seed rows / blind units changed the inputs
    assert D.core_physics_digest(rb.old) == D.core_physics_digest()
    assert D.physics_inputs_digest(rb.old) != D.physics_inputs_digest()  # blind units added
    doc = D.capprobe_rebind("a" * 40, rb.out)
    assert doc["schema"] == 2 and doc["kind"] == "a7-rebinding-chain" and len(doc["chain"]) == 1
    link = doc["chain"][0]
    assert link["from_sha"] == "a" * 40 and link["to_sha"] == "c" * 40
    assert link["from_inputs_digest"] == rb.digest
    assert link["to_inputs_digest"] == D.driver_inputs_digest()
    assert link["from_physics_digest"] == D.physics_inputs_digest(rb.old)
    assert link["to_physics_digest"] == D.physics_inputs_digest()
    assert link["core_physics_digest"] == D.core_physics_digest()
    assert "physics_digest" not in link
    assert link["evidence_units"] == {"added": sorted(D.BLIND_UNITS), "removed": [],
                                      "physics_changed": [], "added_entries": 12,
                                      "canonical_blind_match": True}  # fmt: skip
    assert "if False:  # blind units" in link["normalized_source_diff"]
    assert link["written_at_utc"] and link["schema"] == 2
    assert link["to_seed_maps_sha256"] == D.CANONICAL_SEED_MAPS_SHA256
    assert link["from_seed_maps_sha256"] != D.CANONICAL_SEED_MAPS_SHA256  # (old rehearsal seeds)
    ver = doc["verified_links"]
    assert len(ver) == 1 and ver[0]["index"] == 0
    assert (ver[0]["from_sha"], ver[0]["to_sha"]) == ("a" * 40, "c" * 40)
    assert ver[0]["to_seed_maps_sha256"] == D.CANONICAL_SEED_MAPS_SHA256
    assert ver[0]["added_entries_recomputed"] == 12 and ver[0]["verified_at_utc"]
    assert "added by the link" in doc["legacy_added_entries_note"]
    import json

    rb.out.write_text(json.dumps(doc))
    with pytest.raises(SystemExit, match="frozen inputs digest"):  # a second link must chain on
        D.capprobe_rebind("a" * 40, rb.out)


def test_load_driver_at_uses_a_deep_path_and_restores_the_environment(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import os

    text = D.Path(D.__file__).read_text(encoding="utf-8")
    monkeypatch.setattr(D, "_driver_source_at", lambda sha: text)
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    monkeypatch.setenv("IONMC_CACHE_DIR", "sentinel")
    before = dict(os.environ)
    mod, got = D._load_driver_at("a" * 40)
    assert dict(os.environ) == before
    assert got == text
    assert Path(mod.__file__).parts[-5:-1] == ("w", "validation", "scripts", "nuclear")
    assert mod.CAMPAIGN == 2


def test_rebind_appends_a_second_link_that_adds_no_unit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import hashlib
    import json

    rb = _Rebind(tmp_path, monkeypatch)
    doc = D.capprobe_rebind("a" * 40, rb.out)
    rb.out.write_text(json.dumps(doc))
    cur = D.Path(D.__file__).read_text(encoding="utf-8")
    monkeypatch.setattr(D, "_driver_source_at", lambda sha: rb.text if sha == "a" * 40 else cur)
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", doc["chain"][0]["to_inputs_digest"])
    doc2 = D.capprobe_rebind("b" * 40, rb.out)
    chain = doc2["chain"]
    assert len(chain) == 2
    ver2 = doc2["verified_links"]
    assert [v["index"] for v in ver2] == [0, 1]
    assert [v["added_entries_recomputed"] for v in ver2] == [12, 0]
    assert all(v["to_seed_maps_sha256"] == D.CANONICAL_SEED_MAPS_SHA256 for v in ver2)
    assert chain[0] == doc["chain"][0]  # the legacy link stays byte-identical
    assert chain[1]["from_inputs_digest"] == chain[0]["to_inputs_digest"]
    assert chain[1]["evidence_units"]["added"] == []
    rb.out.write_text(json.dumps(doc2))
    monkeypatch.setattr(
        D, "A7_FROZEN_REBIND_SHA256", hashlib.sha256(rb.out.read_bytes()).hexdigest()
    )
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", chain[-1]["to_inputs_digest"])
    D._require_rebind_chain(
        "check", chain[0]["from_inputs_digest"], D.driver_inputs_digest(), rb.out
    )
    rb.out.write_text(json.dumps(doc))  # negative: the new plan differs from the (current) old one
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", doc["chain"][0]["to_inputs_digest"])
    orig_load = D._load_driver_at

    def shifted_load(sha: str) -> tuple:
        mod, txt = orig_load(sha)
        if sha == "c" * 40:  # the stored link's to-driver has a shifted (case1) seed
            real = mod.shard_plan
            mod.shard_plan = lambda: [
                {**p, "seed": p["seed"] + 1} if p["unit"] == "case1" else p for p in real()
            ]
        return mod, txt

    with monkeypatch.context() as m:
        m.setattr(D, "_load_driver_at", shifted_load)
        with pytest.raises(SystemExit, match="stored link 0 ends at a plan whose seeds differ"):
            D.capprobe_rebind("b" * 40, rb.out)
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", doc["chain"][0]["to_inputs_digest"])
    with monkeypatch.context() as m:
        _plan_patch(
            m, "shard_plan", lambda p: {**p, "n": p["n"] + 5} if p["unit"] == "case1" else p
        )
        with pytest.raises(SystemExit, match="identical|removed|changed"):
            D.capprobe_rebind("b" * 40, rb.out)
    with monkeypatch.context() as m:  # same physics entries, one case1 seed shifted
        _plan_patch(
            m,
            "shard_plan",
            lambda p: {**p, "seed": p["seed"] + 1}
            if p["unit"] == "case1" and p["shard"] == 0
            else p,
        )
        with pytest.raises(SystemExit, match="identical|changed its seed"):
            D.capprobe_rebind("b" * 40, rb.out)


def test_rebind_refuses(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import json

    rb = _Rebind(tmp_path, monkeypatch)
    with monkeypatch.context() as m:  # a dirty tree
        m.setattr(D, "git_state", lambda: ("c" * 40, True))
        with pytest.raises(SystemExit, match="dirty"):
            D.capprobe_rebind("a" * 40, rb.out)
    with monkeypatch.context() as m:  # the freeze binds another digest than the from-SHA's
        m.setattr(D, "A7_FROZEN_INPUTS_SHA256", "9" * 64)
        with pytest.raises(SystemExit, match="frozen inputs digest"):
            D.capprobe_rebind("a" * 40, rb.out)
    summ = tmp_path / D.CAPPROBE_SUMMARY_REL
    summ.write_text(json.dumps({"inputs_digest": "8" * 64, "src_ionmc_tree": "0" * 40}))
    with pytest.raises(SystemExit, match="frozen inputs digest"):  # wrong from-digest (probe's)
        D.capprobe_rebind("a" * 40, rb.out)
    summ.write_text(json.dumps({"inputs_digest": rb.digest, "src_ionmc_tree": "1" * 40}))
    with pytest.raises(SystemExit, match="src/ionmc tree"):
        D.capprobe_rebind("a" * 40, rb.out)
    summ.write_text(json.dumps({"inputs_digest": rb.digest, "src_ionmc_tree": "0" * 40}))
    # a physics change in the old driver (the thin shard size): refused
    changed = _Rebind(tmp_path, monkeypatch, rb.text.replace("= 1500, 5000", "= 1500, 5500"))
    with pytest.raises(SystemExit, match="core physics input differs"):
        D.capprobe_rebind("a" * 40, changed.out)
    # an old driver that already had a different evidence unit set (a removed unit): refused
    removed = rb.text.replace('("tdfulln-C", "tdfulln"', '("tdfulln-X", "tdfulln"')
    chg = _Rebind(tmp_path, monkeypatch, removed)
    with pytest.raises(SystemExit, match="core physics input differs|removed"):
        D.capprobe_rebind("a" * 40, chg.out)
    assert not rb.out.exists()  # nothing is written on a refusal (the CLI writes the result)


def test_rebind_refuses_nonstandard_blind_units_and_changed_or_removed_units(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rb = _Rebind(tmp_path, monkeypatch)
    # the added blind units must be at their probed physics and the campaign-2 standard
    for which, key, val, match in (
        ("shard_plan", "n", 1550, "standard histories"),
        ("shard_plan", "batches", 31, "standard histories"),
        ("shard_plan", "e_per_u", 151.0, "probed case"),
        ("shard_plan", "thin", True, "probed case"),
        ("rehearsal_plan", "e_per_u", 151.0, "rehearsal unit"),
    ):
        with monkeypatch.context() as m:
            _plan_patch(
                m, which, lambda p, k=key, v=val: {**p, k: v} if p["unit"] == "case16" else p
            )
            with pytest.raises(SystemExit, match=match):
                D.capprobe_rebind("a" * 40, rb.out)
    for which in ("shard_plan", "rehearsal_plan"):  # an existing unit's tuple changed
        with monkeypatch.context() as m:
            _plan_patch(m, which, lambda p: {**p, "n": p["n"] + 5} if p["unit"] == "case1" else p)
            with pytest.raises(SystemExit, match="changed"):
                D.capprobe_rebind("a" * 40, rb.out)
    with monkeypatch.context() as m:  # an existing unit removed
        orig = D.shard_plan
        m.setattr(D, "shard_plan", lambda: [p for p in orig() if p["unit"] != "case2"])
        with pytest.raises(SystemExit, match="removed"):
            D.capprobe_rebind("a" * 40, rb.out)


def test_canonical_blind_constants_equal_the_current_plans(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(D, "CAMPAIGN", 2)
    assert len(D.CANONICAL_BLIND_EVIDENCE) == len(D.CANONICAL_BLIND_REHEARSAL) == 12
    assert D._blind_entries(D.shard_plan()) == sorted(D.CANONICAL_BLIND_EVIDENCE, key=repr)
    assert D._blind_entries(D.rehearsal_plan()) == sorted(D.CANONICAL_BLIND_REHEARSAL, key=repr)
    D._require_canonical_blind("x", D.shard_plan(), D.rehearsal_plan())


def test_canonical_blind_seeds_equal_the_current_plans(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(D, "CAMPAIGN", 2)
    assert len(D.CANONICAL_BLIND_SEEDS_EVIDENCE) == len(D.CANONICAL_BLIND_SEEDS_REHEARSAL) == 12
    assert D._blind_seeds(D.shard_plan()) == sorted(D.CANONICAL_BLIND_SEEDS_EVIDENCE, key=repr)
    assert D._blind_seeds(D.rehearsal_plan()) == sorted(D.CANONICAL_BLIND_SEEDS_REHEARSAL, key=repr)


def test_rebind_refuses_shifted_blind_seeds_of_an_adding_link(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rb = _Rebind(tmp_path, monkeypatch)
    for which in ("shard_plan", "rehearsal_plan"):
        with monkeypatch.context() as m:
            _plan_patch(
                m,
                which,
                lambda p: {**p, "seed": p["seed"] + 1} if p["unit"] == "case17" else p,
            )
            with pytest.raises(SystemExit, match="canonical blind seeds"):
                D.capprobe_rebind("a" * 40, rb.out)


def _drop(which: str, pred: object, m: pytest.MonkeyPatch) -> None:
    orig = getattr(D, which)
    m.setattr(D, which, lambda: [p for p in orig() if not pred(p)])  # type: ignore[operator]


def _dup(which: str, pred: object, m: pytest.MonkeyPatch) -> None:
    orig = getattr(D, which)
    m.setattr(D, which, lambda: orig() + [p for p in orig() if pred(p)][:1])  # type: ignore[operator]


def test_rebind_requires_the_exact_canonical_blind_plans(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rb = _Rebind(tmp_path, monkeypatch)
    canon = "not exactly the frozen canonical|missing, changed or duplicated"
    cases: list[tuple[str, object, str]] = [
        ("shard_plan", lambda m: _drop("shard_plan", lambda p: p["unit"] == "case21", m), canon),
        (
            "shard_plan",
            lambda m: _drop("shard_plan", lambda p: p["unit"] == "case16" and p["shard"] == 1, m),
            canon,
        ),
        (
            "shard_plan",
            lambda m: _dup("shard_plan", lambda p: p["unit"] == "case17", m),
            canon,
        ),
        (
            "shard_plan",
            lambda m: _plan_patch(
                m,
                "shard_plan",
                lambda p: {**p, "n": 3000, "batches": D.campaign2_batches(3000)}
                if p["unit"] == "case18" and p["shard"] == 1
                else p,
            ),
            "standard histories",
        ),
        (
            "rehearsal_plan",
            lambda m: _drop("rehearsal_plan", lambda p: p["unit"] == "case20", m),
            canon,
        ),
        (
            "rehearsal_plan",
            lambda m: _plan_patch(
                m,
                "rehearsal_plan",
                lambda p: {**p, "n": 40} if p["unit"] == "case16" and p["shard"] == 0 else p,
            ),
            canon,
        ),
        (
            "rehearsal_plan",
            lambda m: _dup("rehearsal_plan", lambda p: p["unit"] == "case19", m),
            canon,
        ),
    ]
    for _, setup, match in cases:
        with monkeypatch.context() as m:
            setup(m)  # type: ignore[operator]
            with pytest.raises(SystemExit, match=match):
                D.capprobe_rebind("a" * 40, rb.out)
    # n changed but batches kept: also refused (standard histories / batches rule)
    with monkeypatch.context() as m:
        _plan_patch(
            m,
            "shard_plan",
            lambda p: {**p, "batches": 31} if p["unit"] == "case20" and p["shard"] == 0 else p,
        )
        with pytest.raises(SystemExit, match="standard histories"):
            D.capprobe_rebind("a" * 40, rb.out)
    doc = D.capprobe_rebind("a" * 40, rb.out)  # the exact canonical set is accepted
    assert doc["chain"][0]["evidence_units"]["canonical_blind_match"] is True


def test_gate_refuses_a_blind_shard_count_other_than_the_canonical(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    probe, rec, _ = _chain_world(tmp_path, monkeypatch)
    D.require_a7_probe_binding("shard", 3, probe, rec)
    cases = (
        ("shard_plan", _drop, lambda p: p["unit"] == "case16" and p["shard"] == 1),
        ("rehearsal_plan", _drop, lambda p: p["unit"] == "case16" and p["shard"] == 1),
        ("shard_plan", _dup, lambda p: p["unit"] == "case21"),
    )
    for k, (which, edit, pred) in enumerate(cases):
        with monkeypatch.context() as m:
            edit(which, pred, m)
            sub = tmp_path / f"w{k}"  # a consistent chain for the altered plans: only the
            sub.mkdir()  # canonical-plan check can refuse
            probe2, rec2, _ = _chain_world(sub, m)
            with pytest.raises(SystemExit, match="canonical blind plans"):
                D.require_a7_probe_binding("shard", 3, probe2, rec2)


def test_gate_refuses_a_shifted_blind_seed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    probe, rec, _ = _chain_world(tmp_path, monkeypatch)
    D.require_a7_probe_binding("shard", 3, probe, rec)
    with monkeypatch.context() as m:
        _plan_patch(
            m, "shard_plan", lambda p: {**p, "seed": p["seed"] + 1} if p["unit"] == "case18" else p
        )
        sub = tmp_path / "seed"
        sub.mkdir()
        probe2, rec2, _ = _chain_world(sub, m)
        with pytest.raises(SystemExit, match="canonical blind seeds"):
            D.require_a7_probe_binding("shard", 3, probe2, rec2)


def test_gate_refuses_a_shifted_nonblind_seed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    probe, rec, _ = _chain_world(tmp_path, monkeypatch)
    D.require_a7_probe_binding("shard", 3, probe, rec)
    with monkeypatch.context() as m:
        _plan_patch(
            m, "shard_plan", lambda p: {**p, "seed": p["seed"] + 1} if p["unit"] == "case1" else p
        )
        sub = tmp_path / "nonblind"
        sub.mkdir()
        probe2, rec2, _ = _chain_world(sub, m)
        with pytest.raises(SystemExit, match="canonical seed maps"):
            D.require_a7_probe_binding("shard", 3, probe2, rec2)


def test_canonical_seed_maps_equal_the_current_plans(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "CAMPAIGN", 2)
    assert len(D.CANONICAL_SEEDS_EVIDENCE) == 58 and len(D.CANONICAL_SEEDS_REHEARSAL) == 67
    assert D._seed_map(D.shard_plan()) == list(D.CANONICAL_SEEDS_EVIDENCE)
    assert D._seed_map(D.rehearsal_plan()) == list(D.CANONICAL_SEEDS_REHEARSAL)
    assert D.CANONICAL_BLIND_SEEDS_EVIDENCE == tuple(
        e for e in D.CANONICAL_SEEDS_EVIDENCE if e[0] in D.BLIND_UNITS
    )
    assert D.CANONICAL_BLIND_SEEDS_REHEARSAL == tuple(
        e for e in D.CANONICAL_SEEDS_REHEARSAL if e[0] in D.BLIND_UNITS
    )
    assert len(D.CANONICAL_BLIND_SEEDS_EVIDENCE) == len(D.CANONICAL_BLIND_SEEDS_REHEARSAL) == 12
    assert D.CANONICAL_SEED_MAPS_SHA256 == D.seed_maps_sha256(
        D._seed_map(D.shard_plan()), D._seed_map(D.rehearsal_plan())
    )


def _rec_doc(chain: list) -> dict:
    """A schema-2 re-binding document for ``chain`` (verified_links derived from the links)."""
    ver = [
        {"index": i, "from_sha": ln.get("from_sha"), "to_sha": ln.get("to_sha"),
         "to_seed_maps_sha256": ln.get("to_seed_maps_sha256")}
        for i, ln in enumerate(chain)
    ]  # fmt: skip
    return {"schema": 2, "kind": "a7-rebinding-chain", "chain": chain, "verified_links": ver}


def _chain_world(tmp: Path, mp: pytest.MonkeyPatch, links: int = 1) -> tuple[Path, Path, list]:
    import hashlib
    import json

    mp.setattr(D, "CAMPAIGN", 2)
    mp.setattr(D, "A7_FROZEN_CAP", 3)
    mp.setattr(D, "A7_FROZEN_SRC_TREE", "0" * 40)
    mp.setattr(D, "git_src_tree", lambda: "0" * 40)
    now, phys = D.driver_inputs_digest(), D.physics_inputs_digest()
    core = D.core_physics_digest()
    ds = ["a" * 64, *("b" * 64 for _ in range(links - 1)), now]
    ps = ["p" * 64, *("q" * 64 for _ in range(links - 1)), phys]
    chain = [{"from_inputs_digest": ds[i], "to_inputs_digest": ds[i + 1],
              "from_physics_digest": ps[i], "to_physics_digest": ps[i + 1],
              "core_physics_digest": core, "from_sha": f"{i:040x}", "to_sha": f"{i + 1:040x}",
              "to_seed_maps_sha256": D.CANONICAL_SEED_MAPS_SHA256}
             for i in range(links)]  # fmt: skip
    for i in range(1, links):
        chain[i]["from_inputs_digest"] = chain[i - 1]["to_inputs_digest"]
        chain[i]["from_physics_digest"] = chain[i - 1]["to_physics_digest"]
    probe = tmp / "cap-probe.json"
    probe.write_text(
        json.dumps({"n_cap": 3, "inputs_digest": "a" * 64, "src_ionmc_tree": "0" * 40})
    )
    mp.setattr(D, "A7_FROZEN_PROBE_SHA256", hashlib.sha256(probe.read_bytes()).hexdigest())
    mp.setattr(D, "A7_FROZEN_INPUTS_SHA256", now)
    rec = tmp / "rebinding.json"
    rec.write_text(json.dumps(_rec_doc(chain)))
    mp.setattr(D, "A7_FROZEN_REBIND_SHA256", hashlib.sha256(rec.read_bytes()).hexdigest())
    return probe, rec, chain


def test_binding_accepts_a_committed_chain_ending_at_the_recomputed_digest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    probe, rec, _ = _chain_world(tmp_path, monkeypatch)
    D.require_a7_probe_binding("shard", 3, probe, rec)
    probe2, rec2, _ = _chain_world(tmp_path, monkeypatch, links=2)  # a two-link chain
    D.require_a7_probe_binding("shard", 3, probe2, rec2)


def test_binding_chain_refusals(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import hashlib
    import json

    msg = "driver inputs changed since the cap probe"
    probe, rec, chain = _chain_world(tmp_path, monkeypatch)

    def put(ch: list) -> None:
        rec.write_text(json.dumps(_rec_doc(ch)))
        monkeypatch.setattr(
            D, "A7_FROZEN_REBIND_SHA256", hashlib.sha256(rec.read_bytes()).hexdigest()
        )

    with monkeypatch.context() as m:  # no chain pinned: the inputs digest drift refuses
        m.setattr(D, "A7_FROZEN_REBIND_SHA256", None)
        with pytest.raises(SystemExit, match=msg):
            D.require_a7_probe_binding("shard", 3, probe, rec)
    with monkeypatch.context() as m:  # the record differs from the pinned sha256
        m.setattr(D, "A7_FROZEN_REBIND_SHA256", "0" * 64)
        with pytest.raises(SystemExit, match="re-binding record differs"):
            D.require_a7_probe_binding("shard", 3, probe, rec)
    with pytest.raises(SystemExit, match="record is missing"):
        D.require_a7_probe_binding("shard", 3, probe, tmp_path / "none.json")
    put([{**chain[0], "from_inputs_digest": "z" * 64}])  # does not start at the probe digest
    with pytest.raises(SystemExit, match="does not start"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put([{**chain[0], "to_inputs_digest": "z" * 64}])  # does not end at the frozen digest
    with pytest.raises(SystemExit, match="does not end"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put([{**chain[0], "to_physics_digest": "z" * 64}])  # last link's physics digest differs
    with pytest.raises(SystemExit, match="physics input differs"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put([{**chain[0], "core_physics_digest": "z" * 64}])  # a core physics input differs
    with pytest.raises(SystemExit, match="core physics input differs"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    with monkeypatch.context() as m:  # a blind unit's tuple altered after the link
        orig = D.shard_plan
        m.setattr(
            D,
            "shard_plan",
            lambda: [{**p, "n": p["n"] + 50} if p["unit"] == "case16" else p for p in orig()],
        )
        monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", D.driver_inputs_digest())
        put([{**chain[0], "to_inputs_digest": D.driver_inputs_digest()}])
        with pytest.raises(SystemExit, match="physics input differs"):
            D.require_a7_probe_binding("shard", 3, probe, rec)
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", D.driver_inputs_digest())
    _, _, chain2 = _chain_world(tmp_path, monkeypatch, links=2)
    put([chain2[0], {**chain2[1], "from_physics_digest": "z" * 64}])
    with pytest.raises(SystemExit, match="physics digests of the chain are not continuous"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put(chain)
    put([{**chain[0], "to_inputs_digest": "b" * 64},
         {**chain[0], "from_inputs_digest": "c" * 64}])  # fmt: skip
    with pytest.raises(SystemExit, match="not continuous"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put([])
    with pytest.raises(SystemExit, match="does not start"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put(chain)
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", "0" * 64)  # frozen digest != chain end
    with pytest.raises(SystemExit, match="does not end"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    monkeypatch.setattr(D, "A7_FROZEN_INPUTS_SHA256", D.driver_inputs_digest())
    monkeypatch.setattr(D, "A7_FROZEN_SRC_TREE", "5" * 40)  # src-tree check is unchanged
    with pytest.raises(SystemExit, match="src/ionmc tree"):
        D.require_a7_probe_binding("shard", 3, probe, rec)


def test_binding_refuses_unverified_or_foreign_seed_map_records(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import hashlib
    import json

    probe, rec, chain = _chain_world(tmp_path, monkeypatch)

    def put(doc: dict) -> None:
        rec.write_text(json.dumps(doc))
        monkeypatch.setattr(
            D, "A7_FROZEN_REBIND_SHA256", hashlib.sha256(rec.read_bytes()).hexdigest()
        )

    good = _rec_doc(chain)
    put(good)
    D.require_a7_probe_binding("shard", 3, probe, rec)
    put({**good, "schema": 1})  # a schema-1 record
    with pytest.raises(SystemExit, match="not schema 2"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put({k: v for k, v in good.items() if k != "verified_links"})
    with pytest.raises(SystemExit, match="verified_links missing"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    foreign = [{**good["verified_links"][0], "to_seed_maps_sha256": "f" * 64}]
    put({**good, "verified_links": foreign})
    with pytest.raises(SystemExit, match="differ from the frozen canonical seed maps"):
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put({**good, "verified_links": [{**good["verified_links"][0], "to_sha": "9" * 40}]})
    with pytest.raises(SystemExit, match="verified_links missing"):  # not the link's own shas
        D.require_a7_probe_binding("shard", 3, probe, rec)
    put(_rec_doc([{**chain[0], "to_seed_maps_sha256": "f" * 64}]))  # the last link's own sha
    with pytest.raises(SystemExit, match="canonical seed maps"):
        D.require_a7_probe_binding("shard", 3, probe, rec)


def test_capprobe_is_refused_once_a7_is_frozen(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "CAMPAIGN", 2)
    D.require_capprobe_ready()
    monkeypatch.setattr(D, "A7_FROZEN_CAP", 6)
    with pytest.raises(SystemExit, match="capprobe refused: A-7 is frozen"):
        D.main(["capprobe", "--case", "1", "--cap", "6", "--shard", "0"])
    monkeypatch.setattr(D, "A7_FROZEN_CAP", None)  # (unfrozen would start a host job: not run)
    monkeypatch.setattr(D, "A7_FROZEN_REBIND_SHA256", "0" * 64)
    with pytest.raises(SystemExit, match="A-7 is already frozen"):
        D.capprobe_summary()


# ---- A-8 addendum 1: the schema-3 source-transition link --------------------------------------
class _Transition:
    """HEAD = 'c' * 40 with src/ionmc tree 1..1 (the chain's last link ended at 'a' * 40, tree
    0..0); the old driver (loaded from 'a' * 40) is the current one: nothing but the tree moved."""

    def __init__(self, tmp: Path, mp: pytest.MonkeyPatch) -> None:
        import json

        self.mp, self.tmp = mp, tmp
        self.text = D.Path(D.__file__).read_text(encoding="utf-8")
        mp.setattr(D, "_driver_source_at", lambda sha: self.text)
        mp.setattr(D, "git_src_tree", lambda: "0" * 40)
        mp.setattr(D, "A7_FROZEN_SRC_TREE", "0" * 40)
        self.d0, self.p0, self.c0 = (D.driver_inputs_digest(), D.physics_inputs_digest(),
                                     D.core_physics_digest())  # fmt: skip
        mp.setattr(D, "A7_FROZEN_INPUTS_SHA256", self.d0)
        mp.setattr(D, "git_src_tree", lambda: "1" * 40)
        mp.setattr(D, "git_state", lambda: ("c" * 40, False))
        mp.setattr(D, "_src_tree_at", lambda sha: "0" * 40)
        maps = D.CANONICAL_SEED_MAPS_SHA256
        link = {"from_sha": "7313726e", "to_sha": "a" * 40, "schema": 2,
                "from_inputs_digest": "9" * 64, "to_inputs_digest": self.d0,
                "from_physics_digest": "8" * 64, "to_physics_digest": self.p0,
                "core_physics_digest": self.c0, "to_seed_maps_sha256": maps,
                "from_seed_maps_sha256": maps,
                "evidence_units": {"added": [], "added_entries": 0}}  # fmt: skip
        self.rec = tmp / "rebinding.json"
        self.rec.write_text(json.dumps({
            "schema": 2, "kind": "a7-rebinding-chain", "chain": [link],
            "verified_links": [{"index": 0, "from_sha": "7313726e", "to_sha": "a" * 40,
                                "to_seed_maps_sha256": maps}]}))  # fmt: skip
        self.log = self.make_log()

    def make_log(self, name: str = "20261215T000000Z-pyref", **kw: object) -> Path:
        import json

        meta = {"commit": "c" * 40, "git_status": "", "exit_code": 0, **kw}
        d = self.tmp / name
        d.mkdir(exist_ok=True)
        (d / "meta.json").write_text(json.dumps(meta))
        (d / "log.txt").write_text(self.log_text())
        cmd = "env .venv/bin/python -m pytest " + D.PYREF_PIN_TEST + " -q -p no:cacheprovider -rA\n"
        (d / "command.txt").write_text(cmd)
        return d

    @staticmethod
    def log_text(drop: str = "", extra: str = "") -> str:
        nodes = [n for n in D.expected_pyref_nodes() if not (drop and drop in n)]
        lines = [f"PASSED {n}" for n in nodes]
        return (
            ".....\n=== short test summary info ===\n"
            + "\n".join(lines)
            + "\n"
            + extra
            + f"{len(nodes)} passed in 3.2s\n"
        )

    def write(self) -> dict:
        doc: dict = D.capprobe_source_transition("a" * 40, self.log, self.rec)
        return doc


def test_source_transition_link_fields_and_the_chain_validator(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import hashlib
    import json

    w = _Transition(tmp_path, monkeypatch)
    doc = w.write()
    link = doc["chain"][-1]
    assert (link["schema"], link["kind"]) == (3, "source-transition")
    assert (link["from_sha"], link["to_sha"]) == ("a" * 40, "c" * 40)
    assert (link["from_src_ionmc_tree"], link["to_src_ionmc_tree"]) == ("0" * 40, "1" * 40)
    assert link["from_core_physics_digest"] == w.c0 != link["to_core_physics_digest"]
    assert link["to_core_physics_digest"] == D.core_physics_digest()
    assert link["core_physics_digest"] == link["to_core_physics_digest"]
    assert (link["from_physics_digest"], link["from_inputs_digest"]) == (w.p0, w.d0)
    assert link["to_physics_digest"] == D.physics_inputs_digest() != w.p0
    assert link["to_inputs_digest"] == D.driver_inputs_digest() != w.d0
    assert link["evidence_units"] == {"added": [], "added_entries": 0}
    assert link["to_seed_maps_sha256"] == D.CANONICAL_SEED_MAPS_SHA256
    py = link["pyref"]
    assert py == {
        "log_dir": "20261215T000000Z-pyref", "log_commit": "c" * 40, "exit_code": 0,
        "summary_line": "19 passed in 3.2s", "n_passed": 19,
        "nodes": D.expected_pyref_nodes(),
        "command": "env .venv/bin/python -m pytest " + D.PYREF_PIN_TEST
        + " -q -p no:cacheprovider -rA",
        "pin_file_sha256": hashlib.sha256((D.ROOT / D.PYREF_PIN_REL).read_bytes()).hexdigest(),
        "snapshot_sha256": hashlib.sha256((D.ROOT / D.PYREF_SNAPSHOT_REL).read_bytes()).hexdigest(),
    }  # fmt: skip
    assert len(doc["chain"]) == 2 and len(doc["verified_links"]) == 2
    assert doc["verified_links"][1]["index"] == 1 and doc["chain"][0]["schema"] == 2
    assert not json.loads(w.rec.read_text())["chain"][1:]  # the function returns, the CLI writes
    # the chain validator accepts it (and a "0 failed" log)
    w.rec.write_text(json.dumps(doc))
    monkeypatch.setattr(
        D, "A7_FROZEN_REBIND_SHA256", hashlib.sha256(w.rec.read_bytes()).hexdigest()
    )
    now = D.driver_inputs_digest()
    D._require_rebind_chain("check", "9" * 64, now, w.rec)
    # (the run-time gate keeps refusing a changed src tree)
    with pytest.raises(SystemExit, match="src/ionmc"):
        D.require_a7_src_tree("shard")

    def put(mut: object) -> None:
        d = json.loads(json.dumps(doc))
        mut(d["chain"])  # type: ignore[operator]
        d["verified_links"] = _rec_doc(d["chain"])["verified_links"]
        w.rec.write_text(json.dumps(d))
        monkeypatch.setattr(
            D, "A7_FROZEN_REBIND_SHA256", hashlib.sha256(w.rec.read_bytes()).hexdigest()
        )

    def refuses(mut: object, match: str) -> None:
        put(mut)
        with pytest.raises(SystemExit, match=match):
            D._require_rebind_chain("check", "9" * 64, now, w.rec)

    refuses(lambda c: c[1].update(to_core_physics_digest="z" * 64), "not its to-value")
    refuses(
        lambda c: c[1].update(to_core_physics_digest="z" * 64, core_physics_digest="z" * 64),
        "differs from the last",
    )
    refuses(lambda c: c[1].update(core_physics_digest="z" * 64), "not its to-value")
    refuses(lambda c: c[1].update(from_core_physics_digest="z" * 64), "does not chain")
    refuses(lambda c: c[1].update(from_src_ionmc_tree="z" * 40), "does not chain")
    refuses(lambda c: c[1].update(to_src_ionmc_tree="z" * 40), "differs from the last")
    refuses(lambda c: c[1]["pyref"].update(exit_code=1), "PY-REF record")
    refuses(lambda c: c[1]["pyref"].update(log_commit="d" * 40), "PY-REF record")
    refuses(lambda c: c[1]["pyref"].pop("nodes"), "PY-REF nodes")
    refuses(lambda c: c[1]["pyref"].update(nodes=c[1]["pyref"]["nodes"][:-1]), "PY-REF nodes")
    refuses(lambda c: c[1]["pyref"]["nodes"].append("x::extra"), "PY-REF nodes")
    refuses(lambda c: c[1]["pyref"].update(n_passed=18), "n_passed")
    refuses(lambda c: c[1]["pyref"].update(exit_code=2), "PY-REF record")
    refuses(lambda c: [c[1]["pyref"].pop(k) for k in ("nodes", "n_passed", "command")],
            "PY-REF nodes")  # fmt: skip
    refuses(lambda c: c[1]["pyref"].update(command="python -m pytest x.py -rA -k a"), "command")
    refuses(lambda c: c[1]["pyref"].update(pin_file_sha256="z"), "64-hex")
    refuses(lambda c: c[1]["pyref"].update(pin_file_sha256="0" * 64), "may change only")
    refuses(lambda c: c[1]["pyref"].update(snapshot_sha256="0" * 64), "may change only")
    refuses(lambda c: c[1].update(evidence_units={"added": ["case1"], "added_entries": 0}),
            "evidence units are not unchanged")  # fmt: skip
    refuses(lambda c: c[1].pop("pyref"), "required field is missing")
    refuses(lambda c: c[1].update(schema=2), "kind / schema")
    refuses(lambda c: c[1].update(to_physics_digest="z" * 64), "physics input differs")
    refuses(lambda c: c.append({**c[0], "from_inputs_digest": c[1]["to_inputs_digest"]}),
            "follows one|not continuous|does not end")  # fmt: skip
    refuses(lambda c: c.reverse(), "does not start|starts the chain")
    refuses(lambda c: c[0].update(core_physics_digest="y" * 64), "does not chain")
    with monkeypatch.context() as m:  # HEAD moved on without a link
        m.setattr(D, "git_src_tree", lambda: "2" * 40)
        put(lambda c: None)
        with pytest.raises(SystemExit, match="differs|does not end"):
            D._require_rebind_chain("check", "9" * 64, D.driver_inputs_digest(), w.rec)
    # a schema-2 re-binding is no longer accepted once a transition is recorded
    w.rec.write_text(json.dumps(doc))
    with pytest.raises(SystemExit, match="source-transition link"):
        D.capprobe_rebind("a" * 40, w.rec)


def test_source_transition_second_link_chains_from_the_first(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import json

    w = _Transition(tmp_path, monkeypatch)
    doc = w.write()
    w.rec.write_text(json.dumps(doc))
    first = doc["chain"][1]
    monkeypatch.setattr(D, "git_state", lambda: ("e" * 40, False))
    monkeypatch.setattr(D, "git_src_tree", lambda: "2" * 40)
    monkeypatch.setattr(D, "_src_tree_at", lambda sha: "1" * 40)
    # the 'old' driver is read at the first link's to-SHA; its digests at tree 1..1 are the link's
    log2 = w.make_log("20261215T010000Z-pyref2", commit="e" * 40)
    doc2 = D.capprobe_source_transition("c" * 40, log2, w.rec)
    second = doc2["chain"][2]
    assert second["from_src_ionmc_tree"] == "1" * 40 == first["to_src_ionmc_tree"]
    assert second["to_src_ionmc_tree"] == "2" * 40
    assert second["from_core_physics_digest"] == first["to_core_physics_digest"]
    assert second["from_inputs_digest"] == first["to_inputs_digest"]
    assert second["from_physics_digest"] == first["to_physics_digest"]
    assert [v["index"] for v in doc2["verified_links"]] == [0, 1, 2]
    assert doc2["chain"][:2] == doc["chain"]


def test_source_transition_refuses(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import json

    w = _Transition(tmp_path, monkeypatch)
    before = w.rec.read_bytes()

    def refused(match: str, log: Path | None = None, from_sha: str = "a" * 40) -> None:
        with pytest.raises(SystemExit, match=match):
            D.capprobe_source_transition(from_sha, log or w.log, w.rec)

    with monkeypatch.context() as m:  # a dirty tree
        m.setattr(D, "git_state", lambda: ("c" * 40, True))
        refused("dirty")
    refused("lacks meta.json", tmp_path / "nonexistent")
    refused("not run at HEAD", w.make_log("l1", commit="d" * 40))
    refused("dirty tree", w.make_log("l2", git_status=" M src/x.py\n"))
    refused("exit code", w.make_log("l3", exit_code=1))
    refused("exit code", w.make_log("l3b", exit_code=None))
    for name, text, match in (
        ("l4", ".....\n", "no passed test"),
        ("l5", "3 failed, 16 passed in 1s\n", "reports a failure"),
        ("l6", "19 passed, 1 failed in 1s\n", "reports a failure"),
        ("l7", "19 passed, 1 error in 1s\n", "PASSED nodes differ"),
    ):
        d = w.make_log(name)
        (d / "log.txt").write_text(text)
        refused(match, d)
    base = "env .venv/bin/python -m pytest " + D.PYREF_PIN_TEST
    for i, (cmd, match) in enumerate((
        ("env .venv/bin/python -m pytest tests/ionmc -q -rA\n", "does not name exactly"),
        (base + " tests/ionmc/other.py -rA\n", "does not name exactly"),
        (base + " -q\n", "lacks -rA"),
        ("env python " + D.PYREF_PIN_TEST + " -rA\n", "not a pytest invocation"),
        (base + " -q -rA -k pin_file_is_complete\n", "selection"),
        (base + " -rA -m lv\n", "selection"),
        (base + " -rA --deselect x\n", "selection"),
        (base + " -rA -x\n", "selection"),
        (base + " -rA --maxfail=1\n", "selection"),
        (base + " -rA --lf\n", "selection"),
        (base + " -rA --ff\n", "selection"),
        ("env .venv/bin/python -m pytest " + D.PYREF_PIN_TEST + "::test_pyref_pin -rA\n",
         "node-id suffix"),
    )):  # fmt: skip
        d = w.make_log(f"c{i}")
        (d / "command.txt").write_text(cmd)
        refused(match, d)
    for name, text, match in (
        (
            "s1",
            _Transition.log_text().replace("19 passed in", "19 passed, 1 warning in"),
            "no clean pytest summary",
        ),
        (
            "s2",
            _Transition.log_text().replace("19 passed in", "19 passed, 1 skipped in"),
            "no clean pytest summary",
        ),
        (
            "s3",
            _Transition.log_text().replace("19 passed in", "18 passed in"),
            "no clean pytest summary",
        ),
        (
            "s4",
            _Transition.log_text().replace("19 passed in 3.2s", "19 passed in 3.2s, 1 deselected"),
            "no clean pytest summary",
        ),
        ("n1", _Transition.log_text(extra="SKIPPED [1] x.py:91: LV tier\n"), "non-PASSED"),
        ("n2", _Transition.log_text(extra="FAILED " + D.PYREF_PIN_TEST + "::x\n"), "non-PASSED"),
        ("n3", _Transition.log_text(extra="XFAIL " + D.PYREF_PIN_TEST + "::x\n"), "non-PASSED"),
        ("n4", _Transition.log_text(drop="p9_campaign_main"), "PASSED nodes differ"),
        ("n5", _Transition.log_text(drop="[P4]"), "PASSED nodes differ"),
        (
            "n6",
            _Transition.log_text(extra="PASSED " + D.PYREF_PIN_TEST + "::extra\n"),
            "PASSED nodes differ",
        ),
    ):
        d = w.make_log(name)
        (d / "log.txt").write_text(text)
        refused(match, d)
    refused("not the chain's current to_sha", from_sha="b" * 40)
    with monkeypatch.context() as m:  # the from-SHA's tree is not the frozen one
        m.setattr(D, "_src_tree_at", lambda sha: "9" * 40)
        refused("src/ionmc tree is not")
    with monkeypatch.context() as m:  # the chain's last digests are not the from-SHA's
        m.setattr(D, "A7_FROZEN_SRC_TREE", "0" * 40)
        d = json.loads(w.rec.read_text())
        d["chain"][0]["to_physics_digest"] = "7" * 64
        w.rec.write_text(json.dumps(d))
        refused("does not reproduce")
        w.rec.write_bytes(before)
    with monkeypatch.context() as m:  # a core input other than the tree changed
        m.setattr(D, "EVIDENCE_TABLE_ID", "f" * 64)
        refused("other than the src/ionmc tree")
    orig = D.shard_plan
    with monkeypatch.context() as m:  # an evidence unit's seed (hence a blind seed) changed
        m.setattr(D, "shard_plan", lambda: [
            {**p, "seed": p["seed"] + 1} if p["unit"] == "case16" and p["shard"] == 0 else p
            for p in orig()])  # fmt: skip
        refused("units / seeds differ")
    with monkeypatch.context() as m:  # an evidence unit's physics changed
        m.setattr(D, "shard_plan", lambda: [
            {**p, "n": p["n"] + 50} if p["unit"] == "case1" else p for p in orig()])  # fmt: skip
        refused("other than the src/ionmc tree")
    with monkeypatch.context() as m:  # a unit removed
        m.setattr(D, "shard_plan", lambda: [p for p in orig() if p["unit"] != "case16"])
        refused("other than the src/ionmc tree")
    assert w.rec.read_bytes() == before  # nothing is written on a refusal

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

    with pytest.raises(SystemExit, match="capprobe"), D.forced_cap_override(5):
        pass
    assert reference.ION_GENERATION_CAP == D.FROZEN_GENERATION_CAP == 3


def test_run_shard_refuses_a_nonfrozen_cap(monkeypatch: pytest.MonkeyPatch) -> None:
    from ionmc.transport import reference

    monkeypatch.setattr(D, "A7_FROZEN_CAP", 3)
    monkeypatch.setattr(reference, "ION_GENERATION_CAP", 6)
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
        assert reference.ION_GENERATION_CAP == 3


def test_candidates_and_bound() -> None:
    from ionmc.transport.run import CONS5_BOUNDS

    assert D.CAPPROBE_CHOICES == (5, 6)
    assert D.CAPPROBE_BOUND == CONS5_BOUNDS["generation_cap_overflow"] == 1e-3


def test_binomial_upper_bound() -> None:
    assert D.binom_upper(0, 10_000) == pytest.approx(1 - 0.05 ** (1 / 10_000), rel=1e-6)
    assert D.binom_upper(5, 10_000) > 5e-4


def _cases(k5: list[int], k6: list[int], n: int = 10_000) -> dict:
    return {
        5: {f"case{i}": (n, k) for i, k in enumerate(k5)},
        6: {f"case{i}": (n, k) for i, k in enumerate(k6)},
    }


def test_choice_rule_smallest_cap_whose_upper_bound_meets_the_criterion() -> None:
    # upper95(k = 0, n = 1e4) = 3e-4 and upper95(k = 2) pass; upper95(k = 5) > 1e-3 fails
    assert D.binom_upper(2, 10_000) <= 1e-3 < D.binom_upper(5, 10_000)
    ch = D.capprobe_choice(_cases([0, 2], [0, 0]))
    assert ch["n_cap"] == 5 and not ch["stop"]
    ch = D.capprobe_choice(_cases([0, 6], [0, 2]))
    assert ch["n_cap"] == 6 and not ch["stop"]
    assert ch["by_cap"]["5"]["max_upper95"] > ch["by_cap"]["5"]["max_overflow"]


def test_choice_rule_point_estimate_passes_but_upper_bound_fails() -> None:
    k = 5  # 5e-4 <= 1e-3 as a point estimate, but upper95(5) > 1e-3
    assert k / 10_000 <= D.CAPPROBE_BOUND < D.binom_upper(k, 10_000)
    ch = D.capprobe_choice(_cases([k], [0]))
    assert ch["n_cap"] == 6 and ch["by_cap"]["5"]["meets_bound"] is False


def test_choice_rule_stop_when_no_cap_meets() -> None:
    ch = D.capprobe_choice(_cases([60, 0], [30, 0]))
    assert ch["n_cap"] is None and ch["stop"] is True


def test_seed_plan_row13_layout_and_ledger() -> None:
    from tests.ionmc import test_v3_009_seed_families as SF

    plan = D.capprobe_plan()
    cases = [c[0] for c in D.CAPPROBE_CASES]
    assert cases == [*range(1, 14), *range(16, 22)] and len(plan) == 38
    for p in plan:
        i = cases.index(p["case"])
        assert p["k"] == i + 20 * (p["cap"] - 5) and p["shard"] == 0
        assert p["seed"] == 20901300 + p["k"]
        assert p["n"] >= 1e4 and p["control"] == "none" and p["nuclear"]
    assert {p["cap"] for p in plan} == {5, 6}
    assert {p["case"] for p in plan if p["thin"]} == {11, 12, 13, 19, 20, 21}
    led = D.capprobe_ledger()
    assert len(led["entries"]) == 76
    seeds = [e["seed"] for e in led["entries"]]
    assert len(seeds) == len(set(seeds))
    assert max(e["k"] for e in led["entries"]) == 18 + 20 + 50 < SF.FRAG9_K_MAX + 1
    assert set(seeds) <= SF.frag9_seeds()
    assert not {s["seed"] for s in D.ledger()["entries"]} & set(seeds)  # evidence ledger
    assert not set(seeds) & {7, 12345}  # the attribution probes use fixed seeds 7 and 12345
    assert {e["status"] for e in led["entries"]} == {"planned", "planned-contingent"}
    s1 = D.capprobe_entry(3, 6, 1)
    assert s1["k"] == D.capprobe_entry(3, 6, 0)["k"] + 50 and s1["shard"] == 1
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
        ["capprobe", "--case", "14", "--cap", "5"],  # P-CUT case: not in the probe
        ["capprobe", "--case", "1", "--cap", "4"],  # 4 is not a candidate
        ["capprobe", "--case", "1"],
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
    assert D.A7_FROZEN_CAP is None


@pytest.mark.parametrize("argv", [["capprobe", "--case", "1", "--cap", "5"],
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
    with pytest.raises(SystemExit, match=r"A-7 is not frozen \(cap\)"):
        D.main(argv)
    monkeypatch.setattr(D, "A7_FROZEN_CAP", 5)  # frozen at 5 but the engine runs at 3
    assert reference.ION_GENERATION_CAP == 3
    with pytest.raises(SystemExit, match=r"A-7 is not frozen \(cap\)"):
        D.main(argv)


def test_frozen_cap_is_campaign_aware(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "CAMPAIGN", 1)
    assert D.frozen_cap() == D.FROZEN_GENERATION_CAP == 3
    monkeypatch.setattr(D, "CAMPAIGN", 2)
    assert D.frozen_cap() is None
    monkeypatch.setattr(D, "A7_FROZEN_CAP", 5)
    assert D.frozen_cap() == 5


def test_summary_refused_once_the_cap_is_frozen(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "A7_FROZEN_CAP", 5)
    with pytest.raises(SystemExit, match="already frozen"):
        D.capprobe_summary()


# ---- summary binding with synthetic records -----------------------------------------------------
SHA = "a" * 40


def _record(case: int, cap: int, shard: int, k: int = 0, n: int = 10_000) -> dict:
    p = D.capprobe_entry(case, cap, shard)
    return {
        "schema": 2, "kind": "cap-probe", "plan": p, "case": case, "cap": cap, "shard": shard,
        "n": n, "seed": p["seed"],
        "counters": {"generation_cap_overflow": k, "fragment_above_domain": 0,
                     "secondary_proton_above_250": 3, "partition_failure": 0,
                     "fragment_untabulated": 0, "partition_lambda_fallback": 0},
        "overflow": k / n, "code_sha": SHA, "dirty": False,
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
        mp.setattr(D, "_git_is_ancestor", lambda a, b: True)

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
                self.put(_record(c, cap, 0, (k or {}).get((c, cap), 0)))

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
    tree.full({(4, 5): 9})  # case 4 at cap 5: upper bound > 1e-3, cap 6 clean
    doc = _summ(tree)
    assert doc["n_cap"] == 6 and not doc["stop"] and doc["code_sha"] == SHA
    assert len(tree.calls) == 38
    rid, argv = next(c for c in tree.calls if c[0] == "RUN-case4-cap5")
    assert argv == D.capprobe_argv(D.capprobe_entry(4, 5, 0))
    row = doc["records"]["case4-cap5"][0]
    assert row["run_id"] == "RUN-case4-cap5" and row["seed"] == D.capprobe_entry(4, 5)["seed"]
    assert row["counters"]["secondary_proton_above_250"] == 3 and row["n"] == 10_000
    assert row["upper95"] > row["overflow"] == 9e-4 and row["code_sha"] == SHA


def test_summary_sums_a_contingent_second_shard(tree: _Tree) -> None:
    tree.full()
    tree.put(_record(1, 5, 1, k=1))
    doc = _summ(tree)
    assert doc["by_cap"]["5"]["cases"]["case1"]["n"] == 20_000
    assert doc["by_cap"]["5"]["cases"]["case1"]["k"] == 1


def _refuse(tree: _Tree, match: str) -> None:
    with pytest.raises(SystemExit, match=match):
        _summ(tree)


def test_summary_refuses_a_missing_record(tree: _Tree) -> None:
    tree.full()
    next(tree.gen.glob("RUN-case7-cap6/v3009/capprobe/*.json")).unlink()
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
        (lambda r: r.update(code_sha="b" * 40), "code sha"),
        (lambda r: r.update(table_id="0" * 64), "campaign 2"),
        (lambda r: r.update(table_request="0" * 64), "campaign 2"),
        (lambda r: r.update(stopping_model="bethe-ionmc-v2"), "campaign 2"),
        (lambda r: r.update(host_env_before_numpy=False), "campaign 2"),
        (lambda r: r.update(cap=4), "not a planned"),
        (lambda r: r.update(cap=6), "not a planned"),  # the file is case7-cap5.json
        (lambda r: r["plan"].update(thin=not r["plan"]["thin"]), "plan differs"),
        (lambda r: r["plan"].update(n=20_000), "plan differs"),
        (lambda r: r.update(shard=1), "not a planned"),
    ],
)
def test_summary_refuses_altered_records(tree: _Tree, mutate: object, match: str) -> None:
    tree.full()
    rec = _record(7, 5, 0)
    mutate(rec)  # type: ignore[operator]
    tree.put(rec, name=D.capprobe_file_name(7, 5, 0), rid="RUN-case7-cap5")
    _refuse(tree, match)


def test_summary_refuses_a_duplicate_seed(tree: _Tree) -> None:
    tree.full()
    other = _record(8, 5, 0)
    other["seed"] = D.capprobe_entry(7, 5)["seed"]
    tree.put(other)
    _refuse(tree, "seed")  # the ledger check fires first; the seed is never accepted twice


def test_summary_refuses_a_too_small_sample(tree: _Tree) -> None:
    tree.full()
    tree.put(_record(7, 5, 0, n=9_999), rid="RUN-case7-cap5")
    _refuse(tree, "plan differs|n = ")


def test_summary_refuses_an_ancestor_failure(tree: _Tree, monkeypatch: pytest.MonkeyPatch) -> None:
    tree.full()
    monkeypatch.setattr(D, "_git_is_ancestor", lambda a, b: False)
    _refuse(tree, "ancestor")


def test_summary_refuses_a_wrong_host_command(tree: _Tree) -> None:
    tree.full()
    tree.bad_argv["RUN-case7-cap5"] = [*D.capprobe_argv(D.capprobe_entry(7, 5)), "--n", "1"]
    _refuse(tree, "planned command")


def test_summary_refuses_a_record_altered_after_publication(tree: _Tree) -> None:
    tree.full()
    f = next(tree.gen.glob("RUN-case7-cap5/v3009/capprobe/*.json"))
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
    p = {**D.capprobe_entry(3, 5), "n": 6, "batches": 2}
    f = D.run_capprobe(p, tmp_path)
    rec = json.loads(f.read_text())
    assert f.name == "case3-cap5.json" and rec["cap"] == 5 and rec["seed"] == 20901302
    assert caps == [5]  # the requested candidate, exactly
    assert rec["overflow"] == rec["counters"]["generation_cap_overflow"] / 6
    assert set(rec["counters"]) == {"generation_cap_overflow", "fragment_above_domain",
                                    "secondary_proton_above_250", "partition_failure",
                                    "fragment_untabulated",
                                    "partition_lambda_fallback"}  # fmt: skip
    assert reference.ION_GENERATION_CAP == 3 and D._CAPPROBE_ACTIVE is False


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
        ["--case", str(D.CAPPROBE_CASES[0][0]), "--cap", "5"] if cmd == "capprobe" else []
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
    # a sealed summary's eff digest and table id reproduce through the verification path
    root = Path(__file__).resolve().parents[2] / "validation/results/nuclear/v3-009"
    summ = json.loads((root / "summary-att-He.json").read_text())
    plan = next(p for p in D.shard_plan() if p["unit"] == "att-He")
    monkey = pytest.MonkeyPatch()
    try:
        monkey.setattr(D, "CAMPAIGN", 1)
        cfg_ = D.build_config(
            plan, plan["n"], plan["batches"], plan["seed"], D._evidence_table(), {}
        )
        eff = D._validate(cfg_)
    finally:
        monkey.undo()
    assert not eff.runnable
    assert D.eff_digest(eff) == summ["eff_digest"] and D._loaded_table_id(eff) == tid

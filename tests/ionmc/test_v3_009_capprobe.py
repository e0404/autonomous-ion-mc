"""V3-009 A-7(iii) cap probe: override refusal, histogram arithmetic, choice rule, seed plan.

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

    with pytest.raises(SystemExit, match="capprobe"), D.forced_chain_probe():
        pass
    assert reference.ION_GENERATION_CAP == D.FROZEN_GENERATION_CAP == 3


def test_run_shard_refuses_a_nonfrozen_cap(monkeypatch: pytest.MonkeyPatch) -> None:
    from ionmc.transport import reference

    monkeypatch.setattr(reference, "ION_GENERATION_CAP", 6)
    with pytest.raises(SystemExit, match="frozen"):
        D.run_shard({})


def test_probe_restores_engine_and_records_reached_points(monkeypatch: pytest.MonkeyPatch) -> None:
    from ionmc.transport import reference

    orig = reference._Reference._candidate
    monkeypatch.setattr(D, "_CAPPROBE_ACTIVE", True)
    with D.forced_chain_probe() as pr:
        assert reference.ION_GENERATION_CAP == D.CAP_PROBE == 6
        assert reference._Reference._candidate is not orig
        pr.reached(0, 1)
        pr.reached(0, 3)
        pr.reached(0, 2)
        pr.reached(2, 6)
    assert reference.ION_GENERATION_CAP == 3 and reference._Reference._candidate is orig
    assert pr.gmax == {0: 3, 2: 6} and pr.per_gen == [0, 1, 1, 1, 0, 0, 1]


def test_histogram_arithmetic() -> None:
    hist = D.histogram({0: 3, 1: 0, 2: 6, 5: 4, 6: 3}, 10, 6)
    assert hist == {"-1": 5, "0": 1, "1": 0, "2": 0, "3": 2, "4": 1, "5": 0, "6": 1}
    assert sum(hist.values()) == 10
    assert D.ge_counts(hist, 6) == {"3": 4, "4": 2, "5": 1, "6": 1}


def test_binomial_upper_bound() -> None:
    assert D.binom_upper(0, 10_000) == pytest.approx(1 - 0.05 ** (1 / 10_000), rel=1e-6)
    assert D.binom_upper(5, 10_000) > 5e-4


def _cases(ge: dict[str, list[int]], n: int = 10_000) -> dict:
    return {
        f"case{i}": (n, {str(c): v[c - 3] for c in range(3, 7)}) for i, v in enumerate(ge.values())
    }


def test_choice_rule_smallest_cap_meeting_bound_at_every_case() -> None:
    ok = [100, 4, 0, 0]  # c = 3..6 counts; 4 / 1e4 = 4e-4 <= 5e-4 at c = 4
    ch = D.capprobe_choice(_cases({"a": ok, "b": [50, 2, 0, 0]}))
    assert ch["n_cap"] == 4 and not ch["stop"]
    ch = D.capprobe_choice(_cases({"a": ok, "b": [90, 20, 5, 0]}))  # case b needs c = 6? 5e-4 at 5
    assert ch["n_cap"] == 5
    ch = D.capprobe_choice(_cases({"a": ok, "b": [90, 20, 6, 0]}))
    assert ch["n_cap"] == 6
    assert ch["by_cap"]["5"]["max_upper95"] > ch["by_cap"]["5"]["max_overflow"]


def test_choice_rule_stop_when_no_cap_meets() -> None:
    ch = D.capprobe_choice(_cases({"a": [900, 200, 60, 6]}))
    assert ch["n_cap"] is None and ch["stop"] is True


def test_seed_plan_row13_and_no_collisions() -> None:
    plan = D.capprobe_plan()
    assert [p["case"] for p in plan] == [*range(1, 14), *range(16, 22)]
    assert [p["seed"] for p in plan] == [20901300 + k for k in range(19)]
    assert all(p["n"] >= 1e4 and p["control"] == "none" and p["nuclear"] for p in plan)
    thin = {p["case"] for p in plan if p["thin"]}
    assert thin == {11, 12, 13, 19, 20, 21}
    led = D.capprobe_ledger()
    seeds = [e["seed"] for e in led["entries"]]
    assert len(seeds) == len(set(seeds)) == 38
    assert max(seeds) == 20901300 + 18 + 50
    guard = {s["seed"] for s in D.ledger()["entries"]}  # evidence ledger families
    assert not guard & set(seeds)
    assert {e["status"] for e in led["entries"]} == {"planned", "planned-contingent"}


def test_cli_capprobe_arguments() -> None:
    with pytest.raises(SystemExit) as e:
        D.main(["capprobe", "--case", "14"])  # P-CUT case: not part of the probe
    assert e.value.code == 2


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
    p = {**D.capprobe_plan()[2], "n": 6, "batches": 2, "ion": "C", "e_per_u": 200.0}
    f = D.run_capprobe(p, tmp_path)
    rec = json.loads(f.read_text())
    assert f.name == "case3.json" and rec["cap_probe"] == 6 and rec["seed"] == 20901302
    h = rec["g_max_histogram"]
    assert sum(h.values()) == rec["n"] == 6
    assert rec["ge_counts"]["3"] == sum(v for g, v in h.items() if int(g) >= 3)
    assert sum(rec["reached_per_generation"]) >= sum(v for g, v in h.items() if g != "-1")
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
    assert D.CAMPAIGN2_TABLE_ID.startswith("2a609c61")


@pytest.mark.parametrize("cmd", ["shard", "prof1", "capprobe"])
def test_run_commands_refuse_campaign_1(cmd: str, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "CAMPAIGN", 2)
    argv = [cmd, "--campaign", "1"] + (
        ["--case", str(D.CAPPROBE_CASES[0][0])] if cmd == "capprobe" else []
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
            "2a609c61f9ee7ea6f29baa6a338ae5d41272132847694cfaf5a3f1feb8b69291",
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

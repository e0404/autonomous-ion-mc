"""V3-009 campaign-3 grader (``v3009_grade.py c3``) on SYNTHETIC summaries, predicates, topas-c3
records and a fake git only (no real comparison, no TOPAS run, no ``seal_problem``).  Not a clinical
claim."""

# ruff: noqa: E501
from __future__ import annotations

import hashlib
import importlib
import importlib.util
import json
import os
import stat
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NUC = ROOT / "validation/scripts/nuclear"
sys.path.insert(0, str(NUC))


def _mod(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


G = _mod("v3009_grade_c3test", NUC / "v3009_grade.py")
C = importlib.import_module("v3009_c3")
REC = G._records()


def _without_run_head_notes(text: str) -> str:
    """The plan text with every fenced ```json run-head-note block removed: the real plan carries the
    campaign-3 run-head note since bde514e5, and the synthetic history below adds its own note, so a
    verbatim copy would hold two distinct notes (the designation is immutable). Sentences stay intact."""
    head, *chunks = text.split("```json")
    out = [head]
    for chunk in chunks:
        body, _, rest = chunk.partition("```")
        try:
            d = json.loads(body)
        except ValueError:
            d = None
        if isinstance(d, dict) and d.get("kind") == "run-head-note":
            out.append(rest)
        else:
            out.append("```json" + chunk)
    return "".join(out)


REAL_PLAN = _without_run_head_notes((ROOT / "validation/plans/v3-009-acceptance.md").read_text())
HEX = {k: c * 40 for k, c in zip("EUSTHRQ", "abcdef0", strict=False)}  # synthetic 40-hex commit ids
NOTE = {"evidence_sha": HEX["E"], "sealing_head_sha": HEX["T"], "seal_manifest_commit": HEX["U"],
        "seal_review_id": "REVIEW-" + "1" * 32, "seal_review_head": HEX["H"],
        "validation_id": "VAL-20261224-203933-abcdef", "campaign": 3}  # fmt: skip
ZP = {"He": 2, "C": 6, "O": 8}
CASE_ION = {22: "He", 23: "C", 24: "O", 25: "He", 26: "C", 27: "O"}
EST_B, EST_K = {"S": (0.3845, 0.001), "P": (1.0, 0.005)}, {"S": (0.4326, 0.001), "P": (0.9, 0.005)}


def sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def rid(c: int, p: int) -> str:
    return f"RUN-{c}-{p}"


@pytest.fixture(autouse=True)
def _builder_outcome_check(monkeypatch: Any) -> None:
    """One shared records module; the builder's log-directory validation of the seal outcome needs
    the real logged-runner files, so it is replaced by a stub that records its call (it is covered
    by the builder tests)."""
    monkeypatch.setattr(G, "_records", lambda: REC)
    monkeypatch.setattr(
        REC, "check_seal_outcome_c3", lambda text, recs, **kw: SPY.append((text, recs, kw)) or []
    )
    SPY.clear()


SPY: list[Any] = []


def counters(n: int, bad: bool = False) -> dict[str, Any]:
    cnt = {k: 0 for k in (*G.COUNT_BOUNDS, *G.FROZEN_EXACT_ZERO)}
    if bad:
        cnt["partition_failure"] = n
    fr = {k: cnt[k] / n for k in G.COUNT_BOUNDS} | {G.ENERGY_FRACTION: 0.0}
    c = {"n_histories": n, "counts": cnt, "fractions": fr, "bounds": G.FROZEN_STORED_BOUNDS}
    return {"combined": c}


def idd(good: bool) -> list[float]:
    y = [0.0] * 400
    y[99] = 1.0
    y[150], y[200] = (0.05, 0.0) if good else (0.5, 0.5)
    return y


def tails() -> list[float]:
    import numpy as np

    y = np.asarray(idd(True))
    return [float(v) for v in G.O.tail_fractions(G.O.centres(y.size, 1.0), y, 100.0)]


def point(zp: int) -> dict[str, Any]:
    y = idd(True)
    th = {f"z{z}": 0.3 for z in range(1, zp) if z >= zp - 2}
    return {"r80_t_mm": 100.0, "r20_minus_r80_mm": 4.0, "s_xstar_all_gen": 0.5,
            "plane_values": {f"z{z}": [1.0] * 4 for z in range(1, zp)}, "tail_fractions": tails(),
            "idd_peak_fraction": max(y) / sum(y),
            "lateral_second_moment_mm2": {"z1": [4.0, 4.0], "z2": [4.0, 4.0]},
            "thin_partial": th, "thin_partial_pa": th, "thin_partial_pv": th}  # fmt: skip


def estimators(
    comps: list[dict[str, Any]], ion: str, arm: str, est: dict[str, Any]
) -> list[dict[str, Any]]:
    out = []
    for cp in comps:
        key = G.estimator_key(cp)
        if key and cp["proj"] == ion:
            m, se = (
                (
                    est.get(cp["id"])
                    or (EST_B if arm == "B" else EST_K)["S" if cp["row"] == "ATT" else "P"]
                )[:2]
                if cp["id"] not in est
                else est[cp["id"]][arm]
            )
            out.append(
                {"name": key, "values": [m] * 10, "mean": m, "se": se, "n_valid": 10, "combined": m}
            )
    return out


def summary(
    unit: str,
    case: int,
    arm: str | None,
    control: str,
    good: bool,
    comps: list[dict[str, Any]],
    est: dict[str, Any],
    cons5_bad: bool = False,
    nn: int = 20000,
    lat_bad: bool = False,
) -> dict[str, Any]:
    ion, zp = CASE_ION[case], ZP[CASE_ION[case]]
    off = "tdfulln" in unit
    s: dict[str, Any] = {"unit": unit, "case": case, "arm": arm, "control": control, "n": nn,
                         "r80_mm": 100.0 if good else 110.0, "r20_minus_r80_mm": 4.0,
                         "idd_mev_per_primary_1mm": idd(good), "nuclear": not off}  # fmt: skip
    if off:
        s["control"], s["effective_control"] = "nuclear-off", "none"  # the sealed representation
        s["r80_batch_se_mm"], s["tail_fractions_r80_plus_1_to_10cm"] = 0.01, tails()
        return s
    thin = case >= 25
    n = 20 if thin else 200
    s["counters_summary"] = counters(nn, cons5_bad)
    s["survival_primary_zp"] = [0.5 if good else 0.25] * n
    fl = {str(z): [1.0 if good else 2.0] * n for z in range(1, zp + 1)}
    if thin:
        fl = {str(z): [1.0] * (n - 1) + [0.3 if good else 0.9] for z in range(1, zp)} | {
            str(zp): [1.0] * n
        }
    s["fluence_per_z_2mm"] = fl
    s["lateral_second_moment_mm2_z1_z2_at_0p5_0p95_r80"] = {
        "1": [4.0 if good and not lat_bad else 16.0] * 2,
        "2": [4.0 if good and not lat_bad else 16.0] * 2,
    }
    s["sr1"] = {"M_estimate": 0.01}
    s["super_batches"] = {"B": 10, "estimators": estimators(comps, ion, arm or "B", est)}
    return s


def comp(
    id_: str,
    row: str,
    case: int,
    z: int | None,
    frac: float | None,
    sign: int,
    label: str = "non-discriminating (below threshold)",
) -> dict[str, Any]:
    d = {"id": id_, "row": row, "case": case, "proj": CASE_ION[case], "z": z, "plane_frac": frac,
         "predicted_sign": sign, "label": label, "can_contradict_K": True, "tol": 0.25}  # fmt: skip
    if row == "ATT":
        d |= {"S_B": 0.3845, "S_K": 0.4326}
    return d


def components() -> list[dict[str, Any]]:
    out = []
    for ion, (dc, tc) in G.C3_ION_CASES.items():
        zp = ZP[ion]
        out.append(comp(f"ATT-{ion}", "ATT", dc, zp, 0.9, -1 if ion == "C" else 0,
                        "DISCRIMINATING" if ion == "C" else "cannot support K"))  # fmt: skip
        out.append(comp(f"BUILD-Z-{ion}-z1-p0.25", "BUILD-Z", dc, 1, 0.25, -1,
                        "DISCRIMINATING" if ion == "C" else "n/a"))  # fmt: skip
        if ion != "He":
            out.append(comp(f"BUILD-Z-{ion}-z3-p0.25", "BUILD-Z", dc, 3, 0.25, 1))
        for r in ("DIST", "LAT-FRAG", "TD-FULL-N"):
            out.append(comp(f"{r}-{ion}", r, dc, None, None, 0))
        for r in ("THIN", "THIN-PA", "THIN-PV"):
            out.append(comp(f"{r}-{ion}-z{zp - 1}", r, tc, zp - 1, None, 1))
    return out


class Fx:
    """A synthetic results tree, plan and fake git."""

    def __init__(self, tmp: Path, *, good: set[str] = frozenset(), cons5_bad: set[str] = frozenset(),
                 n_of: dict[str, int] | None = None,
                 est: dict[str, Any] | None = None,
                 flag_false: set[str] = frozenset(), lat_bad: set[str] = frozenset(),
                 override: dict[str, dict[str, Any]] | None = None) -> None:  # fmt: skip
        self.res, self.plan = tmp / "res", tmp / "plan.md"
        self.good, self.est, self.comps = set(good), est or {}, components()
        for cp in self.comps:  # the recorded-only pre-label flag (A-13 clarification 1 (b))
            if cp["id"] in flag_false:
                cp["can_contradict_K"] = False
        c3, top = self.res / "c3", self.res / "topas-c3"
        c3.mkdir(parents=True)
        top.mkdir()
        c6 = [ln for ln in REAL_PLAN.splitlines() if "A-13 clarification 6 (orchestrator" in ln][0]
        a3 = [
            ln
            for ln in REAL_PLAN.splitlines()
            if "A-13 clarification 5, addendum 3 (orchestrator" in ln
        ][0]
        rh = {"campaign": 3, "kind": "run-head-note", "order": [list(x) for x in REC.RUN_ORDER_C3],
              "parent_sha": HEX["Q"]}  # fmt: skip
        self.plan.write_text(
            f"{c6}\n{a3}\n```json\n{json.dumps(NOTE)}\n```\n"
            f"```json\n{json.dumps(rh, sort_keys=True)}\n```\n"
        )
        units: dict[str, Any] = {}
        for u in G.c3_units():
            if u.startswith("c3-case"):
                case, arm = int(u[7:9]), u[10]
                ctl, ok = "none", u in self.good
            else:
                pre, ion = u.split("-")[1:]
                case = G.C3_ION_CASES[ion][1 if pre == "thin" else 0]
                arm, ctl, ok = None, "ctl", u in self.good  # controls fail unless listed in good
            s = summary(
                u,
                case,
                arm,
                ctl,
                ok,
                self.comps,
                self.est,
                u in cons5_bad,
                (n_of or {}).get(u, 20000),
                u in lat_bad,
            )
            s.update((override or {}).get(u, {}))
            raw = json.dumps(s).encode()
            (c3 / f"summary-{u}.json").write_bytes(raw)
            units[u] = {"summary_sha256": sha(raw)}
        pred = json.dumps({"components": self.comps, "domain_disclosure": "K2 extrapolation",
                           "summary": {"discriminating": [c["id"] for c in self.comps if c["label"] == "DISCRIMINATING"]}})  # fmt: skip
        (c3 / "predicates.json").write_text(pred)
        self.man = {"units": units, "files_sha256": {"predicates.json": sha(pred.encode())},
                    "seal_sha": HEX["S"], "labels": ["single-node", "same-technique"],
                    "seen_adjacent": {"label": "seen-adjacent reference", "cases": {}},
                    "item10_reading": C.ITEM10_READING, "h1_caveat": C.H1_CAVEAT}  # fmt: skip
        self.man_raw = json.dumps(self.man).encode()
        (c3 / "seal-manifest.json").write_bytes(self.man_raw)
        sm = sha(self.man_raw)
        runs = [{"case": c, "part": p, "run_id": rid(c, p), "code_sha": HEX["R"]}
                for c in CASE_ION for p in range(4)]  # fmt: skip
        by = {(r["case"], r["part"]): r["run_id"] for r in runs}
        self.index = {"seal": NOTE, "seal_topology": {"U": HEX["U"], "manifest_sha256": sm},
                      "runs": runs, "run_head": HEX["R"], "run_head_note_commit": HEX["R"],
                      "designated_run_head": HEX["R"], "run_order": [list(x) for x in REC.RUN_ORDER_C3],
                      "attempts": [{"case": c, "part": p, "run_id": by[(c, p)], "status": "bound"}
                                   for c, p in REC.RUN_ORDER_C3]}  # fmt: skip
        (top / "index.json").write_text(json.dumps(self.index))
        (top / "runs").mkdir()
        for r in runs:
            (top / "runs" / f"{r['run_id']}.json").write_text(json.dumps({"record": {"x": 1}}))
        ents = [{"case": r["case"], "part": r["part"], "seed": 20907000 + 100 * r["part"] + r["case"],
                 "bundle": f"v3009c3-{r['case']}-p{r['part']}", "run_id": r["run_id"],
                 "record_sha256": sha(r["run_id"].encode()),
                 "run_record_sha256": REC.record_object_sha256({"x": 1})} for r in runs]  # fmt: skip
        (top / "seed-binding-topas-c3.json").write_text(json.dumps({"entries": ents}))
        cases = {}
        for c in CASE_ION:
            r = {"schema": "ionmc-v3009-topas-case-1", "campaign": 3, "case": c, "seal": NOTE,
                 "point": point(ZP[CASE_ION[c]]), "n_total": 20000, "histories_per_part": 5000,
                 "run_ids": [rid(c, p) for p in range(4)],
                 "se_part_to_part": {"r80_t_mm": 0.01}}  # fmt: skip
            (top / f"case-{c}.json").write_text(json.dumps(r))
            cases[str(c)] = {"point": r["point"], "se_part_to_part": r["se_part_to_part"]}
        (top / "summary.json").write_text(
            json.dumps({"schema": "ionmc-v3009-topas-summary-c3-1", "cases": cases})
        )
        self.outcome = {"schema": G.C3_SEAL_OUTCOME_SCHEMA, "head_arg": HEX["U"], "verify_runs": True,
                        "result": "OK", "manifest_sha256": sm, "log_dir": "20261225T000000Z-c3-seal",
                        "h1_caveat": C.H1_CAVEAT}  # fmt: skip
        self.resync()
        self.adders = {REC.C3_SEAL_MANIFEST_REL: [HEX["U"]]}
        self.parents = {
            HEX["U"]: [HEX["S"]],
            "HEAD": [HEX["R"]],
            HEX["R"]: [HEX["Q"]],
            HEX["Q"]: [],
        }
        self.touched = {HEX["R"]: [REC.PLAN_REL]}
        self.unreadable: set[tuple[str, str]] = set()  # (rev, path) whose git read fails otherwise
        self.blobs = {("HEAD", REC.PLAN_REL): self.plan.read_bytes(), (HEX["U"], REC.C3_SEAL_MANIFEST_REL): self.man_raw,
                      ("HEAD", REC.C3_SEAL_MANIFEST_REL): self.man_raw,
                      (HEX["R"], REC.PLAN_REL): self.plan.read_bytes(),
                      (HEX["Q"], REC.PLAN_REL): REAL_PLAN.encode(),
                      ("HEAD", f"{REC.C3_REL}/predicates.json"): pred.encode()}  # fmt: skip

    def git(self) -> Any:
        def blob(r: str, p: str) -> bytes:
            if (r, p) in self.unreadable:
                raise REC.RecordsError(f"{p} is not readable at {r}: corrupt object")
            if (r, p) not in self.blobs:
                raise REC.MissingPath(f"{p} does not exist at {r}")
            return self.blobs[(r, p)]

        def touching(r: str, specs: list[str]) -> list[str]:
            return [HEX["R"]] if specs == [REC.PLAN_REL] else []

        return REC.Git(blob, lambda r, p: "x", lambda r: r, lambda a, b: True, lambda r: self.parents[r],
                       lambda r, p: self.adders.get(p, []), touching, lambda r: self.touched.get(r, []),
                       self.rev_list)  # fmt: skip

    def rev_list(self, head: str, base: str) -> list[str]:
        def reach(r: str) -> set[str]:
            todo, seen = [r], set()
            while todo:
                c = todo.pop()
                if c not in seen:
                    seen.add(c)
                    todo.extend(self.parents.get(c, []))
            return seen

        return sorted(reach(head) - reach(base))

    def resync(self) -> None:
        """Rewrite seal-outcome.json with the outputs_sha256 map of the current topas-c3 files."""
        top = self.res / "topas-c3"
        outs = {p.relative_to(top).as_posix(): sha(p.read_bytes()) for p in sorted(top.rglob("*"))
                if p.is_file() and p.name != "seal-outcome.json"}  # fmt: skip
        (top / "seal-outcome.json").write_text(
            json.dumps(
                {
                    **self.outcome,
                    "outputs_sha256": outs,
                    "outputs_manifest_sha256": REC.outputs_manifest_sha256(outs),
                }
            )
        )

    def run(self, **kw: Any) -> dict[str, Any]:
        return G.run_c3(self.res, plan=self.plan, git=self.git(), **kw)

    def rewrite(self, rel: str, fn: Any, resync: bool = True) -> None:
        p = self.res / rel
        d = json.loads(p.read_text())
        fn(d)
        p.write_text(json.dumps(d))
        if rel.startswith("topas-c3/") and not rel.endswith("seal-outcome.json") and resync:
            self.resync()


def comps_of(res: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {c["id"]: c for r in ("main", "thin") for c in res[r]["components"]}


ALL_GOOD = {f"c3-case{c}-{a}" for c in CASE_ION for a in ("B", "K")}


def test_accepted_run_writes_both_records_and_pins_sentences(tmp_path: Path, capsys: Any) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    res = fx.run()
    for nm in ("main-c3.json", "thin-c3.json"):
        rec = G.load_record(fx.res / "c3" / nm)
        assert rec["campaign"] == 3 and rec["not_a_clinical_claim"] is True
        assert rec["stop"] is None and rec["stop_flags"]["section_F_stop"] is False
        assert rec["seal_verify_log_at_U"] == "20261224T203933Z-c3-seal-verify-u"
        assert rec["h1_caveat"] == C.H1_CAVEAT and C.H1_CAVEAT in rec["report"]
        assert (
            rec["labels"] == ["single-node", "same-technique"]
            and rec["item10_reading"] in rec["report"]
        )
    assert {c["class"] for c in comps_of(res).values()} == {
        G.NON_DISC,
        G.NON_DISC_NO_K,
        G.NON_DISC_NOPRED,
    }
    assert res["main"]["cons5"]["verdict"] == "PASS" and len(res["main"]["cons5"]["units"]) == 28
    assert len(res["main"]["controls"]) == 15 and len(res["thin"]["controls"]) == 9
    assert fx.res.joinpath("c3/main-c3.json").read_text() == G.dumps(res["main"])
    with pytest.raises(G.GradeError, match="write-once"):  # a repeated command does not grade
        fx.run()


def test_report_quotes_plan_sentences_verbatim(tmp_path: Path) -> None:
    s = G.c3_plan_sentences(REAL_PLAN)
    assert s["clarification_6c"].startswith("Limit: this proves each bound run was requested after")
    assert s["clarification_6c"].endswith("beside the unchanged addendum 3 (e) sentence.")
    assert s["addendum_3e"].startswith("After the seal witness W_T, the host runner refused")
    assert s["addendum_3e"].endswith("outside the host-run archive closure.")
    assert s["clarification_6c"] in REAL_PLAN and s["addendum_3e"] in REAL_PLAN
    rep = Fx(tmp_path, good=ALL_GOOD).run()["main"]["report"]
    assert s["clarification_6c"] in rep and s["addendum_3e"] in rep
    assert rep.index(s["clarification_6c"]) < rep.index(s["addendum_3e"])
    assert (
        "20261225T000000Z-c3-seal" in rep
        and HEX["U"] in rep
        and "20261224T203933Z-c3-seal-verify-u" in rep
    )
    body = C.plan_section_bytes(
        REAL_PLAN,
        "### Amendment A-15 \u2014 disposition of the A-14 FIRED row: H1-12C FIRED and uncorrected (2026-12-22)",
    )
    assert body is not None and C.H1_CAVEAT.encode() in body


@pytest.mark.parametrize(
    "what", ["absent", "not_ok", "wrong_head", "wrong_digest", "caveat", "refusal"]
)
def test_seal_outcome_refusals(tmp_path: Path, what: str) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    out = fx.res / "topas-c3/seal-outcome.json"
    if what == "absent":
        out.unlink()
    elif what == "refusal":
        (fx.res / "topas-c3/refusal.json").write_text("{}")
    else:
        key = {"not_ok": ("result", "FAIL"), "wrong_head": ("head_arg", HEX["T"]),
               "wrong_digest": ("manifest_sha256", "0" * 64), "caveat": ("h1_caveat", "x")}[what]  # fmt: skip
        fx.rewrite("topas-c3/seal-outcome.json", lambda d: d.update([key]))
    with pytest.raises(G.GradeError):
        fx.run()
    assert not (fx.res / "c3/main-c3.json").exists()


@pytest.mark.parametrize("what", ["adders", "parents", "manifest_head", "manifest_tree", "file_head",
                                  "file_tree", "index_seal", "index_topo", "case_seal"])  # fmt: skip
def test_topology_and_digest_refusals(tmp_path: Path, what: str) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    if what == "adders":
        fx.adders[REC.C3_SEAL_MANIFEST_REL] = [HEX["U"], HEX["T"]]
    elif what == "parents":
        fx.parents[HEX["U"]] = [HEX["T"]]
    elif what == "manifest_head":
        fx.blobs[("HEAD", REC.C3_SEAL_MANIFEST_REL)] = fx.man_raw + b" "
    elif what == "manifest_tree":
        (fx.res / "c3/seal-manifest.json").write_bytes(fx.man_raw + b" ")
    elif what == "file_head":
        fx.blobs[("HEAD", f"{REC.C3_REL}/predicates.json")] = b"{}"
    elif what == "file_tree":
        (fx.res / "c3/predicates.json").write_text("{}")
    elif what == "index_seal":
        fx.rewrite("topas-c3/index.json", lambda d: d["seal"].update(seal_review_head=HEX["R"]))
    elif what == "index_topo":
        fx.rewrite("topas-c3/index.json", lambda d: d["seal_topology"].update(U=HEX["T"]))
    else:  # TOPAS records not bound to seal note 3
        fx.rewrite("topas-c3/case-23.json", lambda d: d["seal"].update(seal_review_head=HEX["R"]))
    with pytest.raises(G.GradeError):
        fx.run()


def test_summary_digest_and_campaign_flag_refusals(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    p = fx.res / "c3/summary-c3-case23-K.json"
    p.write_text(p.read_text().replace('"n": 20000', '"n": 20001', 1))
    with pytest.raises(G.GradeError, match="sha256 differs"):
        fx.run()
    with pytest.raises(SystemExit):  # --campaign 3 is an argparse error (T-h1)
        G.main(["c3", "--campaign", "3", "--results", str(fx.res)])


def test_grader_never_calls_seal_problem_or_rebuild(tmp_path: Path, monkeypatch: Any) -> None:
    calls: list[str] = []
    monkeypatch.setattr(C, "seal_problem", lambda *a, **k: calls.append("seal_problem"))
    rec = REC
    for nm in ("build_records_c3", "build_summaries", "rebuild_summaries"):
        if hasattr(rec, nm):
            monkeypatch.setattr(rec, nm, lambda *a, **k: calls.append("rebuild"))
    Fx(tmp_path, good=ALL_GOOD).run()
    assert calls == []


def test_grading_changes_no_pinned_file(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    pinned = {
        p: (fx.res / "c3" / p).read_bytes() for p in (*fx.man["files_sha256"], "seal-manifest.json")
    }
    pinned |= {
        f"summary-{u}.json": (fx.res / "c3" / f"summary-{u}.json").read_bytes()
        for u in G.c3_units()
    }
    before = {p.name for p in (fx.res / "c3").iterdir()}
    fx.run()
    assert all((fx.res / "c3" / p).read_bytes() == b for p, b in pinned.items())
    assert {p.name for p in (fx.res / "c3").iterdir()} - before == {"main-c3.json", "thin-c3.json"}
    # the manifest-pinned structure still verifies with the new files present
    assert G.verify_seal_c3_light(fx.res, plan=fx.plan, git=fx.git())["U"] == HEX["U"]


def test_control_pass_gives_not_proven_stop_and_exit_zero(
    tmp_path: Path, capsys: Any, monkeypatch: Any
) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD | {"c3-att-C", "c3-buildz-O"})
    res = fx.run()
    cs = comps_of(res)
    assert cs["ATT-C"]["class"] == G.NOT_PROVEN and cs["ATT-C"]["control"] == "pass"
    assert (
        cs["BUILD-Z-O-z1-p0.25"]["class"] == G.NOT_PROVEN
        and cs["BUILD-Z-O-z3-p0.25"]["class"] == G.NOT_PROVEN
    )
    assert (
        cs["BUILD-Z-C-z1-p0.25"]["class"] == G.NON_DISC and cs["ATT-O"]["class"] == G.NON_DISC
    )  # others stay graded
    assert cs["ATT-C"]["B"] == "pass" and cs["ATT-C"]["K"] == "pass"  # every verdict still recorded
    for r in ("main", "thin"):
        assert res[r]["stop_flags"]["section_F_stop"] is True and res[r]["stop"][
            "reason"
        ].startswith("control(s) passed")
        assert res[r]["stop_flags"]["control_pass"] == ["att/C", "build_z/O"]
    orig = G.verify_seal_c3_light
    monkeypatch.setattr(
        G,
        "verify_seal_c3_light",
        lambda results, plan=None, git=None, **kw: orig(results, plan=plan, git=fx.git(), **kw),
    )
    monkeypatch.setattr(REC, "default_git", lambda _root: fx.git())
    for nm in ("main-c3.json", "thin-c3.json"):  # synthetic records: the CLI grades afresh
        (fx.res / "c3" / nm).unlink()
    assert G.main(["c3", "--results", str(fx.res), "--plan", str(fx.plan)]) == 0
    assert capsys.readouterr().out.rstrip().splitlines()[-1].startswith("STOP: ")


def test_lat_frag_control_pass_makes_row_report_only_and_stops(tmp_path: Path) -> None:
    res = Fx(tmp_path, good=ALL_GOOD | {"c3-lat-C"}).run()
    cs = comps_of(res)
    assert cs["LAT-FRAG-C"]["class"] == G.NOT_PROVEN and cs["LAT-FRAG-C"]["report_only"] is True
    assert cs["LAT-FRAG-O"]["report_only"] is False and cs["DIST-C"]["class"] == G.NON_DISC
    assert res["main"]["stop_flags"]["section_F_stop"] is True
    assert res["main"]["stop_flags"]["lat_frag_report_only_ions"] == ["C"]


def test_thin_control_passing_against_pa_or_pv_is_per_ion(tmp_path: Path) -> None:
    res = Fx(tmp_path, good=ALL_GOOD | {"c3-thin-He"}).run()
    cs = comps_of(res)
    for r in ("THIN", "THIN-PA", "THIN-PV"):
        assert cs[f"{r}-He-z1"]["class"] == G.NOT_PROVEN and cs[f"{r}-C-z5"]["class"] == G.NON_DISC


def test_k_supported_needs_resolution_and_discriminating_non_a15_non_o(tmp_path: Path) -> None:
    good = ALL_GOOD - {"c3-case23-B", "c3-case24-B"}  # B FAIL, K PASS at C 23 and O 24
    cs = comps_of(Fx(tmp_path, good=good).run())
    assert (
        cs["ATT-C"]["class"] == G.K_SUPPORTED and cs["ATT-C"]["resolved"] and cs["ATT-C"]["sign_ok"]
    )
    assert (
        cs["ATT-C"]["counts_for_11ab"] is True
        and cs["ATT-C"]["est_K"] == 0.4326
        and cs["ATT-C"]["se_B"] == 0.001
    )
    assert "survival estimator" in cs["ATT-C"]["resolution"]["text"]
    assert cs["BUILD-Z-C-z3-p0.25"]["class"] == G.NON_DISC_PRE  # not DISCRIMINATING
    assert cs["BUILD-Z-C-z3-p0.25"]["resolution"]["text"] == G.RES_NOT_APPLICABLE
    for i in ("ATT-O", "BUILD-Z-O-z1-p0.25", "DIST-O"):  # O never counts FOR K
        assert cs[i]["class"] == G.NON_DISC_O and cs[i]["counts_for_11ab"] is False


def test_a15_component_is_graded_but_never_supports(tmp_path: Path) -> None:
    good = ALL_GOOD - {"c3-case23-B"}
    cs = comps_of(Fx(tmp_path, good=good).run())
    c = cs["BUILD-Z-C-z1-p0.25"]
    assert c["label"] == "DISCRIMINATING" and c["B"] == "fail" and c["K"] == "pass"
    assert (
        c["class"] == G.NON_DISC_A15
        and c["counts_for_11ab"] is False
        and c["counts_for_11c"] is True
    )
    assert (
        c["resolved"] is True and c["a15_excluded"] is True
    )  # resolution still computed and reported


def test_unresolved_and_wrong_sign_difference(tmp_path: Path) -> None:
    good = ALL_GOOD - {"c3-case23-B"}
    est = {"ATT-C": {"B": (0.3845, 0.05), "K": (0.4326, 0.05)}}  # |diff| < 3 SE
    c = comps_of(Fx(tmp_path / "a", good=good, est=est).run())["ATT-C"]
    assert c["class"] == G.NON_DISC_UNRESOLVED and c["resolved"] is False
    est = {"ATT-C": {"B": (0.4326, 0.001), "K": (0.3845, 0.001)}}  # resolved size, wrong sign
    c = comps_of(Fx(tmp_path / "b", good=good, est=est).run())["ATT-C"]
    assert c["class"] == G.NON_DISC_UNRESOLVED and c["sign_ok"] is False
    est = {"ATT-C": {"B": (0.4, 0.0), "K": (0.5, 0.0)}}  # zero SE cannot resolve
    c = comps_of(Fx(tmp_path / "c", good=good, est=est).run())["ATT-C"]
    assert c["class"] == G.NON_DISC_UNRESOLVED


def test_contradiction_needs_no_resolution_and_blocks_for_o(tmp_path: Path) -> None:
    good = ALL_GOOD - {"c3-case23-K", "c3-case24-K"}  # K FAIL, B PASS, control FAIL
    est = {"ATT-C": {"B": (0.4, 0.5), "K": (0.4, 0.5)}}  # no resolution at all
    res = Fx(tmp_path, good=good, est=est).run()
    cs = comps_of(res)
    assert cs["ATT-C"]["class"] == G.K_CONTRADICTED and cs["ATT-C"]["blocks_default_switch"] is True
    assert (
        cs["LAT-FRAG-O"]["class"] == G.NON_DISC_NOT_GRADED
    )  # the K R80 shift leaves no graded plane
    for i in ("ATT-O", "BUILD-Z-O-z1-p0.25", "TD-FULL-N-O", "BUILD-Z-C-z3-p0.25"):
        assert cs[i]["class"] == G.K_CONTRADICTED and cs[i]["counts_for_11c"] is True
    assert cs["ATT-O"]["counts_for_11ab"] is False
    for i in (
        "LAT-FRAG-C",
        "TD-FULL-N-C",
    ):  # item (6)/A-15: information only, never for or against K
        assert cs[i]["class"] == G.NON_DISC_NOPRED and cs[i]["blocks_default_switch"] is False
        assert cs[i]["counts_for_11c"] is False and cs[i]["contradiction_rule"] == G.RULE_C_NOPRED
    assert cs["TD-FULL-N-O"]["contradiction_rule"] == G.RULE_O
    assert cs["ATT-C"]["contradiction_rule"] == G.RULE_GENERAL
    for i in (
        "LAT-FRAG-He",
        "TD-FULL-N-He",
        "ATT-He",
    ):  # helium: no K arm, never "carbon no-predictor"
        if i in cs:
            assert cs[i]["contradiction_rule"] == G.RULE_NO_K
    assert (
        res["main"]["counts_11"]["c_blocking"] >= 9
        and res["main"]["counts_11"]["a_b_supported"] == 0
    )


def test_he_has_no_k_arm_and_gives_no_k_evidence(tmp_path: Path) -> None:
    res = Fx(tmp_path, good={"c3-case22-B", "c3-case25-B"} | ALL_GOOD).run()
    c = comps_of(res)["ATT-He"]
    assert c["K"] is None and c["class"] == G.NON_DISC_NO_K and c["counts_for_11c"] is False
    assert "22" in res["main"]["cases"] and list(res["main"]["cases"]["22"]) == ["B"]


def test_cons5_failed_case_unit_is_not_evaluable_and_invalid_control_cannot_pass(
    tmp_path: Path,
) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD | {"c3-dist-C"}, cons5_bad={"c3-case24-K", "c3-dist-C"})
    res = fx.run()
    cs = comps_of(res)
    assert cs["ATT-O"]["class"] == G.NOT_EVALUABLE and cs["ATT-O"]["K"] == "not_evaluable"
    assert cs["DIST-C"]["control"] == "invalid" and cs["DIST-C"]["class"] == G.NOT_PROVEN
    assert res["main"]["cons5"]["verdict"] == "FAIL"
    assert (
        res["main"]["stop_flags"]["section_F_stop"] is False
    )  # an invalid control is not a passing control


def test_discriminating_component_without_mapping_is_refused(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)

    def mut(d: dict[str, Any]) -> None:
        for c in d["components"]:
            if c["id"] == "DIST-C":
                c["label"] = "DISCRIMINATING"
        d["summary"]["discriminating"].append("DIST-C")

    p = fx.res / "c3/predicates.json"
    d = json.loads(p.read_text())
    mut(d)
    p.write_text(json.dumps(d))
    fx.man["files_sha256"]["predicates.json"] = sha(p.read_bytes())
    fx.man_raw = json.dumps(fx.man).encode()
    (fx.res / "c3/seal-manifest.json").write_bytes(fx.man_raw)
    fx.blobs[("HEAD", f"{REC.C3_REL}/predicates.json")] = p.read_bytes()
    fx.blobs[(HEX["U"], REC.C3_SEAL_MANIFEST_REL)] = fx.blobs[
        ("HEAD", REC.C3_SEAL_MANIFEST_REL)
    ] = fx.man_raw
    newsha = sha(fx.man_raw)
    fx.rewrite(
        "topas-c3/index.json",
        lambda d: d.update(seal_topology={"U": HEX["U"], "manifest_sha256": newsha}),
    )
    fx.rewrite("topas-c3/seal-outcome.json", lambda d: d.update(manifest_sha256=newsha))
    with pytest.raises(G.GradeError, match="no scored estimator mapping for DIST-C"):
        fx.run()


def test_classify_rules_directly() -> None:
    cp = {"proj": "C", "row": "ATT", "z": 6, "label": "DISCRIMINATING"}
    res = {"resolved": True}
    assert G.classify(cp, "fail", "pass", "pass", res) == G.NOT_PROVEN
    assert G.classify(cp, "pass", "pass", "fail", res) == G.NON_DISC
    assert G.classify(cp, "fail", "fail", "fail", res) == G.NON_DISC
    assert G.classify(cp, "pass", "fail", "fail", {"resolved": False}) == G.K_CONTRADICTED
    assert G.classify(cp, "fail", "pass", "fail", res) == G.K_SUPPORTED
    assert G.classify({**cp, "proj": "O"}, "fail", "pass", "fail", res) == G.NON_DISC_O
    assert (
        G.classify({**cp, "row": "BUILD-Z", "z": 2}, "fail", "pass", "fail", res) == G.NON_DISC_A15
    )
    assert G.classify({**cp, "label": "x"}, "fail", "pass", "fail", res) == G.NON_DISC_PRE


FLAGGED_O = {
    "LAT-FRAG-O": 24,
    "TD-FULL-N-O": 24,
}  # A-13 clarification 1 (b): contradiction-eligible
FLAGGED_C = {
    "LAT-FRAG-C": 23,
    "TD-FULL-N-C": 23,
}  # item (6)/A-15: no a-priori predictor, never K evidence
FLAGGED = {**FLAGGED_O, **FLAGGED_C}


def _arms(cid: str, case: int, b_fail: bool, k_fail: bool) -> dict[str, Any]:
    """Fixture options making the B and / or K arm of the component FAIL (and nothing else)."""
    units = [u for u, f in ((f"c3-case{case}-B", b_fail), (f"c3-case{case}-K", k_fail)) if f]
    if cid.startswith("LAT-FRAG"):  # lateral moments bad, R80 good
        return {"good": ALL_GOOD, "lat_bad": set(units)}
    return {"good": ALL_GOOD - set(units)}


@pytest.mark.parametrize("cid", sorted(FLAGGED_O))
def test_oxygen_components_are_contradiction_eligible_whatever_the_flag(
    tmp_path: Path, cid: str
) -> None:
    """A-13 clarification 1 (b): K FAIL, B PASS, control FAIL on an O component is 'K contradicted'."""
    case, ff = FLAGGED[cid], set(FLAGGED)
    cs = comps_of(Fx(tmp_path / "a", flag_false=ff, **_arms(cid, case, False, True)).run())
    c = cs[cid]
    assert (c["B"], c["K"], c["control"]) == ("pass", "fail", "fail") and c[
        "can_contradict_K"
    ] is False
    assert c["class"] == G.K_CONTRADICTED and c["blocks_default_switch"] is True
    assert c["counts_for_11c"] is True and c["counts_for_11ab"] is False
    assert c["contradiction_rule"] == G.RULE_O
    for n, (bf, kf) in enumerate(((False, False), (True, False), (True, True))):
        d = comps_of(Fx(tmp_path / f"b{n}", flag_false=ff, **_arms(cid, case, bf, kf)).run())[cid]
        assert d["class"] != G.K_CONTRADICTED and d["blocks_default_switch"] is False
        assert d["class"] != G.K_SUPPORTED  # 'cannot support' stays in force
    ion = CASE_ION[case]
    opts = _arms(cid, case, False, True)  # control PASS -> not proven, never blocking
    opts["good"] = opts["good"] | {f"c3-lat-{ion}", f"c3-tdfulln-{ion}"}
    d = comps_of(Fx(tmp_path / "c", flag_false=ff, **opts).run())[cid]
    assert d["class"] == G.NOT_PROVEN and d["blocks_default_switch"] is False


@pytest.mark.parametrize("cid", sorted(FLAGGED_C))
def test_carbon_no_predictor_rows_are_information_only(tmp_path: Path, cid: str) -> None:
    """Item (6) and A-15: LAT-FRAG-C / TD-FULL-N-C are graded for both arms but never count for or
    against K; K FAIL, B PASS, control FAIL is not a contradiction and does not block."""
    case, ff = FLAGGED[cid], set(FLAGGED)
    for n, (bf, kf) in enumerate(((False, True), (False, False), (True, False), (True, True))):
        res = Fx(tmp_path / f"a{n}", flag_false=ff, **_arms(cid, case, bf, kf)).run()
        c = comps_of(res)[cid]
        assert (c["B"], c["K"]) == ("fail" if bf else "pass", "fail" if kf else "pass")
        assert c["control"] == "fail" and c["can_contradict_K"] is False
        assert c["class"] == G.NON_DISC_NOPRED and c["contradiction_rule"] == G.RULE_C_NOPRED
        assert c["blocks_default_switch"] is False and c["counts_for_11c"] is False
        assert c["counts_for_11ab"] is False
        assert cid not in str(res["main"]["counts_11"])
    ion = CASE_ION[case]
    opts = _arms(cid, case, False, True)  # control PASS -> not proven, never blocking
    opts["good"] = opts["good"] | {f"c3-lat-{ion}", f"c3-tdfulln-{ion}"}
    d = comps_of(Fx(tmp_path / "c", flag_false=ff, **opts).run())[cid]
    assert d["class"] == G.NOT_PROVEN and d["blocks_default_switch"] is False


def test_classify_contradiction_rules() -> None:
    cp = {
        "row": "LAT-FRAG",
        "proj": "O",
        "z": None,
        "label": "cannot support K",
        "can_contradict_K": False,
    }
    assert G.contradiction_rule(cp) == G.RULE_O
    assert G.classify(cp, "pass", "fail", "fail", {"resolved": False}) == G.K_CONTRADICTED
    assert G.classify(cp, "pass", "pass", "fail", {"resolved": True}) == G.NON_DISC
    assert G.classify(cp, "fail", "pass", "fail", {"resolved": True}) == G.NON_DISC_O
    assert G.classify(cp, "pass", "fail", "pass", {"resolved": True}) == G.NOT_PROVEN
    for row in ("LAT-FRAG", "TD-FULL-N"):
        cc = {**cp, "row": row, "proj": "C", "label": "non-discriminating (no a-priori predictor)"}
        assert G.contradiction_rule(cc) == G.RULE_C_NOPRED
        for b, k in (("pass", "fail"), ("fail", "pass"), ("pass", "pass"), ("fail", "fail")):
            assert G.classify(cc, b, k, "fail", {"resolved": True}) == G.NON_DISC_NOPRED
        assert G.classify(cc, "pass", "fail", "pass", {"resolved": True}) == G.NOT_PROVEN
    assert G.contradiction_rule({**cp, "row": "ATT", "proj": "C"}) == G.RULE_GENERAL


def test_att_gate_report_only_both_branches(tmp_path: Path) -> None:
    good = ALL_GOOD - {"c3-case24-K"}
    ok = comps_of(Fx(tmp_path / "a", good=good).run())["ATT-O"]
    assert (
        ok["report_only"] is False
        and ok["class"] == G.K_CONTRADICTED
        and ok["blocks_default_switch"]
    )
    res = Fx(tmp_path / "b", good=good, n_of={"c3-case24-K": 400}).run()
    g = comps_of(res)["ATT-O"]
    assert g["B"] == "pass" and g["K"] == "fail"  # verdicts recorded
    assert g["report_only"] is True and g["class"].startswith("non-discriminating (ATT report-only")
    assert not (g["counts_for_11ab"] or g["counts_for_11c"] or g["blocks_default_switch"])


def test_c3_point_keys_exist_in_real_campaign2_records() -> None:
    d = ROOT / "validation/results/nuclear/v3-009/topas-c2"
    depth, thin = (
        json.loads((d / "case-16.json").read_text()),
        json.loads((d / "case-19.json").read_text()),
    )
    assert (
        depth["schema"] == "ionmc-v3009-topas-case-1"
        and thin["schema"] == "ionmc-v3009-topas-case-1"
    )
    for k in ("r80_t_mm", "r20_minus_r80_mm", "s_xstar_all_gen", "plane_values", "tail_fractions",
              "idd_peak_fraction", "lateral_second_moment_mm2"):  # fmt: skip
        assert k in depth["point"], k
    assert (
        "z1" in depth["point"]["plane_values"]
        and "z1" in depth["point"]["lateral_second_moment_mm2"]
    )
    assert "n_total" in depth and "r80_t_mm" in depth["se_part_to_part"]
    for k in ("thin_partial", "thin_partial_pa", "thin_partial_pv"):
        assert k in thin["point"] and "z1" in thin["point"][k], k
    assert "n_total" in thin


# ---- F1: authentication of topas-c3/ as the builder's exact output
def _drop_run(d: dict[str, Any]) -> None:
    d["runs"].pop()


@pytest.mark.parametrize(
    "what",
    [
        "n_total",
        "both_points",
        "missing_index_run",
        "23_runs",
        "wrong_seed",
        "seed_run_id",
        "extra_seed_entry",
        "run_record_digest",
        "outputs_mismatch",
        "outputs_missing_key",
        "no_outputs_map",
        "outputs_manifest_stale",
        "run_ids",
        "extra_file",
        "missing_run_file",
        "bad_head",
        "not_bound",
        "run_head",
        "designated",
        "note_commit",
        "swap_cases",
        "swap_parts",
        "order_stale",
        "retry_apart",
        "topo_u",
        "case_digest",
    ],
)
def test_topas_c3_authentication_refusals(tmp_path: Path, what: str, capsys: Any) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    top = fx.res / "topas-c3"
    ns = False  # no resync: the byte map stays stale (a tamper after the build)
    if what == "n_total":
        fx.rewrite("topas-c3/case-23.json", lambda d: d.update(n_total=40000), resync=False)
    elif what == "both_points":  # both point copies edited, the map left stale
        fx.rewrite(
            "topas-c3/case-22.json", lambda d: d["point"].update(r80_t_mm=50.0), resync=False
        )
        fx.rewrite(
            "topas-c3/summary.json",
            lambda d: d["cases"]["22"]["point"].update(r80_t_mm=50.0),
            resync=False,
        )
    elif what == "missing_index_run":
        fx.rewrite(
            "topas-c3/index.json", lambda d: d["runs"].__setitem__(0, {**d["runs"][0], "part": 1})
        )
    elif what == "23_runs":
        fx.rewrite("topas-c3/index.json", _drop_run)
    elif what == "wrong_seed":
        fx.rewrite("topas-c3/seed-binding-topas-c3.json", lambda d: d["entries"][0].update(seed=1))
    elif what == "seed_run_id":
        fx.rewrite(
            "topas-c3/seed-binding-topas-c3.json", lambda d: d["entries"][0].update(run_id="RUN-x")
        )
    elif what == "extra_seed_entry":
        fx.rewrite(
            "topas-c3/seed-binding-topas-c3.json", lambda d: d["entries"].append(d["entries"][0])
        )
    elif (
        what == "run_record_digest"
    ):  # outputs_sha256 recomputed consistently: only the cross-check catches it
        fx.rewrite(
            "topas-c3/seed-binding-topas-c3.json",
            lambda d: d["entries"][3].update(run_record_sha256="1" * 64),
        )
    elif what == "outputs_mismatch":
        fx.rewrite("topas-c3/seal-outcome.json",
                   lambda d: d["outputs_sha256"].update({"runs/RUN-22-0.json": "0" * 64}), resync=ns)  # fmt: skip
    elif what == "outputs_missing_key":
        fx.rewrite(
            "topas-c3/seal-outcome.json",
            lambda d: d["outputs_sha256"].pop("summary.json"),
            resync=ns,
        )
    elif what == "no_outputs_map":
        fx.rewrite("topas-c3/seal-outcome.json", lambda d: d.pop("outputs_sha256"), resync=ns)
    elif what == "outputs_manifest_stale":  # the map is right, its digest (bound by the log) is not
        fx.rewrite("topas-c3/seal-outcome.json",
                   lambda d: d.update(outputs_manifest_sha256="0" * 64), resync=ns)  # fmt: skip
    elif what == "run_ids":
        fx.rewrite("topas-c3/case-24.json", lambda d: d["run_ids"].reverse())
    elif what == "extra_file":
        (top / "stray.json").write_text("{}")
    elif what == "missing_run_file":
        (top / "runs" / "RUN-22-0.json").unlink()
    elif what == "bad_head":
        fx.rewrite("topas-c3/index.json", lambda d: d.pop("run_head"))
    elif what == "run_head":
        fx.rewrite("topas-c3/index.json", lambda d: d.update(run_head=HEX["T"]))
    elif what == "designated":
        fx.rewrite("topas-c3/index.json", lambda d: d.update(designated_run_head=HEX["T"]))
    elif what == "note_commit":
        fx.rewrite("topas-c3/index.json", lambda d: d.update(run_head_note_commit=HEX["T"]))
    elif what == "swap_cases":

        def swap(d: Any) -> None:
            a = d["attempts"]
            a[0], a[12] = a[12], a[0]
            d["run_order"] = [[x["case"], x["part"]] for x in a]

        fx.rewrite("topas-c3/index.json", swap)
    elif what == "swap_parts":

        def swapp(d: Any) -> None:
            a = d["attempts"]
            a[0], a[1] = a[1], a[0]
            d["run_order"] = [[x["case"], x["part"]] for x in a]

        fx.rewrite("topas-c3/index.json", swapp)
    elif what == "order_stale":
        fx.rewrite("topas-c3/index.json", lambda d: d["run_order"].reverse())
    elif what == "retry_apart":

        def apart(d: Any) -> None:
            a = d["attempts"]
            a.insert(3, {**a[0], "run_id": "RUN-failed", "status": "failed-at-runner"})
            d["run_order"] = [[x["case"], x["part"]] for x in a]

        fx.rewrite("topas-c3/index.json", apart)
    elif what == "not_bound":
        fx.rewrite("topas-c3/index.json", lambda d: d["attempts"][0].update(status="accepted"))
    elif what == "topo_u":
        fx.rewrite("topas-c3/index.json", lambda d: d["seal_topology"].update(U=HEX["T"]))
    else:  # a present case digest must verify
        fx.rewrite("topas-c3/case-25.json", lambda d: d.update(digest="0" * 64))
    with pytest.raises(G.GradeError):
        fx.run()
    assert not (fx.res / "c3/main-c3.json").exists() and not (fx.res / "c3/thin-c3.json").exists()


def test_cli_refusal_exit_2_and_no_record(tmp_path: Path, capsys: Any, monkeypatch: Any) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    fx.rewrite("topas-c3/case-22.json", lambda d: d.update(n_total=1), resync=False)
    monkeypatch.setattr(REC, "default_git", lambda _root: fx.git())
    assert G.main(["c3", "--results", str(fx.res), "--plan", str(fx.plan)]) == 2
    assert "refused" in capsys.readouterr().err
    assert not (fx.res / "c3/main-c3.json").exists()


def test_builder_outcome_validation_is_called_with_all_outputs(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    fx.run(log_root=tmp_path / "logs", wt_root=tmp_path / "wt")
    text, recs, kw = SPY[0]
    assert json.loads(text)["schema"] == G.C3_SEAL_OUTCOME_SCHEMA
    assert len(recs) == 6 + 3 + 24 and "index.json" in recs and "seal-outcome.json" not in recs
    assert kw["log_root"] == tmp_path / "logs" and kw["wt_root"] == tmp_path / "wt"


def test_coherent_tamper_needs_the_logged_outputs_digest(tmp_path: Path, monkeypatch: Any) -> None:
    """F1: a point and its summary copy edited and every digest and seal-outcome.json regenerated
    consistently is refused because log.txt (untouched) carries the old outputs_manifest_sha256; the
    same files with a log carrying the new digest are accepted by the records builder's check."""
    fx = Fx(tmp_path, good=ALL_GOOD)
    logs = tmp_path / "logs" / "20261225T000000Z-c3-seal"
    logs.mkdir(parents=True)
    top = fx.res / "topas-c3"

    def read_files() -> dict[str, str]:
        return {p.relative_to(top).as_posix(): p.read_text() for p in sorted(top.rglob("*.json"))
                if p.name != "seal-outcome.json"}  # fmt: skip

    def line(recorded: dict[str, Any]) -> str:
        return REC.SEAL_OUTCOME_LINE.format(manifest_sha256=recorded["manifest_sha256"], log_dir=recorded["log_dir"],
                                            outputs_manifest_sha256=recorded["outputs_manifest_sha256"])  # fmt: skip

    def stub(
        logs_dir: Path,
        ld: str,
        head: str,
        *,
        building: bool,
        wt_root: Path,
        recorded: dict[str, Any],
    ) -> Any:
        if line(recorded) not in (logs_dir / "log.txt").read_text().splitlines():
            raise ValueError(
                "logged run log.txt has no completion line for this manifest digest and outputs digest"
            )
        return {k: None for k in ("log_command_sha256", "log_start_utc", "log_commit", "build_head", "log_runs_sha256",
                                  "log_runs_rel", "log_cache_rel", "log_out_rel", "log_interpreter_rel",
                                  "log_interpreter_in_worktree")}  # fmt: skip

    real = REC.expected_seal_outcome_c3
    monkeypatch.setattr(REC, "_log_binding_c3", stub)
    o0 = json.loads((top / "seal-outcome.json").read_text())
    (logs / "log.txt").write_text(line(o0) + "\n")
    want, bad = real(
        (top / "seal-outcome.json").read_text(),
        read_files(),
        log_root=tmp_path / "logs",
        wt_root=tmp_path,
    )
    assert (
        bad == []
        and want is not None
        and want["outputs_manifest_sha256"] == o0["outputs_manifest_sha256"]
    )
    fx.rewrite("topas-c3/case-22.json", lambda d: d["point"].update(r80_t_mm=50.0))
    fx.rewrite("topas-c3/summary.json", lambda d: d["cases"]["22"]["point"].update(r80_t_mm=50.0))
    o1 = json.loads(
        (top / "seal-outcome.json").read_text()
    )  # regenerated consistently by the fixture
    assert o1["outputs_manifest_sha256"] != o0["outputs_manifest_sha256"]
    assert o1["outputs_manifest_sha256"] == REC.outputs_manifest_sha256(
        REC.outputs_digest_map(read_files())
    )
    want, bad = real(
        (top / "seal-outcome.json").read_text(),
        read_files(),
        log_root=tmp_path / "logs",
        wt_root=tmp_path,
    )
    assert want is None and "completion line" in bad[0]  # log.txt untouched: refused
    (logs / "log.txt").write_text(
        line(o1) + "\n"
    )  # a logged run that really printed the new digest
    want, bad = real(
        (top / "seal-outcome.json").read_text(),
        read_files(),
        log_root=tmp_path / "logs",
        wt_root=tmp_path,
    )
    assert (
        bad == []
        and want is not None
        and want["outputs_manifest_sha256"] == o1["outputs_manifest_sha256"]
    )


def test_builder_outcome_problems_refuse(tmp_path: Path, monkeypatch: Any) -> None:
    monkeypatch.setattr(REC, "check_seal_outcome_c3", lambda *a, **k: ["log differs"])
    with pytest.raises(G.GradeError, match="records builder's validation"):
        Fx(tmp_path, good=ALL_GOOD).run()


# ---- F3: plan binding
def test_plan_path_must_equal_head_blob_and_sentences_come_from_blob(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    other = tmp_path / "other-plan.md"
    other.write_text(fx.plan.read_text() + "\nextra\n")
    with pytest.raises(G.GradeError, match="byte-identical"):
        G.run_c3(fx.res, plan=other, git=fx.git())
    assert not (fx.res / "c3/main-c3.json").exists()
    res = G.run_c3(fx.res, plan=None, git=fx.git())  # no --plan: the HEAD blob alone
    assert res["main"]["plan_sentences"] == G.c3_plan_sentences(REAL_PLAN)
    for nm in ("main-c3.json", "thin-c3.json"):  # synthetic records: grade afresh
        (fx.res / "c3" / nm).unlink()
    G.run_c3(fx.res, plan=fx.plan, git=fx.git())  # an identical file is accepted


@pytest.mark.parametrize(
    "how",
    [
        "two_active",
        "wrong_order",
        "other_parent",
        "other_file",
        "no_note",
        "deleted",
        "second_later",
        "replaced",
    ],
)
def test_run_head_note_refusals(tmp_path: Path, how: str) -> None:
    match = {
        "two_active": "more than one run-head note in history",
        "second_later": "more than one run-head note in history",
        "replaced": "more than one run-head note in history",
        "deleted": "the run-head note was removed from the plan",
        "no_note": "the run-head note was removed from the plan",
    }.get(how, "run-head note")
    fx = Fx(tmp_path, good=ALL_GOOD)
    text = fx.plan.read_text()
    note = json.loads(text.split("```json\n")[2].split("```", 1)[0])
    block = "```json\n" + json.dumps(note, sort_keys=True) + "\n```\n"
    assert block in text
    if how == "two_active":
        text += (
            "```json\n" + json.dumps(note | {"parent_sha": HEX["T"]}, sort_keys=True) + "\n```\n"
        )
        fx.blobs[(HEX["R"], REC.PLAN_REL)] = text.encode()  # both added by the same commit
    elif how == "wrong_order":
        bad = note | {"order": note["order"][::-1]}
        text = text.replace(block, "```json\n" + json.dumps(bad, sort_keys=True) + "\n```\n")
    elif how == "other_parent":
        fx.parents[HEX["R"]] = [HEX["H"]]  # not the note's parent_sha
        fx.parents[HEX["H"]] = []
        fx.blobs[(HEX["H"], REC.PLAN_REL)] = REAL_PLAN.encode()
    elif how == "other_file":
        fx.touched[HEX["R"]] = [REC.PLAN_REL, "src/ionmc/x.py"]
    elif how == "deleted":  # added at R, gone at HEAD
        text = text.replace(block, "")
        fx.blobs[(HEX["R"], REC.PLAN_REL)] = fx.plan.read_bytes()
    elif how == "second_later":  # a second note appears at HEAD only
        text += (
            "```json\n" + json.dumps(note | {"parent_sha": HEX["T"]}, sort_keys=True) + "\n```\n"
        )
        fx.blobs[(HEX["R"], REC.PLAN_REL)] = fx.plan.read_bytes()
    elif how == "replaced":  # edited in place at HEAD
        bad = "```json\n" + json.dumps(note | {"parent_sha": HEX["T"]}, sort_keys=True) + "\n```\n"
        text = text.replace(block, bad)
        fx.blobs[(HEX["R"], REC.PLAN_REL)] = fx.plan.read_bytes()
    else:
        text = text.replace(block, "")
    fx.plan.write_text(text)
    fx.blobs[("HEAD", REC.PLAN_REL)] = text.encode()
    with pytest.raises(G.GradeError, match=match):
        fx.run()
    assert not (fx.res / "c3/main-c3.json").exists()


def _fx_note(fx: Fx) -> tuple[dict[str, Any], str]:
    text = fx.plan.read_text()
    return json.loads(text.split("```json\n")[2].split("```", 1)[0]), text


def test_run_head_merge_second_parent_competing_note_is_refused(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    note, _ = _fx_note(fx)
    other = "1" * 40  # branch B: adds a competing note; HEAD merges it as its second parent
    rival = note | {"parent_sha": HEX["T"]}
    fx.parents["HEAD"] = [HEX["R"], other]
    fx.parents[other] = [HEX["Q"]]
    fx.blobs[(other, REC.PLAN_REL)] = (
        REAL_PLAN + "```json\n" + json.dumps(rival, sort_keys=True) + "\n```\n"
    ).encode()
    with pytest.raises(G.GradeError, match="more than one run-head note"):
        fx.run()


def test_run_head_merge_second_parent_without_plan_file_is_accepted(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    foreign = "2" * 40  # a foreign branch commit that lacks the plan file
    fx.parents["HEAD"] = [HEX["R"], foreign]
    fx.parents[foreign] = [HEX["Q"]]
    fx.run()
    assert (fx.res / "c3/main-c3.json").exists()


def test_run_head_merge_second_parent_unreadable_plan_is_refused(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    foreign = "2" * 40  # a reachable commit whose plan blob cannot be read (not an absent path)
    fx.parents["HEAD"] = [HEX["R"], foreign]
    fx.parents[foreign] = [HEX["Q"]]
    fx.unreadable.add((foreign, REC.PLAN_REL))
    with pytest.raises(G.GradeError, match="not readable"):
        fx.run()


def test_run_head_note_added_by_a_merge_commit_is_refused(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    other = "1" * 40
    fx.parents[HEX["R"]] = [HEX["Q"], other]  # the adding commit is a merge
    fx.parents[other] = [HEX["Q"]]
    fx.blobs[(other, REC.PLAN_REL)] = REAL_PLAN.encode()
    with pytest.raises(G.GradeError, match="sole parent"):
        fx.run()


def test_sealed_nuclear_off_units_pass_cons5_and_controls_are_compared(tmp_path: Path) -> None:
    res = Fx(tmp_path, good=ALL_GOOD).run()["main"]
    assert res["cons5"]["verdict"] == "PASS"
    for ion in G.C3_ION_CASES:
        u = res["cons5"]["units"][f"c3-tdfulln-{ion}"]
        assert u["has_counters"] is False and u["within_bounds"] is None
        assert u["nuclear_off"] is True
        ctl = res["controls"][f"c3-tdfulln-{ion}"]
        assert ctl["valid"] is True and ctl["failed"] is not None


def _off(unit: str, control: str) -> dict[str, Any]:
    s: dict[str, Any] = {"unit": unit, "control": control, "nuclear": False}
    if control == "nuclear-off":
        s["effective_control"] = "none"
    return s


EXEMPT = {"has_counters": False, "within_bounds": None, "violations": [], "nuclear_off": True}
REFUSED = {"has_counters": False, "within_bounds": False, "violations": ["no_counters"],
           "nuclear_off": False}  # fmt: skip
_MISSING = object()


@pytest.mark.parametrize(
    "key,value",
    [
        ("control", "none"),
        ("control", _MISSING),
        ("effective_control", "nuclear-off"),
        ("effective_control", _MISSING),
        ("nuclear", True),
        ("nuclear", _MISSING),
        ("unit", "tdfulln-C"),
        ("unit", _MISSING),
    ],
)
def test_unit_status_single_field_deviation_is_not_exempt(key: str, value: Any) -> None:
    s = _off("c3-tdfulln-C", "nuclear-off")
    if value is _MISSING:
        del s[key]
    else:
        s[key] = value
    assert G.unit_status(s) == REFUSED


def test_unit_status_each_campaign_has_its_own_representation() -> None:
    for u in G.C3_NUCLEAR_OFF_UNITS:
        assert G.unit_status(_off(u, "nuclear-off")) == EXEMPT
        assert G.unit_status(_off(u, "none")) == REFUSED
    for u in G.NUCLEAR_OFF_UNITS:
        assert G.unit_status(_off(u, "none")) == EXEMPT
        assert G.unit_status(_off(u, "nuclear-off")) == REFUSED


def test_run_c3_refuses_before_reading_when_both_targets_exist(
    tmp_path: Path, monkeypatch: Any
) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    targets = [fx.res / "c3" / n for n in ("main-c3.json", "thin-c3.json")]
    for target in targets:
        target.write_bytes(b"recorded")

    def forbidden(*args: Any, **kwargs: Any) -> Any:
        raise AssertionError("must not be called")

    monkeypatch.setattr(G, "load_summaries_c3", forbidden)
    monkeypatch.setattr(G, "_records", forbidden)
    with pytest.raises(G.GradeError, match="already recorded") as err:
        G.run_c3(fx.res, plan=fx.plan, git=None)
    for target in targets:
        assert str(target) in str(err.value) and target.read_bytes() == b"recorded"


def _forbid_evidence(monkeypatch: Any) -> None:
    def read(*args: Any, **kwargs: Any) -> Any:
        pytest.fail("evidence was read")

    for nm in ("verify_seal_c3_light", "load_summaries_c3", "load_topas_c3", "grade_controls_c3"):
        monkeypatch.setattr(G, nm, read)


def _snapshot(fx: Fx) -> dict[str, bytes]:
    return {p.name: p.read_bytes() for p in (fx.res / "c3").iterdir()}


def _refuses(fx: Fx, monkeypatch: Any, match: str, error: type[Exception] | None = None) -> None:
    """The run refuses without reading evidence and changes no file in c3/."""
    before = _snapshot(fx)
    _forbid_evidence(monkeypatch)
    with pytest.raises(error or G.GradeError, match=match):
        fx.run()
    assert _snapshot(fx) == before


def test_run_c3_refuses_the_repository_results_tree(monkeypatch: Any) -> None:
    class NoGit:
        def __getattr__(self, name: str) -> Any:
            pytest.fail("git was used")

    monkeypatch.setattr(G, "_records", lambda: pytest.fail("records module was loaded"))
    with pytest.raises(G.GradeError, match="graded and recorded \\(4cab812c\\)"):
        G.run_c3(G.RESULTS, git=NoGit())


@pytest.mark.parametrize("local", [None, "main-c3.json", "thin-c3.json"])
def test_run_c3_refuses_when_records_are_committed_at_head(
    tmp_path: Path, monkeypatch: Any, local: str | None
) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    fx.blobs[("HEAD", f"{REC.C3_REL}/main-c3.json")] = b"{}"
    if local:
        (fx.res / "c3" / local).write_bytes(b"recorded")
    _refuses(fx, monkeypatch, "committed at HEAD")


@pytest.mark.parametrize("name", ["main-c3.json", "thin-c3.json"])
def test_run_c3_refuses_a_record_deleted_at_head_but_in_history(
    tmp_path: Path, monkeypatch: Any, name: str
) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    fx.adders[f"{REC.C3_REL}/{name}"] = [HEX["T"]]
    _refuses(fx, monkeypatch, "recorded in the history")


def test_run_c3_propagates_an_unreadable_record_blob(tmp_path: Path, monkeypatch: Any) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    fx.unreadable.add(("HEAD", f"{REC.C3_REL}/main-c3.json"))
    _refuses(fx, monkeypatch, "not readable", REC.RecordsError)


def _staged(fx: Fx, pattern: str) -> list[Path]:
    return list((fx.res / "c3").glob(pattern))


def _interrupt_publish(fx: Fx, monkeypatch: Any, at: int = 2) -> None:
    """Run the grader with publish_staged failing on call ``at`` (2: only main-c3.json is
    published; 1: nothing is published)."""
    real, calls = G.publish_staged, []

    def flaky(staged: Path, path: Path, data: bytes) -> None:
        calls.append(path)
        if len(calls) == at:
            raise OSError("interrupted")
        real(staged, path, data)

    with monkeypatch.context() as m:
        m.setattr(G, "publish_staged", flaky)
        with pytest.raises(OSError, match="interrupted"):
            fx.run()
    assert (fx.res / "c3/main-c3.json").is_file() == (at == 2)
    assert not (fx.res / "c3/thin-c3.json").exists()
    assert len(_staged(fx, ".thin-c3.json.*.staged")) == 1
    assert len(_staged(fx, ".main-c3.json.*.staged")) == 2 - at


@pytest.mark.parametrize(
    "what", ["main_only", "thin_only", "staged_only", "stray_staged", "staged_beside_main"]
)
def test_run_c3_refuses_an_interrupted_publication_state(
    tmp_path: Path, monkeypatch: Any, what: str
) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    c3 = fx.res / "c3"
    if what == "main_only":
        _interrupt_publish(fx, monkeypatch, at=2)
        _staged(fx, ".thin-c3.json.*.staged")[0].unlink()
    elif what == "thin_only":
        (c3 / "thin-c3.json").write_bytes(b"recorded")
    elif what == "staged_only":
        _interrupt_publish(fx, monkeypatch, at=1)
    elif what == "stray_staged":
        (c3 / ".other.staged").write_bytes(b"x")
    else:
        _interrupt_publish(fx, monkeypatch, at=2)
    _refuses(fx, monkeypatch, "dated disposition")


def test_main_record_binds_the_thin_bytes(tmp_path: Path) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    res = fx.run()
    assert res["main"]["thin_sha256"] == sha((fx.res / "c3/thin-c3.json").read_bytes())
    assert "thin_sha256" not in res["thin"]


def test_publish_c3_syncs_files_and_directory_before_publishing(
    tmp_path: Path, monkeypatch: Any
) -> None:
    events: list[tuple[str, Any]] = []
    linked: dict[str, int] = {}
    real_fsync, real_dir, real_link = G.os.fsync, G._fsync_dir, G.os.link

    def fsync(fd: int) -> None:
        events.append(("fsync", os.fstat(fd).st_ino))
        real_fsync(fd)

    def sync_dir(path: Path) -> None:
        events.append(("sync_dir", path.name))
        real_dir(path)

    def link(src: Path, dst: Path) -> None:
        linked[Path(dst).name] = os.stat(src).st_ino
        events.append(("link", Path(dst).name))
        real_link(src, dst)

    monkeypatch.setattr(G.os, "fsync", fsync)
    monkeypatch.setattr(G, "_fsync_dir", sync_dir)
    monkeypatch.setattr(G.os, "link", link)
    fx = Fx(tmp_path, good=ALL_GOOD)
    fx.run()
    first_dir = events.index(("sync_dir", "c3"))
    first_link = events.index(("link", "main-c3.json"))
    assert first_dir < first_link < events.index(("link", "thin-c3.json"))
    for name in ("main-c3.json", "thin-c3.json"):
        assert events.index(("fsync", linked[name])) < first_dir
    # each final link is followed by a directory sync before the next event
    for name in ("main-c3.json", "thin-c3.json"):
        assert events[events.index(("link", name)) + 1] == ("sync_dir", "c3")
    assert not _staged(fx, ".*.staged")


def test_write_once_compares_bytes_not_decoded_text(tmp_path: Path) -> None:
    target = tmp_path / "main-c3.json"
    target.write_bytes(b"a\r\nb")
    with pytest.raises(G.GradeError, match="write-once"):
        G.write_once(target, "a\nb")
    assert target.read_bytes() == b"a\r\nb"


@pytest.mark.parametrize("name", ["main-c3.json", "thin-c3.json"])
def test_write_once_never_replaces_a_c3_record(tmp_path: Path, name: str) -> None:
    target = tmp_path / name
    target.write_bytes(b"recorded")
    with pytest.raises(G.GradeError, match="write-once"):
        G.write_once(target, "different")
    assert target.read_bytes() == b"recorded"


def test_write_once_refuses_a_record_created_after_the_existence_check(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    target = tmp_path / "main-c3.json"
    real_exists = Path.exists
    raced: list[bool] = []

    def exists(self: Path, *args: Any, **kwargs: Any) -> bool:
        if self == target and not raced:
            raced.append(True)
            target.write_bytes(b"different")  # appears between the check and the write
            return False
        return real_exists(self, *args, **kwargs)

    monkeypatch.setattr(Path, "exists", exists)
    with pytest.raises(G.GradeError, match="write-once"):
        G.write_once(target, "wanted")
    assert raced and target.read_bytes() == b"different"


def test_write_once_accepts_an_identical_existing_record(tmp_path: Path) -> None:
    target = tmp_path / "main-c3.json"
    target.write_bytes(b"recorded")
    before = target.stat().st_mtime_ns
    G.write_once(target, "recorded")
    assert target.read_bytes() == b"recorded" and target.stat().st_mtime_ns == before


def test_write_once_failed_write_leaves_no_final_record(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    target = tmp_path / "main-c3.json"

    def link(*args: Any, **kwargs: Any) -> None:
        raise OSError("simulated link failure")

    monkeypatch.setattr(G.os, "link", link)
    with pytest.raises(OSError, match="simulated link failure"):
        G.write_once(target, "wanted")
    assert not target.exists()
    assert list(tmp_path.iterdir()) == []


def test_write_once_publishes_complete_content_atomically(tmp_path: Path) -> None:
    target = tmp_path / "main-c3.json"
    text = "".join(f"line {i}\n" for i in range(2000))
    G.write_once(target, text)
    assert target.read_text(encoding="utf-8") == text
    assert list(tmp_path.iterdir()) == [target]
    umask = os.umask(0)
    os.umask(umask)
    st = target.stat()
    assert st.st_mode & 0o777 == 0o666 & ~umask and st.st_nlink == 1


def test_write_once_failed_staging_write_leaves_no_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    target = tmp_path / "main-c3.json"
    staged: list[list[Path]] = []

    def fsync(fd: int) -> None:
        staged.append(list(tmp_path.iterdir()))
        raise OSError("disk full")

    monkeypatch.setattr(G.os, "fsync", fsync)
    with pytest.raises(OSError, match="disk full"):
        G.write_once(target, "wanted")
    assert len(staged) == 1 and len(staged[0]) == 1  # the staging file existed at the failure
    assert not target.exists()
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize(
    "name,digest",
    [
        ("main-c3.json", "dd635d36703345d37cd27803e9f3d22edf6cad4a2c1686c4146c3d2a6ca31fc3"),
        ("thin-c3.json", "8f0329150682665313bd33b6b463f6d67be1f487394b2da8d183352aad03f79e"),
    ],
)
def test_committed_c3_records_are_unchanged(name: str, digest: str) -> None:
    path = G.ROOT / "validation/results/nuclear/v3-009/c3" / name
    assert path.is_file(), f"committed campaign-3 record missing: {path}"
    assert sha(path.read_bytes()) == digest


# ---- FX30: run_c3 early refusal counts directory entries
@pytest.mark.parametrize("name", ["main-c3.json", "thin-c3.json"])
def test_run_c3_refuses_a_dangling_symlink_at_a_final_name(
    tmp_path: Path, monkeypatch: Any, name: str
) -> None:
    fx = Fx(tmp_path, good=ALL_GOOD)
    link = fx.res / "c3" / name
    link.symlink_to(tmp_path / "nowhere")
    _forbid_evidence(monkeypatch)
    with pytest.raises(G.GradeError, match=f"{name} \\(dangling symbolic link\\)"):
        fx.run()
    assert link.is_symlink() and os.readlink(link) == str(tmp_path / "nowhere")
    assert [p.name for p in (fx.res / "c3").glob("*c3.json*")] == [name]


# ---- amendment A-16: post-hoc evaluation of the three nuclear-off controls (synthetic only)
REC_NAME, ATT_NAME = "controls-posthoc-c3.json", "controls-posthoc-c3.attempt.json"
A16_LINE = "**[2026-12-31, A-16 (orchestrator; synthetic)]**\n"
OFF = {ion: f"c3-tdfulln-{ion}" for ion in ("He", "C", "O")}
O_ARMS_FAIL = ALL_GOOD - {"c3-case24-B", "c3-case24-K"}


def _script(name: str) -> str:
    return f"validation/scripts/nuclear/{name}"


def posthoc_fx(tmp_path: Path, monkeypatch: Any, **kw: Any) -> Fx:
    """A synthetic campaign whose originals carry the recorded defect state, and its fake git."""
    kw.setdefault("good", set(O_ARMS_FAIL))
    fx = Fx(tmp_path, **kw)
    assert fx.res.resolve().is_relative_to(tmp_path.resolve())
    assert fx.res.resolve() != G.RESULTS.resolve()
    with monkeypatch.context() as m:  # the defect of clarification 15 (a)
        m.setattr(G, "C3_NUCLEAR_OFF_UNITS", frozenset())
        fx.run()
    pins = {n: sha((fx.res / "c3" / n).read_bytes()) for n in ("main-c3.json", "thin-c3.json")}
    monkeypatch.setattr(G, "C3_ORIGINAL_SHA256", pins)
    for n in pins:
        fx.blobs[("HEAD", f"{REC.C3_REL}/{n}")] = (fx.res / "c3" / n).read_bytes()
    fx.blobs[("HEAD", REC.PLAN_REL)] += A16_LINE.encode()
    for name in G.C3_POSTHOC_SCRIPTS:
        now = (NUC / name).read_bytes()
        fx.blobs[("HEAD", _script(name))] = now
        fx.blobs[("f3e3341f", _script(name))] = now
    old = (NUC / "v3009_grade.py").read_text()
    for a, b in G.C3_ROWS_SUBSTITUTIONS:
        old = old.replace(b, a)
    fx.blobs[("f3e3341f", _script("v3009_grade.py"))] = old.encode()
    fx.blobs[("08c5697b", _script("v3009_grade.py"))] = (NUC / "v3009_grade.py").read_bytes()
    return fx


def posthoc(fx: Fx, git: Any = None) -> dict[str, Any]:
    return G.run_c3_controls_posthoc(fx.res, git=git or fx.git())


def _tree(fx: Fx) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for p in (fx.res / "c3").iterdir():
        out[p.name] = os.readlink(p) if p.is_symlink() else p.is_dir() or p.read_bytes()
    return out


def _sentinels(monkeypatch: Any, loaders: tuple[str, ...] = ()) -> None:
    def forbidden(*a: Any, **kw: Any) -> Any:
        pytest.fail("called past the refusal")

    def printer(*a: Any, **kw: Any) -> None:
        assert "comparison starts" not in " ".join(map(str, a))

    monkeypatch.setattr(G, "print", printer, raising=False)
    for nm in ("grade_controls_c3", "td_full_n", "dist", *loaders):
        monkeypatch.setattr(G, nm, forbidden)


LOADERS = ("verify_seal_c3_light", "load_summaries_c3", "verify_topas_c3_outputs")


@pytest.mark.parametrize(
    "passing", [(), ("He",), ("C",), ("O",), ("He", "C", "O")], ids=lambda v: "-".join(v) or "none"
)
def test_posthoc_outcomes_readings_and_stop(
    tmp_path: Path, monkeypatch: Any, capsys: Any, passing: tuple[str, ...]
) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch, good=O_ARMS_FAIL | {OFF[i] for i in passing})
    before = _tree(fx)
    capsys.readouterr()
    res = posthoc(fx)
    lines = capsys.readouterr().out.splitlines()
    assert lines[0] == "comparison starts" and lines[-1] == res["stop"]["determination"]
    names = sorted(OFF[i] for i in passing)
    assert res["stop"]["control_pass"] == names
    assert res["stop"]["section_F_stop"] is bool(passing)
    assert lines[-1].startswith("STOP" if passing else "NO STOP")
    assert sorted(res["controls"]) == sorted(OFF.values())
    arms = {"He": "B PASS", "C": "B PASS, K PASS", "O": "B FAIL, K FAIL"}
    for ion, unit in OFF.items():
        assert res["controls"][unit]["valid"] is True
        assert res["controls"][unit]["failed"] is (ion not in passing)
        row = res["rows"][f"TD-FULL-N-{ion}"]
        text = row["conditional_reading"]
        assert row["recorded_state"]["class"] == G.NOT_PROVEN and arms[ion] in text
        assert "post-hoc" in text and "CONS-5 FAIL" in text
        assert (G.NOT_PROVEN in text) is (ion in passing)
        assert ("had the control been valid at grading" in text) is (ion not in passing)
    disk = G.load_record(fx.res / "c3" / REC_NAME)
    assert (fx.res / "c3" / REC_NAME).read_text() == G.dumps(res) and disk["digest"]
    assert disk["schema"] == "ionmc-v3009-grading-c3-controls-posthoc-1"
    assert disk["kind"] == "controls-posthoc-c3" and disk["not_a_clinical_claim"] is True
    assert set(disk["unit_status"]) == set(OFF.values()) and disk["digests"] == G.C3_DIGESTS
    assert len(disk["inputs_sha256"]) == 6
    for rel, digest in disk["inputs_sha256"].items():
        assert sha((fx.res / rel).read_bytes()) == digest
    for ion, (case, _) in G.C3_ION_CASES.items():
        t = json.loads((fx.res / f"topas-c3/case-{case}.json").read_text())
        got = disk["controls"][OFF[ion]]["result"]["td_full_n_a"]["topas"]
        assert got == t["point"]["r80_t_mm"]
    assert (
        disk["seal_verification"]["builder_outcome"]
        == G.loads((fx.res / "c3/main-c3.json").read_text())["seal_outcome"]
    )
    att = json.loads((fx.res / "c3" / ATT_NAME).read_text())
    assert att["evaluation_sha"] == disk["evaluation_sha"] and att["pid"] == os.getpid()
    assert att["inputs_sha256"] == disk["inputs_sha256"] and att["digests"] == disk["digests"]
    assert att["started_utc"]
    after = _tree(fx)
    assert set(after) == set(before) | {REC_NAME, ATT_NAME}
    assert all(after[k] == v for k, v in before.items())  # the originals are byte-identical
    _sentinels(monkeypatch, LOADERS)
    with pytest.raises(G.GradeError, match="run once"):
        posthoc(fx)
    assert _tree(fx) == after


@pytest.mark.parametrize("how", ["a_only", "dist_only"])
def test_posthoc_control_fails_by_one_part_alone(
    tmp_path: Path, monkeypatch: Any, how: str
) -> None:
    over = {"r80_mm": 110.0} if how == "a_only" else {"idd_mev_per_primary_1mm": idd(False)}
    fx = posthoc_fx(
        tmp_path, monkeypatch, good=O_ARMS_FAIL | {OFF["He"]}, override={OFF["He"]: over}
    )
    ent = posthoc(fx)["controls"][OFF["He"]]
    assert ent["failed"] is True
    assert ent["result"]["td_full_n_a"]["pass"] is (how == "dist_only")
    assert ent["result"]["dist_pass"] is (how == "a_only")


def test_posthoc_entries_equal_unrestricted_and_call_counts(
    tmp_path: Path, monkeypatch: Any
) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch, good=O_ARMS_FAIL | {OFF["C"]})
    man = json.loads((fx.res / "c3/seal-manifest.json").read_text())
    sums = G.load_summaries_c3(fx.res, man)
    topas = G.load_topas_c3(fx.res, fx.index)
    status = {u: G.unit_status(s, u) for u, s in sums.items()}
    full = G.grade_controls_c3(sums, topas, status)
    calls: list[str] = []
    for nm in ("td_full_n", "dist", "att", "build_z", "lat_frag", "thin", "thin_pa", "thin_pv"):
        real = getattr(G, nm)
        monkeypatch.setattr(G, nm, lambda *a, _n=nm, _f=real, **k: calls.append(_n) or _f(*a, **k))
    res = posthoc(fx)
    assert sorted(calls) == ["dist"] * 3 + ["td_full_n"] * 3
    for unit in OFF.values():
        assert res["controls"][unit] == G.clean(full[unit])


def _entry(fx: Fx, name: str, kind: str) -> None:
    p = fx.res / "c3" / name
    if kind == "file":
        p.write_bytes(b"x")
    elif kind == "dir":
        p.mkdir()
    else:
        p.symlink_to(fx.res / "nowhere")


@pytest.mark.parametrize("kind", ["file", "dir", "dangling"])
@pytest.mark.parametrize("name", [REC_NAME, ATT_NAME])
def test_posthoc_refuses_an_existing_entry(
    tmp_path: Path, monkeypatch: Any, name: str, kind: str
) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch)
    _entry(fx, name, kind)
    before = _tree(fx)
    _sentinels(monkeypatch, LOADERS)
    with pytest.raises(G.GradeError, match="already exists"):
        posthoc(fx)
    assert _tree(fx) == before


@pytest.mark.parametrize(
    "what,match",
    [
        ("staged", "staged files"),
        ("record_head", "committed at HEAD"),
        ("attempt_head", "committed at HEAD"),
        ("record_history", "history"),
        ("attempt_history", "history"),
        ("unreadable", "not readable"),
        ("no_adders", "adders"),
        ("no_heading", "A-16 line"),
        ("two_headings", "A-16 line"),
        ("main_tree", "pinned"),
        ("thin_head", "pinned"),
        ("state_control", "recorded state"),
        ("state_row", "recorded state"),
        ("script_head", "HEAD blob"),
        ("digest_control_test", "control test"),
        ("digest_observables", "observables"),
        ("digest_unit_status", "unit_status"),
        ("digest_function", "grade_controls_c3"),
        ("digest_records", "v3009_topas_records.py differs"),
        ("digest_c3", "v3009_c3.py differs"),
        ("seal", "seal-outcome"),
        ("summary", "sha256 differs"),
    ],
)
def test_posthoc_refusals_before_the_comparison(
    tmp_path: Path, monkeypatch: Any, what: str, match: str
) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch)
    c3, plan_key = fx.res / "c3", ("HEAD", REC.PLAN_REL)
    git = None
    loaders = LOADERS
    grade = ("f3e3341f", _script("v3009_grade.py"))
    if what == "staged":
        (c3 / ".other.staged").write_bytes(b"x")
    elif what in ("record_head", "attempt_head"):
        name = REC_NAME if what == "record_head" else ATT_NAME
        fx.blobs[("HEAD", f"{REC.C3_REL}/{name}")] = b"{}"
    elif what in ("record_history", "attempt_history"):
        name = REC_NAME if what == "record_history" else ATT_NAME
        fx.adders[f"{REC.C3_REL}/{name}"] = [HEX["T"]]
    elif what == "unreadable":
        fx.unreadable.add(("HEAD", f"{REC.C3_REL}/{ATT_NAME}"))
    elif what == "no_adders":
        git = fx.git()._replace(adders=None)
    elif what == "no_heading":
        fx.blobs[plan_key] = fx.blobs[plan_key].replace(A16_LINE.encode(), b"")
    elif what == "two_headings":
        fx.blobs[plan_key] += A16_LINE.encode()
    elif what == "main_tree":
        (c3 / "main-c3.json").write_bytes((c3 / "main-c3.json").read_bytes() + b"\n")
    elif what == "thin_head":
        fx.blobs[("HEAD", f"{REC.C3_REL}/thin-c3.json")] += b"\n"
    elif what in ("state_control", "state_row"):
        d = json.loads((c3 / "main-c3.json").read_text())
        if what == "state_control":
            d["controls"][OFF["C"]]["valid"] = True
        else:
            next(x for x in d["components"] if x["id"] == "TD-FULL-N-O")["class"] = "x"
        raw = G.dumps(d).encode()
        (c3 / "main-c3.json").write_bytes(raw)
        fx.blobs[("HEAD", f"{REC.C3_REL}/main-c3.json")] = raw
        G.C3_ORIGINAL_SHA256["main-c3.json"] = sha(raw)
    elif what == "script_head":
        fx.blobs[("HEAD", _script("v3009_c3.py"))] += b"\n"
    elif what == "digest_control_test":
        fx.blobs[grade] = fx.blobs[grade].replace(b"R80_REL, R80_CAP_MM", b"R80_REL,  R80_CAP_MM")
    elif what == "digest_observables":
        fx.blobs[("f3e3341f", _script("v3009_observables.py"))] += b"\n"
    elif what == "digest_unit_status":
        key = ("08c5697b", _script("v3009_grade.py"))
        fx.blobs[key] = fx.blobs[key].replace(b'"nuclear_off": True}', b'"nuclear_off": 1}')
    elif what == "digest_function":
        fx.blobs[grade] = fx.blobs[grade].replace(b"One entry per (row, ion)", b"One entry")
    elif what in ("digest_records", "digest_c3"):
        name = "v3009_topas_records.py" if what == "digest_records" else "v3009_c3.py"
        fx.blobs[("f3e3341f", _script(name))] += b"\n"
    elif what == "seal":
        (fx.res / "topas-c3/seal-outcome.json").unlink()
        loaders = ("load_summaries_c3",)
    else:
        (c3 / f"summary-{OFF['O']}.json").write_bytes(b"{}")
        loaders = ()  # the seal verification itself reads the topas outputs
    before = _tree(fx)
    _sentinels(monkeypatch, loaders)
    with pytest.raises(G.GradeError, match=match):
        posthoc(fx, git)
    assert _tree(fx) == before


@pytest.mark.parametrize(
    "key,value,match",
    [
        ("nuclear", True, "nuclear-off unit"),
        ("case", 99, "control case"),
        ("r80_batch_se_mm", None, "r80_batch_se_mm"),
        ("idd_mev_per_primary_1mm", [1.0, None], "idd_mev"),
        ("tail_fractions_r80_plus_1_to_10cm", [0.0] * 9, "tail_fractions"),
    ],
)
def test_posthoc_refuses_invalid_units_and_fields(
    tmp_path: Path, monkeypatch: Any, key: str, value: Any, match: str
) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch)
    real = G.load_summaries_c3

    def altered(*a: Any) -> Any:
        sums = real(*a)
        sums[OFF["O"]][key] = value  # the last unit: all are checked before any comparison
        return sums

    monkeypatch.setattr(G, "load_summaries_c3", altered)
    before = _tree(fx)
    _sentinels(monkeypatch)
    with pytest.raises(G.GradeError, match=match):
        posthoc(fx)
    assert _tree(fx) == before


@pytest.mark.parametrize(
    "coherent,match",
    [(False, "differs from seal-outcome.json outputs_sha256"), (True, "from main-c3")],
)
def test_posthoc_refuses_files_replaced_after_the_seal_verification(
    tmp_path: Path, monkeypatch: Any, coherent: bool, match: str
) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch)
    real = G.verify_seal_c3_light

    def replace_after(*a: Any, **k: Any) -> Any:
        sv = real(*a, **k)
        if coherent:  # case file, summary.json and seal-outcome.json together
            fx.rewrite("topas-c3/case-22.json", lambda d: d["point"].update(r80_t_mm=101.0), False)
            fx.rewrite(
                "topas-c3/summary.json",
                lambda d: d["cases"]["22"]["point"].update(r80_t_mm=101.0),
            )
        else:  # the same point and seal note, different values
            fx.rewrite(
                "topas-c3/case-22.json",
                lambda d: d["se_part_to_part"].update(r80_t_mm=0.5),
                False,
            )
        return sv

    monkeypatch.setattr(G, "verify_seal_c3_light", replace_after)
    before = _tree(fx)
    _sentinels(monkeypatch)
    with pytest.raises(G.GradeError, match=match):
        posthoc(fx)
    assert _tree(fx) == before


def test_posthoc_uses_the_verified_bytes_when_files_change_after_the_read(
    tmp_path: Path, monkeypatch: Any
) -> None:
    (tmp_path / "ref").mkdir()
    with monkeypatch.context() as m:  # the same campaign, left untouched
        ref = posthoc(posthoc_fx(tmp_path / "ref", m))
    fx = posthoc_fx(tmp_path, monkeypatch)
    names = ("topas-c3/case-22.json", "topas-c3/summary.json")
    original = {n: (fx.res / n).read_bytes() for n in names}
    real_seal, real_verify = G.verify_seal_c3_light, G.verify_topas_c3_outputs
    sealed: list[bool] = []
    replaced: list[bool] = []

    def seal(*a: Any, **k: Any) -> Any:
        sv = real_seal(*a, **k)  # reads the outputs itself: replace only after the later read
        sealed.append(True)
        return sv

    def replace_after(*a: Any, **k: Any) -> Any:
        files = real_verify(*a, **k)
        if sealed:
            fx.rewrite(names[0], lambda d: d["point"].update(r80_t_mm=101.0), False)
            fx.rewrite(names[1], lambda d: d["cases"]["22"]["point"].update(r80_t_mm=101.0), False)
            replaced.append(True)
        return files

    monkeypatch.setattr(G, "verify_seal_c3_light", seal)
    monkeypatch.setattr(G, "verify_topas_c3_outputs", replace_after)
    res = posthoc(fx)
    assert replaced == [True]
    assert all((fx.res / n).read_bytes() != original[n] for n in names)
    assert res["controls"] == ref["controls"]
    disk = G.load_record(fx.res / "c3" / REC_NAME)
    assert disk["inputs_sha256"][names[0]] == sha(original[names[0]])
    assert disk["inputs_sha256"][names[0]] != sha((fx.res / names[0]).read_bytes())


def _refused_again(fx: Fx, monkeypatch: Any) -> None:
    before = _tree(fx)
    _sentinels(monkeypatch, LOADERS)
    with pytest.raises(G.GradeError, match="already exists|staged files"):
        posthoc(fx)
    assert _tree(fx) == before


def test_posthoc_interruption_after_the_attempt_record(tmp_path: Path, monkeypatch: Any) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch)
    before = _tree(fx)
    with monkeypatch.context() as m:

        def boom(*a: Any, **k: Any) -> Any:
            raise OSError("interrupted")

        m.setattr(G, "stage_record", boom)
        with pytest.raises(OSError, match="interrupted"):
            posthoc(fx)
    after = _tree(fx)
    assert set(after) == set(before) | {ATT_NAME}
    assert all(after[k] == v for k, v in before.items())
    _refused_again(fx, monkeypatch)


def test_posthoc_attempt_record_is_durable_before_the_comparison(
    tmp_path: Path, monkeypatch: Any
) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch)
    out = fx.res / "c3"
    att = out / ATT_NAME
    events: list[tuple[str, ...]] = []
    real_fsync, real_td = os.fsync, G.td_full_n

    def fsync(fd: int) -> None:
        real_fsync(fd)
        if not att.exists():  # only syncs that can make the attempt record durable
            return
        st = os.fstat(fd)
        if stat.S_ISDIR(st.st_mode) and os.path.samestat(st, out.stat()):
            events.append(("fsync_dir",))  # the real directory sync, not a call to its helper
        elif os.path.samestat(st, att.stat()):
            events.append(("fsync_attempt", att.read_text()))

    def td_full_n(*a: Any, **k: Any) -> Any:
        events.append(("td_full_n",))
        return real_td(*a, **k)

    monkeypatch.setattr(os, "fsync", fsync)
    monkeypatch.setattr(G, "td_full_n", td_full_n)
    posthoc(fx)
    before_first = events[: events.index(("td_full_n",))]
    assert [e[0] for e in before_first] == ["fsync_attempt", "fsync_dir"]
    assert before_first[0][1] == att.read_text()  # the complete record was synced


def test_posthoc_interrupted_publication_keeps_the_staged_file(
    tmp_path: Path, monkeypatch: Any
) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch)
    with monkeypatch.context() as m:

        def boom(*a: Any) -> None:
            raise OSError("interrupted")

        m.setattr(G, "publish_staged", boom)
        with pytest.raises(OSError, match="interrupted"):
            posthoc(fx)
    assert len(_staged(fx, f".{REC_NAME}.*.staged")) == 1
    assert (fx.res / "c3" / ATT_NAME).is_file() and not (fx.res / "c3" / REC_NAME).exists()
    _refused_again(fx, monkeypatch)


def test_posthoc_competing_invocation_is_refused(tmp_path: Path, monkeypatch: Any) -> None:
    fx = posthoc_fx(tmp_path, monkeypatch)
    real = G._prepare_c3_posthoc

    def then_compete(*a: Any, **k: Any) -> Any:
        p = real(*a, **k)
        (fx.res / "c3" / ATT_NAME).write_bytes(b"competitor")
        return p

    monkeypatch.setattr(G, "_prepare_c3_posthoc", then_compete)
    before = _tree(fx)
    _sentinels(monkeypatch)
    with pytest.raises(G.GradeError, match="competing"):
        posthoc(fx)
    assert _tree(fx) == {**before, ATT_NAME: b"competitor"}


def test_posthoc_frozen_digests_on_the_real_sources() -> None:
    now = (NUC / "v3009_grade.py").read_text()
    assert G.c3_control_test_digest(now) == G.C3_DIGESTS["control_test"]
    assert sha((NUC / "v3009_observables.py").read_bytes()) == G.C3_DIGESTS["observables_file"]
    status = G._top_segment(now, "unit_status")
    assert sha(status.encode()) == G.C3_DIGESTS["unit_status_segment"]
    seg = G._top_segment(now, "grade_controls_c3")
    assert sha(seg.encode()) == "fccd254182449b6e398284b3b1e2a861d6a98e4e6f4fe56987d82a6af2e69a7d"
    for a, b in G.C3_ROWS_SUBSTITUTIONS:
        assert seg.count(b) == 1
        seg = seg.replace(b, a)
    assert sha(seg.encode()) == "e137c4a30c7b823fe2109150152da0728cd623e55d4f88bb084a9c1ef8c15071"


def test_posthoc_command_line_accepts_only_the_repository_tree(
    tmp_path: Path, monkeypatch: Any
) -> None:
    calls: list[Path] = []  # the evaluator itself is replaced: nothing real is compared
    monkeypatch.setattr(G, "run_c3_controls_posthoc", lambda r, **k: calls.append(r))
    assert G.main(["c3-controls-posthoc", "--results", str(tmp_path)]) == 2
    assert G.main(["c3-controls-posthoc", "--campaign", "1"]) == 2
    assert G.main(["c3-controls-posthoc", "--plan", str(tmp_path / "p.md")]) == 2
    assert not calls
    assert G.main(["c3-controls-posthoc"]) == 0 and calls == [G.RESULTS]


def test_committed_posthoc_record_is_consistent() -> None:
    c3 = G.ROOT / "validation/results/nuclear/v3-009/c3"
    if not (c3 / REC_NAME).exists():
        pytest.skip("the post-hoc evaluation has not been recorded")
    rec = G.load_record(c3 / REC_NAME)
    att = json.loads((c3 / ATT_NAME).read_text())
    assert rec["schema"] == G.SCHEMA_C3_POSTHOC and rec["kind"] == G.C3_POSTHOC_KIND
    assert rec["original_commit"] == "4cab812c" and rec["grading_sha"] == "f3e3341f"
    for name, digest in G.C3_ORIGINAL_SHA256.items():
        assert rec["original_records"][name]["sha256"] == digest == sha((c3 / name).read_bytes())
    assert rec["digests"] == att["digests"] == G.C3_DIGESTS
    assert len(rec["evaluation_sha"]) == 40 and rec["evaluation_sha"] == att["evaluation_sha"]
    assert rec["inputs_sha256"] == att["inputs_sha256"] and len(att["inputs_sha256"]) == 6
    assert sorted(rec["controls"]) == sorted(OFF.values())
    passing = sorted(u for u, v in rec["controls"].items() if v["failed"] is False)
    assert rec["stop"]["control_pass"] == passing
    assert rec["stop"]["section_F_stop"] is bool(passing)
    assert rec["stop"]["determination"].startswith("STOP" if passing else "NO STOP")

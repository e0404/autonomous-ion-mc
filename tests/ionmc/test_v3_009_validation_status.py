"""V3-009 FX35 (plan A-17 (8)(c)): the ``validation_status`` of the unvalidated ion + nuclear
capability in result.json, its reader rules, the report line and the capability report. The runs
use the synthetic world of ``_v3_009_world.py`` (no data or cache dependency).  Not a clinical
claim."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pytest

import ionmc
from ionmc import _result_schema_1_2 as frozen12
from ionmc import results
from ionmc.config import validate
from ionmc.report import regenerate_report
from ionmc.results import ResultFormatError, load, save
from ionmc.simulation import Simulation

STATUS = {"scope": "ion-nuclear", "status": "unvalidated", "amendment": "V3-009 A-17"}
LINE = (
    "Unvalidated capability (V3-009, amendment A-17): the ion nuclear interaction and "
    "fragmentation model failed required comparisons with the specified TOPAS configuration "
    "and has no accepted validation against measured data."
)
WORDS = "; status: unvalidated (V3-009 A-17)"
IONS = ("alpha", "carbon12", "oxygen16")


def _load_world() -> Any:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    spec = importlib.util.spec_from_file_location("v3009_world", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_world"] = mod
    spec.loader.exec_module(mod)
    return mod


W = _load_world()


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


@pytest.fixture
def patched(world: Any, monkeypatch: pytest.MonkeyPatch) -> Any:
    world.patch(monkeypatch)
    return world


def _doc(b: Path) -> dict[str, Any]:
    out: dict[str, Any] = json.loads((b / "result.json").read_text(encoding="utf-8"))
    return out


def _write(b: Path, doc: dict[str, Any]) -> None:
    (b / "result.json").write_bytes(results.canonical_bytes(doc))


def _report(b: Path) -> list[str]:
    return regenerate_report(b)["report.md"].decode("utf-8").rstrip("\n").split("\n")


def test_ion_nuclear_bundle_status_reader_and_report(patched: Any, tmp_path: Path) -> None:
    cfg = W.make_config(n=16, e_per_u=200.0)
    res = Simulation(cfg).run()
    b = save(res, tmp_path / "ionnuc")
    doc = _doc(b)
    assert frozen12.VALIDATION_STATUS_ION_NUCLEAR == STATUS
    assert doc["validation_status"] == STATUS
    # not part of the effective configuration, so summary and eff_digest do not see it
    assert "validation_status" not in json.dumps(doc["effective"])
    assert "validation_status" not in json.dumps(validate(cfg).summary())
    text = (b / "report.md").read_text(encoding="utf-8").rstrip("\n").split("\n")
    assert text == _report(b)
    assert text.count(LINE) == 1
    assert [t for t in text if t][-2:] == [LINE, "Not a clinical claim."]

    for bad in (
        {**STATUS, "status": "validated"},
        {**STATUS, "amendment": "V3-009 A-18"},
        {"status": "unvalidated"},
        None,
    ):
        _write(b, {**doc, "validation_status": bad})
        with pytest.raises(ResultFormatError, match="validation_status"):
            load(b)

    without = {k: v for k, v in doc.items() if k != "validation_status"}
    _write(b, without)
    assert load(b).doc["effective"] == doc["effective"]
    old = _report(b)
    assert LINE not in old and old[-1] == "Not a clinical claim."
    assert old == [t for i, t in enumerate(text) if i not in (len(text) - 3, len(text) - 2)]


def test_other_runs_have_no_status_and_refuse_it(patched: Any, tmp_path: Path) -> None:
    b = save(Simulation(W.make_config(nuclear=False, n=8)).run(), tmp_path / "ion_em")
    doc = _doc(b)
    assert "validation_status" not in doc
    assert LINE not in _report(b)
    _write(b, {**doc, "validation_status": STATUS})
    with pytest.raises(ResultFormatError, match="validation_status"):
        load(b)


def test_capability_report_states_the_status() -> None:
    off, on = ionmc.capabilities(), ionmc.capabilities(nuclear=True)
    for rep in (off, on):
        for ion in IONS:
            assert rep["species_details"][ion]["nuclear"].endswith(WORDS)
        assert "unvalidated (V3-009" not in rep["species_details"]["proton"]["nuclear"]
    assert on["nuclear"]["ion"]["validation_status"] == STATUS
    assert "nuclear" not in off

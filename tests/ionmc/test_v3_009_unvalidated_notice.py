"""V3-009 A-17 (6)(c): the notices N1 and N2 stand on their pages, once, as one line and verbatim,
and N2 agrees with the behaviour after FX35 (second dated correction to A-17, (10)(e) and (f)).
Document checks plus ``validate`` on the synthetic table of ``_v3_009_world.py``; no transport.
Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import inspect
import sys
from pathlib import Path
from typing import Any

import pytest

import ionmc
from ionmc import cli
from ionmc import config as cfg
from ionmc._result_schema_1_2 import TOP_KEYS_1_2, VALIDATION_STATUS_ION_NUCLEAR
from ionmc.materials import WATER, Material, fractions_from_atom_counts, water

ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / "validation" / "plans" / "v3-009-acceptance.md"

N1 = (
    "> **Unvalidated capability (V3-009, amendment A-17).** The ion nuclear interaction and "
    "fragmentation model of decision 0047 (nuclear=True with a 4He, 12C or 16O source) is "
    "unvalidated. It failed required comparisons with the specified TOPAS configuration in three "
    "campaigns, it has no accepted validation against measured data, its 12C alpha/proton split "
    "and its 12C charge-changing cross sections on hydrogen, carbon and water deviate from "
    "held-out measured data and are uncorrected, and its 16O cross sections are uncalibrated "
    "and deviate from measured data on carbon. Do not rely on its attenuation, "
    "fragment yields, distal dose, lateral fragment spread or mixed-field LET. Agreement between "
    "backends is not physics evidence. Every failure and limitation is kept in decision 0047 and "
    "validation/plans/v3-009-acceptance.md. Not a clinical claim."
)
N2 = (
    "> The result file, report.md and the capability report of a new ion + nuclear run carry the "
    'status "unvalidated"; the command-line help, the output of `ionmc check` and bundles written '
    "before this status existed do not. Where they call the ion + nuclear backend "
    '"qualified", this refers to backend parity and performance rows; a table called "qualified" '
    'has passed its build and integrity checks; evidence_class "evidence" means only that every '
    "material and every voxel of the geometry has the composition, density and mean excitation "
    "energy of the built-in water, whatever the material is called. None of these is a statement "
    "of physics accuracy. Not a clinical claim."
)
N1_PAGES = (
    "README.md",
    "docs/getting-started/index.md",
    "docs/architecture/transport.md",
    "docs/physics/em-transport.md",
    "docs/configuration/index.md",
    "docs/cli.md",
    "docs/workflow.md",
    "docs/results/index.md",
    "docs/results/format.md",
    "docs/validation/index.md",
)
N2_PAGES = (
    "docs/cli.md",
    "docs/results/index.md",
    "docs/results/format.md",
    "docs/architecture/transport.md",
)


def _text(page: str) -> str:
    return (ROOT / page).read_text(encoding="utf-8")


def test_the_notices_are_the_frozen_texts_of_the_plan() -> None:
    plan = PLAN.read_text(encoding="utf-8")
    assert plan.count(f"`{N1}`") == 1
    assert plan.count(f"`{N2}`") == 1


@pytest.mark.parametrize("page", N1_PAGES)
def test_each_notice_stands_once_on_its_pages(page: str) -> None:
    text = _text(page)
    lines = text.splitlines()
    assert text.count(N1) == 1 and lines.count(N1) == 1
    want = 1 if page in N2_PAGES else 0
    assert text.count(N2) == want and lines.count(N2) == want
    if want:  # N2 directly after N1
        following = [x for x in lines[lines.index(N1) + 1 :] if x]
        assert following[0] == N2


def test_format_page_carries_the_notices_in_the_schema_1_2_section() -> None:
    section = _text("docs/results/format.md").split("\n## Schema 1.2 ")[1].split("\n## ")[0]
    assert N1 in section and N2 in section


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


CASES: dict[str, tuple[Material, str]] = {
    "other-composition-named-water": (
        dataclasses.replace(
            WATER,
            mass_fractions=fractions_from_atom_counts({"C": 1, "H": 2}),
            density_g_cm3=0.94,
        ),
        "theory-only",
    ),
    "water-with-another-excitation-energy": (water(75.0), "theory-only"),
    "water-under-another-name": (dataclasses.replace(WATER, name="liquid_water"), "evidence"),
}


@pytest.mark.parametrize("case", list(CASES))
def test_n2_statement_on_evidence_class(case: str, monkeypatch: pytest.MonkeyPatch) -> None:
    world = _load_world()
    world.get_world().patch(monkeypatch)
    material, expected = CASES[case]
    setup = cfg.validate(world.make_config(material=material)).ion_nuclear
    assert setup is not None
    assert setup.evidence_class == expected


def test_n2_statement_on_the_carriers_of_the_status() -> None:
    """``result.json`` and ``report.md`` of a run: ``test_v3_009_validation_status.py``."""
    assert VALIDATION_STATUS_ION_NUCLEAR["status"] == "unvalidated"
    assert "validation_status" in TOP_KEYS_1_2
    ion = ionmc.capabilities(nuclear=True)["nuclear"]["ion"]
    assert ion["validation_status"] == VALIDATION_STATUS_ION_NUCLEAR
    # the help texts and the output of ``ionmc check`` are written by this module
    source = inspect.getsource(cli)
    assert "unvalidated" not in source and "validation_status" not in source

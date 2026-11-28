"""Row DOC-1 (V3-007 step S7b): the CLI, workflow and architecture pages name the implemented API.

CI, no data cache. Names are taken from the code objects, not copied. Not a clinical claim.
"""

from __future__ import annotations

from pathlib import Path

from ionmc import configio, report
from ionmc import simulation as sim

DOCS = Path(__file__).resolve().parents[2] / "docs"


def _page(name: str) -> str:
    return (DOCS / name).read_text(encoding="utf-8")


def test_cli_page_names_the_beamlet_report_and_refusals() -> None:
    t = _page("cli.md")
    for s in (report.UNDEFINED_FRACTION, report.UNDEFINED_UNCERTAINTY, "influence_nnz.svg",
              "influence_discarded_fraction.svg", "exit 2", "(exit 4)", "threshold line",
              "discarded summary"):  # fmt: skip
        assert s in t, s
    assert str(configio.MAX_SPOT_LINES).replace("4097", "4 097") in t
    assert "1 MiB" in t


def test_workflow_and_architecture_pages_document_the_column_api() -> None:
    wf, ar = _page("workflow.md"), _page("architecture/transport.md")
    for name in ("influence_columns", "ColumnSet", "plan_dose", "plan_uncertainty"):
        assert name in wf, name
    for f in ("beamlet_ids", "offsets", "influence", "balances", "counters"):
        assert f in wf and f in ar, f
    for name in ("Beamlet", "BeamletSet", "InfluenceOptions", "InfluenceMatrix", "ColumnSet",
                 "influence_columns", "alloc_zeros", "payload", "MEM-1", "bisect"):  # fmt: skip
        assert name in ar, name
    assert sim.ColumnSet.__dataclass_fields__.keys() >= {"beamlet_ids", "balances"}


def test_format_global_declarations_cover_schema_11() -> None:
    t = _page("results/format.md")
    head = t.split("## Schema 1.1", 1)[0]
    assert "`influence` and `beamlet`" in head
    assert "`Gy^2`" in head

"""Row DOC-1 (V3-007 step S7b): the CLI, workflow and architecture pages name the implemented API.

CI, no data cache. Names are taken from the code objects, not copied. Not a clinical claim.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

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


def test_workflow_persisted_planning_example_executes(tmp_path: Path) -> None:
    """The fenced python block of the workflow page runs against the assembled golden 1.1 bundle."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_v3_007_persist import GOLDEN11, _assemble

    from ionmc import InfluenceMatrix, results

    blocks = re.findall(r"```python\n(BUNDLE = .*?)```", _page("workflow.md"), flags=re.S)
    assert len(blocks) == 1
    bundle = _assemble(GOLDEN11, tmp_path / "g11")
    code = re.sub(r'^BUNDLE = ".*?"', f"BUNDLE = {str(bundle)!r}", blocks[0], count=1, flags=re.M)
    ns: dict[str, object] = {}
    exec(compile(code, "workflow.md", "exec"), ns)  # noqa: S102
    m = InfluenceMatrix.from_loaded(results.load(bundle))
    w = np.ones(m.n_beamlets)
    assert ns["dose"].tobytes() == m.plan_dose(w).tobytes()  # type: ignore[attr-defined]
    assert ns["sigma"].tobytes() == m.plan_uncertainty(w).tobytes()  # type: ignore[attr-defined]
    assert m.n_voxels == ns["dose"].shape[0] and float(ns["dose"].sum()) > 0.0  # type: ignore[attr-defined]


def test_in_page_anchors_resolve() -> None:
    """Every `page.md#anchor` link of the three pages names a heading of the target page."""

    def slugs(path: Path) -> set[str]:
        out = set()
        for h in re.findall(r"^#+ (.*)$", path.read_text(encoding="utf-8"), flags=re.M):
            h = re.sub(r"[`*]", "", h).strip().lower()
            out.add(re.sub(r"[-\s]+", "-", re.sub(r"[^\w\s-]", "", h)))
        return out

    for name in ("workflow.md", "cli.md", "architecture/transport.md"):
        src = DOCS / name
        for target, anchor in re.findall(r"\]\(([^)#\s]*)#([^)\s]+)\)", src.read_text("utf-8")):
            dest = (src.parent / target).resolve() if target else src
            assert anchor in slugs(dest), f"{name}: {target}#{anchor}"

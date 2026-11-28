"""Row DOC-1 (V3-007 step S7a): the beamlet and influence documentation is checked against the code.

CI, no data cache. Every expectation is derived from the frozen schema module, ``configio``,
``config`` and ``contract``; nothing here copies a constant. Not a clinical claim.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

from ionmc import _result_schema_1_1 as frozen11
from ionmc import config as ionconfig
from ionmc import configio, contract
from ionmc.sources import Beamlet

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"


def _page(name: str) -> str:
    return (DOCS / name).read_text(encoding="utf-8")


def _sections(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    head: str | None = None
    buf: list[str] = []
    for line in text.splitlines():
        if line.startswith("#"):
            if head is not None:
                out[head] = "\n".join(buf)
            head, buf = line.lstrip("#").strip(), []
        elif head is not None:
            buf.append(line)
    if head is not None:
        out[head] = "\n".join(buf)
    return out


def _row(text: str, name: str) -> str:
    return next(x for x in text.splitlines() if x.startswith(f"| `{name}` |"))


def test_doc1_format_schema_11_blocks_and_arrays() -> None:
    text = _page("results/format.md")
    sec = _sections(text)
    assert "Schema 1.1 — influence bundles" in sec
    for key in frozen11.DOC_BEAMLETS_KEYS:
        assert f"| `{key}` |" in sec["The `beamlets` block"], key
    for key in frozen11.DOC_INFLUENCE_KEYS:
        assert f"| `{key}` |" in sec["The `influence` block"], key
    for prefix, table, heading in (
        ("influence", frozen11.INFLUENCE_ARRAYS, "Arrays `influence__<name>`"),
        ("beamlet", frozen11.BEAMLET_ARRAYS, "Arrays `beamlet__<name>`"),
    ):
        for name, (dtype, units, axes, _definition) in table.items():
            row = _row(sec[heading], f"{prefix}__{name}")
            assert f"| `{dtype.replace('|', chr(92) + '|')}` |" in row, name
            assert f"| {units} |" in row, name
            assert len(axes) >= 1
    for name in ("nuclear_local", "nuclear_alpha_local"):
        assert f"`{name}`" in sec["Arrays `beamlet__<name>`"]
    for token in (
        frozen11.SCHEMA_VERSION,
        frozen11.KIND_INFLUENCE,
        frozen11.REPRESENTATION,
        frozen11.INFLUENCE_UNITS,
        frozen11.INFLUENCE_NORMALISATION,
        frozen11.INFLUENCE_MASS_SOURCE,
        frozen11.UNIT_DIRECTION_STATUS,
        frozen11.BEAMLET_PROFILE_AXIS_TEXT,
        frozen11.LABEL_PATTERN,
    ):
        assert token in text, token
    for name in ("MAX_BEAMLETS", "MAX_HISTORIES_TOTAL", "MAX_SCORING_PIECES"):
        assert f"`{name}`" in text and str(getattr(frozen11, name)) in text, name
    for name in ("RTOL_DERIVED", "RTOL_BATCH", "RTOL_INF7", "RTOL_COMPOSITE"):
        assert f"`{name}`" in text and f"{getattr(frozen11, name):g}".replace("e-0", "e-") in text
    for unit in frozen11.EXTRA_UNITS:
        assert unit in text, unit
    for kind in frozen11.ORIGIN_KINDS:
        assert f"`{kind}`" in text
    for phrase in (
        "undefined (no deposition in the influence grid)",
        "undefined (no entries)",
        "not-persisted",
        "INF-7",
        "composite identity",
        "Known limitation",
        "scipy.sparse",
        "csc_matrix",
    ):
        assert phrase in text, phrase
    assert "(influence` is reserved)" not in text and "reserved" not in sec["`result.json`"]
    assert "2.86e-6" in text  # the page quotes the value of the frozen rule at n_p = 5
    assert abs(frozen11.rtol_inf7("float32", 5) - 2.86e-6) < 0.005e-6


def test_doc1_configuration_beamlet_source_and_influence() -> None:
    text = _page("configuration/index.md")
    sec = _sections(text)
    for name in configio.SPOTS_HEADER:
        assert f"`{name}`" in sec["Spot file"], name
    assert ",".join(configio.SPOTS_HEADER) in sec["Spot file"]
    for key in ("file", "sha256"):
        assert f"`{key}`" in sec["Spot file"]
    assert configio.SPOTS_ROLE in sec["Spot file"]
    assert str(configio.MAX_SPOT_FILE_BYTES) in sec["Spot file"]
    assert "4 097" in sec["Spot file"] and "`MAX_SPOT_LINES`" in sec["Spot file"]
    assert frozen11.LABEL_PATTERN in sec["[[source.beamlets]]"]
    assert str(ionconfig.MAX_BEAMLETS) in sec["Beamlet sources"]
    for cls, table, heading in (
        (Beamlet, configio.BEAMLET_FIELDS, "[[source.beamlets]]"),
        (ionconfig.InfluenceOptions, configio.INFLUENCE_FIELDS, "[influence]"),
    ):
        required = {k for k, (_conv, req) in table.items() if req}
        for f in dataclasses.fields(cls):
            if f.name not in table:
                continue
            line = _row(sec[heading], f.name)
            assert ("| yes |" in line) == (f.name in required), f.name
            d = f.default
            if f.name not in required and d is not dataclasses.MISSING and d is not None:
                shown = str(d).lower() if isinstance(d, bool) else str(d)
                assert f"| {shown} |" in line, (f.name, d)
    for beamlet_row in contract.BEAMLET_ROWS:
        line = next(
            x for x in sec["Requested and effective"].splitlines()
            if x.startswith(f"| `{beamlet_row.id}` |")
        )  # fmt: skip
        for cls, rule in beamlet_row.outcomes:
            assert f"{cls} `{rule}`" in line, (beamlet_row.id, cls, rule)
    body = sec["[influence]"]
    for phrase in (
        "`cpu_workers` above 1",
        "V3-005B",
        "does not bound",
        "payload rule, not a guarantee about process RSS",
        "memory_budget_bytes",
        "MEM-1",
        "sum-of-beamlets",
    ):
        assert phrase in text, phrase
    assert "[[tallies]]" in body and "[[lookups]]" in body and "trace_histories" in body
    assert "`influence`" in sec["Top level"]

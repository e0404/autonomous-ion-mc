"""Row DOC-1 (V3-006 step S7): the new documentation pages are checked against the code.

CI, no data cache. Every expectation is derived from the modules; nothing here copies a constant.
Not a clinical claim.
"""

from __future__ import annotations

import dataclasses
import inspect
import re
import tomllib
from pathlib import Path
from typing import Any

import pytest

from ionmc import cli, configio, contract, results
from ionmc import config as ionconfig

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
NEW_PAGES = (
    "results/index.md",
    "results/format.md",
    "configuration/index.md",
    "cli.md",
    "workflow.md",
)


def _page(name: str) -> str:
    return (DOCS / name).read_text(encoding="utf-8")


def _sections(text: str) -> dict[str, str]:
    """Heading line -> the text up to the next heading."""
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


def test_doc1_results_format_matches_schema_constants() -> None:
    text = _page("results/format.md")
    for token in (results.SCHEMA, results.SCHEMA_VERSION, results.KIND):
        assert token in text
    roles = [
        *results.GRID_ARRAYS,
        *results.QUANTITY_ARRAYS,
        *results.QUANTITY_BATCH_ARRAYS,
        *results.GEOMETRY_ARRAYS,
        *results.DIAGNOSTIC_ARRAYS,
    ]
    for name in roles:
        assert f"`{name}`" in text, name
    for table in (results.GRID_ARRAYS, results.GEOMETRY_ARRAYS, results.DIAGNOSTIC_ARRAYS):
        for name, (units, _definition) in table.items():
            row = next(line for line in text.splitlines() if line.startswith(f"| `{name}` |"))
            assert f"| {units} |" in row, name
    for unit in results.UNIT_VOCABULARY:
        assert f"`{unit}`" in text, unit
    for cls, unit in results.UNITS_TABLE.items():
        assert f"| {cls} | `{unit}` |" in text, cls
    budgets = {
        n: v for n, v in vars(results).items() if n.startswith("MAX_") and isinstance(v, int)
    }
    assert {"MAX_TOTAL_BYTES", "MAX_JSON_TOKENS", "MAX_NDIM_SPECTRUM_BATCH"} <= set(budgets)
    for name, value in budgets.items():
        assert name in text, name
        assert re.search(rf"\b{value}\b", text), (name, value)
    for fixed in results._FIXED_FILES:
        assert f"`{fixed}`" in text
    for name in results.LOOKUP_PLAN_EXCLUSIONS:
        assert name in text, name


def test_doc1_budget_options_documented_with_defaults() -> None:
    fmt, cli_page = _page("results/format.md"), _page("cli.md")
    for flag, dest, _what in cli.BUDGET_OPTIONS:
        assert f"`{flag}`" in cli_page and f"`{flag}`" in fmt, flag
        const = "MAX_" + dest[len("max_") :].upper()
        assert hasattr(results, const), const
        assert f"`{const}`" in fmt


SCHEMA_SECTIONS = {
    "PHYSICS_FIELDS": "[physics]",
    "RUN_FIELDS": "[run]",
    "DIAGNOSTICS_FIELDS": "[diagnostics]",
    "SOURCE_FIELDS": "[source]",
    "BEAMLET_FIELDS": "[[source.beamlets]]",
    "INFLUENCE_FIELDS": "[influence]",
    "PROJECTILE_FIELDS": "Inline projectile definition",
    "SCORING_FIELDS": "[[scoring]]",
    "TALLY_FIELDS": "[[tallies]]",
    "MATERIAL_FIELDS": "[[materials]]",
    "STERNHEIMER_FIELDS": "Sternheimer parameters",
    "BOX_FIELDS": "Geometry type box",
    "VOXEL_FIELDS": "Geometry type voxel",
    "OUTPUT_FIELDS": "[output]",
}


@pytest.mark.parametrize("table", sorted(SCHEMA_SECTIONS))
def test_doc1_configuration_names_every_key(table: str) -> None:
    sections = _sections(_page("configuration/index.md"))
    body = sections[SCHEMA_SECTIONS[table]]
    for key in getattr(configio, table):
        assert f"`{key}`" in body, (table, key)


def test_doc1_configuration_top_level_lookups_and_defaults() -> None:
    text = _page("configuration/index.md")
    sections = _sections(text)
    for key in configio.TOP_KEYS:
        assert f"| `{key}` |" in sections["Top level"], key
    for key in configio.REQUIRED_TOP:
        row = next(x for x in sections["Top level"].splitlines() if x.startswith(f"| `{key}` |"))
        assert "| yes |" in row, key
    lookups = sections["[[lookups]]"]
    for key in ("file", "sha256"):  # the lookup record keys of ``configio._lookups_from``
        assert f"`{key}`" in lookups
    # defaults of the dataclasses appear in their tables (numbers and strings)
    for cls, table in (
        (ionconfig.PhysicsOptions, "[physics]"),
        (ionconfig.RunOptions, "[run]"),
        (ionconfig.DiagnosticsOptions, "[diagnostics]"),
    ):
        for f in dataclasses.fields(cls):
            if f.name == "stopping_model" or f.name not in getattr(
                configio,
                {"[physics]": "PHYSICS_FIELDS", "[run]": "RUN_FIELDS"}.get(
                    table, "DIAGNOSTICS_FIELDS"
                ),
            ):
                continue
            d = f.default
            if d is dataclasses.MISSING or d is None or isinstance(d, bool):
                continue
            row = next(x for x in sections[table].splitlines() if x.startswith(f"| `{f.name}` |"))
            assert f"| {d} |" in row, (f.name, d)
    for key in ("path", "persist_batches"):
        assert f"`{key}`" in sections["[output]"]
    assert configio.SCHEMA in text and configio.SCHEMA_VERSION in text


def test_doc1_configuration_lists_every_reconciliation_row() -> None:
    body = _sections(_page("configuration/index.md"))["Requested and effective"]
    for row in contract.RECONCILIATION_TABLE:
        line = next((x for x in body.splitlines() if x.startswith(f"| `{row.id}` |")), None)
        assert line is not None, row.id
        for cls, rule in row.outcomes:
            assert f"{cls} `{rule}`" in line, (row.id, cls, rule)


def _cli_table() -> list[tuple[str, int]]:
    """(exception name, code) of every row of ``cli._exit_code``, from its source text."""
    src = inspect.getsource(cli._exit_code)
    rows: list[tuple[str, int]] = []
    for m in re.finditer(r"isinstance\(e, ([\w| ]+)\).*?,\s*(\d+)\),", src):
        for name in (n.strip() for n in m.group(1).split("|")):
            rows.append((name, int(m.group(2))))
    fallthrough = re.search(r"return (\d+)\s+#", src)
    assert fallthrough is not None
    rows.append(("any other exception", int(fallthrough.group(1))))
    return rows


def test_doc1_cli_lists_every_exit_code_with_its_exception() -> None:
    rows = _cli_table()
    assert len(rows) >= 9
    text = _page("cli.md")
    lines = [x for x in text.splitlines() if x.startswith("| ")]
    cells = [[c.strip() for c in x.split("|")[1:3]] for x in lines]
    for name, code in rows:
        label = name if name == "any other exception" else f"`{name}`"
        assert [label, str(code)] in cells, (name, code)
    for sub in ("run", "check", "capabilities", "verify", "report"):
        assert f"ionmc {sub}" in text
    for flag in ("--rederive", "--check", "--overwrite", "--out", "--inputs", "--cache-dir"):
        assert flag in text, flag


_P_PATHS = re.compile(r"(?<![\w.])(?:/home/|/Users/|/root/|/tmp/|/mnt/)\S*|[A-Za-z]:\\\S*")
_CLINICAL = re.compile(r"clinical use|treatment planning", re.IGNORECASE)


@pytest.mark.parametrize("name", NEW_PAGES)
def test_doc1_page_hygiene(name: str) -> None:
    text = _page(name)
    assert text.endswith("\n") and not text.endswith("\n\n")
    assert not re.search(r"\bvalidated\b", text)
    assert not _P_PATHS.search(text)
    for line in text.splitlines():
        if _CLINICAL.search(line):
            assert re.search(r"\bnot\b", line, re.IGNORECASE), line
    assert text.rstrip("\n").endswith("Not a clinical claim.")


def test_doc1_pages_are_in_the_navigation() -> None:
    nav = tomllib.loads((ROOT / "zensical.toml").read_text(encoding="utf-8"))["project"]["nav"]
    found: set[str] = set()

    def walk(node: object) -> None:
        if isinstance(node, str):
            found.add(node)
        elif isinstance(node, dict):
            for v in node.values():
                walk(v)
        elif isinstance(node, list):
            for v in node:
                walk(v)

    walk(nav)
    for name in NEW_PAGES:
        assert name in found, name
        assert (DOCS / name).is_file()


# ---- the reproduction procedure of docs/workflow.md section 8 is executed, not only described


def _digests(doc: Any) -> dict[str, str]:
    return {str(e["name"]): str(e["content_sha256"]) for e in doc["arrays"]}


def test_workflow_reproduction_procedure_is_executable(tmp_path: Path) -> None:
    """docs/workflow.md section 8, executed: ``from_dict(result.json.requested)`` with the same
    seed, backend and precision reproduces every array content digest and the effective block
    (row OUT-3, small) for a box with no referenced files and for the file-backed voxel slab with
    a lookup table, whose references are reloaded through the manifest of ``load_toml_full``;
    without that manifest the reference is refused, and a ``not-reconstructible`` record is
    refused by name, never guessed."""
    from ionmc.simulation import Simulation

    data = Path(__file__).parent / "data" / "v3_006"
    # (a) a box configuration: no referenced files, no manifest needed
    cfg = configio.load_toml_full(data / "proton_box.toml").config
    cfg = dataclasses.replace(cfg, run=dataclasses.replace(cfg.run, n_histories=8, n_batches=4))
    first = results.load(results.save(Simulation(cfg).run(), tmp_path / "box_first")).doc
    again = configio.from_dict(first["requested"])
    second = results.load(results.save(Simulation(again).run(), tmp_path / "box_second")).doc
    assert _digests(first) == _digests(second) and _digests(first)
    assert first["effective"] == second["effective"] and first["requested"] == second["requested"]
    # (b) the file-backed voxel slab with a lookup table: references reloaded through the manifest
    loaded = configio.load_toml_full(data / "voxel_slab_lookup.toml")
    first_v = results.load(
        results.save(
            Simulation(loaded.config).run(), tmp_path / "slab_first", manifest=loaded.manifest
        )  # fmt: skip
    ).doc
    rq = first_v["requested"]
    assert {"ref", "sha256", "content_sha256"} <= set(rq["geometry"]["material_index"])
    assert "ref" in rq["lookups"][0]  # the lookup table is a reference as well
    again_v = configio.from_dict(rq, manifest=loaded.manifest)
    second_v = results.load(
        results.save(Simulation(again_v).run(), tmp_path / "slab_second", manifest=loaded.manifest)
    ).doc
    assert _digests(first_v) == _digests(second_v) and _digests(first_v)
    assert first_v["effective"] == second_v["effective"]
    assert first_v["requested"] == second_v["requested"]
    # the limits the page states: a reference needs the manifest; a not-reconstructible record
    # is refused by name (the error names the key path and the status)
    with pytest.raises(configio.ConfigError, match="material_index.*no manifest"):
        configio.from_dict(rq)
    broken = dict(rq)
    broken["geometry"] = {
        **rq["geometry"],
        "material_index": {
            "status": "not-reconstructible",
            "reason": "in-process array",
            "content_sha256": rq["geometry"]["material_index"]["content_sha256"],
        },
    }
    with pytest.raises(configio.ConfigError, match="material_index: not-reconstructible"):
        configio.from_dict(broken, manifest=loaded.manifest)
    page = (Path(__file__).parents[2] / "docs" / "workflow.md").read_text(encoding="utf-8")
    for phrase in ("configio.from_dict", "not-reconstructible", "InputManifest", "not-rederivable"):
        assert phrase in page, phrase


def test_doc1_schema_12_keys_documented() -> None:
    """Every key and array the schema-1.2 writer emits appears in the format page (V3-009 S5b)."""
    from ionmc import _result_schema_1_2 as f12

    text = _page("results/format.md")
    assert "Schema 1.2" in text and f"`{f12.SCHEMA_VERSION}`" in text
    for key in (
        *f12.ION_NUCLEAR_BALANCE_KEYS,
        *f12.ION_NUCLEAR_ACCOUNTING_KEYS,
        *f12.ION_NUCLEAR_COUNTER_KEYS,
        *f12.TOP_KEYS_1_2,
        "species_energy_mev",
        "species_dose_gy",
        "ion_nuclear_mev",
        "ColumnSet.species",
        "plan_dose_by_species",
        "SpeciesInfluence",
        f12.V2_MODEL_ID,
    ):
        assert key in text, key
    assert f"{f12.N_SPECIES} species" in text
    for row in f12.SPECIES_AXIS:
        assert str(row["class"]) in text
    assert "influence__s00__" in text and "influence__s15__" in text
    assert "Not a clinical claim." in text
    assert "`1.3`" in text  # the writer refuses unknown versions
    for page in ("workflow.md", "architecture/transport.md"):
        assert "SpeciesInfluence" in _page(page), page


OBSOLETE_PHRASES = (
    "an ion source with `nuclear=True` fails closed",
    "fails closed for z >= 2",
    "fails for Z >= 2",
    "fails for Z ≥ 2",
    "The ion models are electromagnetic only",
    "Protons only: an ion source",
    "all beamlet bundles are schema 1.1",
    "every run emits schema 1.1",
    "both are schema 1.1",
    "The writer emits version `1.1` for every run",
    "`nuclear=True` on a non-proton source",
    # [2026-12-01, V3-009 S5c: schema 1.2 docs/report] added: the CLI and results pages carry the
    # species report sections and SVGs (pinned by test_v3_009_cli12.test_docs_format_lists_1_2_keys)
    "schema-1.2-pending",
    "schema 1.2 pending",
)


def test_doc1_no_obsolete_ion_nuclear_or_schema_claims() -> None:
    for path in sorted(DOCS.rglob("*.md")):
        if "generated" in path.relative_to(DOCS).parts:
            continue  # frozen decision copies keep their historical wording
        text = path.read_text(encoding="utf-8")
        for phrase in OBSOLETE_PHRASES:
            assert phrase not in text, (str(path), phrase)


def test_doc1_ion_nuclear_tally_subset_documented() -> None:
    """[2026-12-01, V3-009 S6a fix 1] The S6a subset is documented; the blanket refusal is gone."""
    for path in sorted(DOCS.rglob("*.md")):
        if "generated" in path.relative_to(DOCS).parts:
            continue
        text = path.read_text(encoding="utf-8")
        assert "modes other than `none`" not in text, str(path)
        assert "refused until V3-009\nS6" not in text and "refused until V3-009 S6)" not in text
    from ionmc.config import ION_NUCLEAR_TALLY_QUANTITIES as ACC
    from ionmc.config import ION_PROJECTILES
    from ionmc.species import producible

    quantities = ", ".join(
        f"{q}" for q in ("edep", "dose", "fluence", "let_t", "let_d", "let_d_eps") if q in ACC
    )  # the accepted set (the lookup quantities follow), in the documented order
    sentence = "pencil edep, dose, fluence, LET (`let_t`, `let_d`, `let_d_eps`) and lookup tallies"
    assert set(quantities.split(", ")) | {"lookup_sum", "lookup_dose_avg"} == set(ACC)
    assert "fluence_spectrum" not in ACC
    for page in (
        "results/format.md",
        "workflow.md",
        "architecture/transport.md",
        "configuration/index.md",
    ):
        assert "pencil edep, dose, fluence, LET" in _page(page), page
        # [2026-12-02, V3-009 S6b] the obsolete S6a wording is gone
        assert "ion-nuclear-let-lookup-pending" not in _page(page), page
        assert "pencil edep, dose and fluence" not in _page(page), page
        assert "ion-nuclear-spectrum-unsupported" in _page(page), page
    fmt = _page("results/format.md")
    assert sentence in fmt
    assert "`ion-nuclear-spectrum-unsupported`" in fmt and "`beamlet-tallies`" in fmt
    from ionmc import _result_schema_1_2 as frozen12

    assert "lookup_z_keys" in frozen12.ION_NUCLEAR_ACCOUNTING_KEYS
    assert all(f"`{k}`" in fmt for k in frozen12.ION_NUCLEAR_ACCOUNTING_KEYS if k != "cons5")
    assert "lookup_z_keys` the original Z-key form" in fmt
    # [2026-12-05, V3-009 S6b-2] sub-accumulator and path-term rule v2 keys
    for key in (
        "recombined_from",
        "ls2_sub:<label>:b_l_mm",
        "ls2_sub:<label>:s_bar_max",
        "path_term:energy:e_avail_mev",
        "path_term:energy:s_min_lin",
        "path_term:energy:bound_mm",
        "ion-nuclear-path-terms-v2",
        "S6b-2: per-species LS2 sub-accumulators",
    ):
        assert key in fmt, key
    assert all(r in fmt for r in frozen12.PATH_TERMS_RULES)
    transport = _page("architecture/transport.md")
    sample = {"carbon12": ("boron11", "lithium7"), "alpha": ("helium3",)}
    for proj in ION_PROJECTILES:
        names = {n for n, g in producible(proj, nuclear=True) if g == "secondary"}
        for n in sample.get(proj.name, ()):
            assert n in names and n.rstrip("0123456789") in transport
    assert "secondary_by_source" in transport and "nuclear_local" in transport


def test_doc1_configuration_names_ion_nuclear_memory_multipliers() -> None:
    text = _page("configuration/index.md")
    assert "S6b-2" in text and "batch_sub_NN" in text and "sub-accumulators" in text
    tr = _page("architecture/transport.md")
    for key in ("recombine_ls2", "E_avail / S*_min", "global", "path_term:energy"):
        assert key in tr, key
    assert "17 planes" in text and "8 B S 17" in text
    assert "16 slices" in text and "8 G B V_inf 16" in text


def test_doc1_no_stale_counter_or_nuclear_claims() -> None:
    stale = (
        "every nonzero counter raises",
        "a nonzero counter raises\n`TransportLimitError`",
        "a nonzero counter raises `TransportLimitError`",
        "rejected until nuclear interactions are implemented",
        "rejected until nuclear\ninteractions are implemented",
    )
    for path in sorted(DOCS.rglob("*.md")):
        if "generated" in path.relative_to(DOCS).parts:
            continue
        text = path.read_text(encoding="utf-8")
        for phrase in stale:
            assert phrase not in text, (str(path), phrase)
    gs = _page("getting-started/index.md")
    for name in ("generation_cap_overflow", "fragment_untabulated", "report-only"):
        assert name in gs, name


def test_doc1_cons5_coverage_matches_run_constants() -> None:
    from ionmc.transport import run

    text = _page("getting-started/index.md")
    start = text.index("`counters_summary()`")
    para = text[start : text.index("\n\n", start)].replace("\n", " ")
    bounded = [k for k in run.CONS5_BOUNDS if not k.endswith("_fraction")]
    for key in (*bounded, *run.CONS5_EXACT_ZERO, "fragment_above_domain_energy"):
        assert f"`{key}`" in para, key
    assert "`secondary_proton_above_250` is counted and reported with no frozen bound" in para
    assert "`mcs_table_bracket_miss` is outside CONS-5" in para
    assert "bounds the count fractions of exactly" in para
    assert (
        "secondary_proton_above_250"
        not in para.split("bounds the count fractions of exactly")[1].split("bounds the")[0]
    )


def test_doc1_cons5_coverage_cli_page_matches_run_constants() -> None:
    """[2026-12-01, V3-009 S5c fix 1] the CLI page states the CONS-5 coverage of the code."""
    from ionmc.transport import run

    row = next(ln for ln in _page("cli.md").splitlines() if ln.startswith("| CONS-5 summary"))
    bounded = [k for k in run.CONS5_BOUNDS if not k.endswith("_fraction")]
    for key in (*bounded, *run.CONS5_EXACT_ZERO, "fragment_above_domain_energy"):
        assert f"`{key}`" in row, key
    assert "`secondary_proton_above_250` is counted and reported with no frozen bound" in row
    assert "the bound and fraction of each counter" not in _page("cli.md")
    assert "beam axis" not in _page("cli.md").split("Schema-1.2 report sections")[1]

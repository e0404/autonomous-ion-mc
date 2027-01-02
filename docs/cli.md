# Command line

`ionmc` is installed with the package. Global option: `--version` (prints `ionmc <version>`).

| Command | Purpose |
|---|---|
| `ionmc version` | print the package version |
| `ionmc info` | print versions and Warp devices as JSON |
| `ionmc notices` | print the packaged third-party notices |
| `ionmc data ...` | manage cached external datasets |
| `ionmc run CONFIG.toml` | run a configuration and write a result bundle |
| `ionmc check CONFIG.toml` | load, validate and reconcile a configuration; no transport |
| `ionmc capabilities` | print the capability report as JSON |
| `ionmc verify DIR` | verify a result bundle (tier 1; `--rederive` adds tier 2) |
| `ionmc report DIR` | print the report regenerated from a bundle |

Warp prints a banner and kernel messages on stdout. The commands `run`, `check`, `capabilities`,
`verify` and `report` therefore send everything except their result (JSON or report text) to stderr,
so stdout can be piped.

## data

`ionmc data list | fetch ID | verify ID | path ID | import PATH --dataset ID | build nuclear-proton | build nuclear-ion`.
`list`, `fetch`, `verify` and `path` take `--cache-dir` and (except `list`) `--offline`; see
[getting started](getting-started/index.md#external-data) and the [data layer](architecture/data-layer.md).
They exit with 0, 1 (an error message on stderr) or 2 (usage).

`ionmc data build nuclear-proton [--cache-dir DIR] [--points-per-decade N] [--diagnostic-events N] [--strict]`
builds the proton table; `ionmc data build nuclear-ion [--cache-dir DIR]` builds the ion table (decision 0047) and
takes `--cache-dir` only: `--points-per-decade`, `--diagnostic-events` and `--strict` apply to `nuclear-proton` and are
refused for `nuclear-ion` (exit 2, a message on stderr).

> **Unvalidated capability (V3-009, amendment A-17).** The ion nuclear interaction and fragmentation model of decision 0047 (nuclear=True with a 4He, 12C or 16O source) is unvalidated. It failed required comparisons with the specified TOPAS configuration in three campaigns, it has no accepted validation against measured data, its 12C alpha/proton split and its 12C charge-changing cross sections on hydrogen, carbon and water deviate from held-out measured data and are uncorrected, and its 16O cross sections are uncalibrated and deviate from measured data on carbon. Do not rely on its attenuation, fragment yields, distal dose, lateral fragment spread or mixed-field LET. Agreement between backends is not physics evidence. Every failure and limitation is kept in decision 0047 and validation/plans/v3-009-acceptance.md. Not a clinical claim.

> The result file, report.md and the capability report of a new ion + nuclear run carry the status "unvalidated"; the command-line help, the output of `ionmc check` and bundles written before this status existed do not. Where they call the ion + nuclear backend "qualified", this refers to backend parity and performance rows; a table called "qualified" has passed its build and integrity checks; evidence_class "evidence" means only that every material and every voxel of the geometry has the composition, density and mean excitation energy of the built-in water, whatever the material is called. None of these is a statement of physics accuracy. Not a clinical claim.

## run

```bash
ionmc run CONFIG.toml [--out DIR] [--overwrite]
```

Loads the file, verifies the datasets the configuration needs against their pinned hashes, validates
and reconciles it (all before transport), runs, and writes the bundle to `--out` or to `[output].path`.
Exactly one of the two must exist: `--out` wins. The command prints `bundle <path>` on stdout.

- An existing destination is refused (exit 2) unless `--overwrite`. `--overwrite` never deletes: the
  previous bundle is kept as `<path>.previous-<token>` and its location is printed on stderr
  (`previous bundle kept at ...`). Removing it is your decision.
- A run that completes with `valid = false` (only with `allow_invalid_result = true`) writes the bundle
  with a banner in the report, prints a note on stderr and exits 3.
- If the write fails after its temporary directory exists, that directory is kept as
  `<path>.failed-<token>`, and a `note:` line on stderr names it. The destination never holds a partial
  bundle.

## check

```bash
ionmc check CONFIG.toml
```

Prints the effective summary as canonical JSON. Use it to see the resolved configuration, and any refusal,
before spending run time.

## capabilities

```bash
ionmc capabilities [--nuclear]
```

Prints the capability report as JSON (`--nuclear`: the report for `physics.nuclear = true`).

## verify

```bash
ionmc verify DIR [reader budgets] [--rederive --cache-dir CACHE [--inputs ROLE=PATH ...]]
```

Tier 1 (see [persisted results](results/index.md)): reads `result.json` and `arrays.npz` only and prints
`{"binding_limits": [...], "tier1": "ok"}`. With `--rederive` (needs `--cache-dir`; `--cache-dir` and
`--inputs` are accepted only with it) tier 2 rebuilds the effective configuration under explicit trust and
adds a `tier2` record (`ok`, `status`, `differences`, `exclusions`, `not_rederivable`, `lookups_from`);
a failed re-derivation exits 6. `--inputs ROLE=PATH` names a trusted input file for a role of the manifest
(`material_index`, `density`, `lookup:<name>`); each file is checked against the manifest sha256.

## report

```bash
ionmc report DIR [reader budgets] [--check]
```

Prints `report.md` regenerated from the bundle (tier-1 load first). With `--check` nothing is printed
but `report ok (N files)`: the regenerated `report.md` and every `plots/*.svg` are compared byte for byte
with the files on disk, and a difference exits 6. Nothing is written.

`verify` and `report` read every schema version the reader accepts (`1.0`, `1.1` and `1.2`); `run` writes `1.2`.
The report and plots of a `1.0` or `1.1` bundle are unchanged by the schema-1.2 sections below (byte for byte).
A defect of a `1.2` bundle (for example a species slice that no longer adds up to the composite energy) is a
`ResultFormatError`: `verify`, `report` and `report --check` exit 6. `ionmc capabilities` reports `persisted: true`
for ion + nuclear runs (schema 1.2).

### Schema-1.2 report sections

An ion + nuclear bundle (a nuclear run of a Z >= 2 projectile, pencil or beamlet, with or without an influence
matrix) has these sections in `report.md`, after "Energy balance and counters". Not a clinical claim.

| Section | Content |
|---|---|
| Species axis | the rule E sentence and, per grid, the 16 rows index / Z / class with the energy per history of each slice in MeV and its fraction of the total |
| Ion-nuclear energy block | the `ion_nuclear_mev` keys with their role: `fragment_above_domain_energy` is the additive term of the closure, `fragment_escaped_z1` to `fragment_escaped_z8` are sub-terms of `escaped_mev`, `secondary_energy_p/d/t` are report-only; the sum over z of `fragment_escaped_z` against `escaped_mev` |
| Omitted-interaction estimate | `m_num_p/d/t`, `M_p/d/t_estimate`, `M_estimate` and `kappa_z1`; M is a declared diagnostic estimate (`kappa_z1` is an estimate), not an error bound |
| CONS-5 summary | `within_bounds`, the histories N, the violations (the offending keys, or none), the counts, and the bounds with their fractions as far as they exist: the count fractions are bounded for exactly the keys of `run.CONS5_BOUNDS` (`generation_cap_overflow`, `fragment_above_domain`, `fragment_untabulated`, `partition_failure`) plus the `fragment_above_domain_energy` fraction; `queue_overflow` and `genealogy_overflow` must be exactly zero (`run.CONS5_EXACT_ZERO`); `secondary_proton_above_250` is counted and reported with no frozen bound |
| Influence species slices | only for an influence bundle: per slice `nnz` and discarded entries, and the `plan_dose` identity line (maximum of the sum of the 16 slices minus the composite for unit weights, exact to rounding at `threshold_rel = 0`) |

Two more SVGs are written for such a bundle (the profile axis is that of the other plots; undefined voxels are
gaps): `plots/species__dose_depth.svg` (dose per history along the selected Cartesian profile axis (the grid axis with the largest source-direction component, not the beam-path depth), summed over the other two axes, one
line per non-empty (Z, class) slice plus the composite) and `plots/species__distal.svg` (the dose of the non-empty
Z < Z_P slices beyond the composite R80 (a projection on that profile axis: the depth where the composite falls to 80 % of its maximum); the
whole range if there is no such depth).

## Reader budgets

`verify` and `report` take every budget of `ionmc.results.load` as a positive-integer option; an absent
option keeps the default of the [results format](results/format.md#reader-budgets):

| Option | Bounds |
|---|---|
| `--max-total-bytes` | `arrays.npz` and all arrays together |
| `--max-array-bytes` | one array |
| `--max-json-bytes` | `result.json` |
| `--max-central-directory-bytes` | the npz central directory |
| `--max-json-tokens` | JSON tokens of `result.json` |
| `--max-json-depth` | JSON nesting depth of `result.json` |
| `--max-derived-bytes` | `report.md` and `plots/*.svg`, each and together |

## Exit codes

The commands `run`, `check`, `capabilities`, `verify` and `report` map a failure to an exit code by the
first matching row of this table (subclasses precede their bases). Failures print
`error: <ExceptionName>: <message>` on stderr; a defect (code 70) also prints the traceback.

| Exception | Exit | Meaning | Bundle |
|---|---|---|---|
| `_UsageError` | 2 | misuse found after parsing (no output path, existing destination without `--overwrite`, `--rederive` without `--cache-dir`); argparse usage errors also exit 2 | none |
| `ConfigError` | 2 | TOML syntax, unknown table or key, wrong type, missing key, unknown `stopping_model`, sha256 mismatch of an input file | none |
| `DatasetError` | 1 | a needed cache object is missing or does not match its pinned hash | none |
| `UnsupportedCombinationError` | 1 | as above, reached through the stopping selection (a missing or mismatched cache object, a dataset parse failure) | none |
| `UnsupportedCombinationError` | 4 | the combination is outside the declared capabilities, or reconciliation failed | none |
| `BackendUnavailableError` | 5 | the backend or device is not available; no fallback is made | none |
| `TransportLimitError` | 3 | the run hit a transport limit and `allow_invalid_result = false` | none |
| `ResultFormatError` | 6 | a bundle defect found by `verify`, `report`, `report --check` or by the writer | none |
| `VerificationError` | 6 | tier 2 could not be carried out or failed (a failed `--rederive` also exits 6) | none |
| any other exception | 70 | a defect | none, traceback printed |

Two outcomes are not exceptions: success exits 0, and a run that completed with `valid = false` exits 3
with the bundle written.

## Beamlet runs and influence bundles

The commands are the same for a beamlet source (`[source] type = "beamlets"`, see the
[configuration reference](configuration/index.md#beamlet-sources)); the exit codes are unchanged. The bundle has
`kind = "influence"` when the configuration has an `[influence]` table and `kind = "transport"` otherwise (a
composite spot-list run); both are written as schema 1.2 ([format](results/format.md#schema-12-ion-nuclear-bundles); the influence blocks are those of [schema 1.1](results/format.md#schema-11-influence-bundles)).

- `ionmc check` on a beamlet configuration prints the effective summary. When `[run] n_histories` is absent it is
  derived as the sum of the beamlet histories
  ([configuration](configuration/index.md#run-n_histories-for-a-beamlet-source)).
- `ionmc run` writes the bundle with the `beamlet__*` arrays (always) and, when the configuration has an
  `[influence]` table, also the `influence__*` arrays (a composite beamlet run without `[influence]` writes only
  `beamlet__*`), the beamlet report and the plots
  below. The previous-bundle and `valid = false` rules are those of [run](#run).
- `ionmc verify DIR` applies tier 1, including the tier-1 bindings of the influence arrays (the CSC structure, the
  per-beamlet energy closure and the thresholded composite identity, see
  [what tier 1 binds for 1.1](results/format.md#what-tier-1-binds-for-11));
  `--rederive` is as for any bundle (a spot file is the manifest role `spots`).
- `ionmc report DIR` prints the regenerated `report.md`, `--check` compares it and every `plots/*.svg` byte for byte.

What `report.md` of a beamlet bundle contains, in addition to the sections of a pencil report:

| Section | Content |
|---|---|
| Beamlet set | number of beamlets and histories in total, the canonical table sha256, the unit-direction status, the first five history offsets, and one table row per beamlet: `id`, `label` (`-` if absent), `E MeV`, `position mm`, `n_histories`, `weight` (`undefined` if absent) |
| Beamlet table, with `[influence]` | three more columns: `nnz`, `discarded fraction` and `median relative uncertainty (entries >= 50 % of max)` |
| Influence matrix | the **threshold line** (`threshold_rel`, entries below `threshold_rel` times the column maximum dose are dropped, 0 keeps every nonzero entry), the **discarded summary** (beamlets with discards, discarded entries in total, largest discarded fraction) and the influence block keys |

A discarded fraction that is undefined (a beamlet without deposition in the influence grid) is printed as
`undefined (no deposition in the influence grid)`; a median uncertainty without entries as `undefined (no entries)`.
With an influence matrix two more SVGs are written, `plots/influence_nnz.svg` (stored entries per beamlet) and
`plots/influence_discarded_fraction.svg` (discarded fraction per beamlet), both against the beamlet index; undefined
fractions are gaps.

### Spot-file errors (exit 2)

A malformed spot file is a `ConfigError` and exits 2 with `error: ConfigError: ...` on stderr, naming the key
`source.spots.file` (or `.sha256`) and, for a content defect, the line. Examples of the refusals: the sha256 of the
file differs from the one in the configuration; the file is larger than 1 MiB or has more than 4 097 lines; a symbolic
link or a file that is not a regular file; the file changed while it was read; not valid UTF-8;
`line 1: the header must be exactly` followed by the fixed header of the
[configuration reference](configuration/index.md#beamlet-sources);
`line N: carriage returns are not allowed`; `line N: empty line`; a wrong field count or an invalid beamlet.

### Capability refusals (exit 4)

A beamlet or influence combination outside the declared capabilities is an `UnsupportedCombinationError` and exits 4
before any transport (`ionmc check` shows it without a run). The refusals are those listed in the
[configuration reference](configuration/index.md#influence): for example influence with `[[tallies]]` or
`[[lookups]]` (`tallies and lookups are not supported with influence (beamlet channels)`), influence with a
diagnostic, `influence.group_size` outside `[1, J]`, a pencil source with `[influence]`
(`influence requires a BeamletSet source ...`), influence with `cpu_workers > 1`, a beamlet
set with `nuclear = true` on a Warp backend (until V3-005B; the exception is an ion pencil source on `warp-cpu` float64, decision 0047), more than 4 096 beamlets and an allocation that does not
fit `run.memory_budget_bytes` even at G = 1. A backend that is not available is exit 5 as before.

Not a clinical claim.

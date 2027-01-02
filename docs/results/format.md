# Results format reference

Schema `ionmc.result`. The writer emits version `1.2` for every run since V3-009 S5 (`1.1` since V3-007): kind
`transport` for a pencil run and for a beamlet run without influence options, kind `influence` for a beamlet run with
`[influence]` (see [Schema 1.1](#schema-11-influence-bundles)). Schema 1.2 adds the ion + nuclear blocks and arrays of
[Schema 1.2](#schema-12-ion-nuclear-bundles); a non-ion-nuclear run has none of them. Version `1.0` bundles written by
V3-006 and `1.1` bundles written by V3-007 stay readable, each under its own frozen rules. The writer refuses any
version it does not know (for example `1.3`).
A reader accepts exactly the versions it knows; a MINOR change adds optional blocks and a MAJOR change breaks the
format. `save(..., schema_version="1.0")` exists for float64 pencil runs only (the V3-006 golden generator). The
constants below are those of `ionmc.results` and of the frozen schema modules; the documentation tests
`tests/ionmc/test_v3_006_docs.py` and `tests/ionmc/test_v3_007_docs.py` check this page against them. See the
[overview](index.md) for the concepts.

## `result.json`

Strict JSON: `NaN` and infinity are never written, keys are sorted, UTF-8, two-space indent and one
final newline. Top-level keys:

| Key | Content |
|---|---|
| `schema` | `ionmc.result` |
| `schema_version` | `1.2` (written since V3-009; `1.0` and `1.1` bundles stay readable) |
| `kind` | `transport` (a pencil run, or a beamlet run without `[influence]`) or `influence` (a beamlet run with `[influence]`) |
| `valid` | whether the run produced a valid result |
| `requested` | canonical JSON of the configuration as given |
| `input_manifest` | the config file and every referenced file by resolved path and sha256, `base_dir`, `source` (`toml` or `api`) |
| `effective` | `EffectiveConfig.summary()`, byte for byte |
| `effective_extra` | `materials`, `geometry_arrays`, `grid_convention`, `profile_axis`, `resolutions`, `resolutions_status`, `lookup_plan` |
| `provenance` | `code` (package tree object id, commit, dirty flag), `environment`, `data` (dataset ids and hashes), `models` (including `evidence_at_run`, verbatim) |
| `run` | backend, device, precision, production flag, seed, RNG identity, `n_histories`, `n_batches`, `histories_per_batch`, `cpu_workers`, `chunk_histories`, `timings` (labelled non-deterministic), `output_path`, `cache_dir`, `cache_dir_source` |
| `statistics` | normalisation (per primary history), uncertainty definition, mask definitions, the status of batch arrays and quantity batch arrays, one record per grid |
| `accounting` | `energy_balance`, `counters`, `channel_counters`, `valid`, `reasons` |
| `units` | the units table below, as data |
| `arrays` | the array catalogue |
| `files` | `{name: {"sha256", "size"}}` of every other file |

`effective` is never changed by the persistence layer; `effective_extra` holds what the bundle
adds around it. `cache_dir_source` is one of `explicit`, `IONMC_CACHE_DIR`, `default` or `not-used`.

## Array catalogue

Each entry of `arrays` has the fields `name`, `dtype`, `shape`, `axes`, `grid` (the scoring grid name or
`null`), `units`, `definition`, `content_sha256` and `origin`. `content_sha256` is the sha256 of
`dtype.str | shape | C-order bytes`, independent of compression. `origin` has `kind`
(`grid`, `quantity`, `geometry` or `diagnostic`; in schema 1.1 also `influence` and `beamlet`, see
[schema 1.1](#schema-11-influence-bundles)) and the keys that locate the array (`array`,
`grid`, `name`, `quantity`, `index`). Array order is C order `[ix, iy, iz]`; the grid origin is the
corner of voxel (0,0,0); lengths are in mm. An `.npz` member is named like the array plus `.npy`.

Names are checked against an allowlist; an array outside it is refused by the writer and by the
reader. In the patterns, `<g>` is the safe name of the scoring grid and `<q>` the safe name of the
tally (see [safe names](#files-and-safe-names)).

### Grid arrays: `grid__<g>__<name>`

| Name | Units | Definition |
|---|---|---|
| `energy_mev` | MeV | mean deposited energy per primary history |
| `energy_std_mev` | MeV | standard error of the mean of `energy_mev` (batch statistics) |
| `dose_gy` | Gy | dose per primary history (NaN where the voxel mass is 0) |
| `dose_std_gy` | Gy | standard error of the mean of `dose_gy` |
| `relative_uncertainty` | 1 | std / mean (NaN where the mean is 0) |
| `defined_mask` | bool | positive mean energy and positive voxel mass |
| `mass_g` | g | exact voxel mass |
| `n_nonzero_batches` | count | batches with a nonzero sum |
| `sparse_mask` | bool | defined voxels with fewer than B/2 nonzero batches |
| `batch_energy_mev` | MeV | per-batch energy estimates E_b / (N/B); axes `batch, x, y, z`; only with persisted batches |

### Tally arrays: `grid__<g>__q__<q>__<name>`

For every tally the quantity result is stored as `mean`, `std`, `defined_mask`, `n_nonzero` and
`rounding_bound`. With persisted batches the per-batch numerator and denominator sums are stored as
`batch_num` and `batch_den`, so that means and standard errors can be recomputed. The batch arrays of
a spectrum tally (`fluence_spectrum`) have five dimensions
(batch, x, y, z, energy bin); every other array has at most four (`MAX_NDIM`, `MAX_NDIM_SPECTRUM_BATCH`
below). Ratio quantities (`let_t`, `let_d`, `let_d_eps`, `lookup_dose_avg`) are NaN wherever
their mask is false.

### Geometry arrays: `geometry__<name>`

| Name | Units | Definition |
|---|---|---|
| `material_index` | 1 | index of the voxel material in the geometry material list |
| `density_g_cm3` | g/cm3 | per-voxel density override (only if set) |

### Diagnostic arrays: `diag__<name>`

Present only when requested with `[diagnostics]`.

| Name | Units | Definition |
|---|---|---|
| `end_position_mm` | mm | track end position |
| `end_code` | 1 | track end reason code |
| `end_direction` | 1 | track end unit direction |
| `control_residual` | 1 | control residual per track |
| `control_displacement` | 1 | control displacement per track |
| `end_energy_mev` | MeV | track end kinetic energy |
| `escape_history` | count | history index of an escaping particle |
| `escape_position_mm` | mm | escape position |
| `escape_direction` | 1 | escape unit direction |
| `escape_energy_mev` | MeV | escape kinetic energy |
| `trace_end_history` | count | traced history index |
| `trace_end_code` | 1 | end code of a traced history |
| `trace_end_energy_mev` | MeV | end energy of a traced history |

Any other name starting with `trace_` (the per-step trace arrays) is accepted as a diagnostic.

## Units

The `units` block maps each quantity class to its unit; the unit vocabulary of the arrays is that
set plus the entries `MeV/mm` and `channel-unit`.

| Class | Unit |
|---|---|
| energy | `MeV` |
| dose | `Gy` |
| length | `mm` |
| mass | `g` |
| density | `g/cm3` |
| let | `keV/um` |
| fluence | `mm^-2` |
| counts | `count` |
| dimensionless | `1` |
| mask | `bool` |

The full unit vocabulary is `MeV`, `Gy`, `g`, `mm`, `mm^-2`, `keV/um`, `MeV/mm`, `g/cm3`, `1`,
`bool`, `count` and `channel-unit`. Schema 1.1 adds `Gy^2`, admitted for the `influence` and `beamlet` origin
kinds only, and the `influence` array units `MeV and Gy per primary of beamlet j`.

## Reader budgets

`results.load` and the `verify` and `report` commands refuse a bundle that exceeds a budget before any
allocation proportional to it. The defaults are the following module constants; each can be lowered or
raised with a keyword of `load` or the option of the same name of the commands.

| Constant | Value | Applies to | Option |
|---|---|---|---|
| `MAX_TOTAL_BYTES` | 8589934592 | `arrays.npz` and all arrays together (8 GiB) | `--max-total-bytes` |
| `MAX_ARRAY_BYTES` | 4294967296 | one array (4 GiB) | `--max-array-bytes` |
| `MAX_JSON_BYTES` | 16777216 | `result.json` (16 MiB) | `--max-json-bytes` |
| `MAX_CENTRAL_DIRECTORY_BYTES` | 1048576 | the zip central directory (1 MiB) | `--max-central-directory-bytes` |
| `MAX_JSON_TOKENS` | 2000000 | JSON tokens of `result.json` | `--max-json-tokens` |
| `MAX_JSON_DEPTH` | 64 | JSON nesting depth | `--max-json-depth` |
| `MAX_DERIVED_BYTES` | 67108864 | `report.md` and each `plots/*.svg`, each and together (64 MiB) | `--max-derived-bytes` |

Fixed limits (not options): `MAX_NDIM` = 4 dimensions per array, `MAX_NDIM_SPECTRUM_BATCH` = 5 for the
batch arrays of a spectrum tally, `MAX_NPY_HEADER_BYTES` = 1024 for an `.npy` header and
`MAX_INPUT_FILE_BYTES` = 268435456 for one input file read by `verify --rederive` (bounded by its recorded
size). Before the archive is opened the reader locates the end-of-central-directory record within the
last 65557 bytes and checks entry count, directory size and offsets against these budgets; each
`.npy` header must equal its catalogue entry before data are read, and decompression is streamed with
a byte budget.

## Files and safe names

`files` lists `report.md`, every `plots/<name>.svg` and `arrays.npz`, each with `sha256` and `size`.
The fixed file names are `arrays.npz` and `report.md`; plots are `plots/<safe>.svg`. Every name
is bundle-relative, single-level or `plots/<safe>.svg`: never absolute, no `..`, no other separator.
The reader checks each entry with `lstat` (a regular file, not a symbolic link) and refuses
otherwise; the writer never follows or creates symbolic links.

Safe names come from the user's grid, tally and lookup names: lower case, characters `[a-z0-9_-]` only
(other runs become `-`), at most 20 characters for a grid or tally component and at most 64 for a file,
with an index suffix on collisions. The mapping name to member is recorded in the catalogue.

## What tier 1 binds

`load` binds, from `result.json` and `arrays.npz` alone: the run and the run-level effective fields to
`requested`; the array catalogue and the tally channel plan to the requested tallies, grids and lookup
records (the per-channel `f_max` of a lookup tally only through the lookup digests); material definitions
and `mass_g` from the persisted density; the stopping identity block against the registry; every
effective field that does not depend on tables, lookups or a user stopping object, through the
reconciliation table; the accounting identities (relative tolerance 1e-9; for schema 1.1 bundles with
`run.precision` float32 the per-grid identity `in_grid + quantization + outside = deposits` uses
`max(1e-9, rtol_f32(n_p))` with the float32 bound of V3-007 plan Amendment A-9, `n_p = effective.scoring_pieces`,
since 2026-11-28; schema 1.0 keeps 1e-9 for every precision); and the array invariants
(dose from energy and mass, masks from `n_nonzero_batches`, means and standard errors from the batch
arrays with relative tolerance 1e-9).

What it does not bind is returned as `LoadedResult.binding_limits` (and printed by `ionmc verify`):
the table-derived parts of `effective` (`tables`, the multiple-scattering mapping, the scattering
length, the step bound, the scoring pieces), the per-projectile digests of the ICRU 90 model and of a
user stopping object, the `evidence_at_run` records (format-checked and persisted verbatim, never
recomputed), the table-dependent bounds of lookup tallies, the nuclear table summary except its id, and,
when `persist_batches = false`, the recomputation of means and standard errors. Those parts are protected by
the file hashes only; `ionmc verify --rederive` rebuilds them under explicit trust. Lookup tables are
excluded from the tier-2 comparison when only placeholder tables are available:
`effective.tallies.channels[kind == 'FE'].k`, `effective.tallies.channels[kind == 'FE'].bound_per_history`,
`effective.tallies.bounds.f_max`, `effective.tallies.lookups[*].content_sha256` and
`effective_extra.lookup_plan[*].f_max`.

### Schema 1.2 clarification: per-species LS2 sub-accumulators and path-term rule v2

[2026-12-05, V3-009 S6b-2: per-species LS2 sub-accumulators] In an ion + nuclear run every LS2 channel (the
numerator of `let_d`) is the exact recombination of single-species sub-accumulators, one per (species, class):
the primary class is the projectile at generation 0, the secondary class every path-term species at generations
of at least 1. The sub-accumulators are ordinary int64 channels of `effective.tallies.channels` (one species,
their own `k` and `bound_per_history`), appended after the requested channels in increasing species id order
and shared by key between overlapping requests. The recombined channel carries the extra key `recombined_from`
(the channel indices of its sub-accumulators), has no residual column, its `k` is the largest `k` of its
sub-accumulators, and its value is the exact big-integer sum A 2^-K converted once to float64. The per-key
bounds are `effective.tallies.bounds.ls2_sub:<label>:b_l_mm` and `ls2_sub:<label>:s_bar_max` (label `primary` or
the species name): `bound_per_history` = `s_bar_max`^2 `b_l_mm` and `k` = `adaptive_exponent(histories_per_batch,
bound)`; the reader recomputes both and the indices, and checks the quantum floor with the global unit. The raw
int64 sub-accumulators are not persisted, so the reader verifies the plan that fixes the recombination, not the
summed values. Path-term rule `ion-nuclear-path-terms-v2` adds `effective.tallies.bounds.path_term:energy:e_avail_mev`,
`path_term:energy:s_min_lin` and `path_term:energy:bound_mm` (energy-conservation bound of the secondary path,
`bound_mm` = `e_avail_mev` / `s_min_lin`) and `B_L` = 1.25 (mpb(E_hi) + min(sum N_s mpb_s, `bound_mm`)); v1 is the sum
without the minimum.

## Schema 1.1 — influence bundles

Version `1.1` is a MINOR change of `1.0` (decision 0045: a MINOR change adds optional blocks and arrays and
never changes the meaning of an existing one). It adds, for a run of a `BeamletSet` source only, the document
blocks `beamlets` and `influence` and the arrays `beamlet__*` and `influence__*`. The writer emits `1.1` for
every run; a `1.1` pencil document has `kind = "transport"` and none of the optional blocks. A reader accepts
`1.0` and `1.1`, each under its own frozen rules. `save(..., schema_version="1.0")` exists for float64 pencil runs
only (the V3-006 golden generator uses it); `ionmc run` always writes `1.1`.

| `kind` | When it applies | Blocks and arrays |
|---|---|---|
| `transport` | a pencil run, and a beamlet run without `[influence]` (a composite run) | no `influence` block; for a beamlet run the `beamlets` block and the `beamlet__*` arrays |
| `influence` | a beamlet run with `[influence]` | the `beamlets` and `influence` blocks, the `beamlet__*` and the `influence__*` arrays (all required) |

`kind = "influence"` is refused in a `1.0` document, and the `influence` block never exists without it. The
constants of this section are those of the frozen schema module `ionmc._result_schema_1_1` (the reader never
takes a rule from the live engine); the test `tests/ionmc/test_v3_007_docs.py` checks the page against them.

### The `beamlets` block

Present for every beamlet run (`transport` or `influence`).

| Key | Content |
|---|---|
| `n_beamlets` | J, between 1 and `MAX_BEAMLETS` = 4096 |
| `n_histories_total` | N = sum of the `n_j`, at most `MAX_HISTORIES_TOTAL` = 4294967296 (2^32) |
| `offsets` | history offsets `s_j`, length J + 1: beamlet j owns the history indices `[s_j, s_j + n_j)` |
| `table_sha256` | digest of the canonical beamlet table (positions, unit directions, energies, spreads, `n_histories`, weights, labels) |
| `table_columns` | the column names of that canonical table |
| `unit_direction_status` | `not-applicable: beamlets`: `effective.unit_direction` is `null`, the directions are in `beamlet__direction` |
| `profile_axis_source` | `profile axis taken from beamlet 0`: the report and `effective_extra.profile_axis` use beamlet 0 |
| `balances` | the statement that the `beamlet__*` energies are totals over the `n_j` histories of the beamlet |
| `rows` | the beamlet records of `requested.source.beamlets`, byte for byte |

### The `influence` block

Present only for `kind = "influence"`.

| Key | Content |
|---|---|
| `grid` | name of the influence grid (a scoring grid) |
| `shape` | its `[nx, ny, nz]` |
| `n_voxels` | the number of voxels of the grid, the row count of the matrix |
| `representation` | `csc-by-beamlet` |
| `units` | `MeV and Gy per primary of beamlet j` |
| `normalisation` | `per primary of beamlet j` |
| `threshold_rel` | the requested threshold tau (0 is lossless) |
| `group_size` | the effective beamlet group size G |
| `group_size_origin` | `requested` or `memory-budget` (derived from `run.memory_budget_bytes`) |
| `persist_batches` | the requested option |
| `batches` | `{"status": "persisted"}` (the default) or `{"status": "not-persisted", "reason": "user option persist_batches=false"}`: never silent |
| `n_batches` | B |
| `nnz` | the number of stored entries |
| `discarded` | `n_beamlets_with_discards`, `total_count`, `max_fraction` (a scalar record, with a reason when no beamlet has in-grid energy) and a pointer to the per-beamlet arrays |
| `mass_source` | `ionmc.scoring.voxel_mass_g (exact overlap integral of the geometry density)` |

### Arrays `influence__<name>`

The influence matrix is stored in the canonical compressed-sparse-column (CSC) form by beamlet: column j is the
influence of beamlet j on the voxels of the influence grid, in **MeV and Gy per primary of beamlet j** (never
weighted by `n_j / N`). Entry arrays have the length nnz; the origin kind is `influence` and `grid` is `null`.

| Name | dtype | Shape | Units | Definition |
|---|---|---|---|---|
| `influence__indptr` | `<i8` | J + 1 | count | column pointer; `indptr[0] = 0`, non-decreasing, `indptr[J] = nnz` |
| `influence__voxel` | `<i8` | nnz | 1 | flat C-order voxel index of the influence grid; strictly increasing within a column |
| `influence__energy_mev` | `<f8` | nnz | MeV | mean deposited energy per primary of beamlet j |
| `influence__energy_std_mev` | `<f8` | nnz | MeV | standard error of the mean of the energy |
| `influence__dose_gy` | `<f8` | nnz | Gy | dose per primary of beamlet j (NaN where the voxel mass is 0) |
| `influence__dose_std_gy` | `<f8` | nnz | Gy | standard error of the mean of the dose |
| `influence__n_nonzero_batches` | `<i4` | nnz | count | batches with a nonzero sum |
| `influence__defined` | `\|b1` | nnz | bool | positive mean energy and positive voxel mass |
| `influence__sparse` | `\|b1` | nnz | bool | defined entries with fewer than B/2 nonzero batches |
| `influence__batch_energy_mev` | `<f8` | B, nnz | MeV | per-batch energy estimates per primary of beamlet j; only with persisted batches |
| `influence__discarded_energy_mev` | `<f8` | J | MeV | in-grid energy dropped by the threshold, per primary |
| `influence__discarded_fraction` | `<f8` | J | 1 | discarded energy / in-grid energy (NaN where undefined) |
| `influence__discarded_fraction_defined` | `\|b1` | J | bool | the in-grid energy of the beamlet is positive |
| `influence__discarded_count` | `<i8` | J | count | entries dropped by the threshold |
| `influence__discarded_max_dose_gy` | `<f8` | J | Gy | largest dropped dose per primary |
| `influence__discarded_var_gy2` | `<f8` | J | Gy^2 | sum of the variances of the means of the dropped entries |
| `influence__in_grid_energy_mev` | `<f8` | J | MeV | kept plus discarded in-grid energy, per primary |

`Gy^2` is admitted as a unit for these origin kinds only. The CSC convention is canonical: within a column
the voxel indices are strictly increasing (no duplicates), and at tau = 0 the matrix is lossless, so that every
voxel with a nonzero integer accumulator is stored and no entry is an explicit zero. With `persist_batches = false`
the array `influence__batch_energy_mev` is absent and the block records `not-persisted`; the standard errors are
then protected by the file hashes only.

#### Thresholding and the discarded accounting

A user threshold tau in (0, 1) drops, per beamlet, the entries with `dose_gy < tau * max_v dose_gy[:, j]`. There
is no statistical (relative-uncertainty) threshold, which would bias the estimate. The discarded energy, count,
largest dose and variance sum of every column, and its in-grid energy, are persisted per beamlet, so
nothing is dropped silently. A transported beamlet without deposition in the influence grid (outside, or not
intersecting) is legal: it has `nnz = 0` in its column, no threshold applies, and its discarded energy, count,
largest dose and variance sum are 0. Its discarded **fraction is undefined**: it is stored as `NaN` with
`influence__discarded_fraction_defined` false (never as 0), at tau = 0 and at every tau > 0. At tau = 0 the
fraction is exactly 0 for every column with positive in-grid energy. The report prints the two strings
`undefined (no deposition in the influence grid)` (the fraction) and `undefined (no entries)` (the median relative
uncertainty of a column without entries) and distinguishes only "defined" from "undefined" for the fraction.

`plan_uncertainty` excludes the dropped entries. The persisted `influence__discarded_var_gy2` quantifies that
omission: it is the sum of the variances of the means of the dropped entries of the column, and the discarded
variance is not added to the planning variance by the helper. Beamlets use disjoint counter ranges and are
statistically independent, so for plan weights x the variance of voxel v is the sum over j of `x_j^2` times the
squared standard error of entry (v, j); no cross-beamlet covariance is persisted or needed.

### Arrays `beamlet__<name>`

One row per beamlet (length J unless stated); the energy balances are totals over the `n_j` histories of the
beamlet, in MeV (not per primary). The origin kind is `beamlet`.

| Name | dtype | Shape | Units | Definition |
|---|---|---|---|---|
| `beamlet__direction` | `<f8` | J, 3 | 1 | unit direction of the beamlet |
| `beamlet__offsets` | `<i8` | J + 1 | count | history offsets `s_j` |
| `beamlet__histories` | `<i8` | J | count | histories `n_j` of the beamlet |
| `beamlet__weights` | `<f8` | J | count | stored planning weight (0.0 where undefined) |
| `beamlet__weights_defined` | `\|b1` | J | bool | the beamlet has a stored weight |
| `beamlet__initial_mev` | `<f8` | J | MeV | initial kinetic energy of the primaries |
| `beamlet__deposited_mev` | `<f8` | J | MeV | step deposit plus cutoff (plus nuclear local) |
| `beamlet__cutoff_mev` | `<f8` | J | MeV | energy below the cutoff deposited at the end |
| `beamlet__escaped_mev` | `<f8` | J | MeV | energy escaping the world |
| `beamlet__truncated_mev` | `<f8` | J | MeV | energy of truncated tracks |
| `beamlet__unaccounted_mev` | `<f8` | J | MeV | energy unaccounted |
| `beamlet__closure_residual_mev` | `<f8` | J | MeV | initial minus every destination |
| `beamlet__in_grid_mev` | `<f8` | J | MeV | energy in the influence grid (influence runs only) |
| `beamlet__outside_mev` | `<f8` | J, grids | MeV | energy deposited outside each scoring grid |
| `beamlet__quantization_mev` | `<f8` | J, grids | MeV | quantization residual of each scoring grid |

A nuclear run on the python backend adds `beamlet__<n>` (`<f8`, J, MeV) for each of the nuclear tallies
`nuclear_local`, `nuclear_alpha_local`, `nuclear_escaped_neutron` and `nuclear_escaped_gamma`, which sum to the
composite nuclear balance. The weight of a beamlet is metadata for `plan_dose` and `plan_uncertainty`; it never
changes sampling, columns or statistics, and a weight change changes `requested` and `config_sha256` but not one
array.

### What tier 1 binds for `1.1`

`load` binds the new blocks and arrays from `result.json` and `arrays.npz` alone, each with a `ResultFormatError`
naming the defect:

- the beamlet table, `offsets` (the cumulative sum of the `n_j`), the digest and the `effective.source` block are
  recomputed from `requested.source.beamlets` (the single source of truth); the table is checked again with the
  rules of the writer: each record by construction (types, finiteness, nonzero direction), the **label grammar**
  `^[A-Za-z0-9_.-]{1,64}$` (`LABEL_PATTERN`) with unique labels, the **weight domain** (`null` or a finite number
  of at least 0), every `n_j` a positive multiple of `n_batches`, 1 <= J <= 4096 and N <= 2^32;
- `requested.run.n_histories` is `null` for a beamlet run whose count was derived (the TOML file left
  `[run] n_histories` out) or equal to N; `run.n_histories` and `effective` always carry N. A requested count that
  differs from N is refused, and the derived `null` is a valid, reconstructible representation (see the
  [workflow](../workflow.md));
- the CSC structure: `indptr` starts at 0, is non-decreasing and ends at nnz; `voxel` is in `[0, n_voxels)` and
  strictly increasing within each column; all entry arrays have the length nnz; standard errors are finite and
  non-negative; masks, `n_nonzero_batches` and `dose` follow from the energy, the persisted voxel mass and the
  batch values (relative tolerance `RTOL_DERIVED` = 1e-12 for the derived values, `RTOL_BATCH` = 1e-9 for the
  means and standard errors recomputed from `influence__batch_energy_mev`); no explicit zero entry at tau = 0;
- the discarded accounting: counts are non-negative and not above the voxels left over, count and energy agree,
  a column without discards has no largest dose or variance, nothing is discarded at tau = 0, and a column without
  entries has no discarded count and an undefined fraction (NaN and mask, PER-4);
- **INF-7**, the per-beamlet closure: for every beamlet, the in-grid energy (the column energy times `n_j`) plus
  `beamlet__outside_mev` plus `beamlet__quantization_mev` equals `beamlet__deposited_mev`, and
  `influence__in_grid_energy_mev` equals the column energy plus the discarded energy. The relative tolerance is
  `RTOL_INF7` = 1e-12 for `run.precision` float64 and `S c (2 n_p + m) 2^-24` for float32 (S = 2, c = 2, m = 2)
  with `n_p` the bundle's own `effective.scoring_pieces`, at most `MAX_SCORING_PIECES` = 4096 (2.86e-6 at
  `n_p` = 5, 4.82e-5 at 100, 1.954e-3 at 4096; Amendment A-9). An unknown precision or an `n_p` outside
  [1, 4096] is refused. The tolerance grows with `n_p`, so the check loses discriminating power for
  configurations with very many scoring pieces per step;
- the thresholded **composite identity**: the sum over j of `(n_j / N) (kept_j + discarded_j)` equals the composite
  in-grid energy per primary of the influence grid (relative tolerance `RTOL_COMPOSITE` = 1e-9), where `kept_j`
  is the energy sum of column j and `discarded_j` its discarded energy; the weight `n_j / N` appears only in this
  composite sum, never in the stored per-beamlet quantities;
- the per-beamlet balances sum to the composite energy balance (and the nuclear tallies to the composite nuclear
  balance).

The float32 rule for grid-level identities is that of Amendment A-9: for a `1.1` bundle with `run.precision`
float32 the identity `in_grid + quantization + outside = deposits` of every scoring grid uses
`max(1e-9, rtol_f32(n_p))`, the float32 rounding of the apportioning weights of one step being the same
mechanism. Float64 keeps 1e-9, and every other accounting identity keeps 1e-9.

**Known limitation of schema `1.0`.** A `1.0` bundle keeps the frozen 1e-9 for every precision, so that no
historical bundle changes its outcome. A float32 pencil bundle written as `1.0` whose grid-level residual exceeds
1e-9 therefore fails its own `load`. This is reached with few steps (little averaging of the random-sign per-step
rounding): measured on a 200 MeV warp-cpu float32 pencil run along (1, 1, 1)/sqrt(3) in a 30 mm grid, with
`max_step_mm` 30 the residual is 1.44e-9 for 16 histories (fails) and 6.1e-10 for 128 histories (loads); with
`max_step_mm` 5 it is at most 1.7e-10. Since V3-007 the writer emits `1.1` for every run, and the same bundle
written as `1.1` loads; only a bundle rewritten to `1.0` still fails.

### Reader budgets for `1.1`

The budgets of the [section above](#reader-budgets) apply unchanged: no array exceeds `MAX_ARRAY_BYTES` or
`MAX_NDIM` (the largest, `influence__batch_energy_mev`, has two dimensions), the sum stays within
`MAX_TOTAL_BYTES`, and `result.json` (which carries the `beamlets.rows` and the same records in `requested`)
stays within `MAX_JSON_BYTES` and `MAX_JSON_TOKENS`: a set at the limit of 4096 beamlets with 64-character labels
fits within the defaults. The bound of 4096 beamlets, of 2^32 histories and of the scoring pieces are fixed
constants of the schema module and not options.

### Reading an influence bundle with SciPy

SciPy is not a dependency of IonMC. The arrays are already in CSC form, so a user with SciPy can wrap them without
a copy:

```python
import scipy.sparse as sp
from ionmc import results

loaded = results.load("run.ionmc")
a = loaded.arrays
shape = (loaded.doc["influence"]["n_voxels"], loaded.doc["beamlets"]["n_beamlets"])
dose = sp.csc_matrix((a["influence__dose_gy"], a["influence__voxel"], a["influence__indptr"]), shape=shape)
```

`ionmc.InfluenceMatrix` offers the same product in numpy only (`matvec`, `rmatvec`, `to_dense`, `plan_dose`,
`plan_uncertainty`) for tests and small grids.

## Schema 1.2 — ion + nuclear bundles

Version `1.2` is a MINOR change of `1.1` (decision 0045; decision 0047 section 13): it adds optional blocks and
arrays for an **ion + nuclear run** only (a nuclear run of a projectile with Z >= 2, run type `ion_nuclear`) and never
changes the meaning of a `1.0` or `1.1` rule (the six-key `accounting.energy_balance.nuclear_mev` block is
unchanged). The writer emits `1.2` for every run; a pencil or beamlet run that is not ion + nuclear carries none of
the keys below. A reader accepts `1.0`, `1.1` and `1.2`; a `1.0` or `1.1` document carrying a `1.2` key is refused.
The constants of this section are those of the frozen module `ionmc._result_schema_1_2`; the test
`tests/ionmc/test_v3_006_docs.py` checks the page against them. Ion + nuclear runs are python-backend or `warp-cpu` float64 pencil runs (CAP-B1 flip; the persisted schema 1.2 is unchanged), and the
tally subset of V3-009 S6a applies: pencil edep, dose, fluence, LET (`let_t`, `let_d`, `let_d_eps`) and lookup tallies are accepted on the python backend and on the qualified `warp-cpu` ion path (V3-009 S6a/S6b: the LET of every transported charged species at its own water row, per-species and per-Z partials, `edep_excluded_from_let` = cutoff residuals plus nuclear_local deposits, neutrons never contribute; lookup tables are species-keyed, a Z-keyed entry `Z=6` is expanded to every producible isotope before transport and persisted expanded with its `z_key_expansion` record); the fluence spectrum stays refused (rule `ion-nuclear-spectrum-unsupported`, a documented V3-009 limitation); the nuclear-off ion LET is guarded bitwise by a regression fixture produced by the code under test (LET-3); beamlets with tallies are refused (rule `beamlet-tallies`) (the species
dose slices below are always scored). The default stopping model of an ion + nuclear run is derived (rule
`ion-nuclear-v3-default`): requested `bethe-ionmc-v1`, effective `bethe-ionmc-v3` (decision 0047 amendment A-7: the v2 numerics
and species set, every species to 1000 MeV/u; an explicit `bethe-ionmc-v2` is refused with ion + nuclear, and a persisted
campaign-1 result with `bethe-ionmc-v2` stays readable from the frozen data copy `V2_*` of `ionmc._result_schema_1_2`; the v3
copy `V3_MODEL_ID` is the clarification "[2026-12-xx, V3-009 A-7: bethe-ionmc-v3]").

> **Unvalidated capability (V3-009, amendment A-17).** The ion nuclear interaction and fragmentation model of decision 0047 (nuclear=True with a 4He, 12C or 16O source) is unvalidated. It failed required comparisons with the specified TOPAS configuration in three campaigns, it has no accepted validation against measured data, its 12C alpha/proton split and its 12C charge-changing cross sections on hydrogen, carbon and water deviate from held-out measured data and are uncorrected, and its 16O cross sections are uncalibrated and deviate from measured data on carbon. Do not rely on its attenuation, fragment yields, distal dose, lateral fragment spread or mixed-field LET. Agreement between backends is not physics evidence. Every failure and limitation is kept in decision 0047 and validation/plans/v3-009-acceptance.md. Not a clinical claim.

> The result file, report.md and the capability report of a new ion + nuclear run carry the status "unvalidated"; the command-line help, the output of `ionmc check` and bundles written before this status existed do not. Where they call the ion + nuclear backend "qualified", this refers to backend parity and performance rows; a table called "qualified" has passed its build and integrity checks; evidence_class "evidence" means only that every material and every voxel of the geometry has the composition, density and mean excitation energy of the built-in water, whatever the material is called. None of these is a statement of physics accuracy. Not a clinical claim.

### Document blocks

| Key | Content |
|---|---|
| `accounting.energy_balance.ion_nuclear_mev` | the keys `fragment_above_domain_energy`, `fragment_escaped_z1`, `fragment_escaped_z2`, `fragment_escaped_z3`, `fragment_escaped_z4`, `fragment_escaped_z5`, `fragment_escaped_z6`, `fragment_escaped_z7`, `fragment_escaped_z8`, `secondary_energy_p`, `secondary_energy_d`, `secondary_energy_t` (MeV). Closure: `initial = step_deposit + cutoff + escaped + truncated + unaccounted + (signed nuclear destinations, alpha excluded) + fragment_above_domain_energy`. Only `fragment_above_domain_energy` is additive; `fragment_escaped_z1` to `fragment_escaped_z8` are sub-terms of `escaped`; `secondary_energy_p`, `secondary_energy_d` and `secondary_energy_t` are report-only |
| `accounting.ion_nuclear` | the keys `m_num_p`, `m_num_d`, `m_num_t`, `M_p_estimate`, `M_d_estimate`, `M_t_estimate`, `M_estimate`, `kappa_z1`, `cons5`, `path_terms_rule`, `path_terms`, `lookup_z_keys`: `m_num_p`, `m_num_d`, `m_num_t` are the numerators of the omitted-interaction estimate (kappa inside the integral), `M_p_estimate` = `m_num_p` / initial energy (likewise d and t), `M_estimate` their sum, `kappa_z1` the sidecar-derived `effective.nuclear.kappa_z1`, and `path_terms_rule` the derivation rule of the per-species fragment path-bound terms (the writer emits `ion-nuclear-path-terms-v2`, the reader reads only `ion-nuclear-path-terms-v2`; a bundle recording `ion-nuclear-path-terms-v1` (historical name, no evidence bundle of that layout was ever persisted) or an unknown rule is refused with a named `ResultFormatError` before any channel-plan derivation, [2026-12-05, V3-009 S6b-2 fix 1], [2026-12-01, V3-009 S6a: path-term provenance], [2026-12-05, V3-009 S6b-2: path-term rule v2]), `path_terms` their values per species (`n_max`, `t_lab_max_mev`, `mpb_mm`; empty without scoring tallies), `lookup_z_keys` the original Z-key form of a lookup table (lookup name -> `{"Z=6": [expanded species names]}`, empty without a Z-keyed lookup; the persisted requested and effective lookups hold the expanded species only, [2026-12-02, V3-009 S6b: lookup Z-key provenance]), and `cons5` the `counters_summary` of the CONS-5 checks: counts, fractions, bounds (including `exact_zero`), `violations` and `within_bounds` |
| `effective.nuclear.nuclear_control` | [2026-12-05, V3-009 S7a: diagnostic control provenance] a string, one of `none`, `sigma_r_x1p10`, `fragments_local`, `zero_widths`, `partial_zpm1_x1p5` (ion + nuclear 1.2 block only; beside it `nuclear_control_rule`, the one-line rule text of the control, which for `partial_zpm1_x1p5` states that sigma_eff is preserved): the diagnostic-only control of the run (`PhysicsOptions.nuclear_control`, default `none`, refused unless named and unless the run is an ion + nuclear run on the python backend or the qualified `warp-cpu` float64 ion path); every NOMINAL evidence run records `none`, a negative-control evidence run (for example `par-stat-b-warp-control-attempt-1.json` of the B1 PAR-STAT-B row) records its named control; the reader refuses an unknown value and a value that differs from the requested `physics.nuclear_control` (absent = `none`) |
| `effective.nuclear.ion_candidate` | [2026-12-20, V3-009 A-13: optional candidate-arm block] present only when `requested.physics.nuclear_ion_candidate == "a12-k"` (absent for `none`; every default document is unchanged): an object with `name` (`a12-k`), `table_id` (the candidate table id), `labels` (list: `single-node`, `same-technique`), `k1_status` (`UNVALIDATED`) and `evidence_class` (`a13-candidate`); the report renders it with the fixed sentence that the arm is selected explicitly, is not a default, and that TOPAS agreement is not data validation |
| counters | the six ion + nuclear counters `generation_cap_overflow`, `fragment_above_domain`, `secondary_proton_above_250`, `partition_failure`, `fragment_untabulated`, `partition_lambda_fallback`, alongside the nuclear counters; [2026-12-xx, V3-009 A-7: partition_lambda_fallback] `partition_lambda_fallback` is a non-negative integer, the events that used the momentum scale lambda < 1 of decision 0047 A-7(ii), report-only (no bound, never a violation); `accounting.ion_nuclear.cons5.report_only` carries its count and fraction |
| `species_axis` | a table of 16 rows `{index, z, class}`: `index = 2 (Z - 1) + c` for Z = 1 to 8 and class `primary` (c = 0) or `secondary` (c = 1) |
| `validation_status` | [V3-009 A-17] optional top-level object, part of schema `1.2` ion + nuclear documents only, with the frozen value `{"scope": "ion-nuclear", "status": "unvalidated", "amendment": "V3-009 A-17"}`: the writer adds it to every ion + nuclear run, the reader refuses any other value and refuses the key in any other document, and a bundle without it stays readable; it is not part of `effective`; `report.md` then states that the capability is unvalidated |

### Species grid arrays

Every scoring grid of an ion + nuclear run carries two more `grid` arrays with a last axis of 16 species
slices (shape `(x, y, z, 16)`, axes `x`, `y`, `z`, `species`): `species_energy_mev` (MeV, mean deposited energy per
primary history) and `species_dose_gy` (Gy). They are scored by rule E: every transported particle and its cutoff
residual is scored in its own (Z, class) slice, and `nuclear_local` energy in the slice of the interacting parent. The
composite `energy_mev` equals the sum of the slices within 1e-12 of the maximum; the dose slices are derived per slice
from the energy and the voxel mass, with the exact NaN pattern of `dose_gy` (NaN where the mass is 0).

### Beamlet and influence arrays

A beamlet ion + nuclear run (kind `transport` or `influence`) adds, for each key of `ion_nuclear_mev`, the array
`beamlet__<key>` (MeV, axis `beamlet`, the total over the histories of the beamlet): twelve arrays named after
`fragment_above_domain_energy`, `fragment_escaped_z1`, `fragment_escaped_z2`, `fragment_escaped_z3`, `fragment_escaped_z4`, `fragment_escaped_z5`, `fragment_escaped_z6`, `fragment_escaped_z7`, `fragment_escaped_z8`, `secondary_energy_p`, `secondary_energy_d`, `secondary_energy_t`. They are reconciled with the composite `ion_nuclear_mev` block. An ion + nuclear run of kind `influence`
carries the composite `influence__<array>` arrays under their `1.1` names and, in addition, 16 species
slices `influence__s00__<array>` to `influence__s15__<array>` with the same 17 arrays and shapes as `1.1` (origin
name `sNN`). The composite is the exact int64 sum of the slice quanta, truncated on its own: its `discarded_count` is
measured on the composite and bounded by `n_vox` as in `1.1`, and each slice keeps its own count. For `tau = 0` the
slices sum to the composite entry-wise within 1e-12; for `tau > 0` every entry obeys
`|composite - sum of truncated slices| <= n_sp * tau * (column maximum of the composite dose)`, with `n_sp` = 16.

`ionmc.influence.SpeciesInfluence` rehydrates such a bundle: `composite` and `slices` (both `InfluenceMatrix`),
`plan_dose`, `plan_uncertainty` (both on the composite), `plan_dose_by_species` (the 16 slice plan doses, which sum
exactly to `plan_dose` only at `tau = 0`) and `from_loaded` (refuses any bundle that is not an ion + nuclear
`influence` bundle). `Simulation.influence_columns` returns it in `ColumnSet.species` for an ion + nuclear set.

### Memory for `1.2`

The grid term of an ion + nuclear run in the memory budget is 8 B S 17 bytes (B batches, S scored voxels; the 17
covers the composite plus 16 species slices) and the influence payload is 8 G B V_inf 16 (G beamlets per group, B
batches, V_inf influence voxels, 16 slices); both are included in the pre-run budget check.

Not a clinical claim.

## Writing

`save(result, path, manifest=None, persist_batches=True, overwrite=False)` writes into a temporary
sibling directory and publishes it with one atomic rename; the destination never holds a partial
bundle. An existing destination is refused unless `overwrite=True`. `save` never deletes anything:
with `overwrite=True` the new bundle is exchanged atomically with the old one, and the previous bundle
is kept as the sibling `<path>.previous-<token>` (`ionmc run --overwrite` reports it on stderr;
removing it is the user's decision). If a write fails after its temporary directory exists, that
directory is kept as `<path>.failed-<token>` and the exception carries a note naming it, which the
CLI prints. A result with `valid = false` is written only when the run allowed it. Without the
required rename primitives (Linux `renameat2`) the write fails closed.

The keyword `schema_version` defaults to `"1.2"`; `"1.1"` is admitted for any run except an ion + nuclear run, and
`"1.0"` only for a float64 pencil run (it reproduces the V3-006 document byte for byte; the V3-006 golden fixture
generator uses it). Any other value (for example `"1.3"`), or `"1.0"` for a beamlet-set or float32 run, raises
`UnsupportedCombinationError`; the command line keeps the default.

Not a clinical claim.

# Configuration reference

A run is described by a TOML file of schema `ionmc.config`, version `1.0`, read with the standard
library `tomllib`. `ionmc check CONFIG.toml` loads and validates it without transport; `ionmc run
CONFIG.toml` runs it. The reading is strict: an unknown table or key, a wrong type or a missing
required key is a `ConfigError` (exit code 2) that names the key path, for example `physics.nuclear`.
The Python API takes the same fields; the TOML loader only adds the file layer (see the
[workflow](../workflow.md) and the [CLI](../cli.md)).

Documented examples (small, synthetic, used by the tests) are in `tests/ionmc/data/v3_006/`:
`proton_box.toml` (python backend, box phantom, `[output]`), `proton_box_warp_material.toml` (warp-cpu
float32, inline material, LET tally), `voxel_slab_lookup.toml` (voxel geometry from `.npy` files and a
lookup table), `carbon_box.toml` (a carbon-12 beam), `icru90_box.toml` (the ICRU 90 stopping model; needs
its cached dataset) and `nuclear_box.toml` (nuclear interactions; needs a built nuclear table, its
`@TABLE_ID@` placeholder must be replaced).

## Top level

| Key | Type | Required | Meaning |
|---|---|---|---|
| `schema` | string | yes | must be `ionmc.config` |
| `schema_version` | string | yes | must be `1.0` |
| `source` | table | yes | the beam, see `[source]` |
| `geometry` | table | yes | the phantom, see `[geometry]` |
| `scoring` | array of tables | yes | at least one scoring grid |
| `physics` | table | yes | physics options |
| `run` | table | yes | execution options |
| `materials` | array of tables | no | named or inline materials |
| `diagnostics` | table | no | optional diagnostic records |
| `tallies` | array of tables | no | extra scored quantities |
| `lookups` | array of tables | no | user lookup tables |
| `influence` | table | no | dose influence matrix request of a `[source] type = "beamlets"` run (decision 0046; beamlet sources only), see `[influence]` |
| `output` | table | no | where and what to persist |

No environment variable overrides a physics or run field. Floats must be finite; a boolean is never accepted where a number is expected.

## [source]

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `projectile` | string or table | yes | | a registered species name (`proton`, `deuteron`, `triton`, `helium3`, `alpha`, `carbon12` or `oxygen16`; which of them can be transported is reported by `ionmc capabilities`) or an inline definition (see below) |
| `position_mm` | 3 floats | yes | | start position of the pencil beam, mm |
| `direction` | 3 floats | yes | | beam direction; normalised (recorded as a derived value) |
| `kinetic_energy_mev` | float | yes | | mean kinetic energy, MeV |
| `energy_sigma_mev` | float | no | 0.0 | Gaussian energy spread, MeV |
| `lateral_sigma_mm` | float | no | 0.0 | Gaussian lateral spread, mm |
| `type` | string | no | pencil | `pencil` (this table) or `beamlets` (see [Beamlet sources](#beamlet-sources)) |
| `spots` | table `{file, sha256}` | no | | with `type = "beamlets"` only, exclusive with inline `[[source.beamlets]]`: a CSV spot file, see [Spot file](#spot-file) |

## Beamlet sources

`[source] type = "beamlets"` (V3-007, decision 0046) replaces the single pencil beam by a list of beamlets (a spot
list) of one projectile. `type` is `pencil` (the default, the keys of the table above) or `beamlets`. A beamlet
source has the keys `type`, `projectile` (a registered name or inline definition, as above: one projectile per set)
and exactly one of the inline rows `[[source.beamlets]]` or the file form `spots` (below); any other key of
`[source]` is an error naming it. At least 1 and at most 4096 beamlets are allowed. Beamlet j owns the history indices
`[s_j, s_j + n_j)` with `s_j` the sum of the earlier `n_i`, in list order (decision 0037; no counter is ever reused
across beamlets). The `weight` of a beamlet is metadata for the planning helpers and never changes sampling or
results.

## [[source.beamlets]]

One table per beamlet. A beamlet carries no `projectile`: a set with mixed projectiles is refused.

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `position_mm` | 3 floats | yes | | start position of the beamlet, mm |
| `direction` | 3 floats | yes | | direction; normalised per beamlet (recorded as a derived value) |
| `kinetic_energy_mev` | float | yes | | mean kinetic energy, MeV |
| `energy_sigma_mev` | float | no | 0.0 | Gaussian energy spread, MeV (the pencil source rules apply to each beamlet) |
| `lateral_sigma_mm` | float | no | 0.0 | Gaussian lateral spread, mm |
| `n_histories` | integer | yes | | histories of this beamlet: at least `n_batches` and a multiple of `n_batches` |
| `weight` | float or absent | no | none | planning weight (the number of primaries the beamlet delivers in the plan): finite and at least 0 |
| `label` | string or absent | no | none | name matching `^[A-Za-z0-9_.-]{1,64}$`, unique within the set |

The label grammar and the weight domain are checked when the configuration is built and again by the results
reader. The sum of the `n_histories` must not exceed 2^32 (decision 0037); every beamlet must lie within the
energy domain of the projectile with the same limits as a pencil source (checked per beamlet, not on the
envelope).

## Spot file

`spots = { file = "spots.csv", sha256 = "..." }` in `[source]` reads the beamlets from a CSV file instead of inline
rows (exclusive with `[[source.beamlets]]`). Both keys (`file` and `sha256`) are required; a relative `file`
resolves against the
directory of the config file, and the sha256 is mandatory like that of every referenced file. The header line is
fixed and exact, and each of the following lines is one beamlet with the same meaning and rules as the inline keys
(an empty `weight` or `label` is none):

```text
x_mm,y_mm,z_mm,dx,dy,dz,kinetic_energy_mev,energy_sigma_mev,lateral_sigma_mm,n_histories,weight,label
```

The columns are `x_mm`, `y_mm`, `z_mm` (the position), `dx`, `dy`, `dz` (the direction), `kinetic_energy_mev`,
`energy_sigma_mev`, `lateral_sigma_mm`, `n_histories`, `weight` and `label`. The read is bound to one file
descriptor: the file is opened without following links (a symbolic link is refused), `fstat` must report a regular
file of at most 1 MiB (`MAX_SPOT_FILE_BYTES` = 1048576) before any byte is read, exactly `st_size` bytes are read
from that descriptor, and a second `fstat` must show the same size and inode (a change gives "spot file changed
while being read"). The sha256 is computed over those bytes, which are at most 4 097 lines (`MAX_SPOT_LINES`: the
header plus 4096 beamlets). Carriage returns, empty lines, a wrong field count, a wrong header, non-UTF-8 text and
every invalid beamlet are refused naming the line. Every defect is a `ConfigError` (exit code 2). The file is
recorded in the input manifest as role `spots`, with its resolved path and sha256, and the beamlets enter
`requested` as inline records, so a bundle reconstructs without the file.

## [influence]

An optional table; it requests the dose influence matrix of a beamlet run and is refused for a pencil source. It
turns the kind of the bundle into `influence` (see the [format](../results/format.md#schema-11-influence-bundles)).

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `grid` | string | yes | | name of a `[[scoring]]` grid: the influence grid, with its voxels as the matrix rows |
| `threshold_rel` | float | no | 0.0 | relative threshold tau in [0, 1): per beamlet, entries with `dose < tau * column maximum` are dropped and accounted; 0 is lossless |
| `group_size` | integer or absent | no | derived | beamlets transported per accumulator group G, with 1 <= G <= J; absent: the largest G that fits `run.memory_budget_bytes`, recorded as effective |
| `persist_batches` | bool | no | true | keep the per-batch values of every stored entry; `false` is recorded explicitly as `not-persisted` |

Fail-closed rules (an `UnsupportedCombinationError` before any transport, exit code 4):

- influence together with any `[[tallies]]` or `[[lookups]]` (beamlet-resolved tally channels are not implemented);
- influence with a pencil source, `persist_batches` without influence, an unknown influence grid and a `threshold_rel`
  outside [0, 1);
- beamlets with `cpu_workers` above 1 (one process only);
- mixed projectiles, and an `n_histories` of a beamlet that is not a multiple of `n_batches`;
- beamlets together with `nuclear = true` on a Warp backend (that combination is refused until V3-005B for protons, and for ions except pencil sources on `warp-cpu` float64; the python
  backend supports nuclear interactions for beamlets, including ion + nuclear beamlet runs, which are persisted as schema 1.2
  with 16 species-slice influence matrices);
- influence together with any diagnostic (`track_end_positions`, `escape_records`, `trace_histories`);
- an explicit `group_size` outside [1, J] or above the allocation bound below, and a derived G that does not fit even
  at G = 1.

A spot list without `[influence]` is a composite run (kind `transport`, with the `beamlets` block and the per-beamlet
balances, and no matrix).

### The allocation rule is a payload budget

For a beamlet run, `[run] memory_budget_bytes` bounds the **accumulator payload** of the run, which is exactly these
arrays and nothing else:

1. the grid accumulators of all scoring grids, 8 bytes times `n_batches` times the voxels, times 17 planes for an
   ion + nuclear run (the composite and 16 species slices: 8 B S 17);
2. the influence accumulators, 8 bytes times G times `n_batches` times the influence-grid voxels (on the device for
   Warp, on the host for python), times 16 slices for an ion + nuclear run (8 G B V_inf 16);
3. the per-history tally rows (8 bytes per float64 element) and counter rows (4 bytes per int32 element) held at one
   time: one launch chunk on the Warp backends, the whole history range on python;
4. on warp-cuda only, the host copies of the current chunk's rows and of the current group's influence accumulators
   made during readback (the larger of the two phases).

Automatic G is the largest value in [1, J] whose estimate fits; if G = 1 does not fit, the run is refused before any
allocation, naming the budget and the estimate at G = 1. The per-beamlet arrays are bit-identical for every G and every
chunk size, because the accumulation is in integers. The same estimate function is used by `validate` and by the
memory audit (row MEM-1). Pencil configurations keep the earlier check (`B` times the voxels times 8 bytes times
`cpu_workers`).

**Ion + nuclear pencil runs with LET tallies (V3-009 S6b-2).** The per-batch accumulators of a pencil run also hold
the LS2 channels (numerators of `let_d`) as single-species sub-accumulators, one int64 column block per (species,
class) key (about 18 for 12C and 31 for 16O), and each sub-accumulator has its own residual column in the
per-history rows of the reference driver. `compile_channels` counts all of them in `memory_bytes` and in the
per-history rows, so the budget check refuses before any allocation (twin test: the old budget and the new budget
minus one are refused, the new one is accepted). The persisted bundle holds the raw sub-accumulators as int64
arrays `batch_sub_NN` of the quantity (with `persist_batches`). `allocation_estimate` is the beamlet estimate and
has no channel term (beamlet runs accept no scoring tallies).

The rule **does not bound**: the geometry, tables, grid descriptors, the per-beamlet parameter and offset arrays and
dummy arrays; the end-state arrays of the python path and the end-phase copies of the Warp path; reduction temporaries;
diagnostic arrays (diagnostics are refused with influence); the retained sparse output of earlier groups and the
assembled result (bounded when written, by the reader budgets `MAX_ARRAY_BYTES` and `MAX_TOTAL_BYTES` of the
[format](../results/format.md#reader-budgets)); Python object overhead; and the Warp kernel and module cache.
Automatic G
is therefore a payload rule, not a guarantee about process RSS.

## `[run] n_histories` for a beamlet source

For a beamlet source `[run] n_histories` is optional: when it is absent the run uses N, the sum of the beamlet
`n_histories` (a derived value, `sum-of-beamlets`); when it is present and equal to N it is accepted; present and
different is a `ConfigError`. The API refuses a mismatch with an `UnsupportedCombinationError` naming both values.
In `requested` the derived case is `null`, and `run.n_histories` and `effective` carry N. For a pencil source
`n_histories` stays required.

## Inline projectile definition

An inline table in place of the registered name; it is checked against the registry.

| Key | Type | Required | Meaning |
|---|---|---|---|
| `name` | string | yes | species name |
| `symbol` | string | yes | chemical symbol |
| `z` | integer | yes | charge number |
| `a` | integer | yes | mass number |
| `mass_mev` | float | yes | mass energy, MeV |

## [geometry]

`type` selects the form. Both forms need `type`.

### Geometry type box

| Key | Type | Required | Meaning |
|---|---|---|---|
| `type` | string | yes | `box` |
| `lower_mm` | 3 floats | yes | lower corner, mm |
| `size_mm` | 3 floats | yes | edge lengths, mm |
| `material` | string | yes | a built-in material or one defined in `[[materials]]` |

A box is recorded as a derived one-voxel voxel geometry (`box-to-voxel`).

### Geometry type voxel

| Key | Type | Required | Meaning |
|---|---|---|---|
| `type` | string | yes | `voxel` |
| `origin_mm` | 3 floats | yes | corner of voxel (0,0,0), mm |
| `spacing_mm` | 3 floats | yes | voxel size, mm |
| `shape` | 3 integers | yes | `[nx, ny, nz]`, C order `[ix, iy, iz]` |
| `materials` | array of strings | yes | the material list that `material_index` refers to |
| `z_exit_mm` | float or absent | no | optional exit plane |
| `material_index` | `{file, sha256}` | yes | `.npy` file of integer indices |
| `density` | `{file, sha256}` | no | `.npy` file of per-voxel densities, g/cm3 (stored as `density_g_cm3` in the API) |

## [[materials]]

A table `name = "water"` alone selects a built-in material. Otherwise the table is an inline definition,
checked exactly as the API checks a `Material`.

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `name` | string | yes | | material name |
| `density_g_cm3` | float | yes | | density, g/cm3 |
| `mass_fractions` | table | yes | | element symbol to mass fraction, for example `{ H = 0.11, O = 0.89 }` |
| `I_eV` | float or absent | no | none (the material model computes it) | mean excitation energy, eV |
| `sternheimer` | table | no | | density-effect parameters, see below |
| `source` | string | no | empty | free-text origin of the definition |

## Sternheimer parameters

Inside `[materials.sternheimer]` (all required together): `x0`, `x1`, `cbar`, `a`, `m`.

## [[scoring]]

At least one grid; the number of grids is limited. Grid arrays are written in C order `[ix, iy, iz]`.

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `origin_mm` | 3 floats | yes | | corner of voxel (0,0,0), mm |
| `spacing_mm` | 3 floats | yes | | voxel size, mm |
| `shape` | 3 integers | yes | | voxels per axis |
| `name` | string | no | dose | grid name (appears in the array names and the report) |

## [physics]

`nuclear` has no default and `stopping_model` is required: a missing `stopping_model` is a
`ConfigError` naming `physics.stopping_model`. Possible model ids: `bethe-ionmc-v1`,
`bethe-ionmc-v1+ls-eff`, `bethe-ionmc-v1+ls-bare_mixed`, `bethe-ionmc-v2`, `bethe-ionmc-v3`,
`nist-pstar-astar-water-2005` and `icru90-water-v1` (the tabulated ones need their cached datasets,
see the [workflow](../workflow.md)). An explicit `bethe-ionmc-v2` is accepted for ion sources without
nuclear but refused with ion + nuclear (it ends at 500 MeV/u, below the fragment domain; decision
0047 amendment A-7); `bethe-ionmc-v3` (the v2 numerics, every species to 1000 MeV/u) is accepted with
or without nuclear; the default id `bethe-ionmc-v1` resolves to `bethe-ionmc-v3` for ion + nuclear
runs (derived, rule "ion-nuclear-v3-default"); the LS variants, `icru90-water-v1` and
`nist-pstar-astar-water-2005` are refused with ion + nuclear.
A user stopping object exists only in the API.

> **Unvalidated capability (V3-009, amendment A-17).** The ion nuclear interaction and fragmentation model of decision 0047 (nuclear=True with a 4He, 12C or 16O source) is unvalidated. It failed required comparisons with the specified TOPAS configuration in three campaigns, it has no accepted validation against measured data, its 12C alpha/proton split and its 12C charge-changing cross sections on hydrogen, carbon and water deviate from held-out measured data and are uncorrected, and its 16O cross sections are uncalibrated and deviate from measured data on carbon. Do not rely on its attenuation, fragment yields, distal dose, lateral fragment spread or mixed-field LET. Agreement between backends is not physics evidence. Every failure and limitation is kept in decision 0047 and validation/plans/v3-009-acceptance.md. Not a clinical claim.

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `nuclear` | bool | yes | | nuclear interactions (python backend; ion pencil sources also on `warp-cpu` float64; ion sources need `bethe-ionmc-v3` or the default id, which resolves to it) |
| `stopping_model` | string | yes | | registered stopping model id |
| `straggling` | bool | no | true | energy-loss straggling |
| `straggling_model` | string | no | bohr_gamma_v1 | straggling model (`bohr_gamma_v1` or `bohr_gauss_clamped_gamma_v1`) |
| `multiple_scattering` | bool | no | true | multiple Coulomb scattering |
| `mcs_model` | string | no | differential_moliere | scattering model |
| `delta_electrons` | string | no | local | delta-electron model (`local`) |
| `e_cut_mev` | float | no | 2.0 | proton cutoff energy, MeV (must stay 2.0 for ions) |
| `max_step_mm` | float | no | 1.0 | step length bound, mm |
| `max_energy_loss_fraction` | float | no | 0.02 | bound on mean energy loss per step, fraction of the kinetic energy |
| `range_alpha` | float | no | 0.2 | range step function parameter |
| `range_rho_f_mm` | float | no | 0.1 | range step function parameter, mm |
| `short_step_fraction` | float | no | 0.01 | short steps use the midpoint rule below this fraction of the residual range |
| `truncated_hinge_diagnostic` | bool | no | false | a diagnostic, not a physics model |
| `e_cut_deuteron_mev` | float | no | 4.0 | deuteron cutoff for nuclear runs, MeV |
| `nuclear_table_id` | string | no | none | nuclear table id (needed with `nuclear = true`) |
| `e_cut_ion_mev_per_u` | float | no | 2.0 | cutoff of an ion source, MeV per nucleon |
| `nuclear_control` | string | no | none | diagnostic-only control of an ion + nuclear run (V3-009 S7a): `none`, `sigma_r_x1p10`, `fragments_local`, `zero_widths` or `partial_zpm1_x1p5`; never a default, refused otherwise |
| `nuclear_ion_candidate` | string | no | none | [2026-12-20, V3-009 A-13] explicit candidate-table arm of an ion + nuclear run: `none` or `a12-k`; never a default. `a12-k` selects the A-12 candidate table K (labels `single-node`, `same-technique`; k1 status UNVALIDATED; evidence class `a13-candidate`) and needs `nuclear_table_id` equal to its id; rules `ion-nuclear-candidate-ion-only` (Z >= 2 and `nuclear = true`), `ion-nuclear-candidate-explicit` (the candidate id is accepted only with `a12-k`, and `a12-k` only with that id) and `ion-nuclear-candidate-backends` (python or `warp-cpu` float64 only); absent = `none`, in which case every record and report is unchanged. TOPAS agreement is not data validation |
| `mcs_mapping_eval` | string | no | table | evaluation of the ion scattering mapping (`table` or `root`) |
| `end_of_range_model` | string | no | default | `default`, `point_v1` or `continuous_residual_v1` (ions only) |

## [run]

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `backend` | string | yes | | `python`, `warp-cpu` or `warp-cuda` |
| `precision` | string | yes | | `float32` or `float64` |
| `seed` | integer | yes | | 64-bit unsigned random seed |
| `n_histories` | integer | yes (pencil); no (beamlets) | | primary histories; for a beamlet source optional, derived as the sum of the beamlet counts (see below) |
| `n_batches` | integer | no | 20 | interleaved batches (history h is in batch h mod B) |
| `cpu_workers` | integer | no | 1 | worker processes (python and warp-cpu only) |
| `max_steps` | integer | no | computed | per-history step bound; the computed bound is recorded |
| `allow_invalid_result` | bool | no | false | write a result that hit a transport limit, marked `valid = false` |
| `worker_timeout_s` | float | no | none | worker timeout, s |
| `memory_budget_bytes` | integer | no | 2147483648 | bound of the energy accumulators; for a beamlet source the accumulator payload budget below |
| `chunk_histories` | integer | no | 262144 | histories per Warp launch (power of two, at least 1024) |

## [diagnostics]

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `track_end_positions` | bool | no | false | persist the end position and reason of every track |
| `escape_records` | bool | no | false | persist records of escaping particles |
| `trace_histories` | integer | no | 0 | per-step trace of the first N histories |

## [[tallies]]

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `name` | string | yes | | tally name |
| `grid` | string | yes | | name of a `[[scoring]]` grid |
| `quantity` | string | yes | | one of `edep`, `dose`, `fluence`, `let_t`, `let_d`, `let_d_eps`, `lookup_sum`, `lookup_dose_avg`, `fluence_spectrum` |
| `species` | array of strings | no | all | restrict to species |
| `generation` | string | no | all | `all`, `primary` or `secondary` |
| `lookup` | string | no | none | name of a `[[lookups]]` table (for `lookup_sum`, `lookup_dose_avg`) |
| `energy_edges_mev_per_u` | array of floats | no | none | bin edges of a `fluence_spectrum` |
| `let_medium` | string | no | water | only `water` is supported |
| `dose_reference` | string | no | medium | only `medium` is supported |

Ion + nuclear runs (schema 1.2): the species dose and energy of every scoring grid (16 slices on the species axis)
are always on and need no `[[tallies]]` entry; pencil edep, dose, fluence, LET (`let_t`, `let_d`, `let_d_eps`) and lookup tallies are accepted for ion + nuclear runs (S6a/S6b); lookup tables may use Z keys (`Z=6`, expanded before transport); the fluence spectrum is refused (rule `ion-nuclear-spectrum-unsupported`); an influence matrix of an ion + nuclear beamlet run is persisted (the composite and 16
species slices).

## [[lookups]]

User lookup tables are referenced by file, never embedded in the bundle.

| Key | Type | Required | Meaning |
|---|---|---|---|
| `file` | string | yes | JSON table file; a relative path resolves against the directory of the config file |
| `sha256` | string | yes | sha256 of the file, mandatory |

A species key of the table file may be a Z key (`Z=6`): it is expanded when the file is loaded to every species the run can produce from the source with that charge, the table holds the expanded per-species values, and the record `LookupTable.z_key_expansion` (`{"Z=6": [species...]}`) is derived from the file on every load and never written to the configuration [2026-12-02, V3-009 S6b-1].

## [output]

| Key | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `path` | string | no | none | bundle directory; `ionmc run --out` overrides it; a run needs one of the two |
| `persist_batches` | bool | no | true | write the batch arrays; `false` is recorded explicitly, never silent |

## Input files and the manifest

Every referenced file (`material_index`, `density`, each lookup) needs its `sha256`. A relative path
resolves against the directory of the config file (`..` is allowed). The loader records the resolved
absolute path and the hashes in the `InputManifest` (`source = "toml"`, `base_dir`, the config file and
one entry per file with the role `material_index`, `density` or `lookup:<name>`); it also records
`config_sha256`, the digest of the canonical configuration, which binds the manifest to the complete
configuration. A mismatching hash is a `ConfigError`. The manifest is persisted as `input_manifest` in
the bundle; the report names input files by basename and sha256 only.

## Requested and effective

`requested` is the canonical JSON of the configuration; `effective` is the engine's resolved
summary. The reconciliation table gives every requested field one row and one class: **equal**
(effective equals requested), **derived** (a deterministic, named rule), **unused** (not applicable
here, recorded with the reason) or **requested-only** (an execution option without an effective
counterpart). Any difference outside the table raises `UnsupportedCombinationError` before transport.
The table is `ionmc.contract.RECONCILIATION_TABLE`; each run records the outcome of every row in
`effective_extra.resolutions`. A beamlet request takes every row except `source` and `direction`, which the rows
`beamlet-set` and
`beamlet-direction` replace, plus the rows `beamlet-histories`, `influence` and `influence-group`
(`ionmc.contract.BEAMLET_ROWS`, V3-007).

| Row id | Requested fields | Class and rule |
|---|---|---|
| `source` | `source.projectile`, `source.position_mm`, `source.kinetic_energy_mev`, `source.energy_sigma_mev`, `source.lateral_sigma_mm` | equal `equal` |
| `direction` | `source.direction` | derived `normalise`; equal `equal` |
| `geometry-box` | `geometry` | derived `box-to-voxel` |
| `geometry-voxel` | `geometry` | equal `equal` |
| `scoring` | `scoring` | equal `equal` |
| `stopping-model` | `physics.stopping_model`, `physics.stopping` | equal `equal`; derived `ls-variant-z1-default`; derived `user-object-id`; derived `ion-nuclear-v3-default` (requested default id `bethe-ionmc-v1`, effective `bethe-ionmc-v3`, only for an ion + nuclear run) |
| `stopping-identity` | `physics.nuclear`, `tallies` | derived `deuteron-and-water-row` |
| `ls` | `physics.stopping.options.ls` | derived `ls-z1-off`; equal `equal` |
| `physics-flags` | `physics.nuclear`, `physics.straggling`, `physics.multiple_scattering`, `physics.delta_electrons` | equal `equal` |
| `straggling-model` | `physics.straggling_model` | equal `equal`; unused `straggling-off` |
| `mcs-model` | `physics.mcs_model` | equal `equal`; unused `mcs-off` |
| `mcs-mapping` | `physics.mcs_mapping_eval` | equal `equal`; derived `mcs-off-root`; unused `proton-has-no-mapping` |
| `e-cut` | `physics.e_cut_mev` | equal `equal`; unused `ion-uses-per-u` |
| `e-cut-ion` | `physics.e_cut_ion_mev_per_u` | derived `per-u-times-A`; unused `proton-uses-total` |
| `nuclear-options` | `physics.e_cut_deuteron_mev`, `physics.nuclear_table_id` | equal `equal`; unused `nuclear-off` |
| `end-of-range` | `physics.end_of_range_model` | equal `equal`; derived `default-by-z` |
| `physics-numerics` | `physics.max_step_mm`, `physics.max_energy_loss_fraction`, `physics.range_alpha`, `physics.range_rho_f_mm`, `physics.short_step_fraction`, `physics.truncated_hinge_diagnostic` | equal `equal` |
| `run` | `run.backend`, `run.precision`, `run.seed`, `run.n_histories`, `run.n_batches`, `run.cpu_workers` | equal `equal`; derived `float32-warp` |
| `max-steps` | `run.max_steps` | equal `user`; derived `computed` |
| `chunk` | `run.chunk_histories` | equal `equal`; unused `python-backend` |
| `run-only` | `run.allow_invalid_result`, `run.worker_timeout_s`, `run.memory_budget_bytes` | requested-only `execution-option` |
| `diagnostics` | `diagnostics` | equal `arrays-present` |
| `tallies` | `tallies` | equal `in-channel-plan` |
| `lookups` | `lookups` | equal `in-channel-plan` |
| `beamlet-set` | `source.type`, `source.projectile`, `source.beamlets[*].position_mm`, `source.beamlets[*].kinetic_energy_mev`, `source.beamlets[*].energy_sigma_mev`, `source.beamlets[*].lateral_sigma_mm`, `source.beamlets[*].n_histories`, `source.beamlets[*].weight`, `source.beamlets[*].label` | equal `equal` |
| `beamlet-direction` | `source.beamlets[*].direction` | equal `not-applicable`; derived `normalise-per-beamlet` |
| `beamlet-histories` | `run.n_histories` | equal `sum-equal`; derived `sum-of-beamlets` |
| `influence` | `influence.grid`, `influence.threshold_rel`, `influence.persist_batches` | equal `equal`; unused `no-influence` |
| `influence-group` | `influence.group_size` | equal `equal`; derived `memory-budget`; unused `no-influence` |

A feature that was requested but has no effective implementation object (tallies without a channel plan,
nuclear without a nuclear setup, lookups without lookup channels, multiple scattering without a scattering
model, straggling without a straggling model) is refused. `ionmc capabilities` prints the declared
capability matrix; what a configuration outside it does is described in the [workflow](../workflow.md).

### Diagnostic nuclear controls (V3-009 S7a)

`physics.nuclear_control` (default `none`) names one diagnostic-only perturbation of the ion + nuclear model for the negative-control rows of the V3-009 validation plan: `sigma_r_x1p10`, `fragments_local`, `zero_widths` or `partial_zpm1_x1p5` (rules in `ionmc.nuclear_controls`). It is never a default, is refused unless the run is an ion (Z >= 2) + nuclear run on the python backend or the qualified `warp-cpu` float64 ion path, and is recorded in `effective.nuclear.nuclear_control`.

Not a clinical claim.

# Workflow

From a clean checkout to a checked result bundle. Every step is a command of the [CLI](cli.md); the
configuration keys are in the [configuration reference](configuration/index.md) and the bundle in the
[results format](results/format.md).

> **Unvalidated capability (V3-009, amendment A-17).** The ion nuclear interaction and fragmentation model of decision 0047 (nuclear=True with a 4He, 12C or 16O source) is unvalidated. It failed required comparisons with the specified TOPAS configuration in three campaigns, it has no accepted validation against measured data, its 12C alpha/proton split and its 12C charge-changing cross sections on hydrogen, carbon and water deviate from held-out measured data and are uncorrected, and its 16O cross sections are uncalibrated and deviate from measured data on carbon. Do not rely on its attenuation, fragment yields, distal dose, lateral fragment spread or mixed-field LET. Agreement between backends is not physics evidence. Every failure and limitation is kept in decision 0047 and validation/plans/v3-009-acceptance.md. Not a clinical claim.

## 1. Install

```bash
uv sync
uv run ionmc version
```

(or `pip install .` in a virtual environment, see [getting started](getting-started/index.md)).

## 2. Fetch the data a configuration needs

The analytic model `bethe-ionmc-v1` needs no download. The tabulated stopping models and nuclear runs need
cached datasets, which are downloaded once into `IONMC_CACHE_DIR` (default `~/.cache/ionmc`) and
re-verified against pinned hashes at every use:

```bash
ionmc data list
ionmc data fetch nist-pstar-water-2005
ionmc data verify nist-pstar-water-2005
```

## 3. Write a configuration

Start from a documented example in `tests/ionmc/data/v3_006/` (`proton_box.toml` is the smallest) and
follow the [configuration reference](configuration/index.md). `schema`, `schema_version`, `[source]`,
`[geometry]`, `[[scoring]]`, `[physics]` (with `nuclear` and `stopping_model`) and `[run]` are required;
every file reference needs its sha256.

## 4. Check

```bash
ionmc check proton_box.toml
```

Loads the file, verifies the datasets and the input hashes, validates and reconciles the configuration
and prints the effective summary. Nothing is run and nothing is written. A refusal is exit code 2 (the
file), 1 (a dataset), 4 (the combination is not supported) or 5 (no such backend); see the
[exit codes](cli.md#exit-codes).

## 5. Run

```bash
ionmc run proton_box.toml --out results/proton_box
```

The run writes `result.json`, `arrays.npz`, `report.md` and `plots/*.svg` to the destination. Use
`--overwrite` to replace an existing bundle; the old one is kept next to the new one as
`<path>.previous-<token>`.

## 6. Read the report and the plots

`report.md` states the identity of the code, the validity of the run, the requested and the effective
configuration, the physics and the stopping model with their evidence records as recorded, the data
identities, the random-number setup, the statistics definition, a per-grid summary, the energy balance and
counters and the list of missing items. `plots/*.svg` hold the depth dose profile with a one-standard-error
band, the depth-integrated energy profile and one lateral profile per grid, and a LET depth profile for
LET tallies. The report is regenerated without rerunning with `ionmc report results/proton_box`.

## 7. Verify

```bash
ionmc verify results/proton_box                 # tier 1, bundle only
ionmc report results/proton_box --check         # derived files equal their regeneration
ionmc verify results/proton_box --rederive --cache-dir "$IONMC_CACHE_DIR"
```

Tier 1 reads only the bundle and may be run anywhere. Tier 2 trusts your installation and cache and
compares the stored effective configuration with a rebuilt one; for a bundle with lookup tallies add
`--inputs lookup:<name>=PATH` to supply the trusted table files. The `binding_limits` printed by tier 1
list what tier 1 does not bind. For an untrusted bundle lower the reader budgets
(`--max-total-bytes` and the others).

## 8. Reproduce from `requested`

The `requested` block of `result.json` is the `configio.to_dict` form of the configuration that was run:
every value of every table, with the random seed, backend and precision. It is read back with
`configio.from_dict`, not by writing a TOML file:

```python
from ionmc import configio, results
from ionmc.simulation import Simulation

loaded = results.load("results/proton_box")            # tier 1
cfg = configio.from_dict(loaded.doc["requested"])       # the configuration that was run
again = Simulation(cfg).run()                           # same seed, backend, precision: same streams
results.save(again, "results/proton_box_again")
```

Every array `content_sha256` of the second bundle equals the first (the same random streams
produce the same deposits) and the `requested` and `effective` blocks are equal; the two
bundles differ only in their non-scientific records: the output path, the timings and the
hashes of the files that print them. Limits of the reconstruction:

- A geometry array or a lookup table given as a **file** is stored as a reference (`ref`,
  `sha256`, `content_sha256`), not by value. `from_dict` reloads it through an `InputManifest`
  built from the same files (`configio.load_toml_full` builds one for a TOML run), re-hashing
  every file against the recorded digests; the files themselves are not in the bundle.
- An array that was passed in process (an API run without a file) and a user-constructed
  `stopping` object are recorded as `not-reconstructible`; `from_dict` refuses such a record
  rather than guessing. The identity of such an array is still bound by the digests of the
  persisted arrays; a user-constructed `stopping` object cannot be rebuilt by tier 2 either:
  `ionmc verify --rederive` reports `not-rederivable` for it (tier 1 still binds its identity).
- The `[output]` table (bundle path, batch persistence) is not part of `requested`; pass the
  output path to `save` or `ionmc run --out` again.

`tests/ionmc/test_v3_006_docs.py` runs this procedure on a tiny proton box and on the file-backed
voxel slab with a lookup table (manifest from `load_toml_full`) and checks the equal digests and the
refusals, so the text above is executed, not only described. The recorded `provenance.code`
identifies the code that produced the bundle.

## 9. Offline reuse

After the data have been fetched, `ionmc check`, `ionmc run`, `ionmc verify`, `ionmc report` and
`ionmc data fetch ID --offline` need no network. A bundle can be moved to another machine and read there
with tier 1 alone.

## 10. A beamlet run and its influence matrix

A beamlet set is run, verified and read like any configuration; the new parts are the `[source] type = "beamlets"`
table, the optional `[influence]` table and the planning helpers. The tables are defined in the
[configuration reference](configuration/index.md#beamlet-sources); the arrays and blocks in the
[format reference](results/format.md#schema-11-influence-bundles).

```toml
[source]
type = "beamlets"
projectile = "proton"

[[source.beamlets]]
position_mm = [0.0, 0.0, -50.0]
direction = [0.0, 0.0, 1.0]
kinetic_energy_mev = 100.0
n_histories = 2000
weight = 1.0e6
label = "spot-a"

# ... one [[source.beamlets]] table per beamlet (or spots = { file = "spots.csv", sha256 = "..." })

[influence]
grid = "dose"
threshold_rel = 0.0
```

(Only the beamlet and influence tables are shown; geometry, scoring, physics and run tables are as in a pencil
configuration. `[run] n_histories` may be left out: it is then derived as the sum of the beamlet histories.)

```bash
ionmc check beamlets.toml                      # refusals (exit 4) and the effective configuration
ionmc run beamlets.toml --out results/beamlets # writes result.json, arrays.npz, report.md, plots/*.svg
ionmc verify results/beamlets                  # tier 1: CSC structure, per-beamlet closure, thresholded identity
ionmc report results/beamlets                  # beamlet table, threshold line, discarded summary
```

Load the bundle and form plan dose and uncertainty. SciPy is not a dependency; the arrays are CSC and can be
wrapped without a copy (see
[reading an influence bundle with SciPy](results/format.md#reading-an-influence-bundle-with-scipy)).
`ionmc.InfluenceMatrix` is the numpy-only container of the same matrix (the writer builds it from the exact sparse
accumulations of the run, and `Simulation.influence_columns` returns one). `InfluenceMatrix.from_loaded(loaded)`
rebuilds it exactly from a loaded `kind = "influence"` bundle (`results.load`): the `influence__*` arrays, the
`beamlet__histories`, `beamlet__weights` and `beamlet__weights_defined` arrays, the labels of
`requested.source.beamlets` and the `influence` block; the arrays are the read-only arrays of the loaded result (no
copy), and any other bundle kind is refused with `UnsupportedCombinationError`. Its methods
`plan_dose(weights=None)` and `plan_uncertainty(weights=None)` use the stored beamlet weights when `weights` is
`None` (an undefined stored weight is an error) or an explicit finite non-negative vector of length J.
`plan_dose` is the sum of `x_j D[:, j]` in Gy; `plan_uncertainty` is `sqrt(sum_j x_j^2 sigma_vj^2)` without a
covariance term, because the beamlets use disjoint counter ranges and are independent. Entries dropped by a
threshold are excluded from both; the omitted variance of column j is `influence__discarded_var_gy2[j]`.

```python
BUNDLE = "results/beamlets"  # a directory written by `ionmc run` (kind = "influence")
import numpy as np
from ionmc import InfluenceMatrix, results

loaded = results.load(BUNDLE)  # tier 1; raises ResultFormatError on any defect
m = InfluenceMatrix.from_loaded(loaded)  # the persisted matrix, bitwise
weights = np.ones(m.n_beamlets)  # explicit planning weights (or the stored m.weights)
dose = m.plan_dose(weights)  # Gy per voxel of the influence grid, length m.n_voxels
sigma = m.plan_uncertainty(weights)  # Gy, independent beamlets, no covariance term
```

The configuration is reconstructed from the bundle as for a pencil run (section 8), from `requested`: for a derived
history count `requested.run.n_histories` is `null` and the count is the sum of the persisted per-beamlet
`n_histories` (`beamlets.n_histories_total`); the reader checks that identity.

### Diagnostic columns: `Simulation.influence_columns`

`Simulation.influence_columns(beamlets)` re-transports the named beamlets only, with their original history offsets,
so that their columns are bit-identical to those of the full run (same random streams and batch assignment), and
returns a `ColumnSet`: `beamlet_ids` (original ids, requested order), `offsets`, `influence` (an `InfluenceMatrix` whose
column k is beamlet `beamlet_ids[k]`), `balances`, `counters` and `species` (a `SpeciesInfluence` with the 16 species
slice columns for an ion + nuclear set, otherwise `None`). It is for inspecting a few columns of a configuration
without running the whole set. It is **not** a `Result`: no composite grids, no statistics, no traces, it cannot be
saved, and no bundle is written. It is refused (`UnsupportedCombinationError`) for a pencil source, without
`[influence]`, with `allow_invalid_result`, with any field of the configuration that it does not honour set away from
its default, for a reassigned `Simulation.config`, and for an invalid subset (empty, duplicate, non-integer or
out-of-range ids); it raises `TransportLimitError` if any invalidating transport counter is nonzero.
It reuses the device
context of the `Simulation`, so a second call does not rebuild the kernel, tables or geometry on the device.

## What the capability contract refuses

`ionmc capabilities` declares what the engine supports; the declaration is derived from the rules the
validation enforces, so a configuration outside it is refused before transport with
`UnsupportedCombinationError` (exit 4) or `BackendUnavailableError` (exit 5), never run with a changed
backend, precision or model. Examples are nuclear interactions with an ion source on `warp-cuda`, on `warp-cpu` float32, with `cpu_workers > 1` or with beamlets (an ion + nuclear run
is supported on the python backend and on `warp-cpu` float64 with a pencil source and one worker, and pencil edep, dose, fluence, LET (`let_t`, `let_d`, `let_d_eps`) and lookup tallies are accepted (V3-009 S6a/S6b), the fluence spectrum is refused, rule `ion-nuclear-spectrum-unsupported`), nuclear interactions of a proton source on a Warp backend (V3-005B pending), an energy outside the domain of the selected stopping model and a species the model does not
cover. A requested feature that would leave no trace in the result is an error, not a thinner bundle.

Not a clinical claim.

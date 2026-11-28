# ionmc result report

## Identity

- schema: ionmc.result 1.1 (kind: influence)
- code version: 0.1.0.dev0
- package tree object id: 0123456789abcdef0123456789abcdef01234567
- commit: unknown
- dirty: unknown
- code identity status: unknown (synthetic golden fixture: not produced by a code version)

## Validity

**Result status: valid** (no transport-limit counter is nonzero).

## Requested versus effective configuration

Resolution status: computed: contract.reconcile(requested, effective). Classes: equal, derived, unused, requested-only (decision 0045 section 4).

| row | class | rule | requested | effective | reason |
|---|---|---|---|---|---|
| geometry-box | derived | box-to-voxel | geometry = {lower_mm: [-2, -2, 0], material: water, size_mm: [4, 4, 8], type: ... | /geometry/origin_mm = [-2, -2, 0]; /geometry/spacing_mm = [4, 4, 8]; /geometry/shape = [1, 1, 1]; /geometry/materials = [water]; /geometry/z_exit_mm = undefined | - |
| scoring | equal | equal | scoring = [{name: dose, origin_mm: [-2, -2, 0], shape: [2, 2, 2], spacing_mm:... | /scoring = [{name: dose, origin_mm: [-2, -2, 0], shape: [2, 2, 2], spacing_mm:... | - |
| stopping-model | equal | equal | physics.stopping_model = bethe-ionmc-v1; physics.stopping = not given | /stopping/model_id_requested = bethe-ionmc-v1; /stopping/model_id_effective = bethe-ionmc-v1 | - |
| stopping-identity | derived | deuteron-and-water-row | physics.nuclear = false; tallies = [] | /stopping/species_transported = [proton]; /tables/materials = [{I_eV_effective: 78, I_eV_requested: 78, content_sha256: undefined... | - |
| ls | derived | ls-z1-off | physics.stopping.options.ls = not given | /physics/ls_requested = off; /physics/ls_effective = off | - |
| physics-flags | equal | equal | physics.nuclear = false; physics.straggling = true; physics.multiple_scattering = true; physics.delta_electrons = local | /physics/nuclear = false; /physics/straggling = true; /physics/multiple_scattering = true; /physics/delta_electrons = local | - |
| straggling-model | equal | equal | physics.straggling_model = bohr_gamma_v1 | /physics/straggling_model = bohr_gamma_v1 | - |
| mcs-model | equal | equal | physics.mcs_model = differential_moliere | /physics/mcs_model = differential_moliere | - |
| mcs-mapping | unused | proton-has-no-mapping | physics.mcs_mapping_eval = table | - | - |
| e-cut | equal | equal | physics.e_cut_mev = 2 | /physics/e_cut_effective_mev = 2 | - |
| e-cut-ion | unused | proton-uses-total | physics.e_cut_ion_mev_per_u = 2 | - | - |
| nuclear-options | unused | nuclear-off | physics.e_cut_deuteron_mev = 4; physics.nuclear_table_id = undefined | - | - |
| end-of-range | derived | default-by-z | physics.end_of_range_model = default | /physics/end_of_range_model_effective = point_v1 | - |
| physics-numerics | equal | equal | physics.max_step_mm = 1; physics.max_energy_loss_fraction = 0.02; physics.range_alpha = 0.2; physics.range_rho_f_mm = 0.1; physics.short_step_fraction = 0.01; physics.truncated_hinge_diagnostic = false | /physics/max_step_mm = 1; /physics/max_energy_loss_fraction = 0.02; /physics/range_alpha = 0.2; /physics/range_rho_f_mm = 0.1; /physics/short_step_fraction = 0.01; /physics/truncated_hinge_diagnostic = false | - |
| run | equal | equal | run.backend = python; run.precision = float64; run.seed = 11; run.n_batches = 4; run.cpu_workers = 1 | /backend = python; /precision = float64; /seed = 11; /n_batches = 4; /cpu_workers = 1; /production = false | - |
| max-steps | derived | computed | run.max_steps = undefined | /max_steps = 1012; /max_steps_origin = computed | - |
| chunk | unused | python-backend | run.chunk_histories = 262144 | /chunk_histories = 262144 | - |
| run-only | requested-only | execution-option | run.allow_invalid_result = false; run.worker_timeout_s = undefined; run.memory_budget_bytes = 2147483648 | - | - |
| diagnostics | equal | arrays-present | diagnostics = {escape_records: false, trace_histories: 0, track_end_positions: fa... | - | - |
| tallies | equal | in-channel-plan | tallies = [] | - | - |
| lookups | equal | in-channel-plan | lookups = [] | - | - |
| beamlet-set | equal | equal | source.type = beamlets; source.projectile = proton; source.beamlets[*].position_mm = per beamlet (2 values), first [-1, -1, -5]; source.beamlets[*].kinetic_energy_mev = per beamlet (2 values), first 20; source.beamlets[*].energy_sigma_mev = per beamlet (2 values), first 0.2; source.beamlets[*].lateral_sigma_mm = per beamlet (2 values), first 0.5; source.beamlets[*].n_histories = per beamlet (2 values), first 8; source.beamlets[*].weight = per beamlet (2 values), first 1.5; source.beamlets[*].label = per beamlet (2 values), first spot-a | /source/type = beamlets; /source/projectile = proton; /source/z = 1; /source/a = 1; /source/mass_mev = 938.272; /source/n_beamlets = 2; /source/n_histories_total = 16; /source/envelope = {e0_max_mev: 22, e0_min_mev: 20, e_cap_mev: 23.2, e_hi_mev: 23.2, e...; /source/beamlets_sha256 = c5fb062258c8e3707d6fc90506ec473179a312486fdd52325ee1a63a9b35c924 | - |
| beamlet-direction | equal | not-applicable | source.beamlets[*].direction = per beamlet (2 values), first [0, 0, 1] | /unit_direction = undefined; /unit_direction_status = not-applicable: beamlets | - |
| beamlet-histories | derived | sum-of-beamlets | run.n_histories = undefined | /n_histories = 16; /source/n_histories_total = 16 | - |
| influence | equal | equal | influence.grid = dose; influence.threshold_rel = 0; influence.persist_batches = true | /influence/grid = dose; /influence/n_voxels = 8; /influence/threshold_rel = 0; /influence/persist_batches = true | - |
| influence-group | derived | memory-budget | influence.group_size = undefined | /influence/group_size = 2; /influence/group_size_origin = memory-budget | - |

## Source, geometry and materials

- source (beamlet set): a = 1, beamlets_sha256 = c5fb062258c8e3707d6fc90506ec473179a312486fdd52325ee1a63a9b35c924, envelope = {e0_max_mev: 22, e0_min_mev: 20, e_cap_mev: 23.2, e_hi_mev: 23.2, e_lo_mev: 18.8, sigma_e_max_mev: 0.2, sigma_lat_max_mm: 0.5}, mass_mev = 938.272, n_beamlets = 2, n_histories_total = 16, projectile = proton, type = beamlets, z = 1
- source unit direction: not-applicable: beamlets (per-beamlet directions: array beamlet__direction)
- geometry: origin [-2, -2, 0] mm, spacing [4, 4, 8] mm, shape [1, 1, 1], materials [water], exit plane z = undefined
- grid convention: origin = corner of voxel (0,0,0); C order [ix, iy, iz]; lengths in mm (decision 0037)
- profile axis: 2 (z), the grid axis of the largest absolute component of the unit direction of beamlet 0 (profile axis taken from beamlet 0)
- scoring grid dose: origin [-2, -2, 0] mm, spacing [2, 2, 2] mm, shape [2, 2, 2]

Input files (basename and sha256 only):

- manifest source: api; configuration sha256: 4a0a2f075e8cdd022cfea682adf64015557eb593b4995afd4d0ac498d3ef6612
- no referenced input files

Materials:

| name | density g/cm3 | I eV requested / effective | mass fractions | source |
|---|---|---|---|---|
| water | 1.0 | 78 / 78 | {H: 0.111898, O: 0.888102} | G4NistMaterialBuilder v11.4.2: G4_WATER; I and Sternheimer parameters as cited in module docstring |

## Beamlet set

- beamlets: 2; histories in total: 16
- canonical table sha256: c5fb062258c8e3707d6fc90506ec473179a312486fdd52325ee1a63a9b35c924
- unit direction status: not-applicable: beamlets
- history offsets (first 5): [0, 8, 16]

| id | label | E MeV | position mm | n_histories | weight | nnz | discarded fraction | median relative uncertainty (entries >= 50 % of max) |
|---|---|---|---|---|---|---|---|---|
| 0 | spot-a | 20 | [-1, -1, -5] | 8 | 1.5 | 2 | 0 | 0.195932 |
| 1 | spot-b | 22 | [1, 1, -5] | 8 | undefined | 2 | 0 | 0.0171266 |

## Influence matrix

- threshold line: threshold_rel = 0: entries with a dose below threshold_rel times the column maximum dose are dropped from each column (0 keeps every nonzero entry); dropped entries are accounted per beamlet
- discarded summary: beamlets with discards 0, discarded entries in total 0, largest discarded fraction 0
- grid: dose
- shape: [2, 2, 2]
- representation: csc-by-beamlet
- units: MeV and Gy per primary of beamlet j
- normalisation: per primary of beamlet j
- threshold_rel: 0
- group_size: 2
- group_size_origin: memory-budget
- persist_batches: true
- batches: {status: persisted}
- nnz: 4
- discarded: {max_fraction: 0 1, n_beamlets_with_discards: 0, per_beamlet: influence__discarded_* arrays (NaN fraction where the mask is false), total_count: 0}
- mass_source: ionmc.scoring.voxel_mass_g (exact overlap integral of the geometry density)

## Physics and stopping model

- physics options: delta_electrons = local, e_cut_effective_mev = 2, e_cut_ion_mev_per_u = 2, e_cut_mev = 2, end_of_range_model = default, end_of_range_model_effective = point_v1, ls_effective = off, ls_requested = off, max_energy_loss_fraction = 0.02, max_rejection_attempts = 64, max_step_mm = 1, mcs_model = differential_moliere, multiple_scattering = true, nuclear = false, range_alpha = 0.2, range_rho_f_mm = 0.1, scattering_E_s_mev = 15, short_step_fraction = 0.01, straggling = true, straggling_model = bohr_gamma_v1, truncated_hinge_diagnostic = false
- stopping model: requested bethe-ionmc-v1, effective bethe-ionmc-v1, version 1, spec sha256 3aa2d5b987c77afb228f4c015e579be7c9935fbbf1cfdb6accda44ccd9b9cc26
- stopping kind: analytic; interpolation: analytic on a log grid; range exact-loglog-quadrature-v1; range construction: exact-loglog-quadrature-v1
- straggling: bohr_gamma_v1; multiple scattering: differential_moliere; end of range: point_v1; delta electrons: local; nuclear table: undefined

Stopping-evidence records at run time (verbatim, as persisted; never recomputed):

```evidence
{"graded_at_sha": null, "plan": "validation/plans/v3-008-acceptance.md", "row": null, "spec_sha256": "3aa2d5b987c77afb228f4c015e579be7c9935fbbf1cfdb6accda44ccd9b9cc26", "status": "as-graded:0043"}
```

## Data identities and roles

- stopping data used: none (analytic model)
- stopping data content sha256: undefined
- table sha256: fb18e5e56087c86425c6cddc6b99464e2df4339ab885643157f58e57691916e9; table stopping source: bethe
- table material water (proton): source bethe, dataset undefined, content sha256 undefined

## Run and random numbers

- backend: python, device: python (float64), precision: float64, production: false
- seed: 11; histories: 16 in 4 batches (4 per batch); cpu workers: 1; chunk histories: 262144
- random numbers: counter = (history, genealogy id, block, purpose), generator = philox4x32-10, key = seed low/high 32 bits, u01 = ((w >> 8) + 0.5) * 2**-24
- timings are recorded in result.json only (not deterministic) and are not printed here

## Statistics definition

- normalisation: per primary history
- uncertainty: batch standard error of the mean over B batches (history h in batch h mod B); ratio quantities by the delta method (decision 0040)
- defined_mask: positive mean energy and positive voxel mass
- sparse_mask: defined voxels with fewer than B/2 nonzero batches
- batch arrays: {status: persisted}
- quantity batch arrays: {reason: the result has no tally quantities, status: not-persisted}

## Per-grid summary

### Grid dose

- shape: [2, 2, 2]; valid: true; low batch count: true
- defined voxels: 4; sparse voxels: 0
- total energy per history: 11.1048 MeV
- maximum dose per history: 7.36784e-08 Gy
- maximum relative uncertainty (defined voxels): 0.196413 1
- voxel of maximum dose (indices): [1, 1, 1]

## Energy balance and counters

- closure_residual_mev: 0 MeV
- cutoff_mev: 25.7099 MeV
- escaped_mev: 59.7179 MeV
- in_grid_mev: [177.677] MeV
- initial_mev: 335.584 MeV
- outside_mev: [98.1899] MeV
- quantization_mev: [8.92441e-09] MeV
- step_deposit_mev: 250.157 MeV
- truncated_mev: 0 MeV
- unaccounted_mev: 0 MeV
- counter accumulator_overflow: 0
- counter energy_inversion: 0
- counter genealogy_overflow: 0
- counter queue_overflow: 0
- counter scoring_pieces_overflow: 0
- counter source_energy_out_of_range: 0
- counter stall: 0
- counter step_truncation: 0
- counter straggling_rejection: 0
- channel counter lookup_out_of_domain: 0
- channel counter path_bound_exceeded: 0

## Missing items

- quantity batch arrays: {reason: the result has no tally quantities, status: not-persisted}
- input files and configuration file: constructed in process (unavailable)
- stopping, range, LET-water and nuclear table values: identities only; values are never persisted

Not a clinical claim.

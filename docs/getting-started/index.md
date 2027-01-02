# Getting started

IonMC is a Python package (`ionmc`) built on NumPy and NVIDIA Warp. Requirements:
Python 3.12 or newer. The runtime dependencies are `numpy>=2` and
`warp-lang>=1.17,<2`; Warp runs on the CPU and, when an NVIDIA driver is
available, on CUDA devices.

At the current stage the package provides the project scaffold (version and
environment report), the external data layer, materials, the electronic
stopping-power model and tables, and the electromagnetic transport engine for protons and the ions 4He, 12C and 16O with its
Python reference backend and the Warp CPU and CUDA backends. `ionmc.capabilities()` reports the
supported species with their energy domains, cutoff rule, nuclear support, multiple-scattering
mapping, Lindhard-Sorensen option default and producible tallies. Protons are the default
example below; ion sources (z >= 2) use the same API (`PencilBeamSource(ALPHA, ...)`), electromagnetic
interactions by default; `nuclear=True` for an ion source is the ion + nuclear model on the python backend or on `warp-cpu` float64 for pencil sources (CAP-B1 flip; fragments and
secondary ions, schema 1.2).

> **Unvalidated capability (V3-009, amendment A-17).** The ion nuclear interaction and fragmentation model of decision 0047 (nuclear=True with a 4He, 12C or 16O source) is unvalidated. It failed required comparisons with the specified TOPAS configuration in three campaigns, it has no accepted validation against measured data, its 12C alpha/proton split and its 12C charge-changing cross sections on hydrogen, carbon and water deviate from held-out measured data and are uncorrected, and its 16O cross sections are uncalibrated and deviate from measured data on carbon. Do not rely on its attenuation, fragment yields, distal dose, lateral fragment spread or mixed-field LET. Agreement between backends is not physics evidence. Every failure and limitation is kept in decision 0047 and validation/plans/v3-009-acceptance.md. Not a clinical claim.

## Installation

From a clone of the repository, with [uv](https://docs.astral.sh/uv/):

```bash
uv sync
uv run ionmc version
```

or with pip in a virtual environment:

```bash
python -m venv .venv
. .venv/bin/activate
pip install .
```

## Command line

```bash
ionmc version   # print the package version
ionmc --version # same, in "ionmc <version>" form
ionmc info      # print versions and Warp devices as JSON
```

`ionmc info` reports the ionmc, Python, NumPy and Warp versions and the Warp
devices (alias, whether CUDA, name, architecture). Git SHA and dirty flag are
reported only if a tracked `src/ionmc/_build_info.json` exists; otherwise they
are `null`. Warp may print CUDA driver messages on stderr on hosts without a GPU.

## External data

Reference tables (NIST PSTAR/ASTAR and the ICRU 90 arrays embedded in Geant4) are not
part of the repository. Download them once into the cache (`IONMC_CACHE_DIR` or
`~/.cache/ionmc`); later use is offline and re-verified against pinned SHA-256 hashes:

```bash
ionmc data list
ionmc data fetch nist-pstar-water-2005
ionmc data fetch nist-astar-water-2005
ionmc data fetch geant4-icru90-stopping-11.4.2
ionmc data verify nist-pstar-water-2005
ionmc data fetch nist-pstar-water-2005 --offline   # cache only, never the network
```

See [data layer](../architecture/data-layer.md) and
[stopping power](../physics/stopping-power.md).

## A minimal transport run

The reference backend (`backend="python"`, float64) runs a few histories of a 30 MeV proton
beam in a water box with the analytic Bethe stopping power (no downloaded data). It is slow by
design: use small numbers of histories.

```python
from ionmc.config import PhysicsOptions, RunOptions, SimulationConfig
from ionmc.geometry import BoxPhantom
from ionmc.materials import WATER
from ionmc.physics.projectiles import PROTON
from ionmc.physics.stopping import BetheStoppingSource
from ionmc.scoring import ScoringGrid
from ionmc.simulation import Simulation
from ionmc.sources import PencilBeamSource

config = SimulationConfig(
    source=PencilBeamSource(
        PROTON, position_mm=(0.0, 0.0, 0.0), direction=(0.0, 0.0, 1.0), kinetic_energy_mev=30.0
    ),
    geometry=BoxPhantom(lower_mm=(-10.0, -10.0, 0.0), size_mm=(20.0, 20.0, 20.0), material=WATER),
    scoring=(ScoringGrid(origin_mm=(-10.0, -10.0, 0.0), spacing_mm=(2.0, 2.0, 1.0), shape=(10, 10, 20)),),
    physics=PhysicsOptions(nuclear=False, stopping=BetheStoppingSource(), max_step_mm=1.0),
    run=RunOptions(backend="python", precision="float64", seed=1, n_histories=4, n_batches=2),
)
result = Simulation(config).run()
dose = result.grid("dose")
print(result.valid, dose.dose_gy.shape, result.energy_balance.relative_residual)
```

`result.grid("dose")` holds the mean energy and dose per primary (`energy_mev`, `dose_gy`), their
standard errors and the defined-value mask; `result.energy_balance` and `result.counters` report
where the energy went and whether any transport limit was hit. A nonzero hard-limit counter
(`step_truncation`, `stall`, `straggling_rejection`, `genealogy_overflow`, `queue_overflow`,
`source_energy_out_of_range`, `energy_inversion`, `accumulator_overflow`, `scoring_pieces_overflow`, the nuclear
conditional counters, `mcs_mapping_failure`, and the channel counters `lookup_out_of_domain` and
`path_bound_exceeded`) invalidates the result and raises `TransportLimitError` unless `allow_invalid_result` is set.
The ion + nuclear counters `generation_cap_overflow`, `fragment_above_domain`, `secondary_proton_above_250`,
`partition_failure` and `fragment_untabulated` never raise and never invalidate a result; `mcs_table_bracket_miss` is
likewise report-only. In the LV tier `counters_summary()` (row CONS-5) bounds the count fractions of exactly
`generation_cap_overflow`, `fragment_above_domain`, `fragment_untabulated` and `partition_failure`, bounds the
`fragment_above_domain_energy` fraction, and requires `queue_overflow` and `genealogy_overflow` to be zero.
`secondary_proton_above_250` is counted and reported with no frozen bound, and `mcs_table_bracket_miss` is outside
CONS-5. `nuclear` has
no default; `nuclear=True` is supported on the python backend for protons (decision 0041) and for ions
(V3-009, decision 0047) and is refused on a Warp backend except for ion pencil sources on `warp-cpu` float64 (decision 0047, CAP-B1 flip; `warp-cuda`, float32 and proton nuclear on Warp stay refused). See [transport engine](../architecture/transport.md) and
[EM transport](../physics/em-transport.md).

## Configuration files, results and the workflow

Runs can also be described by a TOML file and run with `ionmc run`; the bundle that is written (data,
report, plots and provenance) can be checked with `ionmc verify`. See the
[configuration reference](../configuration/index.md), the [CLI](../cli.md), the
[workflow](../workflow.md) and the [results format](../results/index.md).

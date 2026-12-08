# V3-009 verification probes (A-7 research notes)

Runnable, deterministic copies of the scratch probes behind the notes `../cons5-attribution.md`,
`../a7-stopping-v3-verification.md` and `../nucfrg2-missed-region-check.md`.  They are read-only
diagnostics of the committed code: event sampling or channel draws on the frozen nuclear table, and
closed-form evaluations of the stopping and partition modules.  No transport is run, no sealed
summary or TOPAS record is read, and nothing is tuned.  Not a clinical claim.

Run every probe from the repository root with the worktree environment; the data cache is selected
by `IONMC_CACHE_DIR` (or `--cache DIR`).  Each probe prints its table and, with `--out FILE`, writes
the same numbers as small JSON (no arrays beyond a few dozen numbers).  Run times are about 0.5 s,
7 s, 6 s and 0.2 s (a few seconds in total).

Inputs common to the table probes: the nuclear-ion table `ca653279b480d10806985603705784b31a602298be45d8557dd56238bbc74706`
(`NuclearIonTable.load`, `<cache>/derived/nuclear-ion-<id>.npz`, sha256-checked by the loader).

| probe | note | inputs | seed, sample | command |
|---|---|---|---|---|
| `cons5_probe.py` | `cons5-attribution.md` | table above; the committed event model (`sample_ion_event`) | 12345, `--n` 1500 events per point (32 points: C-12, O-16, He-4 on H and O, E/u 400 ... 20 MeV) | `IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python validation/plans/v3-009/probes/cons5_probe.py --n 1500 --out OUT.json` |
| `cons5_chan.py` | `cons5-attribution.md` | table above (`sample_event_channel`) | 7, 20000 channel draws per point (18 points) | `IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python validation/plans/v3-009/probes/cons5_chan.py --out OUT.json` |
| `a7_stop_check.py` | `a7-stopping-v3-verification.md` | the committed stopping module and water material; no cache | none (deterministic) | `.venv/bin/python validation/plans/v3-009/probes/a7_stop_check.py --out OUT.json` |
| `missed_region_check.py` | `nucfrg2-missed-region-check.md` | the committed partition module and the AME2020 mass table (`ame2020-mass`, sha256-checked cache object) | none (deterministic) | `IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python validation/plans/v3-009/probes/missed_region_check.py --out OUT.json` |

## What each probe reports

- **cons5_probe**: per (projectile, target element, E/u): event failure rate, mean draws, above-domain
  pieces (E/A > 500 MeV/u) per event with the most frequent species, protons with 250 < T <= 500 MeV per event (`protons_250_to_500_per_event`; T > 500 MeV is counted as above-domain)
  and the most frequent failing channels.
- **cons5_chan**: per point: effective cross section (mb), mean charge loss, probability of full
  disintegration (0, 0), mean number of proton pieces and the four most frequent (Z, A) channels.
- **a7_stop_check**: for p, He-4, C-12, O-16 at 500, 600, 800 and 1000 MeV/u: density-effect, shell,
  Barkas, Bloch, Mott and Lindhard-Sorensen terms, the stopping change when the Sternheimer
  parameters are switched off, and the node counts / common nodes of the stopping and nuclear log
  grids for the two table upper edges.
- **missed_region_check**: for six systems, the impact-parameter areas (mb) of the geometric,
  ablation-top, total-top, intermediate and below-one-nucleon bins, the full-disintegration shares of
  readings T and B, and the module's (0, 0), 11C and 11B channel cross sections.

Two runs of `cons5_probe.py` and `cons5_chan.py` give byte-identical JSON (fixed seeds, fixed loop
order).  The JSON outputs are committed together with their sha256, the commit that produced them
and the log directories as a "Provenance" section of each note.

## Committed outputs (run at code SHA e91fe683, LV mode; `cons5_probe.json` re-run 2026-12-08 as s8r1 after the field rename below)

| output | sha256 | log directory |
|---|---|---|
| `out/cons5_probe.json` | `94e502949a6fa3ece3c019821438bfa22a6961802b5edd53464682aa997bfa7b` | `/home/wahln/.local/share/ionmc-experiment/experiment-v3/telemetry/test-logs/20261208T041448Z-s8r1` |
| `out/cons5_chan.json` | `f0d8b410d6de14be7c6cb245e5c66d8b3c05a23156dc85b4037e114a7b24d969` | `/home/wahln/.local/share/ionmc-experiment/experiment-v3/telemetry/test-logs/20261208T040244Z-s8q2` |
| `out/a7_stop_check.json` | `84951501f529fc9630d9837f28fef12366db9d8f6864ee367b2048d262a87327` | `/home/wahln/.local/share/ionmc-experiment/experiment-v3/telemetry/test-logs/20261208T040259Z-s8q3` |
| `out/missed_region_check.json` | `ad807344776ee193590839e0431811607bd66930a38538f3e8332980ba121853` | `/home/wahln/.local/share/ionmc-experiment/experiment-v3/telemetry/test-logs/20261208T040315Z-s8q4` |

**cons5_probe re-run (s8r1; Codex REVIEW-9c6cd54e minor finding):** only a label changed. The JSON field `protons_above_250_per_event` counted 250 < T <= 500 MeV (the above-domain branch takes T > 500 first) and is renamed `protons_250_to_500_per_event`; every number is identical (the diff to the earlier output is the 31 renamed lines). The re-run used the committed `src` of HEAD (the working tree's table loader was being edited concurrently).

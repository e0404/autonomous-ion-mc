# `hr/` — host-runner tier of the V3-007 `inf7` evidence

Not a clinical claim. Synthetic water phantoms only; JSON records, logs and RESULT lines only (row REG-4: the
bundles stayed in the runner-published output directory, ignored by Git). Every host run is a signed record of the
host runner (`host-records/<run id>.json`, signer `host-runner`, key id 4d02f521f3fb9344; verify with
`validation/scripts/transport/attest_verify.py`): the snapshot is mounted read-only at `/workspace`, no network,
`HOME=/tmp/home`, every child single-process with thread limits 1, `IONMC_REQUIRE_DATA=1`, `IONMC_LV_TIER=1` (a
missing cache object or a skipped test is a failure, never a skip). Driver entry: `validation/scripts/influence/
inf7_run.py host --part <N> --out validation/generated/inf7-hr --cache-dir /workspace/.ionmc-cache/ionmc-data
--sha <sha> --tree-oid <git rev-parse sha:src/ionmc>` (the full argv is in each record). GPU: NVIDIA RTX A6000
(cuda:0), Warp 1.17.0, CUDA 12.9.

## Runs

| Run (signed record) | Commit (`src/ionmc` tree 3845bd83 in every run) | Part | Outcome |
|---|---|---|---|
| `RUN-20261128T214933Z-6a119610` (189 s) | dc6c8809 | 1 + V3-013 `steps_v13.py predict` | HOST-1 PASS (21 rows); superseded by the part-1 run at 7b79878d below (same tree; identical digests) |
| `RUN-20261128T215257Z-ddd3488c` (31 s) | dc6c8809 | 2 | **HOST-2 FAIL** (exit 1): CAP-1-HR, REG-1-HR, A9-HR PASS; MEM-1-HR FAIL because the MEM-1 child crashed writing its record to a RELATIVE path from the output-directory cwd (`logs/mem1-cuda.log`); a driver path bug, no MEM-1 verdict was produced; preserved under `attempt-1-part2-dc6c8809/` |
| `RUN-20261128T215646Z-39598676` (26 s) | 7b79878d (driver fix 4: absolute record path) | 2 | HOST-2 PASS |
| `RUN-20261128T215733Z-476e91a9` (421 s) | 7b79878d | 3 (PERF) | HOST-3 PASS (21 records, 3 repeats × 7 modes) |
| `RUN-20261128T220447Z-e1186f04` (174 s) | 7b79878d | 1 + `steps_v13.py predict` | HOST-1 PASS (21 rows); `vc-predictions.json` sha256 7ca8857a, identical to the dc6c8809 run |

## Rows (files of the committed set: part 1 and the V3-013 re-derivation at 7b79878d, parts 2 and 3 at 7b79878d)

| File | Row(s) | Verdict |
|---|---|---|
| `r3k0.summary.json` | RUN-r3 (R-INF on warp-cuda f32, device `cuda:0`, J = 4, N = 8 000, B = 10: `ionmc run` 0, clean-process `ionmc verify` 0, `ionmc report --check` 0) | PASS |
| `r0k0.summary.json`, `r1k0.summary.json`, `r2k0.summary.json`, `r3k0-cpu.summary.json` | RUN-r0 (python f64), RUN-r1 (warp-cpu f64), RUN-r2 (warp-cpu f32) on the host; `r3k0-cpu` = the r3 configuration and seed on warp-cpu f32 (the declared seed reuse for PAR-3) | PASS ×4 |
| `compare-hr.json` | CLI-5-HR (r0/r1/r2/r3 differ only in the backend/device/precision pointers and their effects; the sparse-pattern pointers listed per pair under `allowed_sparse`); PAR-1-HR (python f64 vs warp-cpu f32: max \|z\| 0.97); PAR-2-HR (warp-cpu f32 vs warp-cuda f32, per-beamlet in-grid energy: z = −0.50, 1.01, −0.43, 0.19, max \|z\| 1.01 ≤ 4); PAR-3-HR (report-only, same seed warp-cpu f32 vs warp-cuda f32: per-batch integer quanta rebuilt from the persisted batch values, 147 540 cells on the sparse union, 54.4 % equal, max \|Δ\| 4.3 × 10⁶ quanta — float32 device arithmetic differs, as the row expects; not gating) | PASS, PASS, PASS, recorded |
| `r4k0.summary.json`, `r5k0.summary.json`, `r5k1.summary.json`, `r5k2.summary.json` | RUN-r4 k0 (UNC-2 replica on warp-cpu f32) and RUN-r5 k0, k1 (replicas on warp-cuda f32, J = 16, n_j = 10 000, B = 20), k2 (pilot) | PASS ×4 |
| `coverage-UNC-2-HR.json` | UNC-2-HR (r5k0 vs r5k1, pilot r5k2: J_used = 16, ν = 38, both levels within the margin, power control fails as required) | PASS |
| `coverage-PAR-2.json` | PAR-2 entry-wise coverage (r4k0 warp-cpu vs r5k0 warp-cuda, pilot r5k2, the UNC-2 criterion) | PASS |
| `prov7.json` | PROV-7 (the r3 bundle: `code.source = git`, `git_dirty = false`, `git_commit` = the run's sha, `package_tree_oid` = 3845bd83) | PASS |
| `clean-process-r0k0.json`, `-r1k0.json`, `-r3k0.json` | PER-2 (`python -I` round trip on python, warp-cpu, warp-cuda) | PASS ×3 |
| `r10k0.summary.json` | CLI-4-HR (offline workflow with the spot file on warp-cuda; network denied by the host sandbox) | PASS |
| `pytest-CAP-1-HR.json` | CAP-1-HR (`tests/ionmc/test_v3_007_contract.py` with CUDA present incl. the tabulated CAP-1b matrix × source kind × influence crossing: 33 passed, 0 skipped) | PASS |
| `pytest-REG-1-HR.json` | REG-1-HR (the trace fixture and the four A16 digest tests: 5 passed, 0 skipped) | PASS |
| `pytest-A9-HR.json` | the A-9 high-crossing float32 control on warp-cuda (1 passed; the loaded bundle persisted `run.backend = warp-cuda`, `device = cuda:0`, read by the test and recorded in `host-summary-part2.json`) | PASS |
| `mem1-warp-cuda.json` | MEM-1-HR (warp-cuda, G ∈ {1, 2, J = 4}: measured payload peak 21.6 / 36.0 / 64.8 MB, estimate equal to the peak in each case, so peak ≤ estimate ≤ 1.5 × peak) | PASS |
| `perf-r9k<K>.json` (21 records) | PERF-1 and PERF-2 (*measurement*, no pass/fail; label "not the performance.json influence workload (nuclear unavailable on Warp until V3-005B)"): EM-only protons, 120 × 120 × 300 mm, 1 mm transport, 2 mm influence grid, 100 beamlets × 10 000 histories (modes 0–4) and 1 / 10 beamlets (modes 5, 6); k = repeat·10 + mode; every record carries the `performance.json` metrics (external process wall, wall throughput, isolated cold start with a verified-empty Warp cache, cold compilation, host = wall − device, CUDA-event kernel time, GPU and host peak memory, save time, bundle size), `code`, `cold_cache` and `timings_s`; see the table below | recorded |
| `host-summary-part1.json`, `host-summary-part2.json`, `host-summary-part3.json` | every expected row of each part with its outcome (fail-closed aggregation) | PASS ×3 |
| `vc-predictions.json` | the V3-013 prediction re-derivation on the host (`steps_v13.py predict`): differs from the committed file only in the `src/ionmc` tree pin (→ 3845bd83); every value, identity and table hash unchanged (dated note in `validation/plans/v3-013-acceptance.md`) | recorded |
| `attempt-1-part2-dc6c8809/` | the failed first part-2 run (host summary, pytest records, `logs/mem1-cuda.log` with the traceback) | preserved FAIL |
| `host-records/` | the five signed host-runner records and, per run, `<run id>.output-manifest.json`: the list of every published output file with its sha256 (the bundles themselves are not committed, REG-4); the digest recomputed from the list by the runner's rule equals the signed `output_manifest_sha256`, and every committed file of this directory is byte-identical to its entry (`tests/ionmc/test_v3_007_evidence.py`) | — |

### PERF measurements (RTX A6000, warp-cuda float32, 3 repeats per mode; wall = external process wall)

| Mode | Configuration | wall s (3 repeats) | histories / s (wall) | CUDA kernel s | save s | bundle MB |
|---|---|---|---|---|---|---|
| 0 | 100 × 10 000, B = 20, grouped (G auto) | 12.4, 12.0, 12.1 | 80 400, 83 500, 82 700 | 0.95 | 3.8–4.0 | 83.8 |
| 1 | 100 × 10 000, B = 20, sequential (G = 1) | 12.6, 12.4, 12.4 | 79 500, 80 900, 80 400 | 1.77 | 3.9–4.1 | 83.7 |
| 2 | 100 × 10 000, B = 2 | 4.8, 4.7, 4.7 | 209 700, 211 000, 214 500 | 0.84–0.85 | 1.4–1.5 | 33.9 |
| 3 | 100 × 10 000, B = 40 | 18.8, 18.8, 18.8 | 53 200, 53 200, 53 200 | 1.13–1.14 | 5.7–6.1 | 123.2 |
| 4 | 100 × 10 000, B = 10 | 8.6, 8.3, 8.6 | 116 800, 120 600, 116 100 | 0.87 | 2.7 | 59.3 |
| 5 | 1 × 10 000, B = 20 (PERF-2) | 2.2, 2.2, 2.3 | 4 620, 4 600, 4 300 | 0.023 | 0.5 | 0.7 |
| 6 | 10 × 10 000, B = 20 (PERF-2) | 3.2, 3.2, 3.0 | 30 900, 31 600, 33 100 | 0.10 | 0.8 | 8.7 |

Observations (recorded, not graded): the CUDA kernel time is about 1 s of a 12 s wall at B = 20 — the wall is
dominated by host work (per-group sparsification, assembly, `save`: the batch-persisting bundles grow with B);
the sequential mode doubles the kernel time (0.95 → 1.77 s) at an equal wall; the wall scales with B through the
persisted batch arrays (4.7 s at B = 2, 18.8 s at B = 40); cold start adds about 1 s (compilation 0.75–0.93 s).
No target is set and no pass/fail is attached (plan rows PERF-1, PERF-2).

Not a clinical claim.

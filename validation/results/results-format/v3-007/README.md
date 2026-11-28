# V3-007 `inf7` evidence — local-validation (LV) tier

Not a clinical claim. Synthetic water phantoms only. Every file here is a JSON record or a log of the driver
`validation/scripts/influence/inf7_run.py` (cases `inf7_cases.py`, templates `inf7/`, seed family `inf7` =
20800000 + 100 r + k, plan `validation/plans/v3-007-acceptance.md` §C); no bundle is committed (row REG-4): the
bundles stayed in the ignored output directory `validation/generated/inf7-lv1`.

## Runs at the final driver commit dc6c8809 (`lv/`)

The LV sequence (scratchpad script `inf7_lv_runs.sh`: one heavy job at a time, single process, thread limits 1,
`IONMC_REQUIRE_DATA=1`, `IONMC_LV_TIER=1`, cache `.ionmc-cache/ionmc-data`) was run four times while the driver
was reviewed; the committed set is the last one, at the clean commit dc6c8809 (`code.git_commit` in every summary,
`git_dirty = false`, `package_tree_oid` 3845bd83 = `git rev-parse dc6c8809:src/ionmc`). Earlier sets: attempt 1 at
9ddf795d (CLI-5-LV FAIL, preserved under `lv/attempt-1-9ddf795d/`, see below), attempt 2 at 0fca7598 and attempt 3
at d2425c43 (every row PASS; superseded by the set at dc6c8809, which repeats them bitwise for the same seeds).

| File | Row(s) | Outcome |
|---|---|---|
| `r0k0.summary.json` (python f64), `r1k0.summary.json` (warp-cpu f64), `r2k0.summary.json` (warp-cpu f32) | RUN-r0..r2 (R-INF, J = 4, N = 8 000, B = 10): `ionmc run` 0, clean-process `ionmc verify` 0, `ionmc report --check` 0; `influence_facts`: n_p = 7, the INF-7 tolerance that applied (`closure_rtol` 1e-12 for float64, 3.81e-6 = `rtol_inf7("float32", 7)` for float32), `kept_plus_discarded_vs_in_grid_max_rel` ≤ 1.3e-14, per-beamlet in-grid energy and standard error | PASS, PASS, PASS |
| `compare-lv.json` | CLI-5-LV (r0/r1, r0/r2 differ only in the backend/device/precision pointers and their effects; the sparse-pattern pointers `/influence/nnz` and the nnz-sized `influence__*` shapes are listed per pair under `allowed_sparse`, plan clarification note of 2026-11-28); PAR-1-LV (per-beamlet in-grid energy python f64 vs warp-cpu f32: z = 0.97, −0.73, 0.19, −0.82; max \|z\| 0.97 ≤ 4) | PASS, PASS |
| `r4k0.summary.json`, `r4k1.summary.json`, `r4k2.summary.json` | RUN-r4 k = 0, 1 (UNC-2 replicas, warp-cpu f32, J = 16, n_j = 10 000, B = 20, N = 160 000) and k = 2 (pilot) | PASS ×3 |
| `coverage-UNC-2.json` | UNC-2: entry set from the pilot, J_used = 16, ν = 38, both levels within max(3·sd/√J, 0.03) of P(\|T_38\| ≤ L); power control (s × 0.8) FAILS the criterion as required | PASS |
| `r6k0.summary.json`, `r6k1.summary.json`, `r6k2.summary.json` | RUN-r6 k = 0 (n_j = 4 000), k = 1 (16 000), k = 2 (pilot, 4 000) | PASS ×3 |
| `scaling-UNC-3.json` | UNC-3: median s(16 000)/s(4 000) over the 121 pilot entries = 0.458 ∈ [0.45, 0.55] | PASS |
| `r7k0.summary.json` | RUN-r7 (nuclear, python, 2 beamlets 150/200 MeV, N = 400; the cached nuclear table) | PASS |
| `r8k0.summary.json` | RUN-r8 (carbon beamlets, warp-cpu, N = 400) | PASS |
| `r11k0.summary.json`, `repro/reproduce-r11k0.json` | RUN-r11 and PER-6 (reproduction from `requested` + seed in a child process: `requested_equal`, `arrays_equal` = true) | PASS, PASS |
| `clean-process-r0k0.json`, `-r1k0.json`, `-r2k0.json` | PER-2 (`python -I` round trip, canonical SHA equal) | PASS ×3 |
| `logs/` | the child logs of every run (`ionmc run`, `verify`, `report --check`, the reproduction and clean-process children) | — |

pytest rows of the LV tier (logged runner, telemetry labels `inf7-lv-cap1`, `inf7-lv-mem1`, `inf7-lv-reg1`,
`inf7-lv-a9`, all at dc6c8809, zero skips): CAP-1-LV (`tests/ionmc/test_v3_007_contract.py` incl. the tabulated
CAP-1b matrix × source kind × influence crossing: 33 passed), MEM-1 warp-cpu (8 passed), REG-1 (the trace fixture
and the four A16 digest tests: 5 passed), the A-9 high-crossing float32 control on warp-cpu (1 passed).

## Preserved failure: first attempt at 9ddf795d (`lv/attempt-1-9ddf795d/`)

The first LV sequence (driver commit 9ddf795d, 2026-11-28) PASSED every row except CLI-5-LV: both pairs differed
in exactly ten pointers outside the driver's allowed list, `/influence/nnz` and the `shape` of the nine
nnz-sized `influence__*` arrays (`compare-lv.json` of that attempt). The deposited voxel set, and therefore the
sparsity pattern of the CSC arrays, differs between backends (float32 vs float64 arithmetic, python vs Warp),
which no dense V3-006 array could show. The plan's criterion ("differ only in backend/device/precision fields and
array contents") is unchanged; the dated clarification note of 2026-11-28 states that the sparsity pattern is array
content and the driver names these pointers explicitly (`allowed_sparse`). The FAIL record is kept here as
recorded; it is not re-graded.

Not a clinical claim.

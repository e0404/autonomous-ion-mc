# Performance targets proposal v1

Status: PROPOSED — unratified; not a release plan

Derived by the pure rule A-10 (5) of `validation/plans/v3-009-acceptance.md` (`benchmarks/transport/perf_propose.py`): throughput = floor to 2 significant figures of 0.80 x the minimum over >= 3 timed repeats (0.70 x the value for single-run cells); max-metrics = ceil to 2 significant figures of 1.25 x the maximum over repeats (1.5 x for single-run cells); host_peak_mib capped at 16 384; every CF warp-cpu throughput target is at least 20 hist/s. Measured values only: no projection, no extrapolation. Report-only measurements; these are proposals, not release-plan values.

Records: J2-attempt-1, J3-attempt-1, J4-attempt-1, J5-attempt-1, J7-attempt-1, J8-attempt-1, J9-attempt-1
Measurement SHA: 31f7d6dd5864067eb4c8e8beeac20a2d2a773f4b, 399719ae01e0ae6279ef3bd293c46d262b610aab, 5dccebb62160bd327c7aaea11069d7cdcd41589f, 77a43118e5677c03ad227c24bb70c94da238d366, 7abb4695afa4051f15f3c15b8f5b85767c836d79, 98dac05c9436d0cc3d8b1c316e8f5ccc50bbbcb1, ede015bb58a66832ce2b85553677027573d98deb

## CF-DL warp-cpu

Cell label: N_max cell. Defining point: J2 p2, N = 8544.

| metric | direction | value | rule value | rule | flags | CV | n values | max-voxel rel. SE | null reason |
|---|---|---|---|---|---|---|---|---|---|
| histories_per_second (N = 8544) | min | 42 | 42 | floor2(0.70 x value of a single-run cell); max(rule, 20) |  | null | 1 | 0.0566541 |  |
| wall_seconds (N = 8544) | max | 220 | 220 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| cold_start_seconds (N = 1000) | max | 90 | 90 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| compilation_seconds (N = 1000) | max | 6.6 | 6.6 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_seconds (N = 1000) | max | 22 | 22 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_peak_mib (N = 8544) | max | 16384 | 30000 | ceil2(1.5 x value of a single-run cell) | cap binding | null | 1 | null |  |
| gpu_kernel_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |
| gpu_peak_mib (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |

## CF-D warp-cpu

Cell label: dose-only subset; not the performance.json carbon-fragments scorer set. Defining point: J9 p0, N = 1000000.

| metric | direction | value | rule value | rule | flags | CV | n values | max-voxel rel. SE | null reason |
|---|---|---|---|---|---|---|---|---|---|
| histories_per_second (N = 1000000) | min | 78 | 78 | floor2(0.70 x value of a single-run cell); max(rule, 20) |  | null | 1 | 0.00719769 |  |
| wall_seconds (N = 1000000) | max | 14000 | 14000 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| cold_start_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no cold run of this workload in the job |
| compilation_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no cold run of this workload in the job |
| host_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no instrumented repeat of this workload in the job |
| host_peak_mib (N = 1000000) | max | 8700 | 8700 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| gpu_kernel_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |
| gpu_peak_mib (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |

## CF-DL python

Cell label: N = 1000. Defining point: J3 p0, N = 1000.

| metric | direction | value | rule value | rule | flags | CV | n values | max-voxel rel. SE | null reason |
|---|---|---|---|---|---|---|---|---|---|
| histories_per_second (N = 1000) | min | 1.2 | 1.2 | floor2(0.70 x value of a single-run cell) |  | null | 1 | 0.171743 |  |
| wall_seconds (N = 1000) | max | 830 | 830 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| cold_start_seconds (N = 1000) | max | 830 | 830 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| compilation_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: cold compilation_seconds is zero or absent |
| host_seconds (N = 1000) | max | 830 | 830 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_peak_mib (N = 1000) | max | 8000 | 8000 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| gpu_kernel_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |
| gpu_peak_mib (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |

## P3 warp-cpu WAT

Cell label: EM-only; proton nuclear on Warp pending V3-005B. Defining point: J4 p2, N = 1000000.

| metric | direction | value | rule value | rule | flags | CV | n values | max-voxel rel. SE | null reason |
|---|---|---|---|---|---|---|---|---|---|
| histories_per_second (N = 1000000) | min | 3300 | 3300 | floor2(0.70 x value of a single-run cell) |  | null | 1 | 0.00618506 |  |
| wall_seconds (N = 1000000) | max | 310 | 310 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| cold_start_seconds (N = 10000) | max | 18 | 18 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| compilation_seconds (N = 10000) | max | 4.3 | 4.3 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_seconds (N = 100000) | max | 5.6 | 5.6 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_peak_mib (N = 1000000) | max | 4200 | 4200 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| gpu_kernel_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |
| gpu_peak_mib (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |

## P3 python WAT

Cell label: full physics, N = 1e4. Defining point: J5 p1, N = 10000.

| metric | direction | value | rule value | rule | flags | CV | n values | max-voxel rel. SE | null reason |
|---|---|---|---|---|---|---|---|---|---|
| histories_per_second (N = 10000) | min | 23 | 23 | floor2(0.70 x value of a single-run cell) |  | null | 1 | 0.0689563 |  |
| wall_seconds (N = 10000) | max | 450 | 450 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| cold_start_seconds (N = 1000) | max | 49 | 49 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| compilation_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: cold compilation_seconds is zero or absent |
| host_seconds (N = 10000) | max | 450 | 450 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_peak_mib (N = 10000) | max | 3900 | 3900 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| gpu_kernel_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |
| gpu_peak_mib (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |

## INF warp-cpu

Cell label: EM-only; influence output only. Defining point: J7 p2, N = 1000000.

GPU evidence cited (no GPU job in this step): validation/results/results-format/v3-007/hr/perf-r9k*.json (V3-007 PERF-1/PERF-2, warp-cuda, EM-only)

| metric | direction | value | rule value | rule | flags | CV | n values | max-voxel rel. SE | null reason |
|---|---|---|---|---|---|---|---|---|---|
| histories_per_second (N = 1000000) | min | 6600 | 6600 | floor2(0.80 x min over 3 timed repeats) |  | 0.00298481 | 3 | null |  |
| wall_seconds (N = 1000000) | max | 160 | 160 | ceil2(1.25 x max over 3 repeats) |  | 0.00298083 | 3 | null |  |
| cold_start_seconds (N = 10000) | max | 13 | 13 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| compilation_seconds (N = 10000) | max | 4.2 | 4.2 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_seconds (N = 1000000) | max | 9.6 | 9.6 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_peak_mib (N = 1000000) | max | 3000 | 3000 | ceil2(1.25 x max over 4 repeats) |  | 0.00151827 | 4 | null |  |
| gpu_kernel_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |
| gpu_peak_mib (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |

## INF python

Cell label: J = 1 full physics; influence output only. Defining point: J8 p0, N = 1000.

| metric | direction | value | rule value | rule | flags | CV | n values | max-voxel rel. SE | null reason |
|---|---|---|---|---|---|---|---|---|---|
| histories_per_second (N = 1000) | min | 47 | 47 | floor2(0.70 x value of a single-run cell) |  | null | 1 | null |  |
| wall_seconds (N = 1000) | max | 23 | 23 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| cold_start_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no cold run of this workload in the job |
| compilation_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no cold run of this workload in the job |
| host_seconds (N = 1000) | max | 23 | 23 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| host_peak_mib (N = 1000) | max | 660 | 660 | ceil2(1.5 x value of a single-run cell) |  | null | 1 | null |  |
| gpu_kernel_seconds (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |
| gpu_peak_mib (N = null) | max | null | null |  |  | null | 0 | null | no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B) |

Incomplete: 3 workloads x 8 metrics not all measurable (GPU nuclear deferred; proton nuclear on Warp pending V3-005B).

Not a clinical claim.

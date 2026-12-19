# Operator directive (2026-12-15): disposition B for V3-009 and Warp CPU nuclear acceleration before any further campaign

Received 2026-12-15 (UTC) as the operator's response to intervention IR-20261215-104439-4BBA08 (task V3-009).
Recorded verbatim by the orchestrator; processed as amendment A-8 of the V3-009 acceptance plan and decision 0047. The
text between the rules is the operator's message, unchanged.

---

In response to IR-20261215-104439-4BBA08, proceed with Option B. Keep PR #97 unmerged, preserve all existing validation results and continue development from the current branch towards successful scientific qualification.

Before undertaking another expensive validation campaign, prioritize Warp CPU acceleration of nuclear transport. Decouple backend implementation and numerical parity qualification from scientific model qualification. You may reuse relevant architectural work from V3-005B without requiring its integration or reopening its scientific disposition. Retain the Python reference as the correctness baseline.

You are authorized to revise the task sequencing and corresponding implementation-scope restrictions through reviewed, version-controlled amendments. Autonomously determine the appropriate implementation strategy based on profiling, expected benefit and maintainability. Establish numerical parity and demonstrate meaningful performance improvements before using the accelerated backend for qualification.

Defer GPU acceleration for nuclear transport for now. Retain existing resource and concurrency restrictions.

All scientific requirements, validation tolerances and integration gates remain in force. Continue independently investigating and correcting the discrepancies with TOPAS, with prospectively defined validation criteria and fresh blind cases where required.

Record this intervention response and resume the autonomous development loop. Continue through subsequent tasks without waiting for further operator input unless a genuine human intervention condition arises.

---

## Nonconformance note (2026-12-15; review REVIEW-06bb9b7b71b34ccb9c98dee8acc01bef)

The request was filed under EXPERIMENT.md category 4 (authorization), citing the integration-scope precedent
IR-20261116-204824-29B867. The review of the A-8 commit found that the failed plan §F gate by itself required leaving
PR #97 unmerged and continuing autonomously (EXPERIMENT.md: repository operations are pre-authorized; project
management and sequencing belong to the autonomous system), so the integration-scope choice offered as options A/B was
not an authorization condition. The request is therefore recorded as NONCONFORMING in that respect; its text is
preserved as filed and is not edited.

The operator's reply is nevertheless authentic and is recorded here. The reply contains (i) a disposition that the §F gate
had already decided (unmerged, continue), (ii) sequencing steering (Warp CPU acceleration before any further campaign; GPU
deferred) that lies outside the intervention categories 1-5 and is recorded as NONCONFORMING STEERING, and (iii) explicit
permissions (revise sequencing by reviewed amendments; reuse V3-005B architecture; choose the implementation strategy
autonomously) and retained constraints (resource and concurrency restrictions; all requirements, tolerances and gates). The
autonomous system does not adopt (ii) because it was said; it adopts the same sequencing by its own documented decision
(next paragraph). Had the autonomous analysis disagreed with the steering, the steering would have been disregarded and the autonomous decision recorded with its grounds; nonconforming steering is not an experiment constraint, so no intervention category applies to such a disagreement, and only a formal version-controlled amendment of the experiment boundary (EXPERIMENT.md) could change that. No such amendment exists. [round 4, review REVIEW-cbcfd58e] No experiment-boundary amendment is needed: the reply changes no constraint of EXPERIMENT.md
and relaxes no scientific requirement, tolerance or gate.

**Autonomous sequencing decision (2026-12-15).** The python ion + nuclear reference runs at about 1.0-1.7 hist/s (sandbox
profile, design note §2; campaign 2 on the host: case 7, O 400, 3000 histories in 3016 s = 1.0 hist/s). TOPAS-matched
statistics for a discriminating campaign need N = 2e4 per case (plan A-8 PERF justification: SE_rel 2.29 % at N = 3000 vs
0.89 % for TOPAS at 2e4); for a campaign-2-sized unit list that is about 11.56 h x 6.7 = 77 h of host time, almost five times
the unchanged 16 h LV cap, and the B2 diagnostics that discriminate the Z = 1 hypotheses (H2 fast participant Z = 1; H5
secondary-proton interactions) need >= 1e4 histories per case to resolve few-percent yield differences (SE of a 5 % yield at
1e4 histories: 0.2 pp absolute). Under the existing caps the Python reference therefore cannot produce the statistics that
any further discriminating qualification needs; the backend acceleration is the rate-limiting prerequisite of B2's host
diagnostics and of B3, while B2's table-only diagnostics (D1, D3, D4) and literature work need no acceleration and run in
parallel. The autonomous system therefore sequences B1 (backend parity and performance) before the B2 host diagnostics and
before campaign 3, on these grounds. The GPU deferral is also autonomous: the single-process directive and the one-heavy-job
rule make a CUDA path no faster for qualification than a parity-exact CPU path today, and option A (in-kernel event sampler)
would change the reference arithmetic (design note §4). Not a clinical claim.

Lesson recorded for future requests: a failed integration gate is resolved autonomously (unmerged, continue); an
authorization request is filed only for an integration WITH retained FAILs (a scope reduction), as in IR-20261116.
Not a clinical claim.

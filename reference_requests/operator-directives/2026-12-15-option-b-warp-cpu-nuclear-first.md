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

The operator's reply is nevertheless authentic and is recorded here as an operator directive (precedent: the
directives of 2026-11-01, 2026-11-07 and 2026-11-17), binding for the experiment as every operator directive is.
Amendment A-8 is grounded in three things, in this order: (i) the autonomous consequence of the §F gate (PR #97
unmerged; every record preserved; work continues on the branch); (ii) the operator directive's sequencing (Warp CPU
acceleration before any further campaign; backend parity decoupled from model qualification; the Python reference as
the baseline; GPU deferred; resource limits unchanged); (iii) the autonomous technical decision from the profile (the
event-boundary hybrid, design note). No experiment-boundary amendment is needed: the directive changes no constraint of
EXPERIMENT.md and relaxes no scientific requirement, tolerance or gate.

Lesson recorded for future requests: a failed integration gate is resolved autonomously (unmerged, continue); an
authorization request is filed only for an integration WITH retained FAILs (a scope reduction), as in IR-20261116.
Not a clinical claim.

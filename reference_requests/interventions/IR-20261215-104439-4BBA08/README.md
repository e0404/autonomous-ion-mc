# Human Intervention Request IR-20261215-104439-4BBA08

**Task:** v3-009
**Category:** authorization
**Status:** resolved 2026-12-15 (operator response in `response.json`: Option B, PR #97 stays unmerged; Warp CPU acceleration of nuclear transport with numerical parity before any further validation campaign; the request text below is kept as filed)

## Nonconformance note (2026-12-15)

Review REVIEW-06bb9b7b found that this request was nonconforming in so far as it asked the operator to choose between
integration scopes that the failed plan §F gate had already decided (PR #97 unmerged, continue autonomously; repository
operations are pre-authorized). The filed text below is not edited. The operator's reply is authentic and is recorded as
an operator directive in `reference_requests/operator-directives/2026-12-15-option-b-warp-cpu-nuclear-first.md`, which
also carries the full note. The sequencing portion of the reply is recorded as nonconforming steering; the autonomous sequencing decision of 2026-12-15 is in that directive file. Lesson: authorization requests are filed only for an integration with retained FAILs.

## Summary

V3-009 (PR #97, ion nuclear reaction cross sections and projectile fragmentation, python reference backend only): campaign 2 has been graded once against TOPAS (OpenTOPAS 4.3 / Geant4 11.4.2) with the blind cases 16-21 sealed before any TOPAS bundle existed (head d76e0218, signed review REVIEW-deee36bf, VAL-20261215-104318-A8334B, pushed). CONS-5 PASS (31/31 units); all 17 negative controls FAIL (discriminating). Gating rows (main / held-out / blind): BUILD-Z FAIL for He, C, O in every set; DIST He FAIL / FAIL / PASS, C and O FAIL in every set; LAT-FRAG He PASS in every set, C and O FAIL in every set; TD-FULL-N He PASS and C PASS in every set, O FAIL / PASS / FAIL; THIN He, C, O FAIL; THIN-PA FAIL (bitwise identical to THIN, as pre-registered); THIN-PV (the held-out discriminator for the campaign-1 THIN-He FAIL) FAIL with readings He B (the He Z = 1 deficit is fast projectile-velocity Z = 1 that the model does not emit; decision 0047 limitation 21), C and O C (the Z_P-2 / Z_P-1 excess, about 2 x TOPAS, is a fragment-yield discrepancy consistent with, but not isolated to, the partial-cross-section model; limitation 22). ATT (report-only in campaign 2) is outside its 6 % at every case (8-23 %). Passing blind evidence: LAT-FRAG-He, TD-FULL-N-He, TD-FULL-N-C. Plan §F: the STOP condition "a gating row FAIL without a reviewed prospective amendment" is met and the integration criterion "every gating row PASS" is not met. No tolerance or row was relaxed; every FAIL is preserved; nothing is re-graded. Records: validation/results/nuclear/v3-009/grading/{cons5-c2,main-c2,heldout-c2,blind-c2}.json and report.md; decision 0047 "Later validation outcome" and limitations 21-22; plan Status entries of 2026-12-15; ledger rows V1-MUST-005 / V2-ION / V1-MUST-015. Not a clinical claim.

## Why autonomous resolution is not possible

Plan §F forbids integrating V3-009 with a gating FAIL; EXPERIMENT.md forbids merging a task branch unless validation passes; the frozen-criteria-after-FAIL rule forbids re-grading or relaxing the failed rows; and the operator holds the integration-scope authority (precedent: IR-20261116-204824-29B867 for V3-008, option A). The scientific content is settled: the FAILs are recorded with their patterns and the pre-registered consequences are applied (S8b theory-only downgrade of the distal fragment field at He 220 / C 400 / O 300 / O 400; A-2 oxygen rule). Only the disposition of the task is open, and every option changes the experiment's scope or the develop branch irreversibly, which is not pre-authorized.

## Exact requested input or action

Choose one. (A) Integrate V3-009 (PR #97) with every FAIL retained as a documented limitation: the ion nuclear model enters v3/develop as an explicit opt-in (`nuclear` has no default and must be requested; python backend only), labelled NOT TOPAS-validated in the ledger and decision 0047; the release cannot claim ion nuclear capability; the validated subset (LAT-FRAG-He, TD-FULL-N-He and TD-FULL-N-C, blind) is stated as such; the remaining lifecycle gates (signed Codex review, exact-SHA validation record, CI green, controlled merge) still apply; the follow-up model work (fast Z = 1 emission / full-disintegration channel, C and O fragment yields, Z = 1 lateral widths) becomes a new task with its own prospective plan and blind discriminators (decision 0047 A-8 route). (B) Keep PR #97 unmerged as a preserved failed task (as V3-005C disposition A): follow-up work continues from the unmerged branch state; v3/develop keeps no ion nuclear model; the infrastructure delivered by V3-009 (schema 1.2 species tallies, counters, mixed-field LET hooks, campaign tooling) stays off develop until a passing qualification. (C) Another disposition you define (for example a reduced integration scope such as helium only, or a defined re-qualification plan). Orchestrator recommendation: (A), because the failed rows are preserved and labelled, the model is opt-in and cannot be mistaken for validated capability, and the follow-up corrections need the merged tally and campaign infrastructure; (B) is the conservative alternative if v3/develop must stay free of any unvalidated ion nuclear code. No merge will happen before your decision; until then the orchestrator continues with work that does not depend on it (CI of d76e0218, a draft outline of the follow-up plan).

## Decision or task depending on this request

Not specified.

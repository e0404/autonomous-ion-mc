# Human Intervention Request IR-20261230-102001-108941

**Task:** V3-009
**Category:** authorization
**Status:** open

## Summary

V3-009 (PR #97): decide the integration disposition after campaign 3 was graded once (A-13 item (17)). The default ion nuclear model (table d882c587) fails the TOPAS-graded gating rows at the fresh blind cases He 200 / C 350 / O 350 MeV/u, as it did in campaigns 1 and 2; the candidate table K is not adopted (no component supports it, three contradict it); the plan's integration criterion 'every gating row PASS' is not met and every FAIL is retained. Merging PR #97 with the limitations declared, or any other disposition, is reserved to the operator. The request also asks whether a separately named, versioned corrected evaluation of the three TD-FULL-N controls (not compared because of a disclosed grader defect) is authorised. Not a clinical claim.

## Why autonomous resolution is not possible

Plan section F and A-13 items (15) and (17): the orchestrator may neither merge past a failed gate nor reduce the validation scope. Campaign 3 (A-13) ended with gating rows FAIL and no default switch (item (11)); the records are write-once and final; the decision-0047 note and the requirement-ledger notes are written (commit f30bb18b). The one open technical item, the three TD-FULL-N controls, cannot be evaluated without an operator decision because the evaluation would come after the campaign-3 verdicts were seen (clarification 15 (d)). Not a clinical claim.

## Exact requested input or action

Choose one disposition and, separately, answer the control question. (A) Amend the scope: the ion nuclear model stays an explicitly declared, non-validated capability (limitations 22-26 of decision 0047 plus the campaign-3 outcome); merge PR #97 with the limitations declared, GPU nuclear deferred, the default table d882c587 retained and K an unadopted candidate; the ledger rows V1-MUST-005, V1-MUST-015 and V2-ION keep their current status. (B) Keep V3-009 open and PR #97 unmerged; authorise a new reviewed amendment for a further source-justified model investigation (a new table or physics change) with fresh blind cases and TOPAS evidence; the resource restrictions stay. (C) Keep V3-009 open, PR #97 unmerged, and continue with other tasks; no further nuclear work now. Control question (independent of A/B/C): (Q1) authorise a separately named, versioned corrected evaluation of the three sealed TD-FULL-N nuclear-off controls (c3-tdfulln-He, -C, -O) against the campaign-3 TOPAS records under its own reviewed amendment, with the original records main-c3.json and thin-c3.json preserved unchanged and the new record disclosed as post-hoc; a control that passes would be the section F STOP of item (15); or (Q2) leave the three rows NOT PROVEN. If you choose (A), state whether the merge may proceed before or only after Q1 is resolved. Recorded disposition (plan, first dated correction to A-13 clarification 15, commit 6e6ed602, after Codex REVIEW-431f9f0fe34a4b349fa5a9238719b9e3): the rows TD-FULL-N-He, -C and -O of main-c3 are NOT PROVEN, with the control invalid, and stay so; this is the disposition of record under clarification 15 (d) unless the operator, answering this request, authorizes the separately named, versioned corrected evaluation (its own reviewed amendment; the original records preserved unchanged; disclosed as post-hoc; a passing control is the §F STOP of item (15)). No command compares the three sealed summaries with the TOPAS records before that authorization; declining it leaves the disposition as recorded. Not a clinical claim.

## Decision or task depending on this request

Not specified.

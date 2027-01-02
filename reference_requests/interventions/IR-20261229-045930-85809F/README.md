# Human Intervention Request IR-20261229-045930-85809F

**Task:** V3-009
**Category:** inaccessible-information
**Status:** resolved (2026-12-29T07:19:13Z, see response.json)

## Summary

V3-009: the mandatory Codex review tool (start_codex_review) has failed on every attempt since 2026-12-29 02:23Z with "Codex exited 1; inspect protected stderr" 8-9 s after start (5 attempts over 2.5 h), so the signed-review gate for the FX-CI commit 78c332a5 (one-line numpy==2.5.3 pin of the mypy pre-commit hook, A-13 clarification 14 (b) correction 5) cannot be met. The failure diagnostics live outside the sandbox. No scientific decision is requested; the campaign-3 preflight and the single authorized records build stay blocked until the gate chain completes. Not a clinical claim.

## Why autonomous resolution is not possible

Chain of events: CI runs 52390049551 (b8898f39) and 52426273934 (44955d76) had every test shard, docs and the aggregate green but the pre-commit job cancelled at the 10-minute limit. Root cause diagnosed and reproduced outside CI: the mypy hook installs unpinned numpy>=2 afresh per CI run; numpy 2.6.0 (PyPI 2026-12-28T19:11Z) makes mypy 1.17.1 exceed 13 minutes on the 101 src/ionmc files, numpy 2.5.3 (uv.lock) passes in 42 s. Plan correction 5 (commit 4e2eadec) prescribes one infrastructure commit pinning numpy==2.5.3; that commit is 78c332a551eae756853e3a45828a8b6705c564e2 (tree under src, tests, validation/scripts byte-identical to the last FX commit b8898f39). Its clarification 12 (c) gates require a signed Codex review before validation/push/CI. start_codex_review returned failed records REVIEW-7778f8717f3a4c04b4def6d0f9bcb993 (02:23Z), REVIEW-2ab4f8bd321d4a89864cf3e8b4a3a6e2 (02:34Z), REVIEW-fc5e5e59e21d4565b79bdd94ebf0109a (03:06Z), REVIEW-cc331e50acd84a4c965886422d88ea66 (03:47Z), REVIEW-a20062a502b946b5b0398d16da6d6025 (04:48Z), each "Codex exited 1; inspect protected stderr" within 9 s. The last successful review was REVIEW-d161e4e9bace45f690a4acc8b19d85a4 (pass) on b8898f39 at 18:08Z on 2026-12-28; no review was attempted between. The protected stderr, the host-side Codex installation (~/.local/bin/codex -> ~/.codex/packages/standalone/current/bin/codex) and its login state are outside the sandbox's readable paths; a generic codex_worker no-op call in a scratch clone also errored. The orchestrator will not bypass, substitute or fabricate the review. The full CI-equivalent suite at 78c332a5 is running (log 20261229T022357Z-ci-equivalent-c3-fxci, 86 % at 04:58Z); its result will be recorded as usual.

## Exact requested input or action

Please check the host-side Codex CLI (installation/auto-update under ~/.codex/packages/standalone, login/token validity, provider quota) and the codex-worker's protected stderr for the review ids above, and restore the review tool. Once it works again (or if you designate an alternative signed reviewer), reply so; the orchestrator will then re-run start_codex_review on the unchanged commit 78c332a5 and continue the gate chain (VAL -> push -> CI -> preflight -> single build). No change to scientific criteria, the FX commits, the preserved refusal records or the single authorized build is requested.

## Decision or task depending on this request

Not specified.

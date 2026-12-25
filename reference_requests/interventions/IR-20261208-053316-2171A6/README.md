# Human Intervention Request IR-20261208-053316-2171A6

**Task:** v3-009
**Category:** authorization
**Status:** resolved 2026-12-08 (operator response in `response.json`; the request text below is kept as filed)

## Summary

Authorization needed to restore 48 accidentally reformatted files in the V3-009 worktree from HEAD (line-wrapping-only changes from a worker's repo-wide `ruff format`); the sandbox classifier denies the restore, blocking a clean commit of the A-7(i) work.

## Why autonomous resolution is not possible

While finishing amendment A-7(i) (bethe-ionmc-v3, 1000 MeV/u grids, campaign-aware driver), an implementation worker ran `ruff format tests src validation/scripts` repo-wide in /home/wahln/aiprojects/ion-mc-worktrees/v3-009. The venv ruff uses a different line length than the pinned pre-commit hooks, so 48 files outside the hook-covered paths (tests/infrastructure/*.py; validation/scripts/{ion_em,rng,stopping,transport,warp-architecture}/*.py; validation/scripts/nuclear/{gen_v3009_topas_bundles,v3009_grade,v3009_topas_io,v3009_topas_records}.py) now differ from HEAD by line wrapping only (2058 insertions / 730 deletions, no intended semantic change; the 10 hook-covered files were re-normalised by the hooks). My restore attempts were denied by the Claude Code auto-mode classifier as "Undermining Oversight"; I will not work around that. commit_task_changes stages everything, so a commit now would carry 48 unrelated files into the A-7(i) review scope. Nothing is committed; the intended A-7(i) edits (about 40 files) are intact and under final test runs. File lists: /home/wahln/.local/share/ionmc-experiment/experiment-v3/tmp/claude-1000/-home-wahln-aiprojects-ion-mc/7253bd60-c1c4-4639-87ca-be1d01b37b4f/scratchpad/v3-009/extra-a7i.txt (to restore) and intended-a7i.txt (to keep). Not a clinical claim.

## Exact requested input or action

One of: (A) run `cd /home/wahln/aiprojects/ion-mc-worktrees/v3-009 && git restore --worktree --source=HEAD -- $(cat /home/wahln/.local/share/ionmc-experiment/experiment-v3/tmp/claude-1000/-home-wahln-aiprojects-ion-mc/7253bd60-c1c4-4639-87ca-be1d01b37b4f/scratchpad/v3-009/extra-a7i.txt)` yourself (restores exactly those 48 files; the intended A-7(i) edits stay) and tell me to resume; or (B) authorize me to run that exact command (a permission rule or an explicit go-ahead); or (C) direct me to commit the reformatting as a separate, labelled formatting-only commit (not recommended). A-7(i) commit, review and campaign 2 pause until then; the final test runs on the current tree continue meanwhile.

## Decision or task depending on this request

Not specified.

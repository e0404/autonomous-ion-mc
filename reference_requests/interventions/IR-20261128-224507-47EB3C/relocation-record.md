# Relocation record for IR-20261128-224507-47EB3C (2026-11-30)

Authorization: the operator's response of 2026-11-30 (`response.json`) explicitly authorizes relocating this intervention
directory, including its resolution record, to a permitted persistent staging location and restoring it at its canonical
relative path in the V3-009 task worktree for the first task commit. The authorization covers preservation and relocation
only.

Chain of custody (every step performed by the V3 orchestrator session 7253bd60-c1c4-4639-87ca-be1d01b37b4f):

1. The directory was written, untracked, into the main `v3/develop` checkout (`/home/wahln/aiprojects/ion-mc`, at 7ecce78a)
   by the intervention tool on 2026-11-28 (request) and 2026-11-30 (response).
2. Staged with `cp -a` to `/home/wahln/.cache/ionmc-experiment/experiment-v3/intervention-staging/IR-20261128-224507-47EB3C/`
   (persistent cache location outside every Git checkout); sha256 lists of the source and the staged copy were written beside it
   (`IR-20261128-224507-47EB3C.src.sha256`, `IR-20261128-224507-47EB3C.stage.sha256`) and compared with `diff`: identical.
3. Removed from the main checkout with `rm -r` only after that comparison; the checkout was then clean, and the V3-009
   worktree was created through the controlled task tooling (`create_task_worktree`, base 7ecce78a).
4. Restored with `cp -a` from the staging copy into the worktree at `reference_requests/interventions/IR-20261128-224507-47EB3C/`
   and compared again with the staged sha256 list: identical.
5. Committed in the first V3-009 commit (a31f3558); the committed `request.json` and `response.json` were compared with the
   staged copy by sha256: identical. `README.md` differs from the staged copy only by the status line, updated from
   `**Status:** open` to the resolved status (the convention used for IR-20261120-111407-B2596D), and by the dated notes added
   on 2026-11-30 (this record, the requester/dependency note). The staging copy is retained.

Staged digests (sha256, from `IR-20261128-224507-47EB3C.stage.sha256`):

| file | sha256 |
|---|---|
| README.md (as staged, status `open`) | 49b3d3ec5b0c938129b2d15a89ed80d19f26ba813285f9499a5f7057a974c3bb |
| request.json | ff81e63bf797460c1bea729c47e10121774b5575dfeaa627dccdbeee4ef85f5f |
| response.json | e8c0852adc15f29699c22810a6fd79e9884f57ebeda77e045bbcd72ad24b30ae |

Not a clinical claim.

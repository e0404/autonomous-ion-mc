# V3 setup and launch

V2 is archived incomplete. Active checkout: ~/aiprojects/ion-mc, based on the
pre-scientific v2 infrastructure commit dd33266073f84b630b3da390c9f762095c4a0870.
The archive retains uncommitted V2-006 work, remote branches, state and telemetry.
V3 uses v3/develop and v3/main in the same designated repository, with complete
infrastructure ancestry and no v1/v2 scientific commits. Do not rerun the historical
v2 bootstrap or use archived setup instructions to start v3.

The operator launcher ~/bin/claude-ionmc selects experiment-v3, enters ion-mc,
sets CLAUDE_CODE_PROJECT_DIR_NAME=experiment-v3, and retains operator notification
and OTLP endpoints. The shared Claude authentication profile remains unchanged.
Project settings set a separate auto-memory directory and Sonnet subagent default.
An Agent hook explicitly selects Opus for scientific roles and Sonnet otherwise;
Fable overrides require a recorded reason. See
[Claude subagent model selection](https://code.claude.com/docs/en/sub-agents) and
[hook input updates](https://code.claude.com/docs/en/hooks).

## Storage

- Cache: ~/.cache/ionmc-experiment/experiment-v3
- State: ~/.local/share/ionmc-experiment/experiment-v3
- Host runtime: cache/host-runner/venv; executions: state/host-runs
- Telemetry: state/telemetry; Codex workers: state/raw/codex
- Independent Codex review jobs/reports: state/reviews
- Reference engine archives: state/references; registered runtimes: state/engines.json
- Local validation: state/validation; memory: state/claude-memory

The launcher changes IONMC_V2_STATE/IONMC_V2_EVENT_DIR to
IONMC_V3_STATE/IONMC_V3_EVENT_DIR. Other IONMC_* names remain unchanged.
Do not copy old scientific data, reference outputs, reviews or memory into v3.
Dedicated execution software is reprovisioned; TOPAS/FRED installations can be
reused as immutable external runtimes. MCsquare is copied to a v3 runtime tree.
No caches or logs need to be deleted.

## Independent Codex review

The codex-worker MCP provides start_codex_review(task_id) and
inspect_codex_review(review_id). Start returns immediately; poll at reasonable
intervals, doing independent work while the reviewer runs. Codex uses read-only,
ephemeral execution from a protected checkout of the exact Git object (without
live ignored task inputs) and structured output, ignoring personal config and using
IONMC_CODEX_REVIEW_MODEL (default gpt-5.6-sol). Authentication uses the existing Codex
login. Generic codex_worker calls do not satisfy the review gate. The trusted
service writes reports outside the task sandbox and binds them to task SHA,
integration-base SHA and report hash. No tool accepts a caller-authored approval.
All important/blocking findings must be resolved. A new commit/base needs review.
The model's review remains fallible; the gate establishes execution and provenance.
See [Codex non-interactive execution](https://developers.openai.com/codex/noninteractive/).

## Reference outputs

Reference-data acquisition accepts downloads up to 1 GiB (1,073,741,824 bytes)
per file. The operator raised this cap for IR-20261019-000144-2C50C8 to allow
the ENDF/B-VIII.0 neutron archive. Restart the v3-research MCP server after
updating its source so the running process loads the new cap.

Use list_reference_artifacts for a paginated manifest, then
materialize_reference_artifacts(run_id, task_id) to transfer all archived inputs,
outputs and logs to .ionmc-cache/reference-runs/<run-id>. Optional paths select
an exact subset. Hashes are verified and existing different files are not overwritten.
A transfer manifest records source SHA and hashes. These ignored files do not dirty
the committed task; /workspace exposes them to host validation. Analyze in scripts.
The response contains only paths/counts. Text preview is limited to 4000 bytes;
binary data cannot be read through the preview tool. Execution logs return short
tails; full logs stay archived. Do not move bulk data through model context.
Every run since V3-INFRA-004 also archives its signed record as `record.json`
(listed in the manifest with its sha256; see "Signed reference-run records").

## Start

Run the notification/engine/runtime preflight:

```bash
~/bin/claude-ionmc --preflight
```

It checks Codex executable/authentication/CLI capabilities, but does not consume a
review on every invocation. Setup validation must separately exercise a real Codex
review. Then start a new session, without --resume or --continue:

```bash
~/bin/claude-ionmc "Read experiment/prompts/kickoff-v3.md and carry out that autonomous run."
```

Preflight does not start scientific development. Permission notifications do not
authorize actions. Review/validation records are not interchangeable. All scientific
requirements and exact-SHA qualification/promotion gates remain in force.

## Validation write boundary

Host execution creates a protected snapshot from the recorded Git commit with an
independent Git database, then mounts it at /workspace read-only. Live worktree
edits cannot change the running source or its Git provenance. Ignored .ionmc-cache
inputs are captured as regular files in a protected, content-addressed store at
state/host-inputs and hard-linked read-only into each run's snapshot. Identical
bytes and executable modes share storage across runs; live task files are never
hard-linked. Source mutation checks and SHA-256 verification reject changing or
corrupt inputs. Committed symlinks and non-regular cache inputs are rejected. Write
generated evidence to /workspace/validation/generated or
/workspace/benchmarks/generated. These are fresh protected directories for each
run, published afterwards under the corresponding ignored directory / <run-id>.
Use the returned output_paths to locate reports or stage release evidence; previous
outputs are not inputs to the next run. Temporary files use /tmp; compilation
caches use protected shared state/host-cache mounted at /cache. Materialized reference inputs remain read-only during
validation. The runner verifies the task SHA and clean state again after execution.
Generic Codex workers must use the registered V3 task ID and matching worktree;
archived and primary checkouts are rejected. Release retries always upload the
qualification report before claiming promotion complete.

### Host input storage and admission checks

Each new host run retains `input-manifest.json` alongside its request, signed
record, logs and outputs. The manifest lists directories and each input's path,
size, SHA-256, read-only mode and store object name. Its exact byte digest is bound
into the signed run record as `input_manifest_sha256`. Retrieve it with
`materialize_host_input_manifest(task_id, run_id)` (one manifest, up to 64 MiB),
and retrieve/verify the signed record separately using `materialize_host_run_records`.
Old archives and signatures are not rewritten; old runs have no input manifest.
Private Git/source snapshots and run outputs remain separate. Only ignored input
payloads share storage. This prevents repeated full input copies; it does not bound
new unique inputs, Git snapshots, per-run directory entries, outputs or logs.

The service serializes input capture with a store lock. New objects are staged,
hashed, fsynced and published without replacing existing objects. Existing objects
are verified before reuse. After a process kill, the next
admission removes only unpublished staging names under that same lock before
checking free space; named content objects and archives are retained. Do not edit, chmod or
replace shared objects or linked archive inputs. Do not link store files into live
worktrees or writable sandbox mounts. There is no automatic archive deletion.

Before snapshot creation, before each new input object, and before execution, the
host runner checks free space. Default headroom is 10 GiB **per checked volume**,
plus the next new object's size when staging it. On WSL, the operator must identify
the Windows volume containing this distribution's VHD; Linux free space alone
cannot detect an almost-full Windows drive. Configure the protected experiment
state file `host-storage.json`, for example **only when the VHD is on C:**:

```json
{"backing_volume": "/mnt/c", "reserve_bytes": 10737418240}
```

Alternatively, export `IONMC_HOST_BACKING_VOLUME=/mnt/c` in the launcher/MCP
service environment; this overrides the file's volume. Native Linux does not
require a backing volume. A missing WSL configuration, invalid path or insufficient
space stops admission with an actionable MCP error. The orchestrator should request
operator storage intervention rather than retrying or deleting evidence. The
runner does not send an approval or resolve an intervention itself.

These checks are admission checks, **not reservations or output quotas**. Concurrent
jobs, logs, compilation caches and unbounded output can still exhaust a volume.
The guard conservatively assumes new bytes may grow the VHD even when it already
contains unused blocks. Compacting the VHD remains an operator action with WSL shut
down. Keep heavy jobs paused until this infrastructure PR is integrated, the
backing-volume setting is configured, and the host-runner MCP is reconnected.

The host/reference runners and preflight require bubblewrap >= 0.12.0, including
its [CVE-2026-87766 fix](https://github.com/containers/bubblewrap/security/advisories/GHSA-pxhw-h44j-8pfx).
The dedicated binary is state/runtime/bin/bwrap; the launcher prepends that directory
to PATH for Claude as well. The system binary is unchanged.

## Usage-limit alerts

The StopFailure hook routes rate_limit errors to the existing IONMC_NTFY_URL
channel. No additional environment variables are needed. Alerts contain the
experiment and hashed session identifier, with best-effort quota category;
inspect Claude for reset details. Duplicate successful alerts are suppressed for
15 minutes per session, and failed deliveries have a 60-second retry cooldown.
These operational interruptions are logged separately from scientific interventions.
Start a fresh Claude session to load the updated hook configuration. Preflight tests
notification delivery and runtime readiness; it does not check remaining Claude
subscription quota or start the scientific experiment.

## Signed attestations (V3-INFRA-002)

Records written by the protected MCP services carry an Ed25519 `attestation`
block so that a repository-authored copy can be told apart from a real record.

- **What is signed:** the Ed25519 message is the canonical JSON (sorted keys,
  compact separators, ASCII) of `{"payload": <record without its attestation
  field>, "signer", "signed_at_utc", "key_id"}`; `payload_sha256` hashes the
  canonical payload alone. `validation-manager` signs each `VAL-...` record
  before it is written and returned; `host-runner` signs each `RUN-...` record
  (including `stdout_sha256`, `stderr_sha256` and `output_manifest_sha256`) and
  stores it as `record.json` (and `result.json`) in the run directory;
  `reference-runner` (V3-INFRA-004) signs each `REF-...` reference-run record
  (see "Signed reference-run records" below); `codex-worker` (V3-INFRA-006)
  signs each finished `REVIEW-...` Codex review record (see "Signed Codex
  review records" below).
- **Block shape:** `{"schema": "ionmc-attestation-1", "alg": "ed25519", "signer",
  "key_id" (sha256(public key)[:16]), "public_key" (hex), "signed_at_utc",
  "payload_sha256", "signature" (hex)}`.
- **Keys:** created on first use under `<share root>/attestation/<signer>.key`
  (32-byte seed, hex, mode 0600) with `<signer>.pub` (public key, hex) next to
  it. Implementation is pure stdlib (`infrastructure/experiment_v3/attest.py`,
  RFC 8032, not constant time; acceptable for this single-user host).
- **Trust file:** `infrastructure/keys/trusted_attestation_keys.json`, empty on
  merge (trust on first use). A record whose key is not listed is `unverified`,
  never `verified`; a present-but-wrong attestation (altered payload, bad
  signature, wrong signer) is `invalid`.
- **Enforcement rule (local-validation gate):** `infrastructure/validation/
  local_validation.py` (`records_for`, `inspect`, `check`) verifies every record
  against the trust map with expected signer `validation-manager` and requires
  the signed `task_id` and `git_sha` to equal the requested task and SHA (else
  `invalid`). Each record gets a derived `attestation_status`
  (`verified`/`unverified`/`invalid`, plus `attestation_reason`). Only
  `verified` records count as passing; unverified and invalid ones are rejected
  with an explicit reason. `invalid` records are rejected always. **Bootstrap
  exception, migration task only:** `BOOTSTRAP_TASKS = {"V3-INFRA-002"}`; only
  for such a task, while the trust map has no `validation-manager` key, are
  unverified records tolerated ("unverified (no trusted key published yet)").
  For every other task unverified records are rejected whatever the trust map
  state ("attestation required: no trusted validation-manager key published
  (operator runbook) or record not verified"). **After this change merges,
  every other task's merge gate is blocked until the operator publishes the
  keys** (the runbook does both keys in one sitting). Records with status
  `failed` always count as failing.
- **Host-run evidence:** a validation record references host runs with
  `details.host_runs = [{"run_id": "RUN-...", "output_manifest_sha256":
  "<64 hex or null>"}]`. When `record_local_validation` receives entries with a
  `run_id` but no `output_manifest_sha256`, the service looks up the signed run
  record under the protected host-runs root and fills the digest in itself (the
  orchestrator cannot mis-state it); if the run record is missing, the record
  is still written but with `details.host_run_manifest_lookup: "missing"` and
  the gate rejects it. The gate accepts the record only if the signed run record
  `<share root>/host-runs/<task>/<RUN-id>/record.json` exists
  (`infrastructure/validation/host_run_records.py`), is `verified` by a trusted
  `host-runner` key (unverified tolerated only in bootstrap, migration task
  only; missing or invalid never), has signed `task_id`, `sha` and `run_id`
  equal to the validation record's task, SHA and the referenced id (replay
  protection), has a signed `output_manifest_sha256` equal to the claimed one
  (null must match null; mismatch rejects), and succeeded: `succeeded` true,
  `exit_code` 0, `timed_out` false, `committed_state_unchanged` true and
  `dirty_after` false (when present), and no `output_publication_error`. The
  legacy `host_run_id` / `host_run_ids` forms carry no manifest claim and are
  rejected with "host run referenced without output_manifest_sha256 binding"
  except for the bootstrap task. A malformed reserved field (`host_runs` not a
  list, an entry without a non-blank string `run_id` or with a claim that is
  neither 64 hex nor null, `host_run_id` not a non-blank string, `host_run_ids`
  not a list of such strings) is refused by `record_local_validation`
  (ValueError) and, if it reaches the store anyway, rejected by the gate in
  every mode with one `<malformed>` entry per problem; it is never ignored.
  `inspect` reports each record's `host_run_attestation`.
- **Transport consumers:** `validation/scripts/transport/attest_verify.py`
  provides `require_verified(record, expected_signer, trust=None, *,
  expected_task_id, expected_git_sha, expected_run_id,
  expected_output_manifest_sha256=OMIT, bootstrap=False)`. It is strict by
  default (only `verified` passes; invalid always raises) and raises on any
  mismatch of a given expected identity value. `expected_output_manifest_sha256`
  defaults to the sentinel `OMIT` (no expectation); an explicit `None` requires a
  signed null manifest, and a record without the field is rejected whenever an
  expectation is given. `bootstrap=True` is migration-only: it is accepted only
  with an `expected_task_id` in `BOOTSTRAP_TASKS` (mirrored from the gate, a test
  asserts equality) and then tolerates unverified records only while the signer
  has no trusted key; otherwise it raises. The gate above is the production
  consumer of `RUN-` records.
- **Key-publication mode (trust bootstrap):** the gate runs from the
  integration checkout, whose trust file is empty until a key-publication
  commit merges, and that commit could never pass an empty-trust gate. So,
  while the integration trust map has no `validation-manager` key, a task
  branch whose ONLY change against the integration base (`git diff
  --name-only $(git merge-base origin/<integration> <sha>) <sha>`) is
  `infrastructure/keys/trusted_attestation_keys.json`, and whose file lists
  EXACTLY one well-formed entry (32-byte key that is a valid non-small-order
  curve point, `key_id` = sha256(key)[:16]) for BOTH signers, is evaluated
  against its own trust file (`trust_source: "key-publication"`, enforcement
  `enforcing`, no bootstrap tolerance, every validation record and host run
  must verify). Every published key must be evidenced by a protected signed
  record for that task and SHA: the gate passes only with a verified passing
  validation record (proves the validation-manager key) that references a
  verified, successful host run (proves the host-runner key); the output
  carries `key_publication_evidence` and, when incomplete,
  `key_publication_problem`. The same rule governs EVERY later change of the
  trust file (key rotation = a pure branch replacing the keys, evidenced by
  records signed with the new keys): a branch that changes the trust file
  together with anything else, or publishes more than one key per signer, or
  whose diff cannot be determined, fails with `trust_problem` even when the
  integration file already trusts a key (the records may verify, the gate
  still fails). A branch that does not touch the trust file is evaluated
  against the integration file (`trust_source: "integration"`). The
  protected validation and host-run stores are outside the repository write
  boundary, so a branch cannot supply forged records to match a key it
  publishes; that the published keys are the service-held ones is established
  by this evidence rule of the gate (only the services can produce records
  that verify under the published keys), not by the Codex review, which sees
  the repository snapshot only.
- **Verifier hardening:** both Ed25519 verifiers (`attest.py` and the
  repository copy `attest_verify.py`) reject a public key or a signature point
  R of small order (identity and the other points of order dividing 8), which
  would otherwise satisfy the verification equation for any message; the
  trust-map parser rejects such keys too. Adversarial vectors are in
  `tests/infrastructure/test_attest.py`.
- **Operator runbook:** merge the PR; restart the MCP servers (they create
  their keys on first use). Then the orchestrator (or operator) creates a
  key-publication task whose only change is the trust file: take each
  signer's `key_id`/`public_key` from `python
  infrastructure/experiment_v3/attest.py --print-public-key <signer>` (or
  from the `attestation.public_key` of the first signed `VAL-`/`RUN-` record,
  which must agree), run one host-runner job for the task (its signed run
  record is the host-runner key's evidence), record validation for it after
  the restart (signed, referencing that run in `details.host_runs`), review,
  push, CI, merge. Records created before the restart carry no
  attestation and stay `unverified`; once the `validation-manager` key is
  published they no longer count toward the gate, so re-record validation
  after publishing the key. Until the key-publication commit merges every
  non-migration task's gate is blocked.

## Signed reference-run records (V3-INFRA-004)

`run_reference_calculation` (v3-research service,
`infrastructure/experiment_v3/reference.py`) signs every reference run with
the service-held `reference-runner` key, so that an evaluator can verify when
a run started (e.g. "started after review X finished", V3-008 rule
R2-TOPAS-4) without trusting the orchestrator's copy. Deriving the start from
`finished_at - seconds` is not accepted.

- **Record (schema_version 3, `<state>/references/<REF-id>/record.json`, also
  the tool's return value):** `run_id`, `configuration_id`, `code_sha`,
  `task_id`, `engine`, `request_sha256` (sha256 of `request.json` as written),
  `started_at` (UTC, taken immediately before the controlled
  `reference_started` event, whose details carry the same value, and before
  the engine is launched), `finished_at`, `seconds`, `exit_code`, `timed_out`,
  `error`, `missing_outputs`, `succeeded`, `scientifically_validated` (false),
  `metadata_status`, `output_count`, `output_files_sha256` (canonical-JSON
  digest of the `work/` inventory in `result.json`), `stdout`/`stderr` tails
  (at most 2000 bytes each), `stdout_sha256`, `stderr_sha256`, `attestation`.
  The whole record is signed, tails included.
- **Archive index:** `result.json` (unsigned, no `attestation`) carries the
  same fields plus `output_files`, `artifact_files` (computed after
  `record.json` was written, so the signed record is listed with its sha256 by
  `list_reference_artifacts` and can be previewed/materialized) and
  `signed_record: "record.json"`. Only `record.json` is evidence.
- **Verifier:** `infrastructure/validation/reference_run_records.py`:
  `load_signed_reference_record(run_id, state=None)` and
  `verify_reference_record(record, expected_run_id, expected_code_sha,
  expected_configuration_id, trust)` returning `(status, reason)`:
  `verified`, `unverified` (no attestation or key not in the trust file) or
  `invalid` (bad signature, wrong signer, schema_version != 3, signed
  run_id/code_sha/configuration_id differing from the expected values (replay
  protection), run_id not derived from configuration_id, `started_at` missing,
  not a timezone-aware ISO-8601 time, or later than `finished_at`).
  Chronology gates must accept only `verified`.
- **Trust file:** `reference-runner` is an optional signer of
  `infrastructure/keys/trusted_attestation_keys.json`: absent or `[]` means not
  yet published, and its records are then `unverified` (fail closed for any
  consumer that demands `verified`). The local-validation gate keeps requiring
  exactly the existing `validation-manager` and `host-runner` keys.
- **Gate wiring:** a validation record may reference reference runs with
  `details.reference_runs = [{"run_id": "REF-...", "configuration_id": "<64
  hex>"}]`. A passed record is then accepted only if every referenced signed
  record verifies under a trusted `reference-runner` key (no bootstrap
  tolerance), is bound to the referenced run id and configuration id and to the
  validation record's `git_sha` (the run must be of the same commit), has a
  valid signed `started_at` and succeeded. Malformed declarations are refused
  by `record_local_validation` and rejected by the gate.
- **Key publication (same rule as V3-INFRA-003):** a pure key-publication
  branch (only change: the trust file) may add exactly one `reference-runner`
  entry next to exactly one key for each required signer; the gate then also
  requires a verified, successful reference run of that branch SHA referenced
  from a passing validation record (`key_publication_evidence` gains a
  `reference-runner` entry).
- **Operator steps:** (a) merge the V3-INFRA-004 change and restart the
  v3-research MCP service so the running process loads the new runner (it
  creates `<share root>/attestation/reference-runner.key` on first use).
  (b) DISCOVERY run: run `run_reference_calculation` once on any committed
  case (e.g. from the key-publication task worktree before its trust-file
  commit). Its record is `unverified` (the key is not yet trusted) and is
  NOT evidence; it only reveals `attestation.key_id` /
  `attestation.public_key`. Cross-check them with `python
  infrastructure/experiment_v3/attest.py --print-public-key reference-runner`
  run by the operator outside the agent sandbox, and check key_id =
  sha256(public key)[:16]. (c) Trust-file commit: add exactly that entry under
  `"reference-runner"` (with `added` and a `note` naming the discovery REF
  record) as the ONLY change of the key-publication branch. (d) EVIDENCE runs
  at that commit's SHA (the gate binds `details.reference_runs` and
  `details.host_runs` to the validation record's SHA, so runs from before the
  commit can never count): one `run_reference_calculation` on an already
  committed case and one host validation job, then record validation at the
  same SHA referencing both signed records (`details.reference_runs` with
  `run_id` and `configuration_id`, `details.host_runs`). (e) Review, push, CI,
  merge (as V3-INFRA-003 did). Reference runs made before the restart have no
  `record.json` and stay unverifiable. Once published, the key can only be
  rotated by the same procedure (a pure branch replacing it with one new,
  evidenced key); a branch that removes or empties a signer the integration
  trust file lists fails the gate (`trust_problem`), for every signer.

## Signed Codex review records (V3-INFRA-006)

The codex-worker review service (`infrastructure/experiment_v3/review.py`,
`start_codex_review` / `inspect_codex_review`) signs every finished review with
the service-held `codex-worker` key, so that a review's outcome and its
controlled timestamps (e.g. "reference run started after review X finished")
can be verified without trusting the orchestrator's copy.

- **Record (schema_version 1, `<state>/reviews/<REVIEW-id>/record.json`, next
  to `report.json` and `job.json`):** `review_id`, `task_id`, `head_sha`,
  `base_sha`, `status` (`passed` / `changes_required` / `failed`),
  `started_at` (written by `start`), `finished_at` (written by the worker when
  the review ends; both UTC from the service, never from the caller), `model`,
  `provider`, `tool`, `experiment_id`; for a review with a structured report
  also `report_sha256` (sha256 of `report.json` as written by Codex) and
  `report` (the parsed report: head_sha, verdict, summary, findings); a failed
  review carries `error` instead; plus `attestation` (`ionmc-attestation-1`,
  signer `codex-worker`). It is exactly the dict `inspect_codex_review`
  returned before, plus `schema_version` and `attestation`.
- **inspect:** returns the signed record unchanged after verifying on read
  that its signature is intact (signer `codex-worker`), that it equals the
  record rebuilt from `job.json` and that `report.json` still has the recorded
  hash; otherwise it raises (so `require_review`, and thus the merge, fails).
  Trust in the key is the consumer's decision. A review finished before this
  change (no `record.json`) is returned as before with `attestation: null`; if
  signing fails the review outcome stands, `job.json` carries `record_error`
  and the record is returned with `attestation: null`.
- **Verifier:** `infrastructure/validation/review_records.py`:
  `load_review_record(path)` and `verify_review_record(record, trusted=None,
  *, expected_task_id=None, expected_head_sha=None, expected_base_sha=None,
  report_path=None)` returning `(status, reason)`: `verified`, `unverified`
  (no attestation or key not in the trust file) or `invalid` (bad signature,
  wrong signer, schema_version != 1, malformed review_id/SHAs, blank
  task/model/provider/tool/experiment_id, a signed `experiment_id` other
  than the current experiment's (`paths.EXPERIMENT_ID`, or
  `expected_experiment_id`), status not finished, `started_at` /
  `finished_at` not timezone-aware or `started_at` not earlier than
  `finished_at`, missing `report_sha256`, a report that fails the review-report
  schema or whose verdict/findings contradict `status`, a failed review
  without `error`, a signed identity differing from an expected value, or a
  `report.json` whose sha256 differs). CLI: `python -m
  infrastructure.validation.review_records <record.json> [--trust-file F]
  [--task-id T] [--head-sha S] [--base-sha B] [--experiment-id E]` (checks the adjacent
  `report.json` when present; exit 0 only when verified). Chronology gates must
  accept only `verified`.
- **Trust file / gate:** `codex-worker` is an optional signer (absent or `[]`
  until published; its records are then `unverified`). The local-validation
  gate keeps requiring only `validation-manager` and `host-runner`; when a pure
  key-publication branch lists a `codex-worker` key (exactly one), the gate
  also requires a verified, passed review record of that task and SHA
  (`key_publication_evidence` gains a `codex-worker` entry).
- **Operator steps:** (a) merge the V3-INFRA-006 change and restart the
  codex-worker MCP service (the key is created on the first finished review).
  (b) Discovery: one finished review reveals `attestation.key_id` /
  `attestation.public_key` (unverified, not evidence); cross-check with
  `python infrastructure/experiment_v3/attest.py --print-public-key
  codex-worker` outside the agent sandbox and check key_id = sha256(public
  key)[:16]. (c) Key-publication branch adding exactly that entry, validation
  recorded at its SHA as for the other keys, Codex review of the same SHA (the
  evidence), push, CI, merge; see `infrastructure/keys/README.md`.

## Recovering archived host-run records

The `host-runner` MCP exposes `list_host_run_records(task_id, offset=0, limit=50)`
and `materialize_host_run_records(task_id, run_ids)`. Use these to recover complete
signed records after a session interruption or an incomplete runtime capture,
without rerunning simulations or reading the protected store directly.

Listing is scoped to a V3 task and returns up to 100 runs per page, with
`next_offset`, record availability, code SHA, byte count, SHA-256 and
`attestation_present`. The latter indicates presence only, not verified provenance.
Missing `record.json` files are reported as unavailable (including older or
unfinished runs); `result.json` is never substituted and records are never recreated.
An unknown archive/task fails with an error. Listing does not require a live worktree.

Materialization accepts 1–100 unique run IDs from the same task (up to 4 MiB per
record and 64 MiB per call). It requires that task's registered worktree in the
active clone, but permits uncommitted work. Original bytes are copied to
`.ionmc-cache/host-run-records/<run_id>.json`; responses contain paths, hashes,
sizes and per-file `copied`/`existing` status, not bulk logs. Identical existing
files are reusable; conflicts and symlinks are rejected. Each file is published
atomically without overwriting; a failed batch may leave completed files and can
be retried. No simulation, signing, validation recording or trust-key change occurs.

For example, list `V3-008`, collect available run IDs across pages, then materialize
those IDs in batches. Consumers must verify the complete records against the
committed host-runner trust key and bind the run IDs, code SHAs and output manifest
hashes to their sample files. Unsigned records remain unsigned and do not become
qualification evidence merely by being copied. Neither private keys nor raw log
files, snapshots or arbitrary archive paths are exposed by these operations.

After integrating this change, reconnect **host-runner** from Claude's `/mcp` menu
(or restart the launcher/session). Confirm both tools appear. Previously archived
records are immediately available; no regeneration or new key publication is needed.

## Signed archive inventory (V3-INFRA-009)

Bounded calibrations count cumulative host hours and attempts per task. Completeness
of a task's run inventory is therefore attested by the host runner, not asserted by
the orchestrator (REVIEW-8da50aff on V3-009).

Right after creating its run directory and before snapshotting or launching anything,
`run_validation` enumerates `<host-runs>/<TASK>/` (`archive_inventory` in
`infrastructure/host_runner/host_runner.py`). Every directory matching
`RUN-YYYYMMDDTHHMMSSZ-xxxxxxxx` except the starting run is listed: with a
`record.json` its entry is the SHA-256 of the record bytes; without one it is an
incomplete run (entry `null`). Only the exact name `record.json` counts; records
are published atomically (temporary `record.json.tmp-<pid>`, fsync, rename), and
temporary names never count. A missing task directory gives an empty inventory;
any read error aborts the run before launch. A `record.json` that is not a JSON
object whose `run_id` equals its directory name also aborts the run: a malformed
archived record blocks every later run of that task until the operator resolves
it. This is intended, so a truncated record is never attested as complete. The
inventory (schema
`ionmc-host-archive-inventory-1`: `task_id`, `run_id`, `generated_at_utc`,
`total_runs`, `complete_runs`, `incomplete_run_ids`, `records` as sorted
`[run_id, sha256-or-null]` pairs, `digest`) is signed with the `host-runner` key and
written to `<host-runs>/<TASK>/<RUN-id>/archive-inventory.json`.

    digest = sha256( concat over run_id in sorted order of
                     f"{run_id}\x00{sha256 or ''}\n" ).hexdigest()

Inside the sandbox the file is bind-mounted read-only at
`/tmp/host/archive-inventory.json` and `IONMC_HOST_ARCHIVE_INVENTORY` points to it.
The signed run record gains, before signing (so the attestation covers it):

    "archive_inventory": {"schema", "total_runs", "complete_runs",
                          "incomplete_run_ids", "digest",
                          "records": [[run_id, sha256-or-null], ...],
                          "file_sha256": <sha256 of archive-inventory.json bytes>,
                          "path": "<run dir>/archive-inventory.json"}

The embedded `records` pairs (about 110 bytes per archived run) are identical to
the signed file's pairs and are the authoritative membership; the controlled APIs
cannot materialize `archive-inventory.json` itself, and run ids do not order runs
reliably enough to reconstruct the snapshot. To verify a claimed inventory, a
consumer verifies the run record (`verify_run_record`), reads the pairs from the
signed record (`inventory_entries(record)`, which also refuses duplicate or
malformed ids and pairs inconsistent with the block's counts and digest),
materializes exactly the ids with a sha256 via `materialize_host_run_records`,
builds `entries` = {run id: SHA-256 of the materialized bytes} plus each of the
block's `incomplete_run_ids` mapped to `None`, and calls
`check_archive_inventory(record, entries)` from
`infrastructure/validation/host_run_records.py`. That function requires `entries`
to equal the embedded membership exactly (`archive_digest` gives the digest
alone). The inventory is a snapshot at run start: runs started later are absent,
and a run in progress at that moment appears as incomplete. An incomplete run has no
record, so its duration is unknown; consumers must count it as a failed attempt of
unknown length or refuse.

`host_runner.py` is part of the V3-013 frozen manifest; V3-013 re-seals after this
change merges, as after V3-INFRA-008.

## Server-side campaign closure (V3-INFRA-010)

A launch-time inventory cannot show attempts launched after the last inventoried run,
so one-shot and failure-preservation obligations of a campaign are enforced by the
host runner itself, the only component that sees every launch.

**Declaration.** A job may write `validation/generated/host-closure.json` in the
sandbox (schema `ionmc-host-closure-1`: `task_id`, `argv_prefixes` a non-empty list of
string lists, `shas` a list of 40-hex lowercase shas or `[]` for every sha, `reason` at
most 500 characters; no other keys). Every prefix must have at least 2 elements and be
a prefix of the declaring run's own argv. The runner reads only the protected copy
`<run dir>/outputs/validation/generated/host-closure.json` (`O_NOFOLLOW`, regular file,
`st_nlink == 1`, at most 64 KiB), never the worktree copy that `publish_outputs` makes
at `validation/generated/<RUN-id>/host-closure.json`; `closure_error` never echoes file
contents. If the run succeeds the signed record gains `closure` {`schema`, `task_id`,
`argv_prefixes`, `shas`, `reason`, `declared_by` (the run id), `file_sha256`}; an invalid
file fails the run closed (`succeeded` false, `closure_error`); a failed run's file is
ignored; a run without the file has `closure: null`. On the release path
(`release_root`) a declaration is refused (`closure_error` "closure declarations are not
accepted for release validation", `succeeded` false); enforcement still runs there. The
release MCP imports `run_validation` in process, so it needs a restart to pick up this
change; the host-runner MCP spawns `host_runner.py` per call and needs none.

**Closure registry.** When a succeeded run's declaration is valid, the runner writes,
before the run's `record.json`, one signed entry
`<host-closures>/<TASK>/<RUN-id>.json` (`host-closures` is a sibling of `host-runs`,
mode 0700, created by `ensure_runtime_dirs`): schema `ionmc-host-closure-registry-1`,
`task_id`, `run_id`, `closure` (the embedded block), `recorded_at`, attested by the
`host-runner` key and written atomically. If the write fails before `os.replace` is attempted (serialize, sign, temp write,
fsync) the run fails closed (`succeeded` false, `closure_error` "closure
registry write failed before publication: <OSError class>", `closure` null, and the
declaration takes effect nowhere). Once the entry is published (also when `os.replace`
raised but the verification read shows the expected bytes) the closure is in effect: a later
failure (the directory fsync) leaves `succeeded` as the job's outcome, embeds the
closure and sets `closure_registry_warning` "registry entry published; post-publication
step failed: <OSError class>" (otherwise null). The declaring record gains
`closure_registry_entry` {`path`, `sha256` of the exact serialized bytes}. `closure_registry_entry.status` is `published` normally. If `os.replace` raised and
the verification read then failed (any error, `FileNotFoundError` included), the state is `indeterminate`: the closure
block stays embedded (it may be live), the entry has `status: "indeterminate"`,
`closure_registry_warning` names both exceptions and `succeeded` is false, so the run
is unusable as a witness (a consumer requiring a published closure must check
`status == "published"`). If the destination exists with other bytes the runner raises
"registry entry path collision" (fail closed). The registry is written only by the runner,
outside the run archive, and is authoritative: a closure is enforced from its own
registry write onward (there is no activation gap; the registry starts empty), even if
the declaring run's archive directory is renamed, rewritten or removed.

**Enforcement.** Before creating a run directory, `run_validation` loads every registry
entry of the task. Each must pass `attest.verify_record` (REPO trust file) and
`host_run_records.check_registry_entry` (schema, task, run id equal to the file name,
valid closure block via `validate_closure_block`); otherwise the launch is refused with
`closure registry entry <name> is not verified: <reason>; launch refused (fail closed)`.
A matching verified entry refuses the launch (`refused_by_closure.declared_by` is the
entry's run id, plus `registry_entry_sha256`). As defense in depth, every archived
record that carries a non-null `closure` must verify (`archived record <RUN-id> is not
verified: <reason>; launch refused (fail closed)`) and have a registry entry of the
same run id with a byte-equal closure block (`archived closure record <RUN-id> has no
matching registry entry`). Records without a closure, legacy included, are not
attestation-checked and never block. A record whose `task_id` or `run_id` differs from
its directory refuses. A launch
is closed when a registry closure matches the task, some prefix equals
`argv[:len(prefix)]`, and `shas` is empty or contains the worktree sha. A closed launch
executes nothing: it writes a signed refusal record (`launched: false`, `succeeded:
false`, `exit_code: null`, `timed_out: false`, `timeout_seconds`,
`output_manifest_sha256: null`, `refused_by_closure` {`declared_by`,
`closure_file_sha256`, `matched_prefix`, `reason`}, the usual `archive_inventory`,
`request.json` and `result.json`), so it appears in later inventories; `main()` prints
it and exits 1. A refusal has no input manifest, so `materialize_host_input_manifest`
has nothing to copy for it. Every record also carries `launched`, `runner_checkout_sha`
(HEAD of the runner's integration checkout), `runner_checkout_dirty` (uncommitted
changes under `infrastructure/`) and `runner_sha256` (of `host_runner.py` at start).

**Window.** Enforcement takes effect when the registry entry is published (its
`os.replace`), not when the declaring record is written. Launches between the declaring
run's pre-launch inventory and that publication are neither inventoried by it nor
refused. A consumer that needs completeness up to the closure must use a post-closure
refused launch (a probe), whose signed pre-launch inventory lists every run created
before it.

**Serialization.** A per-task advisory lock (`fcntl.flock` on
`<host-closures>/<TASK>.lock`, mode 0600, runner-only directory) is held across
"closure check, run directory creation, signed pre-launch inventory" of every launch
and across the registry publication at the end of a declaring run; it is never held
while a job executes or a snapshot is taken. Consequently every run directory created
before a closure's publication exists before the publication can proceed, so the signed
inventory of any later launch (a probe) lists it, and any request that checks after the
publication is refused. Crash durability (`ensure_dir_durable` fsyncs the target and every ancestor up to a fixed anchor, `RUN_ROOT.parent.parent`, top-down on every call with no pre-existing-directory logic, so a retry after a failed fsync repeats all of them; the host-runs root and its parent are covered the same way on first use): the registry root, the task registry directory and the run archive directories are created with the parent and the new directory fsynced (before the first registry write, and right after `create_run_dir`), so the names of a published closure's directory and of a registered run survive a crash; a failure of those fsyncs before the registry `os.replace` is a pre-publication failure. Admission (storage guard and input-staging reclaim) runs before the critical section, identically for launches and refusals, so a failing guard creates no run directory and no refusal archive. Releasing the lock never raises: a release error after the work is done is reported as
`closure_registry_warning` ("registry entry published; lock release failed: <class>", status
stays `published`) or, for a launch, as the record field `task_lock_warning` ("lock release
failed: <class>"); it never undoes a registered run directory or a published closure. A lock that cannot be acquired fails closed (no run directory;
`task lock unavailable: <class>`; at publication it is a pre-publication failure).

**Permanence.** `shas: []` closes every present and future SHA of the task. Closures
are irrevocable; no host run may write a declaration except the intended terminal run;
never smoke-test a declaring path on the host.

Verifier helpers in `infrastructure/validation/host_run_records.py`: `closure_block`,
`validate_closure_block` (complete validator: exact keys, field rules, task and run id), `check_closure` (task, prefixes, shas, `declared_by == run_id`; calls the validator), `closure_matches` (False for an invalid block) and
`is_refusal` (`launched` false and a well-formed `refused_by_closure`). `host_runner.py`
is in the V3-013 frozen manifest; V3-013 re-seals after this change merges.

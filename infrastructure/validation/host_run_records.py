"""Production consumer of signed host-runner (RUN-...) records.

The host runner writes ``<host-runs root>/<task>/<RUN-id>/record.json`` with an
Ed25519 attestation (signer "host-runner"). This module loads such a record by
run id and verifies it *bound to the identity the caller expects*: task id,
git SHA and run id (and optionally the output-manifest digest). A genuine,
validly signed record replayed for another task, SHA or run id is "invalid".

Status values follow infrastructure/experiment_v3/attest.py: verified,
unverified (no attestation or key not trusted), invalid (anything wrong).
Whether "unverified" is tolerated (bootstrap) is the caller's decision; see
infrastructure/validation/local_validation.py.
"""

import hashlib
import json
import re
import sys
from pathlib import Path

SIGNER = "host-runner"
RUN_ID_PATTERN = re.compile(r"RUN-[A-Za-z0-9][A-Za-z0-9._-]{0,127}")


class RunRecordMissing(Exception):
    """No (unambiguous) signed run record exists for the run id."""


def _attest():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from infrastructure.experiment_v3 import attest

    return attest


def host_runs_root() -> Path:
    """Protected host-runs root (the same directory the host runner writes)."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from infrastructure.experiment_v3.paths import SHARE_ROOT

    return SHARE_ROOT / "host-runs"


HOST_RUNS_ROOT = None  # tests monkeypatch; None means host_runs_root()


def load_signed_run_record(host_run_id: str, task_id: str | None = None) -> dict:
    """Load ``record.json`` of run ``host_run_id`` (raises RunRecordMissing).

    With ``task_id`` only that task's directory is consulted; without it the
    run id must be found under exactly one task directory.
    """
    if not isinstance(host_run_id, str) or not RUN_ID_PATTERN.fullmatch(host_run_id):
        raise RunRecordMissing(f"invalid host run id: {host_run_id!r}")
    root = HOST_RUNS_ROOT if HOST_RUNS_ROOT is not None else host_runs_root()
    if task_id is not None:
        candidates = [Path(root) / task_id.strip().upper() / host_run_id / "record.json"]
    else:
        candidates = sorted(Path(root).glob(f"*/{host_run_id}/record.json"))
    found = [path for path in candidates if path.is_file()]
    if len(found) != 1:
        raise RunRecordMissing(
            f"host run record {host_run_id}: {'not found' if not found else 'ambiguous'}"
        )
    try:
        record = json.loads(found[0].read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise RunRecordMissing(f"host run record {host_run_id} unreadable: {exc}") from exc
    if not isinstance(record, dict):
        raise RunRecordMissing(f"host run record {host_run_id} is not an object")
    return record


def verify_run_record(
    record: dict,
    expected_task_id: str,
    expected_sha: str,
    expected_run_id: str,
    trust: dict,
    expected_output_manifest_sha256: str | None = None,
) -> tuple[str, str]:
    """Return (status, reason): attestation plus identity binding.

    Signature/trust problems keep their attest classification. Any mismatch of
    the signed task_id, sha (run-record field name), run_id or, when given,
    output_manifest_sha256 makes the record "invalid" even when the signature
    is genuine (replay protection).
    """
    status, reason = _attest().classify_record(record, trust, SIGNER)
    if status == "invalid":
        return status, reason
    expected = {
        "task_id": expected_task_id.strip().upper(),
        "sha": expected_sha,
        "run_id": expected_run_id,
    }
    if expected_output_manifest_sha256 is not None:
        expected["output_manifest_sha256"] = expected_output_manifest_sha256
    for field, want in expected.items():
        if record.get(field) != want:
            return "invalid", (
                f"signed identity mismatch: {field} is {record.get(field)!r}, "
                f"expected {want!r}"
            )
    return status, reason


ARCHIVE_INVENTORY_SCHEMA = "ionmc-host-archive-inventory-1"
# Exact host-runner run-id shape (host_records.RUN_PATTERN).
ARCHIVED_RUN_PATTERN = re.compile(r"RUN-\d{8}T\d{6}Z-[0-9a-f]{8}")
SHA256_PATTERN = re.compile(r"[0-9a-f]{64}")


class ArchiveInventoryError(ValueError):
    """The record's embedded archive inventory is missing or inconsistent."""


def archive_digest(entries: dict[str, str | None]) -> str:
    """Digest of a task's host-run archive inventory (V3-INFRA-009).

    ``entries`` maps run id -> sha256 hex of its record.json bytes, or None for
    an incomplete run (no record.json). The digest is the sha256 hex of the UTF-8
    concatenation, in sorted run-id order, of ``f"{run_id}\\x00{sha256 or ''}\\n"``
    (identical to infrastructure/host_runner/host_runner.archive_digest).
    """
    lines = [f"{run_id}\x00{entries[run_id] or ''}\n" for run_id in sorted(entries)]
    return hashlib.sha256("".join(lines).encode("utf-8")).hexdigest()


def inventory_entries(record: dict) -> dict[str, str | None]:
    """Authoritative archive membership embedded in a signed run record.

    Returns run id -> record sha256 (None: incomplete) from
    ``record["archive_inventory"]["records"]``. Raises ArchiveInventoryError for
    a missing block or wrong schema, malformed pairs, duplicate ids, ids not
    matching the host-runner run pattern, or pairs inconsistent with the block's
    digest, total_runs, complete_runs or incomplete_run_ids.
    """
    block = record.get("archive_inventory")
    if not isinstance(block, dict):
        raise ArchiveInventoryError("record has no archive_inventory block")
    if block.get("schema") != ARCHIVE_INVENTORY_SCHEMA:
        raise ArchiveInventoryError(
            f"archive_inventory schema is {block.get('schema')!r}"
        )
    pairs = block.get("records")
    if not isinstance(pairs, list):
        raise ArchiveInventoryError("archive_inventory has no records list")
    entries: dict[str, str | None] = {}
    for pair in pairs:
        if not isinstance(pair, list) or len(pair) != 2:
            raise ArchiveInventoryError(f"malformed inventory pair: {pair!r}")
        run_id, digest = pair
        if not isinstance(run_id, str) or not ARCHIVED_RUN_PATTERN.fullmatch(run_id):
            raise ArchiveInventoryError(f"invalid run id in inventory: {run_id!r}")
        if digest is not None and not (
            isinstance(digest, str) and SHA256_PATTERN.fullmatch(digest)
        ):
            raise ArchiveInventoryError(f"invalid sha256 for {run_id}: {digest!r}")
        if run_id in entries:
            raise ArchiveInventoryError(f"duplicate run id in inventory: {run_id}")
        entries[run_id] = digest
    incomplete = sorted(r for r, d in entries.items() if d is None)
    expected = {
        "total_runs": len(entries),
        "complete_runs": len(entries) - len(incomplete),
        "incomplete_run_ids": incomplete,
        "digest": archive_digest(entries),
    }
    for field, want in expected.items():
        if block.get(field) != want:
            raise ArchiveInventoryError(
                f"embedded records give {field} {want!r}, "
                f"block has {block.get(field)!r}"
            )
    return entries


def check_archive_inventory(
    record: dict, entries: dict[str, str | None]
) -> tuple[bool, str]:
    """Check a signed run record's ``archive_inventory`` block against ``entries``.

    ``entries`` is built by the consumer: run id -> sha256 of the materialized
    record bytes for every run id in the block's embedded ``records`` pairs, plus
    each of its ``incomplete_run_ids`` mapped to None. Returns (True, "ok") or
    (False, reason naming the first mismatch). Beyond the counts and digest,
    ``entries`` must equal inventory_entries(record) exactly. The record's
    attestation must be verified separately (verify_run_record); the block is
    covered by it.
    """
    block = record.get("archive_inventory")
    if not isinstance(block, dict):
        return False, "record has no archive_inventory block"
    if block.get("schema") != ARCHIVE_INVENTORY_SCHEMA:
        return False, f"archive_inventory schema is {block.get('schema')!r}"
    if block.get("total_runs") != len(entries):
        return False, (
            f"total_runs is {block.get('total_runs')!r}, expected {len(entries)}"
        )
    complete = sum(1 for digest in entries.values() if digest is not None)
    if block.get("complete_runs") != complete:
        return False, (
            f"complete_runs is {block.get('complete_runs')!r}, expected {complete}"
        )
    incomplete = sorted(r for r, digest in entries.items() if digest is None)
    if block.get("incomplete_run_ids") != incomplete:
        return False, (
            f"incomplete_run_ids is {block.get('incomplete_run_ids')!r}, "
            f"expected {incomplete!r}"
        )
    digest = archive_digest(entries)
    if block.get("digest") != digest:
        return False, f"digest is {block.get('digest')!r}, expected {digest!r}"
    try:
        embedded = inventory_entries(record)
    except ArchiveInventoryError as exc:
        return False, f"embedded records invalid: {exc}"
    if entries != embedded:
        differing = sorted(
            r for r in set(entries) | set(embedded)
            if entries.get(r, "absent") != embedded.get(r, "absent")
        )
        return False, f"records differ from the embedded membership: {differing}"
    return True, "ok"

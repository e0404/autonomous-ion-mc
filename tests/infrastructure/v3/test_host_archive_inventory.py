"""V3-INFRA-009: host-runner-signed inventory of a task's host-run archive.

The host runner enumerates ``<RUN_ROOT>/<task>/<RUN-id>/`` before launch,
signs the inventory with its service key, exposes it read-only in the sandbox
and binds its digest into the signed run record; consumers check the record's
``archive_inventory`` block against their materialized records with
``host_run_records.check_archive_inventory``. No bwrap process is spawned here.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable
from pathlib import Path

import pytest

from infrastructure.experiment_v3 import attest, host_records
from infrastructure.host_runner import host_runner
from infrastructure.validation import host_run_records as hrr

TASK = "V3-TEST"
OWN = "RUN-20261201T000000Z-0000000a"
A = "RUN-20261101T000000Z-aaaaaaaa"
B = "RUN-20261102T000000Z-bbbbbbbb"
C = "RUN-20261103T000000Z-cccccccc"


def _independent_digest(entries: dict[str, str | None]) -> str:
    text = ""
    for run_id in sorted(entries):
        text += run_id + "\0" + (entries[run_id] or "") + "\n"
    return hashlib.sha256(text.encode()).hexdigest()


@pytest.fixture
def run_root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    root = tmp_path / "host-runs"
    root.mkdir()
    monkeypatch.setattr(host_runner, "RUN_ROOT", root)
    return root


def _mixed(root: Path) -> dict[str, bytes]:
    task = root / TASK
    records = {B: b'{"run_id": "B"}\n', A: b'{"run_id": "A"}\n'}
    for run_id, data in records.items():
        (task / run_id).mkdir(parents=True)
        (task / run_id / "record.json").write_bytes(data)
    (task / C).mkdir()  # incomplete: no record.json
    (task / OWN).mkdir()  # the starting run itself
    (task / OWN / "record.json").write_bytes(b"{}")
    (task / "not-a-run").mkdir()
    return records


def test_run_pattern_matches_listing_code() -> None:
    assert host_runner.RUN_PATTERN.pattern == host_records.RUN_PATTERN.pattern


def test_empty_archive(run_root: Path) -> None:
    inv = host_runner.archive_inventory(TASK.lower(), OWN)
    assert inv["schema"] == "ionmc-host-archive-inventory-1"
    assert (inv["task_id"], inv["run_id"]) == (TASK, OWN)
    assert (inv["total_runs"], inv["complete_runs"]) == (0, 0)
    assert inv["incomplete_run_ids"] == [] and inv["records"] == []
    assert inv["digest"] == hashlib.sha256(b"").hexdigest()


def test_mixed_archive(run_root: Path) -> None:
    records = _mixed(run_root)
    inv = host_runner.archive_inventory(TASK, OWN)
    sha = {r: hashlib.sha256(d).hexdigest() for r, d in records.items()}
    assert inv["records"] == [[A, sha[A]], [B, sha[B]], [C, None]]
    assert (inv["total_runs"], inv["complete_runs"]) == (3, 2)
    assert inv["incomplete_run_ids"] == [C]
    expected = _independent_digest({A: sha[A], B: sha[B], C: None})
    assert inv["digest"] == expected
    assert hrr.archive_digest({A: sha[A], B: sha[B], C: None}) == expected
    assert host_runner.archive_digest({C: None, B: sha[B], A: sha[A]}) == expected


def test_explicit_run_root(tmp_path: Path) -> None:
    _mixed(tmp_path)
    assert (
        host_runner.archive_inventory(TASK, OWN, run_root=tmp_path)["total_runs"] == 3
    )


def test_oserror_propagates(run_root: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _mixed(run_root)

    def boom(path: Path) -> str:
        raise PermissionError("denied")

    monkeypatch.setattr(host_runner, "file_sha256", boom)
    with pytest.raises(OSError, match="denied"):
        host_runner.archive_inventory(TASK, OWN)


def test_record_that_is_not_a_regular_file_fails_closed(run_root: Path) -> None:
    (run_root / TASK / A / "record.json").mkdir(parents=True)
    with pytest.raises(OSError, match="not a regular file"):
        host_runner.archive_inventory(TASK, OWN)


def test_inventory_mount_args() -> None:
    assert host_runner.inventory_mount_args(Path("/x/archive-inventory.json")) == [
        "--dir",
        "/tmp/host",
        "--ro-bind",
        "/x/archive-inventory.json",
        "/tmp/host/archive-inventory.json",
        "--setenv",
        "IONMC_HOST_ARCHIVE_INVENTORY",
        "/tmp/host/archive-inventory.json",
    ]


def _block(inv: dict) -> dict:
    keys = ("schema", "total_runs", "complete_runs", "incomplete_run_ids", "digest")
    return {"archive_inventory": {k: inv[k] for k in keys}}


def _entries(root: Path) -> tuple[dict, dict[str, str | None]]:
    records = _mixed(root)
    inv = host_runner.archive_inventory(TASK, OWN)
    entries: dict[str, str | None] = {
        r: hashlib.sha256(d).hexdigest() for r, d in records.items()
    }
    entries.update({r: None for r in inv["incomplete_run_ids"]})
    return _block(inv), entries


def test_check_archive_inventory_accepts(run_root: Path) -> None:
    record, entries = _entries(run_root)
    assert hrr.check_archive_inventory(record, entries) == (True, "ok")


@pytest.mark.parametrize(
    ("mutate", "reason"),
    [
        (lambda rec, ent: ent.pop(A), "total_runs"),
        (lambda rec, ent: ent.update({A: None}), "complete_runs"),
        (
            lambda rec, ent: rec["archive_inventory"].update(incomplete_run_ids=[B]),
            "incomplete_run_ids",
        ),
        (lambda rec, ent: ent.update({A: "0" * 64}), "digest"),
        (lambda rec, ent: rec.pop("archive_inventory"), "no archive_inventory"),
        (
            lambda rec, ent: rec["archive_inventory"].update(schema="other"),
            "schema",
        ),
    ],
    ids=["count", "complete", "incomplete-set", "digest", "missing", "schema"],
)
def test_check_archive_inventory_refuses(
    run_root: Path, mutate: Callable[[dict, dict], object], reason: str
) -> None:
    record, entries = _entries(run_root)
    mutate(record, entries)
    ok, why = hrr.check_archive_inventory(record, entries)
    assert not ok and reason in why


def test_signed_inventory_verifies_and_tamper_fails(run_root: Path) -> None:
    _mixed(run_root)
    key = attest.generate_keypair()
    trust = {"host-runner": {key.key_id: key.public_key.hex()}}
    path = run_root / "archive-inventory.json"
    inv = host_runner.archive_inventory(TASK, OWN)
    host_runner.write_json(path, attest.sign_record(inv, key, "host-runner"))
    loaded = json.loads(path.read_text())
    assert attest.classify_record(loaded, trust, "host-runner") == ("verified", "ok")
    loaded["records"][0][1] = "0" * 64
    assert attest.classify_record(loaded, trust, "host-runner")[0] == "invalid"


class _Stop(Exception):
    pass


@pytest.fixture
def launch_stub(run_root: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """run_validation up to the snapshot, with no git, storage or bwrap."""
    from infrastructure.experiment_v3 import host_inputs, host_snapshot, storage_guard

    class _Null:
        def __init__(self, *a: object, **k: object) -> None:
            pass

        def __enter__(self) -> None:
            return None

        def __exit__(self, *a: object) -> None:
            return None

        def require(self) -> None:
            return None

    monkeypatch.setattr(host_runner, "ensure_runtime_dirs", lambda: None)
    monkeypatch.setattr(
        host_runner,
        "inspect_worktree",
        lambda task: {"path": run_root, "branch": "task/x", "sha": "1" * 40},
    )
    monkeypatch.setattr(storage_guard, "StorageGuard", _Null)
    monkeypatch.setattr(host_inputs, "InputStore", _Null)
    monkeypatch.setattr(
        host_snapshot, "create", lambda *a, **k: (_ for _ in ()).throw(_Stop())
    )
    monkeypatch.setattr(
        host_runner.subprocess, "run", lambda *a, **k: pytest.fail("launched")
    )
    return run_root


def test_run_validation_writes_signed_inventory_before_snapshot(
    launch_stub: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _mixed(launch_stub)
    key = attest.generate_keypair()
    monkeypatch.setattr(
        attest, "sign_with_service_key", lambda rec, s: attest.sign_record(rec, key, s)
    )
    with pytest.raises(_Stop):
        host_runner.run_validation(TASK, ["true"], 60)
    written = sorted((launch_stub / TASK).glob("RUN-*/archive-inventory.json"))
    assert len(written) == 1
    signed = json.loads(written[0].read_text())
    trust = {"host-runner": {key.key_id: key.public_key.hex()}}
    assert attest.classify_record(signed, trust, "host-runner")[0] == "verified"
    assert signed["run_id"] == written[0].parent.name
    assert signed["total_runs"] == 4  # A, B, C and the pre-existing OWN fixture dir


def test_run_validation_fails_closed_on_inventory_oserror(
    launch_stub: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def boom(*a: object, **k: object) -> dict:
        raise PermissionError("archive unreadable")

    monkeypatch.setattr(host_runner, "archive_inventory", boom)
    with pytest.raises(OSError, match="archive unreadable"):
        host_runner.run_validation(TASK, ["true"], 60)

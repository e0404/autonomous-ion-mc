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
    records = {r: json.dumps({"run_id": r}).encode() + b"\n" for r in (B, A)}
    for run_id, data in records.items():
        (task / run_id).mkdir(parents=True)
        (task / run_id / "record.json").write_bytes(data)
    (task / C).mkdir()  # incomplete: no record.json
    (task / OWN).mkdir()  # the starting run itself
    (task / OWN / "record.json").write_bytes(json.dumps({"run_id": OWN}).encode())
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

    def boom(path: object) -> list[str]:
        raise PermissionError("denied")

    monkeypatch.setattr(host_runner.os, "listdir", boom)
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
    ]
    assert host_runner.inventory_env_args() == [
        "--setenv",
        "IONMC_HOST_ARCHIVE_INVENTORY",
        "/tmp/host/archive-inventory.json",
    ]


def _block(inv: dict) -> dict:
    keys = (
        "schema",
        "total_runs",
        "complete_runs",
        "incomplete_run_ids",
        "digest",
        "records",
    )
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
    # V3-INFRA-010: the fixture's archived records are unsigned; skip verification.
    monkeypatch.setattr(host_runner, "load_archive_trust", lambda: None)
    monkeypatch.setattr(host_runner, "git_text", lambda cwd, *args: "9" * 40)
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


# --- Round 2 (REVIEW-529fcd44) -------------------------------------------------


def test_temp_record_name_is_ignored(run_root: Path) -> None:
    run = run_root / TASK / A
    run.mkdir(parents=True)
    (run / "record.json.tmp-123").write_text(json.dumps({"run_id": A}))
    inv = host_runner.archive_inventory(TASK, OWN)
    assert inv["records"] == [[A, None]] and inv["incomplete_run_ids"] == [A]


@pytest.mark.parametrize(
    "data",
    [b"", b'{"run_id": "RUN-2026', b"[]", json.dumps({"run_id": B}).encode()],
    ids=["empty", "truncated", "not-object", "wrong-run-id"],
)
def test_malformed_record_fails_closed(run_root: Path, data: bytes) -> None:
    (run_root / TASK / A).mkdir(parents=True)
    (run_root / TASK / A / "record.json").write_bytes(data)
    with pytest.raises(ValueError, match="archived record"):
        host_runner.archive_inventory(TASK, OWN)


def test_write_json_is_atomic(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    target = tmp_path / "record.json"

    def fail(*a: object) -> None:
        raise OSError("interrupted")

    monkeypatch.setattr(host_runner.os, "replace", fail)
    with pytest.raises(OSError, match="interrupted"):
        host_runner.write_json(target, {"run_id": A})
    assert list(tmp_path.iterdir()) == []
    monkeypatch.undo()
    host_runner.write_json(target, {"run_id": A})
    assert [p.name for p in tmp_path.iterdir()] == ["record.json"]
    assert json.loads(target.read_text()) == {"run_id": A}


def test_inventory_entries_accepts(run_root: Path) -> None:
    record, entries = _entries(run_root)
    assert hrr.inventory_entries(record) == entries


def _with_pairs(record: dict, pairs: list) -> dict:
    record["archive_inventory"]["records"] = pairs
    return record


@pytest.mark.parametrize(
    ("mutate", "reason"),
    [
        (lambda pairs: [*pairs, pairs[0]], "duplicate"),
        (lambda pairs: [["RUN-x", None], *pairs], "invalid run id"),
        (lambda pairs: [[pairs[0][0], "0" * 64], *pairs[1:]], "digest"),
        (lambda pairs: pairs[1:], "total_runs"),
        (lambda pairs: [[pairs[0][0], "xyz"], *pairs[1:]], "invalid sha256"),
        (lambda pairs: "nope", "no records list"),
    ],
    ids=["duplicate", "bad-id", "digest", "count", "bad-sha", "not-list"],
)
def test_inventory_entries_refuses(
    run_root: Path, mutate: Callable[[list], object], reason: str
) -> None:
    record, _ = _entries(run_root)
    pairs = record["archive_inventory"]["records"]
    _with_pairs(record, mutate(pairs))  # type: ignore[arg-type]
    with pytest.raises(hrr.ArchiveInventoryError, match=reason):
        hrr.inventory_entries(record)


def test_inventory_entries_refuses_missing_block() -> None:
    with pytest.raises(hrr.ArchiveInventoryError, match="no archive_inventory"):
        hrr.inventory_entries({})


def test_check_refuses_set_differing_from_embedded_pairs(run_root: Path) -> None:
    record, entries = _entries(run_root)
    del entries[A]
    # Counts and digest rewritten consistently for the reduced consumer set ...
    record["archive_inventory"].update(
        total_runs=len(entries),
        complete_runs=1,
        digest=hrr.archive_digest(entries),
    )
    # ... but the embedded pairs still name A, so the membership is refused.
    ok, why = hrr.check_archive_inventory(record, entries)
    assert not ok and "embedded records invalid" in why


def test_check_refuses_set_differing_from_unchecked_embedded_pairs(
    run_root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    record, entries = _entries(run_root)
    other = dict(entries)
    monkeypatch.setattr(hrr, "inventory_entries", lambda rec: other)
    other[A] = "0" * 64  # embedded membership differs; consumer set unchanged
    ok, why = hrr.check_archive_inventory(record, entries)
    assert not ok and "differ from the embedded membership" in why and A in why


def test_run_record_embeds_the_signed_file_pairs(
    launch_stub: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from infrastructure.experiment_v3 import host_snapshot

    _mixed(launch_stub)
    key = attest.generate_keypair()
    monkeypatch.setattr(
        attest, "sign_with_service_key", lambda rec, s: attest.sign_record(rec, key, s)
    )

    def snapshot(
        repo: Path, wt: Path, sha: str, br: str, dest: Path, **k: object
    ) -> Path:
        (dest.parent / "input-manifest.json").write_text("{}")
        return dest

    monkeypatch.setattr(host_snapshot, "create", snapshot)
    monkeypatch.setattr(
        host_runner,
        "git_text",
        lambda cwd, *args: "1" * 40 if args[0] == "rev-parse" else "",
    )
    monkeypatch.setattr(host_runner, "build_bwrap_command", lambda *a: ["true"])
    monkeypatch.setattr(host_runner.subprocess, "run", _completed)
    monkeypatch.setattr(host_runner, "publish_outputs", lambda wt, rd: [])
    record = host_runner.run_validation(TASK, ["true"], 60)
    block = record["archive_inventory"]
    inventory = Path(block["path"])
    signed = json.loads(inventory.read_text())
    assert block["records"] == signed["records"] and len(block["records"]) == 4
    assert block["file_sha256"] == hashlib.sha256(inventory.read_bytes()).hexdigest()
    assert block["digest"] == signed["digest"]
    trust = {"host-runner": {key.key_id: key.public_key.hex()}}
    assert attest.classify_record(record, trust, "host-runner")[0] == "verified"
    entries = hrr.inventory_entries(record)
    assert hrr.check_archive_inventory(record, entries) == (True, "ok")
    on_disk = json.loads((inventory.parent / "record.json").read_text())
    assert on_disk == record


def _completed(argv: list[str], **k: object) -> object:
    import subprocess

    return subprocess.CompletedProcess(argv, 0, "", "")


# --- Round 3 (REVIEW-4e8ba88f) -------------------------------------------------


def test_complete_bwrap_command_sets_inventory_env_after_clearenv(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import subprocess

    from infrastructure.experiment_v3 import sandbox_runtime

    worktree = tmp_path / "wt"
    worktree.mkdir()
    git = ["git", "-c", "user.name=t", "-c", "user.email=t@t", "-C", str(worktree)]
    subprocess.run([*git, "init", "-q"], check=True)
    (worktree / "README").write_text("x\n")
    subprocess.run([*git, "add", "README"], check=True)
    subprocess.run([*git, "commit", "-q", "-m", "init"], check=True)
    venv = tmp_path / "venv"
    venv.mkdir()
    monkeypatch.setattr(sandbox_runtime, "require", lambda: "/fake/bwrap")
    monkeypatch.setattr(host_runner, "require_gpu_device", lambda: None)
    monkeypatch.setattr(host_runner, "HOST_VENV", venv)
    monkeypatch.setattr(host_runner, "RUN_ROOT", tmp_path / "share" / "host-runs")
    inventory = tmp_path / "run" / "archive-inventory.json"
    args = host_runner.build_bwrap_command(
        worktree, ["/bin/true"], tmp_path / "run" / "outputs", inventory
    )
    assert args[0] == "/fake/bwrap"
    clear = args.index("--clearenv")
    env = args.index("IONMC_HOST_ARCHIVE_INVENTORY")
    assert clear < env and args[env - 1] == "--setenv"
    assert args[env + 1] == "/tmp/host/archive-inventory.json"
    assert args.count("IONMC_HOST_ARCHIVE_INVENTORY") == 1
    binds = [
        i
        for i in range(len(args) - 2)
        if args[i : i + 3]
        == ["--ro-bind", str(inventory), "/tmp/host/archive-inventory.json"]
    ]
    assert len(binds) == 1
    assert args.index("/tmp/host") > args.index("--tmpfs")
    for key in host_runner.SAFE_ENV:
        position = args.index(key)
        assert args[position - 1] == "--setenv" and position > clear
    assert args[args.index("--") + 1 :] == ["/bin/true"]

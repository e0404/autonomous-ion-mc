"""V3-INFRA-010: server-side campaign closure declared by a signed run record.

A succeeded run may write ``validation/generated/host-closure.json``; the host
runner validates it, embeds it as the record's ``closure`` block and refuses
(with a signed, archived refusal record) every later matching launch. Storage,
snapshot and bwrap are stubbed; nothing is executed in a sandbox.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import threading
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pytest

from infrastructure.experiment_v3 import attest
from infrastructure.host_runner import host_runner
from infrastructure.validation import host_run_records as hrr

TASK = "V3-TEST"
SHA1 = "1" * 40
SHA2 = "2" * 40
RUNNER_SHA = "9" * 40
PREFIX = ["python", "-m", "calib"]
DECL_ARGV = [*PREFIX, "--declare"]


@dataclass
class Env:
    root: Path
    key: Any
    sha: str = SHA1
    returncode: int = 0
    declaration: bytes | None = None
    launches: list[list[str]] = field(default_factory=list)
    outputs: Path | None = None
    stray_run: str | None = None
    declare_for: list[str] | None = None
    on_job: Callable[[list[str]], None] | None = None
    outputs_by_thread: dict[int, Path] = field(default_factory=dict)

    def declare(self, value: object) -> None:
        self.declaration = json.dumps(value).encode()

    @property
    def trust(self) -> dict:
        return {"host-runner": {self.key.key_id: self.key.public_key.hex()}}

    def run(self, argv: list[str], task: str = TASK, **kw: Any) -> dict:
        return host_runner.run_validation(task, argv, 60, **kw)


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Env:
    from infrastructure.experiment_v3 import host_inputs, host_snapshot, storage_guard

    root = tmp_path / "host-runs"
    root.mkdir()
    state = Env(root=root, key=attest.generate_keypair())

    class _Null:
        def __init__(self, *a: object, **k: object) -> None:
            pass

        def __enter__(self) -> None:
            return None

        def __exit__(self, *a: object) -> None:
            return None

        def require(self) -> None:
            return None

    def snapshot(
        repo: Path, wt: Path, sha: str, br: str, dest: Path, **k: object
    ) -> Path:
        (dest.parent / "input-manifest.json").write_text("{}")
        return dest

    def bwrap(snap: Path, argv: list[str], outputs: Path, *a: object) -> list[str]:
        state.outputs = outputs
        state.outputs_by_thread[threading.get_ident()] = outputs
        return ["launch", *argv]

    def fake_run(cmd: list[str], **k: object) -> object:
        state.launches.append(cmd[1:])
        if state.on_job is not None:
            state.on_job(cmd[1:])
        outputs = state.outputs_by_thread[threading.get_ident()]
        if state.stray_run is not None:  # a launch racing the declaring job
            (root / TASK / state.stray_run).mkdir(parents=True)
        if state.declaration is not None and state.declare_for in (None, cmd[1:]):
            target = outputs / "validation" / "generated"
            target.mkdir(parents=True)
            (target / "host-closure.json").write_bytes(state.declaration)
        return subprocess.CompletedProcess(cmd, state.returncode, "", "")

    def git(cwd: Path, *args: str) -> str:
        if args[0] == "rev-parse":
            return RUNNER_SHA if cwd == host_runner.REPO else state.sha
        if args[0] == "branch":
            return "integration"
        return ""

    monkeypatch.setattr(host_runner, "RUN_ROOT", root)
    monkeypatch.setattr(host_runner, "ensure_runtime_dirs", lambda: None)
    monkeypatch.setattr(
        host_runner,
        "inspect_worktree",
        lambda task: {"path": tmp_path, "branch": "task/x", "sha": state.sha},
    )
    monkeypatch.setattr(storage_guard, "StorageGuard", _Null)
    monkeypatch.setattr(host_inputs, "InputStore", _Null)
    monkeypatch.setattr(host_snapshot, "create", snapshot)
    monkeypatch.setattr(host_runner, "git_text", git)
    monkeypatch.setattr(host_runner, "build_bwrap_command", bwrap)
    monkeypatch.setattr(host_runner, "publish_outputs", lambda wt, rd: [])
    monkeypatch.setattr(host_runner.subprocess, "run", fake_run)
    monkeypatch.setattr(host_runner, "load_archive_trust", lambda: state.trust)
    monkeypatch.setattr(
        attest,
        "sign_with_service_key",
        lambda rec, signer: attest.sign_record(rec, state.key, signer),
    )
    return state


RUN = "RUN-20261221T160000Z-abcdef01"


def _block(**over: object) -> dict:
    block: dict[str, object] = {
        "schema": "ionmc-host-closure-1",
        "task_id": TASK,
        "argv_prefixes": [PREFIX],
        "shas": [],
        "reason": "r",
        "declared_by": RUN,
        "file_sha256": "a" * 64,
    }
    block.update(over)
    return block


def _declaration(**over: object) -> dict:
    value: dict[str, object] = {
        "schema": "ionmc-host-closure-1",
        "task_id": TASK,
        "argv_prefixes": [PREFIX],
        "shas": [],
        "reason": "campaign sealed",
    }
    value.update(over)
    return value


def _close(env: Env, **over: object) -> dict:
    env.declare(_declaration(**over))
    record = env.run(DECL_ARGV)
    env.declaration = None
    env.launches.clear()
    assert record["succeeded"] is True and record["closure"] is not None
    return record


# --- declaration ------------------------------------------------------------------


def test_valid_declaration_is_embedded_on_success(env: Env) -> None:
    env.declare(_declaration(shas=[SHA1]))
    record = env.run(DECL_ARGV)
    data = env.declaration
    assert record["succeeded"] is True and record["closure_error"] is None
    assert record["closure"] == {
        "schema": "ionmc-host-closure-1",
        "task_id": TASK,
        "argv_prefixes": [PREFIX],
        "shas": [SHA1],
        "reason": "campaign sealed",
        "declared_by": record["run_id"],
        "file_sha256": hashlib.sha256(data or b"").hexdigest(),
    }
    _provenance(record)
    assert attest.classify_record(record, env.trust, "host-runner")[0] == "verified"
    on_disk = json.loads((Path(record["run_directory"]) / "record.json").read_text())
    assert on_disk == record


def test_run_without_declaration_has_null_closure(env: Env) -> None:
    record = env.run(["true"])
    assert record["succeeded"] is True
    assert record["closure"] is None and record["closure_error"] is None
    _provenance(record)


def _provenance(record: dict) -> None:
    assert record["launched"] is True
    assert record["runner_checkout_sha"] == RUNNER_SHA
    assert record["runner_checkout_dirty"] is False
    runner = Path(host_runner.__file__).read_bytes()
    assert record["runner_sha256"] == hashlib.sha256(runner).hexdigest()


@pytest.mark.parametrize(
    ("data", "why"),
    [
        (b"{not json", "not valid JSON"),
        (b"[]", "not a JSON object"),
        (json.dumps(_declaration(schema="x")).encode(), "schema"),
        (json.dumps(_declaration(task_id="OTHER")).encode(), "task_id"),
        (json.dumps(_declaration(argv_prefixes=[])).encode(), "non-empty list"),
        (json.dumps(_declaration(argv_prefixes=[[]])).encode(), "at least 2"),
        (json.dumps(_declaration(argv_prefixes=[["python"]])).encode(), "at least 2"),
        (
            json.dumps(_declaration(argv_prefixes=[["python", 1]])).encode(),
            "at least 2",
        ),
        (
            json.dumps(_declaration(argv_prefixes=[["python", "-m", "zzz"]])).encode(),
            "prefix of the declaring run's argv",
        ),
        (
            json.dumps(_declaration(argv_prefixes=[PREFIX, ["python", "-x"]])).encode(),
            "prefix of the declaring run's argv",
        ),
        (json.dumps(_declaration(argv_prefixes="a")).encode(), "non-empty list"),
        (json.dumps(_declaration(shas=["A" * 40])).encode(), "40-hex"),
        (json.dumps(_declaration(shas=["1" * 39])).encode(), "40-hex"),
        (json.dumps(_declaration(shas="")).encode(), "40-hex"),
        (json.dumps(_declaration(reason="x" * 501)).encode(), "reason"),
        (json.dumps(_declaration(reason=3)).encode(), "reason"),
        (json.dumps({**_declaration(), "extra": 1}).encode(), "keys"),
        (b" " * 70000, "exceeds"),
    ],
)
def test_invalid_declaration_fails_closed(env: Env, data: bytes, why: str) -> None:
    env.declaration = data
    record = env.run(DECL_ARGV)
    assert record["succeeded"] is False and record["closure"] is None
    assert why in record["closure_error"]
    assert "{not json" not in record["closure_error"]
    env.declaration = None
    again = env.run(PREFIX)  # no closure took effect
    assert again["launched"] is True


def test_failed_run_declaration_is_ignored(env: Env) -> None:
    env.declare(_declaration())
    env.returncode = 3
    record = env.run(DECL_ARGV)
    assert record["succeeded"] is False
    assert record["closure"] is None and record["closure_error"] is None
    env.returncode = 0
    env.declaration = None
    assert env.run(PREFIX)["launched"] is True


def test_failed_run_with_invalid_declaration_has_no_error(env: Env) -> None:
    env.declaration = b"{bad"
    env.returncode = 1
    record = env.run(DECL_ARGV)
    assert record["closure"] is None and record["closure_error"] is None


# --- enforcement ------------------------------------------------------------------


def test_refusal_by_exact_prefix(env: Env) -> None:
    closing = _close(env)
    refused = env.run([*PREFIX, "--n", "5"])
    assert refused["launched"] is False and refused["succeeded"] is False
    assert refused["refused_by_closure"] == {
        "declared_by": closing["run_id"],
        "closure_file_sha256": closing["closure"]["file_sha256"],
        "matched_prefix": PREFIX,
        "reason": "campaign sealed",
        "registry_entry_sha256": closing["closure_registry_entry"]["sha256"],
    }
    assert env.launches == []
    exact = env.run(PREFIX)  # the prefix itself is matched too
    assert exact["launched"] is False
    for argv in (
        ["python", "-m", "calibx"],
        ["python", "-m"],
        ["python"],
        ["x", *PREFIX],
    ):
        assert env.run(argv)["launched"] is True


def test_refusal_by_sha_set(env: Env) -> None:
    _close(env, shas=[SHA1, SHA2])
    assert env.run(PREFIX)["launched"] is False
    env.sha = SHA2
    assert env.run(PREFIX)["launched"] is False
    env.sha = "3" * 40
    assert env.run(PREFIX)["launched"] is True


def test_empty_sha_set_closes_every_sha(env: Env) -> None:
    _close(env, shas=[])
    for sha in (SHA1, SHA2, "3" * 40):
        env.sha = sha
        assert env.run(PREFIX)["launched"] is False


def test_other_task_is_not_closed(env: Env) -> None:
    _close(env)
    assert env.run(PREFIX, task="V3-OTHER")["launched"] is True


def test_closure_of_another_task_id_does_not_match() -> None:
    closure = _block()
    assert hrr.closure_matches(closure, TASK.lower(), PREFIX, SHA1)
    assert not hrr.closure_matches(
        {**closure, "task_id": "V3-OTHER"}, TASK, PREFIX, SHA1
    )
    assert not hrr.closure_matches(closure, "V3-OTHER", PREFIX, SHA1)


def test_refusal_record_is_signed_archived_and_inventoried(
    env: Env, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _close(env)
    refused = env.run(PREFIX)
    expected = {
        "schema_version",
        "run_id",
        "task_id",
        "worktree",
        "branch",
        "sha",
        "argv",
        "requested_at",
        "timeout_seconds",
        "output_manifest_sha256",
        "runner_checkout_dirty",
        "runner_sha256",
        "refused_by_closure",
        "succeeded",
        "exit_code",
        "timed_out",
        "launched",
        "runner_checkout_sha",
        "run_directory",
        "archive_inventory",
        "attestation",
    }
    assert set(refused) == expected
    assert (refused["exit_code"], refused["timed_out"]) == (None, False)
    assert refused["runner_checkout_sha"] == RUNNER_SHA
    assert refused["runner_checkout_dirty"] is False
    assert (
        refused["output_manifest_sha256"] is None and refused["timeout_seconds"] == 60
    )
    assert "duration_seconds" not in refused
    run_dir = Path(refused["run_directory"])
    request = json.loads((run_dir / "request.json").read_text())
    assert request["argv"] == PREFIX and request["timeout_seconds"] == 60
    assert json.loads((run_dir / "result.json").read_text()) == refused
    assert refused["task_id"] == TASK and refused["argv"] == PREFIX
    assert attest.classify_record(refused, env.trust, "host-runner")[0] == "verified"
    assert hrr.is_refusal(refused)
    record_path = Path(refused["run_directory"]) / "record.json"
    assert json.loads(record_path.read_text()) == refused
    assert hrr.inventory_entries(refused)  # the block is consistent (the closing run)
    assert env.launches == []
    # The next launch's inventory lists the refusal record by its bytes.
    nxt = env.run(["true"])
    entries = hrr.inventory_entries(nxt)
    assert (
        entries[refused["run_id"]]
        == hashlib.sha256(record_path.read_bytes()).hexdigest()
    )
    # main() exits 1 and prints the refusal.
    monkeypatch.setattr("sys.argv", ["host_runner", "--task-id", TASK, "--", *PREFIX])
    assert host_runner.main() == 1
    assert '"launched": false' in capsys.readouterr().out
    assert env.launches == [["true"]]


def _closing_record_path(env: Env) -> Path:
    return Path(_close(env)["run_directory"]) / "record.json"


def test_altered_closure_record_blocks_launches(env: Env) -> None:
    path = _closing_record_path(env)
    tampered = json.loads(path.read_text())
    tampered["exit_code"] = 7
    path.write_text(json.dumps(tampered))
    with pytest.raises(
        RuntimeError,
        match=r"archived record RUN-.* is not verified: .*; launch refused "
        r"\(fail closed\)",
    ):
        env.run(["true"])
    assert env.launches == []
    assert len(list((env.root / TASK).iterdir())) == 1  # no run dir was created


def test_unsigned_closure_record_blocks_launches(env: Env) -> None:
    path = _closing_record_path(env)
    unsigned = json.loads(path.read_text())
    del unsigned["attestation"]
    path.write_text(json.dumps(unsigned))
    with pytest.raises(
        RuntimeError, match="is not verified: record has no attestation"
    ):
        env.run(["true"])


def test_missing_trust_file_blocks_when_a_closure_exists(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    _close(env)
    monkeypatch.setattr(host_runner, "load_archive_trust", lambda: None)
    with pytest.raises(RuntimeError, match="trusted-keys file unavailable"):
        env.run(["true"])


def _registry_dir(env: Env) -> Path:
    return env.root.parent / "host-closures" / TASK


def _entry_path(env: Env, record: dict) -> Path:
    return _registry_dir(env) / f"{record['run_id']}.json"


def test_legacy_unsigned_records_without_closure_never_block(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    for name in ("RUN-20260101T000000Z-aaaaaaaa", "RUN-29990101T000000Z-bbbbbbbb"):
        legacy = env.root / TASK / name
        legacy.mkdir(parents=True)
        (legacy / "record.json").write_text(json.dumps({"run_id": name}))
    monkeypatch.setattr(host_runner, "load_archive_trust", lambda: None)
    assert env.run(["true"])["launched"] is True  # empty registry needs no trust


def test_archive_record_with_closure_but_no_registry_entry_fails_closed(
    env: Env,
) -> None:
    legacy = env.root / TASK / "RUN-20260101T000000Z-aaaaaaaa"
    legacy.mkdir(parents=True)
    unsigned = {"run_id": legacy.name, "succeeded": True, "closure": _block()}
    (legacy / "record.json").write_text(json.dumps(unsigned))
    with pytest.raises(
        RuntimeError, match="is not verified: record has no attestation"
    ):
        env.run(["true"])
    signed = attest.sign_record(unsigned, env.key, "host-runner")
    (legacy / "record.json").write_text(json.dumps(signed))
    with pytest.raises(
        RuntimeError,
        match=f"archived closure record {legacy.name} has no matching registry entry",
    ):
        env.run(["true"])


def test_registry_entry_is_signed_and_written_before_the_record(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: dict[str, object] = {}
    real = host_runner.write_json

    def spy(path: Path, value: dict) -> None:
        if path.name == "record.json":
            seen["entry_existed"] = any(_registry_dir(env).glob("RUN-*.json"))
        real(path, value)

    monkeypatch.setattr(host_runner, "write_json", spy)
    record = _close(env)
    assert seen["entry_existed"] is True
    path = _entry_path(env, record)
    entry = json.loads(path.read_text())
    assert attest.classify_record(entry, env.trust, "host-runner")[0] == "verified"
    assert entry["schema"] == "ionmc-host-closure-registry-1"
    assert (entry["task_id"], entry["run_id"]) == (TASK, record["run_id"])
    assert entry["closure"] == record["closure"] and entry["recorded_at"]
    assert record["closure_registry_entry"] == {
        "path": str(path),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "status": "published",
    }
    assert hrr.check_registry_entry(entry, task_id=TASK, run_id=record["run_id"]) == (
        True,
        "ok",
    )


def test_registry_write_failure_fails_closed_without_any_closure(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    def boom(*a: object, **k: object) -> None:
        raise PermissionError("denied")

    real = host_runner.write_closure_registry_entry
    monkeypatch.setattr(host_runner, "write_closure_registry_entry", boom)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    assert record["succeeded"] is False and record["closure"] is None
    assert record["closure_error"] == (
        "closure registry write failed before publication: PermissionError"
    )
    assert record["closure_registry_warning"] is None
    assert record["closure_registry_entry"] is None
    monkeypatch.setattr(host_runner, "write_closure_registry_entry", real)
    env.declaration = None
    assert env.run(PREFIX)["launched"] is True  # nothing was closed


def test_post_publication_fsync_failure_keeps_the_closure_in_effect(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    real = host_runner.fsync_directory

    def fail(directory: Path) -> None:
        if directory.parent.name == "host-closures" and list(
            directory.glob("RUN-*.json")
        ):
            raise OSError("fsync failed")
        real(directory)

    monkeypatch.setattr(host_runner, "fsync_directory", fail)
    # file_sha256 must not be needed for the entry hash (exact in-memory bytes).
    real_sha = host_runner.file_sha256

    def no_registry_hashing(path: Path) -> str:
        assert "host-closures" not in str(path)
        return real_sha(path)

    monkeypatch.setattr(host_runner, "file_sha256", no_registry_hashing)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    assert record["succeeded"] is True and record["closure_error"] is None
    assert record["closure"] is not None
    assert record["closure_registry_warning"] == (
        "registry entry published; post-publication step failed: OSError"
    )
    path = Path(record["closure_registry_entry"]["path"])
    assert (
        record["closure_registry_entry"]["sha256"]
        == hashlib.sha256(path.read_bytes()).hexdigest()
    )
    entry = json.loads(path.read_text())
    assert attest.classify_record(entry, env.trust, "host-runner")[0] == "verified"
    assert entry["closure"] == record["closure"]
    env.declaration = None
    assert env.run(PREFIX)["launched"] is False


def _indeterminate(
    env: Env, monkeypatch: pytest.MonkeyPatch, *, really_published: bool
) -> tuple[dict, Callable[[], None]]:
    real_replace = host_runner.os.replace
    real_read = Path.read_bytes

    def replace(src: object, dst: object) -> None:
        if "host-closures" in str(dst):
            if really_published:
                real_replace(src, dst)  # type: ignore[arg-type]
            raise OSError("replace raised")
        real_replace(src, dst)  # type: ignore[arg-type]

    def read_bytes(self: Path) -> bytes:
        if "host-closures" in str(self):
            raise PermissionError("read raised")
        return real_read(self)

    monkeypatch.setattr(host_runner.os, "replace", replace)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)

    def restore() -> None:
        monkeypatch.setattr(host_runner.os, "replace", real_replace)
        monkeypatch.setattr(Path, "read_bytes", real_read)

    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    restore()
    env.declaration = None
    return record, restore


@pytest.mark.parametrize("really_published", [True, False])
def test_indeterminate_publication_is_modelled_explicitly(
    env: Env, monkeypatch: pytest.MonkeyPatch, really_published: bool
) -> None:
    record, _ = _indeterminate(env, monkeypatch, really_published=really_published)
    assert record["succeeded"] is False and record["closure_error"] is None
    assert record["closure"] is not None  # a possibly live closure stays visible
    assert record["closure_registry_entry"]["status"] == "indeterminate"
    assert record["closure_registry_warning"] == (
        "registry publication indeterminate: os.replace raised OSError; "
        "verification read raised PermissionError"
    )
    assert attest.classify_record(record, env.trust, "host-runner")[0] == "verified"
    entries = list(_registry_dir(env).glob("*"))
    assert [e.name for e in entries] == (
        [f"{record['run_id']}.json"] if really_published else []
    )  # no stale temp file either way
    later = env.run(PREFIX)
    assert later["launched"] is (not really_published)
    if really_published:
        assert later["refused_by_closure"]["declared_by"] == record["run_id"]


@pytest.mark.parametrize("really_published", [True, False])
def test_replace_raise_with_file_not_found_read_is_indeterminate(
    env: Env, monkeypatch: pytest.MonkeyPatch, really_published: bool
) -> None:
    real_replace = host_runner.os.replace
    real_read = Path.read_bytes

    def replace(src: object, dst: object) -> None:
        if "host-closures" in str(dst):
            if really_published:
                real_replace(src, dst)  # type: ignore[arg-type]
            raise OSError("replace raised")
        real_replace(src, dst)  # type: ignore[arg-type]

    def read_bytes(self: Path) -> bytes:
        if "host-closures" in str(self):
            raise FileNotFoundError("vanished")
        return real_read(self)

    monkeypatch.setattr(host_runner.os, "replace", replace)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    monkeypatch.setattr(host_runner.os, "replace", real_replace)
    monkeypatch.setattr(Path, "read_bytes", real_read)
    assert record["succeeded"] is False and record["closure"] is not None
    assert record["closure_error"] is None
    assert record["closure_registry_entry"]["status"] == "indeterminate"
    assert record["closure_registry_warning"] == (
        "registry publication indeterminate: os.replace raised OSError; "
        "verification read raised FileNotFoundError"
    )
    env.declaration = None
    later = env.run(PREFIX)
    assert later["launched"] is (not really_published)
    assert not list(_registry_dir(env).glob("*.tmp-*"))


def test_failure_before_os_replace_is_pre_publication(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    real = host_runner.os.fsync

    def fsync(fd: int) -> None:
        target = os.readlink(f"/proc/self/fd/{fd}")
        if ".tmp-" in target and "host-closures" in target:
            raise OSError("fsync of temp failed")
        real(fd)

    monkeypatch.setattr(host_runner.os, "fsync", fsync)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    monkeypatch.setattr(host_runner.os, "fsync", real)
    assert record["closure"] is None and record["closure_registry_entry"] is None
    assert record["closure_error"] == (
        "closure registry write failed before publication: OSError"
    )
    assert not list(_registry_dir(env).glob("*"))


def test_destination_with_other_bytes_is_a_path_collision(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    real = host_runner.os.replace
    holder: dict[str, str] = {}

    def replace(src: object, dst: object) -> None:
        if "host-closures" in str(dst):
            Path(str(dst)).write_text("other bytes")
            holder["dst"] = str(dst)
            raise OSError("replace raised")
        real(src, dst)  # type: ignore[arg-type]

    monkeypatch.setattr(host_runner.os, "replace", replace)
    env.declare(_declaration())
    with pytest.raises(RuntimeError, match="registry entry path collision"):
        env.run(DECL_ARGV)


def test_clean_publication_has_no_warning(env: Env) -> None:
    assert _close(env)["closure_registry_warning"] is None
    assert env.run(["true"])["closure_registry_warning"] is None


def test_os_replace_raising_after_publication_is_treated_as_published(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    real = host_runner.os.replace

    def replace_then_raise(src: object, dst: object) -> None:
        real(src, dst)  # type: ignore[arg-type]
        if str(dst).endswith(".json") and "host-closures" in str(dst):
            raise OSError("ambiguous")

    monkeypatch.setattr(host_runner.os, "replace", replace_then_raise)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    assert record["succeeded"] is True and record["closure"] is not None
    assert record["closure_registry_entry"] is not None
    env.declaration = None
    assert env.run(PREFIX)["launched"] is False


def test_refusal_carries_the_registry_entry_sha(env: Env) -> None:
    closing = _close(env)
    refused = env.run(PREFIX)
    assert (
        refused["refused_by_closure"]["registry_entry_sha256"]
        == (closing["closure_registry_entry"]["sha256"])
    )
    assert refused["refused_by_closure"]["declared_by"] == closing["run_id"]


@pytest.mark.parametrize("how", ["rename", "rewrite", "delete"])
def test_closure_survives_changes_to_the_declaring_run_directory(
    env: Env, how: str
) -> None:
    import shutil

    closing = _close(env)
    run_dir = Path(closing["run_directory"])
    if how == "rename":
        run_dir.rename(run_dir.parent / "RUN-20200101T000000Z-aaaaaaaa")
    elif how == "rewrite":
        (run_dir / "record.json").write_text(
            json.dumps({"run_id": run_dir.name, "succeeded": True})
        )
    else:
        shutil.rmtree(run_dir)
    if how == "rename":
        # the renamed record's run_id no longer matches its directory: fail closed
        with pytest.raises(ValueError, match="run_id does not match"):
            env.run(PREFIX)
    else:
        refused = env.run(PREFIX)
        assert refused["launched"] is False
        assert refused["refused_by_closure"]["declared_by"] == closing["run_id"]
    assert env.launches == []


def test_rename_with_rewritten_record_is_still_refused_by_the_registry(
    env: Env,
) -> None:
    closing = _close(env)
    run_dir = Path(closing["run_directory"])
    old = "RUN-20200101T000000Z-aaaaaaaa"
    renamed = run_dir.parent / old
    run_dir.rename(renamed)
    (renamed / "record.json").write_text(json.dumps({"run_id": old}))
    refused = env.run(PREFIX)
    assert refused["launched"] is False
    assert refused["refused_by_closure"]["declared_by"] == closing["run_id"]


@pytest.mark.parametrize(
    "tamper",
    [
        lambda r: r.update(closure=None),
        lambda r: r.pop("closure"),
        lambda r: r.pop("attestation"),
        lambda r: r.update(launched=False),
    ],
    ids=["null-closure", "remove-closure", "remove-attestation", "alter"],
)
def test_archive_record_downgrade_is_still_refused(
    env: Env, tamper: Callable[[dict], object]
) -> None:
    closing = _close(env)
    path = Path(closing["run_directory"]) / "record.json"
    record = json.loads(path.read_text())
    tamper(record)
    path.write_text(json.dumps(record))
    refused = env.run(PREFIX)  # the registry is authoritative
    assert refused["launched"] is False
    assert refused["refused_by_closure"]["declared_by"] == closing["run_id"]


def test_archive_closure_mismatching_the_registry_fails_closed(env: Env) -> None:
    closing = _close(env)
    path = Path(closing["run_directory"]) / "record.json"
    record = json.loads(path.read_text())
    record["closure"]["reason"] = "other"
    record.pop("attestation")
    path.write_text(json.dumps(attest.sign_record(record, env.key, "host-runner")))
    with pytest.raises(RuntimeError, match="has no matching registry entry"):
        env.run(["true"])


@pytest.mark.parametrize(
    "tamper",
    [
        lambda e: e.update(recorded_at="x"),
        lambda e: e.pop("attestation"),
        lambda e: e["closure"].update(reason="other"),
    ],
    ids=["altered", "unsigned", "closure-altered"],
)
def test_tampered_registry_entry_refuses_launches(
    env: Env, tamper: Callable[[dict], object]
) -> None:
    closing = _close(env)
    path = _entry_path(env, closing)
    entry = json.loads(path.read_text())
    tamper(entry)
    path.write_text(json.dumps(entry))
    for argv in (PREFIX, ["true"]):
        with pytest.raises(
            RuntimeError,
            match=rf"closure registry entry {closing['run_id']}\.json is not "
            r"verified: .*; launch refused \(fail closed\)",
        ):
            env.run(argv)
    assert env.launches == []


def _resign_entry(env: Env, path: Path, **over: object) -> None:
    entry = json.loads(path.read_text())
    entry.pop("attestation")
    entry.update(over)
    path.write_text(json.dumps(attest.sign_record(entry, env.key, "host-runner")))


@pytest.mark.parametrize(
    "over",
    [
        {"schema": "x"},
        {"task_id": "V3-OTHER"},
        {"run_id": "RUN-20261221T160000Z-abcdef01"},
        {"closure": "nope"},
    ],
)
def test_registry_entry_with_wrong_content_refuses(env: Env, over: dict) -> None:
    closing = _close(env)
    _resign_entry(env, _entry_path(env, closing), **over)
    with pytest.raises(RuntimeError, match="closure registry entry .* is not verified"):
        env.run(["true"])


def test_registry_entry_with_wrong_file_name_refuses(env: Env) -> None:
    closing = _close(env)
    path = _entry_path(env, closing)
    path.rename(path.with_name("RUN-20261221T160000Z-abcdef01.json"))
    with pytest.raises(
        RuntimeError, match="closure registry entry RUN-.* is not verified"
    ):
        env.run(["true"])


def test_registry_entry_without_trust_file_refuses(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    _close(env)
    monkeypatch.setattr(host_runner, "load_archive_trust", lambda: None)
    with pytest.raises(RuntimeError, match="trusted-keys file unavailable"):
        env.run(["true"])


def test_registry_is_per_task(env: Env) -> None:
    _close(env)
    assert env.run(PREFIX, task="V3-OTHER")["launched"] is True


def test_registry_entry_schema_helper_refusals() -> None:
    entry = {
        "schema": hrr.CLOSURE_REGISTRY_SCHEMA,
        "task_id": TASK,
        "run_id": RUN,
        "closure": _block(),
        "recorded_at": "t",
    }
    assert hrr.check_registry_entry(entry, task_id=TASK, run_id=RUN)[0]
    for over, why in (
        ({"schema": "x"}, "schema"),
        ({"task_id": "O"}, "task_id"),
        ({"run_id": "R"}, "run_id"),
        ({"recorded_at": 1}, "recorded_at"),
        ({"closure": _block(shas=["x"])}, "invalid"),
    ):
        ok, reason = hrr.check_registry_entry(
            {**entry, **over}, task_id=TASK, run_id=RUN
        )
        assert not ok and why in reason
    assert not hrr.check_registry_entry("x", task_id=TASK, run_id=RUN)[0]


def test_registry_dir_is_created_with_mode_0700(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(host_runner, "RUN_ROOT", tmp_path / "share" / "host-runs")
    monkeypatch.setattr(host_runner, "CACHE_ROOT", tmp_path / "cache")
    host_runner.ensure_runtime_dirs()
    registry = tmp_path / "share" / "host-closures"
    assert registry == host_runner.closure_registry_root()
    assert registry.stat().st_mode & 0o777 == 0o700


# --- validate_closure_block ------------------------------------------------------


def test_validator_accepts_a_valid_block() -> None:
    assert hrr.validate_closure_block(_block()) == []
    assert hrr.validate_closure_block(_block(), task_id="v3-test", run_id=RUN) == []
    assert hrr.validate_closure_block(_block(shas=["a" * 40, "b" * 40])) == []


@pytest.mark.parametrize(
    ("over", "why"),
    [
        ({"schema": "other"}, "schema"),
        ({"task_id": ""}, "task_id"),
        ({"task_id": 3}, "task_id"),
        ({"argv_prefixes": []}, "non-empty list"),
        ({"argv_prefixes": "ab"}, "non-empty list"),
        ({"argv_prefixes": [[]]}, "at least 2"),
        ({"argv_prefixes": [["python"]]}, "at least 2"),
        ({"argv_prefixes": [["python", ""]]}, "non-empty strings"),
        ({"argv_prefixes": [["python", 1]]}, "non-empty strings"),
        ({"argv_prefixes": ["python"]}, "at least 2"),
        ({"shas": "x"}, "40-hex"),
        ({"shas": ["A" * 40]}, "40-hex"),
        ({"shas": ["1" * 39]}, "40-hex"),
        ({"shas": [1]}, "40-hex"),
        ({"shas": ["1" * 40, "1" * 40]}, "duplicates"),
        ({"reason": "x" * 501}, "reason"),
        ({"reason": None}, "reason"),
        ({"declared_by": "RUN-x"}, "declared_by"),
        ({"declared_by": None}, "declared_by"),
        ({"file_sha256": "a" * 63}, "file_sha256"),
        ({"file_sha256": "A" * 64}, "file_sha256"),
        ({"file_sha256": 1}, "file_sha256"),
    ],
)
def test_validator_refuses_each_constraint(over: dict, why: str) -> None:
    problems = hrr.validate_closure_block(_block(**over))
    assert problems and any(why in p for p in problems)
    # check_closure and closure_matches refuse the same block.
    record = {
        "succeeded": True,
        "task_id": TASK,
        "run_id": RUN,
        "closure": _block(**over),
    }
    ok, reason = hrr.check_closure(
        record, task_id=TASK, argv_prefixes=[PREFIX], shas=[]
    )
    assert not ok and reason
    assert not hrr.closure_matches(_block(**over), TASK, PREFIX, SHA1)


def test_validator_refuses_wrong_keys_and_types() -> None:
    assert hrr.validate_closure_block("x") == ["closure block is not an object"]
    block = _block()
    del block["reason"]
    assert "keys" in hrr.validate_closure_block(block)[0]
    assert "keys" in hrr.validate_closure_block({**_block(), "extra": 1})[0]
    assert "task_id" in " ".join(hrr.validate_closure_block(_block(), task_id="OTHER"))
    assert "declared_by" in " ".join(
        hrr.validate_closure_block(_block(), run_id="RUN-20261221T160000Z-00000000")
    )


def test_runner_declaration_uses_the_shared_field_rules(tmp_path: Path) -> None:
    outputs = tmp_path / "outputs"
    (outputs / "validation" / "generated").mkdir(parents=True)
    path = outputs / "validation" / "generated" / "host-closure.json"
    for over, expect in (
        ({"shas": ["1" * 40, "1" * 40]}, "duplicates"),
        ({"argv_prefixes": [["python", ""]]}, "non-empty strings"),
    ):
        path.write_text(json.dumps(_declaration(**over)))
        closure, error = host_runner.read_closure_declaration(outputs, TASK, DECL_ARGV)
        assert closure is None and error is not None and expect in error


def test_record_of_another_task_in_the_directory_refuses(env: Env) -> None:
    other = env.root / TASK / "RUN-20260101T000000Z-bbbbbbbb"
    other.mkdir(parents=True)
    (other / "record.json").write_text(
        json.dumps({"run_id": other.name, "task_id": "V3-OTHER"})
    )
    with pytest.raises(ValueError, match="task_id does not match"):
        env.run(["true"])


def test_declaring_job_window_is_covered_by_a_later_refusal_probe(env: Env) -> None:
    """A run directory created while the declaring job executes is not in the
    declaring run's inventory, but is in the inventory of a later refused launch."""
    stray = "RUN-20261221T000000Z-dddddddd"
    env.stray_run = stray
    env.declare(_declaration())
    closing = env.run(DECL_ARGV)
    assert closing["succeeded"] is True
    assert stray not in hrr.inventory_entries(closing)
    env.stray_run = None
    env.declaration = None
    probe = env.run(DECL_ARGV)
    assert hrr.is_refusal(probe)
    entries = hrr.inventory_entries(probe)
    assert entries[stray] is None  # incomplete: no record
    assert closing["run_id"] in entries


def test_worktree_copy_of_the_declaration_is_ignored(env: Env, tmp_path: Path) -> None:
    copy = tmp_path / "validation" / "generated"
    copy.mkdir(parents=True)
    (copy / "host-closure.json").write_text(json.dumps(_declaration()))
    record = env.run(DECL_ARGV)
    assert record["closure"] is None and record["closure_error"] is None
    assert env.run(PREFIX)["launched"] is True


def test_declaration_symlink_and_hard_link_are_refused(tmp_path: Path) -> None:
    target = tmp_path / "secret.txt"
    target.write_text("TOPSECRET")
    outputs = tmp_path / "outputs"
    generated = outputs / "validation" / "generated"
    generated.mkdir(parents=True)
    path = generated / "host-closure.json"
    path.symlink_to(target)
    closure, error = host_runner.read_closure_declaration(outputs, TASK, DECL_ARGV)
    assert closure is None and error is not None and "TOPSECRET" not in error
    path.unlink()
    good = json.dumps(_declaration())
    target.write_text(good)
    path.hardlink_to(target)
    closure, error = host_runner.read_closure_declaration(outputs, TASK, DECL_ARGV)
    assert closure is None and error is not None and "hard links" in error
    path.unlink()
    path.write_text(good)
    closure, error = host_runner.read_closure_declaration(outputs, TASK, DECL_ARGV)
    assert error is None and closure is not None and closure["task_id"] == TASK
    closure, error = host_runner.read_closure_declaration(
        outputs, TASK, DECL_ARGV, release=True
    )
    assert closure is None and error == (
        "closure declarations are not accepted for release validation"
    )


def test_failed_closing_record_does_not_close_even_if_tampered_field_added(
    env: Env,
) -> None:
    env.returncode = 1
    env.declare(_declaration())
    env.run(DECL_ARGV)
    env.returncode = 0
    env.declaration = None
    assert env.run(PREFIX)["launched"] is True


def test_release_root_refuses_declarations_but_enforces(
    env: Env, tmp_path: Path
) -> None:
    release = tmp_path / "release"
    release.mkdir()
    (release / ".ionmc-condition.json").write_text(
        json.dumps(
            {"experiment_id": "experiment-v3", "integration_branch": "integration"}
        )
    )
    env.declare(_declaration())
    declared = env.run(DECL_ARGV, release_root=release)
    assert declared["succeeded"] is False and declared["closure"] is None
    assert declared["closure_error"] == (
        "closure declarations are not accepted for release validation"
    )
    env.declaration = None
    assert env.run(PREFIX)["launched"] is True  # nothing took effect
    closing = _close(env)  # a normal-path closure of the same task
    env.launches.clear()
    refused = env.run(PREFIX, release_root=release)
    assert refused["launched"] is False and env.launches == []
    assert refused["refused_by_closure"]["declared_by"] == closing["run_id"]
    assert refused["worktree"] == str(release)


def test_run_pattern_listing_ignores_incomplete_and_foreign_names(env: Env) -> None:
    (env.root / TASK / "RUN-20260101T000000Z-aaaaaaaa").mkdir(parents=True)
    (env.root / TASK / "notes").mkdir()
    assert env.run(["true"])["launched"] is True


# --- verifier helpers -------------------------------------------------------------


def test_verifier_helpers_accept_and_refuse(env: Env) -> None:
    record = _close(env, shas=[SHA2, SHA1])
    assert hrr.closure_block(record) == record["closure"]
    assert hrr.check_closure(
        record, task_id=TASK, argv_prefixes=[PREFIX], shas=[SHA1, SHA2]
    ) == (True, "ok")
    assert record["closure"]["task_id"] == TASK
    wrong_task = {**record, "closure": {**record["closure"], "task_id": "V3-OTHER"}}
    assert (
        "closure task_id"
        in hrr.check_closure(
            wrong_task, task_id=TASK, argv_prefixes=[PREFIX], shas=[SHA1, SHA2]
        )[1]
    )
    block = record["closure"]
    assert hrr.closure_matches({**block, "task_id": TASK}, TASK, [*PREFIX, "x"], SHA1)
    assert not hrr.closure_matches({**block, "task_id": TASK}, TASK, PREFIX, "3" * 40)
    assert not hrr.is_refusal(record)

    def refused(**kw: Any) -> str:
        ok, why = hrr.check_closure(
            record,
            **{"task_id": TASK, "argv_prefixes": [PREFIX], "shas": [SHA1, SHA2], **kw},
        )
        assert not ok
        return why

    assert "argv_prefixes" in refused(argv_prefixes=[["python"]])
    assert "shas" in refused(shas=[])
    assert "task_id" in refused(task_id="OTHER")
    failed = {**record, "succeeded": False}
    assert hrr.closure_block(failed) is None
    assert (
        "did not succeed"
        in hrr.check_closure(
            failed, task_id=TASK, argv_prefixes=[PREFIX], shas=[SHA1, SHA2]
        )[1]
    )
    assert (
        "no closure"
        in hrr.check_closure(
            {**record, "closure": None},
            task_id=TASK,
            argv_prefixes=[PREFIX],
            shas=[SHA1, SHA2],
        )[1]
    )
    bad_schema = {**record, "closure": {**block, "schema": "x"}}
    assert (
        "schema"
        in hrr.check_closure(
            bad_schema, task_id=TASK, argv_prefixes=[PREFIX], shas=[SHA1, SHA2]
        )[1]
    )
    other = {**record, "closure": {**block, "declared_by": "RUN-x"}}
    assert (
        "declared_by"
        in hrr.check_closure(
            other, task_id=TASK, argv_prefixes=[PREFIX], shas=[SHA1, SHA2]
        )[1]
    )


@pytest.mark.parametrize(
    "mutate",
    [
        lambda r: r.update(launched=True),
        lambda r: r.update(succeeded=True),
        lambda r: r.pop("refused_by_closure"),
        lambda r: r["refused_by_closure"].update(matched_prefix=[]),
        lambda r: r["refused_by_closure"].update(declared_by="RUN-x"),
        lambda r: r["refused_by_closure"].update(closure_file_sha256=None),
        lambda r: r["refused_by_closure"].update(reason=1),
    ],
    ids=[
        "launched",
        "succeeded",
        "no-block",
        "empty-prefix",
        "bad-declarer",
        "bad-sha",
        "bad-reason",
    ],
)
def test_is_refusal_rejects_non_refusals(
    env: Env, mutate: Callable[[dict], object]
) -> None:
    _close(env)
    refused = env.run(PREFIX)
    assert hrr.is_refusal(refused)
    mutate(refused)
    assert not hrr.is_refusal(refused)


# --- per-task lock (REVIEW-175a6a89) ---------------------------------------------


def _wait_for(predicate: Callable[[], bool], timeout: float = 5.0) -> bool:
    import time

    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if predicate():
            return True
        time.sleep(0.01)
    return False


def test_closure_publication_is_serialized_with_run_directory_creation(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    b_in_job, b_release = threading.Event(), threading.Event()
    a_in_section, a_release = threading.Event(), threading.Event()
    results: dict[str, object] = {}
    real_create = host_runner.create_run_dir
    real_write = host_runner.write_closure_registry_entry
    published = threading.Event()

    def on_job(argv: list[str]) -> None:
        if argv == DECL_ARGV:  # run B's job: pause after launching, before closing
            b_in_job.set()
            assert b_release.wait(10)

    def create(task_id: str) -> tuple[str, Path]:
        if threading.current_thread().name == "A":
            a_in_section.set()  # A holds the task lock here
            assert a_release.wait(10)
        return real_create(task_id)

    def write(*a: object, **k: object) -> tuple[dict, str | None]:
        result = real_write(*a, **k)  # type: ignore[arg-type]
        published.set()
        return result

    env.on_job = on_job
    env.declare_for = DECL_ARGV
    env.declare(_declaration())
    monkeypatch.setattr(host_runner, "create_run_dir", create)
    monkeypatch.setattr(host_runner, "write_closure_registry_entry", write)

    def runner(name: str, argv: list[str]) -> None:
        try:
            results[name] = env.run(argv)
        except BaseException as exc:
            results[name] = exc

    thread_b = threading.Thread(target=runner, args=("B", DECL_ARGV), name="B")
    thread_b.start()
    assert b_in_job.wait(10)  # B passed its critical section and is "executing"
    thread_a = threading.Thread(target=runner, args=("A", ["true"]), name="A")
    thread_a.start()
    assert a_in_section.wait(10)  # A is inside the critical section, lock held
    b_release.set()  # B finishes its job and tries to publish
    assert not published.wait(0.5)  # ... but is blocked on the task lock
    assert not list(_registry_dir(env).glob("RUN-*.json"))
    a_release.set()
    thread_a.join(10)
    thread_b.join(10)
    assert published.is_set()
    a, b = results["A"], results["B"]
    assert isinstance(a, dict) and isinstance(b, dict), results
    assert (env.root / TASK / a["run_id"]).is_dir()  # created before the publication
    assert b["closure"] is not None and b["succeeded"] is True
    assert list(_registry_dir(env).glob("RUN-*.json"))
    env.declaration = None
    env.on_job = None
    probe = env.run(PREFIX)  # C, after B's publication
    assert hrr.is_refusal(probe)
    assert a["run_id"] in hrr.inventory_entries(probe)  # listed by the probe
    assert probe["refused_by_closure"]["declared_by"] == b["run_id"]


def test_task_lock_is_not_held_during_the_job(env: Env) -> None:
    seen: list[bool] = []

    def on_job(argv: list[str]) -> None:
        import fcntl

        path = host_runner.closure_registry_root() / f"{TASK}.lock"
        fd = os.open(path, os.O_RDWR)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)  # raises if held
            seen.append(True)
        finally:
            os.close(fd)

    env.on_job = on_job
    assert env.run(["true"])["launched"] is True
    assert seen == [True]
    lock = host_runner.closure_registry_root() / f"{TASK}.lock"
    assert lock.stat().st_mode & 0o777 == 0o600


def test_task_lock_failure_is_fail_closed(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    def broken(fd: int, op: int) -> None:
        raise OSError("flock failed")

    monkeypatch.setattr(host_runner.fcntl, "flock", broken)
    with pytest.raises(RuntimeError, match="task lock unavailable: OSError"):
        env.run(["true"])
    assert not (env.root / TASK).exists() or not list((env.root / TASK).iterdir())
    assert env.launches == []


def test_task_lock_failure_at_publication_is_a_pre_publication_failure(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    import contextlib

    real = host_runner.task_lock
    calls = {"n": 0}

    @contextlib.contextmanager
    def lock(task_id: str):  # type: ignore[no-untyped-def]
        calls["n"] += 1
        if calls["n"] == 2:  # the publication lock
            raise host_runner.TaskLockError("task lock unavailable: OSError")
        with real(task_id) as handle:
            yield handle

    monkeypatch.setattr(host_runner, "task_lock", lock)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    assert record["succeeded"] is False and record["closure"] is None
    assert record["closure_error"] == (
        "closure registry write failed before publication: task lock unavailable"
    )


@pytest.mark.parametrize("read_fails", [False, True])
def test_unlink_failure_after_replace_raise_never_masks_the_ambiguity(
    env: Env, monkeypatch: pytest.MonkeyPatch, read_fails: bool
) -> None:
    real_replace = host_runner.os.replace
    real_read = Path.read_bytes
    real_unlink = Path.unlink

    def replace(src: object, dst: object) -> None:
        real_replace(src, dst)  # type: ignore[arg-type]
        if "host-closures" in str(dst):
            raise OSError("replace raised")

    def unlink(self: Path, missing_ok: bool = False) -> None:
        if "host-closures" in str(self):
            raise PermissionError("unlink raised")
        real_unlink(self, missing_ok=missing_ok)

    def read_bytes(self: Path) -> bytes:
        if read_fails and "host-closures" in str(self):
            raise PermissionError("read raised")
        return real_read(self)

    monkeypatch.setattr(host_runner.os, "replace", replace)
    monkeypatch.setattr(Path, "unlink", unlink)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    monkeypatch.setattr(host_runner.os, "replace", real_replace)
    monkeypatch.setattr(Path, "unlink", real_unlink)
    monkeypatch.setattr(Path, "read_bytes", real_read)
    assert record["closure"] is not None and record["closure_error"] is None
    if read_fails:
        assert record["succeeded"] is False
        assert record["closure_registry_entry"]["status"] == "indeterminate"
    else:
        assert record["succeeded"] is True
        assert record["closure_registry_entry"]["status"] == "published"
    env.declaration = None
    assert env.run(PREFIX)["launched"] is False  # the entry really is live


def test_ambiguous_error_records_cleanup_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def replace(src: object, dst: object) -> None:
        raise OSError("replace raised")

    def unlink(self: Path, missing_ok: bool = False) -> None:
        raise PermissionError("unlink raised")

    monkeypatch.setattr(host_runner.os, "replace", replace)
    monkeypatch.setattr(Path, "unlink", unlink)
    with pytest.raises(host_runner.AmbiguousReplaceError) as info:
        host_runner.publish_json(tmp_path / "x.json", b"{}")
    assert info.value.cleanup_error == "PermissionError"
    assert isinstance(info.value.__cause__, OSError)


@pytest.mark.parametrize("which", ["close", "unlock"])
def test_lock_release_error_after_publication_is_only_a_warning(
    env: Env, monkeypatch: pytest.MonkeyPatch, which: str
) -> None:
    real_close, real_flock = host_runner.os.close, host_runner.fcntl.flock
    armed = {"on": False}

    def close(fd: int) -> None:
        target = os.readlink(f"/proc/self/fd/{fd}")
        real_close(fd)
        if armed["on"] and which == "close" and target.endswith(".lock"):
            raise OSError("close failed")

    def flock(fd: int, op: int) -> None:
        if armed["on"] and which == "unlock" and op == host_runner.fcntl.LOCK_UN:
            raise OSError("unlock failed")
        real_flock(fd, op)

    real_write = host_runner.write_closure_registry_entry

    def write(*a: object, **k: object) -> tuple[dict, str | None]:
        armed["on"] = True  # the failure strikes only at the publication lock release
        return real_write(*a, **k)  # type: ignore[arg-type]

    monkeypatch.setattr(host_runner, "write_closure_registry_entry", write)
    monkeypatch.setattr(host_runner.os, "close", close)
    monkeypatch.setattr(host_runner.fcntl, "flock", flock)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    armed["on"] = False
    assert record["succeeded"] is True and record["closure"] is not None
    assert record["closure_error"] is None
    assert record["closure_registry_entry"]["status"] == "published"
    assert record["closure_registry_warning"] == (
        "registry entry published; lock release failed: OSError"
    )
    env.declaration = None
    assert env.run(PREFIX)["launched"] is False


def test_lock_release_error_in_the_launch_critical_section_is_a_warning(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    real_flock = host_runner.fcntl.flock
    state = {"fail": True}

    def flock(fd: int, op: int) -> None:
        if state["fail"] and op == host_runner.fcntl.LOCK_UN:
            raise OSError("unlock failed")
        real_flock(fd, op)

    monkeypatch.setattr(host_runner.fcntl, "flock", flock)
    record = env.run(["true"])
    state["fail"] = False
    assert record["launched"] is True and record["succeeded"] is True
    assert record["task_lock_warning"] == "lock release failed: OSError"
    assert (env.root / TASK / record["run_id"] / "record.json").is_file()
    assert hrr.inventory_entries(record) == {}
    assert env.run(["true"])["task_lock_warning"] is None  # the lock is usable again


def test_registry_dir_parent_fsync_precedes_the_first_publication(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    events: list[str] = []
    real_fsync, real_replace = host_runner.fsync_directory, host_runner.os.replace

    def fsync(directory: Path) -> None:
        if "host-closures" in str(directory):
            events.append(f"fsync:{directory.name}")
        real_fsync(directory)

    def replace(src: object, dst: object) -> None:
        if "host-closures" in str(dst):
            events.append("replace")
        real_replace(src, dst)  # type: ignore[arg-type]

    monkeypatch.setattr(host_runner, "fsync_directory", fsync)
    monkeypatch.setattr(host_runner.os, "replace", replace)
    _close(env)
    assert "replace" in events
    first = events.index("replace")
    # the task registry dir and its parent were fsynced before the entry was published
    assert f"fsync:{TASK}" in events[:first]
    assert "fsync:host-closures" in events[:first]


def test_registry_dir_fsync_failure_is_a_pre_publication_failure(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    real = host_runner.fsync_directory

    def fsync(directory: Path) -> None:
        if armed["on"] and directory.name == "host-closures":  # parent of the task dir
            raise OSError("parent fsync failed")
        real(directory)

    armed = {"on": False}
    real_write = host_runner.write_closure_registry_entry

    def write(*a: object, **k: object) -> tuple[dict, str | None]:
        armed["on"] = True  # only the publication's directory step fails
        return real_write(*a, **k)  # type: ignore[arg-type]

    monkeypatch.setattr(host_runner, "write_closure_registry_entry", write)
    monkeypatch.setattr(host_runner, "fsync_directory", fsync)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    assert record["succeeded"] is False and record["closure"] is None
    assert record["closure_error"] == (
        "closure registry write failed before publication: OSError"
    )
    assert record["closure_registry_entry"] is None
    assert not list(_registry_dir(env).glob("RUN-*.json"))


def test_run_directory_and_its_parent_are_fsynced_after_creation(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    events: list[str] = []
    real_fsync, real_create = host_runner.fsync_directory, host_runner.create_run_dir

    def fsync(directory: Path) -> None:
        if str(directory).startswith(str(env.root)):
            events.append(f"fsync:{directory.name}")
        real_fsync(directory)

    def create(task_id: str) -> tuple[str, Path]:
        result = real_create(task_id)
        events.append(f"created:{result[0]}")
        return result

    monkeypatch.setattr(host_runner, "fsync_directory", fsync)
    run_id, run_dir = None, None
    # call create_run_dir directly (the spy on the module function is not needed)
    run_id, run_dir = real_create(TASK)
    assert events[-2:] == [f"fsync:{TASK}", f"fsync:{run_id}"]
    assert run_dir.is_dir()
    events.clear()
    monkeypatch.setattr(host_runner, "create_run_dir", create)
    record = env.run(["true"])
    created = events.index(f"created:{record['run_id']}")
    assert f"fsync:{record['run_id']}" in events[:created]  # fsynced inside create


def test_combined_indeterminate_and_lock_release_failure_wording(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    real_replace, real_read = host_runner.os.replace, Path.read_bytes
    real_flock = host_runner.fcntl.flock
    armed = {"on": False}

    def replace(src: object, dst: object) -> None:
        real_replace(src, dst)  # type: ignore[arg-type]
        if "host-closures" in str(dst):
            armed["on"] = True
            raise OSError("replace raised")

    def read_bytes(self: Path) -> bytes:
        if armed["on"] and "host-closures" in str(self):
            raise PermissionError("read raised")
        return real_read(self)

    def flock(fd: int, op: int) -> None:
        if armed["on"] and op == host_runner.fcntl.LOCK_UN:
            raise OSError("unlock failed")
        real_flock(fd, op)

    monkeypatch.setattr(host_runner.os, "replace", replace)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    monkeypatch.setattr(host_runner.fcntl, "flock", flock)
    env.declare(_declaration())
    record = env.run(DECL_ARGV)
    armed["on"] = False
    monkeypatch.setattr(Path, "read_bytes", real_read)
    assert record["closure_registry_entry"]["status"] == "indeterminate"
    assert record["succeeded"] is False
    warning = record["closure_registry_warning"]
    assert "registry publication indeterminate: os.replace raised OSError" in warning
    assert warning.endswith(
        "registry publication indeterminate; lock release failed: OSError"
    )
    assert "registry entry published" not in warning


def test_ensure_dir_durable_retry_fsyncs_every_ancestor_up_to_the_anchor(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    target = tmp_path / "a" / "b" / "c"
    real = host_runner.fsync_directory
    calls: list[Path] = []
    state = {"fail": True}

    def fsync(directory: Path) -> None:
        calls.append(directory)
        if state["fail"] and directory == tmp_path:  # parent of the highest created
            raise OSError("fsync failed")
        real(directory)

    monkeypatch.setattr(host_runner, "fsync_directory", fsync)
    full = [tmp_path, tmp_path / "a", tmp_path / "a" / "b", target]
    with pytest.raises(OSError, match="fsync failed"):
        host_runner.ensure_dir_durable(target, 0o700, anchor=tmp_path)
    assert target.is_dir()
    state["fail"] = False
    calls.clear()
    host_runner.ensure_dir_durable(target, 0o700, anchor=tmp_path)  # retry
    assert calls == full  # the full ancestor list, top-down, on every call
    calls.clear()
    host_runner.ensure_dir_durable(target, 0o700, anchor=tmp_path)
    assert calls == full


def test_storage_guard_failure_creates_no_refusal_archive_or_run_dir(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    from infrastructure.experiment_v3 import storage_guard

    _close(env)
    before = sorted(p.name for p in (env.root / TASK).iterdir())

    class _Full:
        def __init__(self, *a: object, **k: object) -> None:
            pass

        def require(self) -> None:
            raise RuntimeError("insufficient free space")

    monkeypatch.setattr(storage_guard, "StorageGuard", _Full)
    with pytest.raises(RuntimeError, match="insufficient free space"):
        env.run(PREFIX)  # would be a refusal
    with pytest.raises(RuntimeError, match="insufficient free space"):
        env.run(["true"])
    assert sorted(p.name for p in (env.root / TASK).iterdir()) == before
    assert env.launches == []


def test_first_use_orders_root_fsyncs_before_run_dirs_and_registry_publication(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    share = tmp_path / "share"
    run_root = share / "host-runs"
    monkeypatch.setattr(host_runner, "RUN_ROOT", run_root)
    monkeypatch.setattr(host_runner, "CACHE_ROOT", tmp_path / "cache")
    key = attest.generate_keypair()
    monkeypatch.setattr(
        attest, "sign_with_service_key", lambda rec, s: attest.sign_record(rec, key, s)
    )
    events: list[str] = []
    real_fsync, real_replace = host_runner.fsync_directory, host_runner.os.replace
    real_mkdir = Path.mkdir

    def fsync(directory: Path) -> None:
        events.append(f"fsync:{directory}")
        real_fsync(directory)

    def replace(src: object, dst: object) -> None:
        events.append(f"replace:{dst}")
        real_replace(src, dst)  # type: ignore[arg-type]

    def mkdir(self: Path, *a: object, **k: object) -> None:
        if self.name.startswith("RUN-"):
            events.append(f"mkdir-run:{self.name}")
        real_mkdir(self, *a, **k)  # type: ignore[arg-type]

    monkeypatch.setattr(host_runner, "fsync_directory", fsync)
    monkeypatch.setattr(host_runner.os, "replace", replace)
    monkeypatch.setattr(Path, "mkdir", mkdir)
    host_runner.ensure_runtime_dirs()
    run_id, _ = host_runner.create_run_dir(TASK)
    host_runner.write_closure_registry_entry(TASK, run_id, _block(declared_by=run_id))
    first_run = next(i for i, e in enumerate(events) if e.startswith("mkdir-run:"))
    first_replace = next(i for i, e in enumerate(events) if e.startswith("replace:"))
    before_run = events[:first_run]
    assert f"fsync:{share}" in before_run and f"fsync:{run_root}" in before_run
    before_publication = events[:first_replace]
    registry = share / "host-closures"
    assert f"fsync:{share}" in before_publication
    assert f"fsync:{registry}" in before_publication
    assert f"fsync:{registry / TASK}" in before_publication

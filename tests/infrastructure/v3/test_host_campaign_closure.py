"""V3-INFRA-010: server-side campaign closure declared by a signed run record.

A succeeded run may write ``validation/generated/host-closure.json``; the host
runner validates it, embeds it as the record's ``closure`` block and refuses
(with a signed, archived refusal record) every later matching launch. Storage,
snapshot and bwrap are stubbed; nothing is executed in a sandbox.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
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
        return ["launch", *argv]

    def fake_run(cmd: list[str], **k: object) -> object:
        state.launches.append(cmd[1:])
        assert state.outputs is not None
        if state.stray_run is not None:  # a launch racing the declaring job
            (root / TASK / state.stray_run).mkdir(parents=True)
        if state.declaration is not None:
            target = state.outputs / "validation" / "generated"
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
    # Runs created by these tests (stamped now) are post-epoch; legacy ids are 2026-01.
    monkeypatch.setattr(host_runner, "ATTESTED_ARCHIVE_EPOCH", "RUN-20260601T000000Z")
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


def test_pre_epoch_unsigned_record_without_closure_does_not_block(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    legacy = env.root / TASK / "RUN-20260101T000000Z-aaaaaaaa"
    legacy.mkdir(parents=True)
    (legacy / "record.json").write_text(json.dumps({"run_id": legacy.name}))
    monkeypatch.setattr(host_runner, "load_archive_trust", lambda: None)
    assert env.run(["true"])["launched"] is True


def test_pre_epoch_unsigned_record_with_closure_blocks(env: Env) -> None:
    legacy = env.root / TASK / "RUN-20260101T000000Z-aaaaaaaa"
    legacy.mkdir(parents=True)
    (legacy / "record.json").write_text(
        json.dumps({"run_id": legacy.name, "succeeded": True, "closure": _block()})
    )
    with pytest.raises(
        RuntimeError, match="is not verified: record has no attestation"
    ):
        env.run(["true"])


def test_epoch_constant_and_boundary(env: Env, monkeypatch: pytest.MonkeyPatch) -> None:
    source = Path(host_runner.__file__).read_text()
    assert '\nATTESTED_ARCHIVE_EPOCH = "RUN-20261221T150000Z"\n' in source
    monkeypatch.setattr(host_runner, "ATTESTED_ARCHIVE_EPOCH", "RUN-20261221T150000Z")
    for name, blocks in (
        ("RUN-20261221T145959Z-aaaaaaaa", False),
        ("RUN-20261221T150000Z-aaaaaaaa", True),
    ):
        run = env.root / TASK / name
        run.mkdir(parents=True)
        (run / "record.json").write_text(json.dumps({"run_id": name}))
        if blocks:
            with pytest.raises(
                RuntimeError, match=f"archived record {name} is not verified"
            ):
                env.run(["true"])
        else:
            host_runner.find_closure(TASK, ["true"], SHA1)


@pytest.mark.parametrize(
    "tamper",
    [
        lambda r: r.update(closure=None),
        lambda r: r.pop("closure"),
        lambda r: r.pop("attestation"),
        lambda r: r.update(reason_extra="x"),
        lambda r: r.update(launched=False),
    ],
    ids=["null-closure", "remove-closure", "remove-attestation", "add-field", "alter"],
)
def test_signed_post_epoch_record_cannot_be_downgraded(
    env: Env, tamper: Callable[[dict], object]
) -> None:
    path = _closing_record_path(env)
    record = json.loads(path.read_text())
    tamper(record)
    path.write_text(json.dumps(record))
    with pytest.raises(RuntimeError, match="is not verified"):
        env.run(PREFIX)
    assert env.launches == []


def test_post_epoch_record_without_closure_is_verified_too(env: Env) -> None:
    plain = env.run(["true"])
    path = Path(plain["run_directory"]) / "record.json"
    altered = json.loads(path.read_text())
    altered["exit_code"] = 5
    path.write_text(json.dumps(altered))
    with pytest.raises(RuntimeError, match="is not verified"):
        env.run(["true"])


def test_post_epoch_record_blocks_without_trust_file(
    env: Env, monkeypatch: pytest.MonkeyPatch
) -> None:
    env.run(["true"])
    monkeypatch.setattr(host_runner, "load_archive_trust", lambda: None)
    with pytest.raises(RuntimeError, match="trusted-keys file unavailable"):
        env.run(["true"])


def _signed_record_with_closure(env: Env, closure: object) -> None:
    run_id = "RUN-20261221T160000Z-abcdef01"
    run = env.root / TASK / run_id
    run.mkdir(parents=True)
    record = {"run_id": run_id, "task_id": TASK, "succeeded": True, "closure": closure}
    signed = attest.sign_record(record, env.key, "host-runner")
    (run / "record.json").write_text(json.dumps(signed))


@pytest.mark.parametrize(
    "bad",
    [
        {"schema": "x"},
        {"task_id": ""},
        {"argv_prefixes": [["python"]]},
        {"shas": ["1" * 40, "1" * 40]},
        {"declared_by": "RUN-x"},
        {"file_sha256": "A" * 64},
        "not-an-object",
        {"extra": 1},
    ],
)
def test_invalid_closure_block_on_verified_record_refuses(
    env: Env, bad: object
) -> None:
    block = _block(declared_by="RUN-20261221T160000Z-abcdef01")
    if isinstance(bad, dict):
        block.update(bad)
    else:
        block = bad  # type: ignore[assignment]
    _signed_record_with_closure(env, block)
    with pytest.raises(
        RuntimeError,
        match=r"archived closure record RUN-20261221T160000Z-abcdef01 "
        r"has an invalid closure block: ",
    ):
        env.run(PREFIX)
    assert env.launches == []


def test_valid_hand_signed_closure_record_enforces(env: Env) -> None:
    _signed_record_with_closure(
        env, _block(declared_by="RUN-20261221T160000Z-abcdef01")
    )
    assert env.run(PREFIX)["launched"] is False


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

#!/usr/bin/env python3

import argparse
import contextlib
import fcntl
import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import time
from collections.abc import Iterator
from datetime import datetime, timezone
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
WORKTREE_ROOT = Path(__file__).resolve().parents[2].parent / (Path(__file__).resolve().parents[2].name + "-worktrees")
IS_V2 = (Path(__file__).resolve().parents[2] / ".ionmc-condition.json").exists()
if IS_V2:
    # The runner is also invoked as a script by the trusted MCP server.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from infrastructure.experiment_v3.paths import CACHE_ROOT as EXPERIMENT_CACHE
    from infrastructure.experiment_v3.paths import SHARE_ROOT

    RUN_ROOT = SHARE_ROOT / "host-runs"
    CACHE_ROOT = EXPERIMENT_CACHE / "host-runner"
else:
    RUN_ROOT = Path.home() / ".local/share/ionmc-experiment/host-runs"
    CACHE_ROOT = Path.home() / ".cache/ionmc-experiment/host-runner"
HOST_VENV = CACHE_ROOT / "venv"
SANDBOX_VENV = str(HOST_VENV)

MAX_TIMEOUT_SECONDS = 14400  # 7200 until V3-INFRA-008 (IR-20261118-201459-7CFC95): one 1e6-history sample
MAX_INLINE_OUTPUT_CHARS = 65536

# V3-INFRA-009: same run-id shape as infrastructure/experiment_v3/host_records.py
# RUN_PATTERN (duplicated so this script needs no package import at load time;
# a unit test pins the two patterns equal).
RUN_PATTERN = re.compile(r"RUN-\d{8}T\d{6}Z-[0-9a-f]{8}")
ARCHIVE_INVENTORY_SCHEMA = "ionmc-host-archive-inventory-1"
ARCHIVE_INVENTORY_NAME = "archive-inventory.json"
SANDBOX_INVENTORY_DIR = "/tmp/host"
SANDBOX_INVENTORY_PATH = f"{SANDBOX_INVENTORY_DIR}/{ARCHIVE_INVENTORY_NAME}"
INVENTORY_ENV = "IONMC_HOST_ARCHIVE_INVENTORY"

# V3-INFRA-010: a succeeded run may declare a campaign closure that makes the
# runner itself refuse later matching launches (schema documented in
# experiment/v3/SETUP.md; verifier helpers in infrastructure/validation/host_run_records.py).
CLOSURE_SCHEMA = "ionmc-host-closure-1"
CLOSURE_RELATIVE_PATH = "validation/generated/host-closure.json"
CLOSURE_MAX_BYTES = 65536
# The closure registry lives OUTSIDE the per-run archive (written only by the
# runner, one signed entry per declaring run) and is authoritative: archive
# directory names and record contents cannot weaken a closure. Default location
# RUN_ROOT.parent / "host-closures"; tests may set this override.
CLOSURE_REGISTRY_ROOT: Path | None = None
CLOSURE_REGISTRY_SCHEMA = "ionmc-host-closure-registry-1"

SAFE_ENV = {
    "HOME": "/tmp/home",
    "XDG_CACHE_HOME": "/cache",
    "UV_CACHE_DIR": "/cache/uv",
    "WARP_CACHE_PATH": "/cache/warp",
    "NUMBA_CACHE_DIR": "/cache/numba",
    "CUDA_CACHE_PATH": "/cache/cuda",
    "PYTHONUNBUFFERED": "1",
    "VIRTUAL_ENV": str(HOST_VENV),
    "PATH": (
        f"{HOST_VENV}/bin:"
        "/usr/lib/wsl/lib:"
        "/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"
    ),
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def git_text(cwd: Path, *args: str) -> str:
    proc = subprocess.run(
        ["git", *args],
        cwd=cwd,
        text=True,
        capture_output=True,
        check=True,
    )
    return proc.stdout.strip()


def normalize_task_id(task_id: str) -> str:
    value = task_id.strip().upper()
    if not re.fullmatch(r"[A-Z0-9][A-Z0-9._-]{1,63}", value):
        raise ValueError(f"invalid task ID: {task_id!r}")
    return value


def task_worktree(task_id: str) -> Path:
    return WORKTREE_ROOT / normalize_task_id(task_id).lower()


def inspect_worktree(task_id: str) -> dict:
    path = task_worktree(task_id)

    if not path.is_dir():
        raise RuntimeError(f"task worktree does not exist: {path}")

    from infrastructure.experiment_v3.worker_boundary import validate_task
    _, path = validate_task(task_id, path, root=REPO)

    branch = git_text(path, "branch", "--show-current")
    sha = git_text(path, "rev-parse", "HEAD")
    status = git_text(path, "status", "--porcelain")

    if not branch.startswith("task/"):
        raise RuntimeError(f"unexpected task branch: {branch!r}")

    if status:
        raise RuntimeError(
            "host validation requires a clean committed task worktree"
        )

    return {
        "path": path,
        "branch": branch,
        "sha": sha,
    }


def ensure_runtime_dirs() -> None:
    ensure_dir_durable(RUN_ROOT, 0o700)
    CACHE_ROOT.mkdir(parents=True, exist_ok=True)

    os.chmod(RUN_ROOT, 0o700)
    os.chmod(CACHE_ROOT, 0o700)
    (RUN_ROOT.parent / "host-cache").mkdir(mode=0o700, exist_ok=True)
    registry = closure_registry_root()
    ensure_dir_durable(registry, 0o700)
    os.chmod(registry, 0o700)


def closure_registry_root() -> Path:
    """Directory of the signed closure registry (``<root>/<TASK>/<RUN-id>.json``)."""
    if CLOSURE_REGISTRY_ROOT is not None:
        return CLOSURE_REGISTRY_ROOT
    default: Path = RUN_ROOT.parent / "host-closures"
    return default


def ensure_dir_durable(path: Path, mode: int, anchor: Path | None = None) -> None:
    """mkdir -p ``path`` and make it crash-durable.

    On every call (idempotent, no "pre-existing" logic) the target and EVERY
    ancestor up to and including ``anchor`` are fsynced, top-down. ``anchor``
    defaults to ``RUN_ROOT.parent.parent`` (the share root's parent, which always
    exists). A retry after a failed fsync therefore repeats all of them. An
    fsync failure propagates (callers treat it as a failure before their work).
    """
    stop = RUN_ROOT.parent.parent if anchor is None else anchor
    path.mkdir(mode=mode, parents=True, exist_ok=True)
    chain = [path]
    while chain[-1] != stop and chain[-1] != chain[-1].parent:
        chain.append(chain[-1].parent)
    for component in reversed(chain):
        fsync_directory(component)


def create_run_dir(task_id: str) -> tuple[str, Path]:
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    suffix = os.urandom(4).hex()
    run_id = f"RUN-{stamp}-{suffix}"

    task_dir = RUN_ROOT / normalize_task_id(task_id)
    ensure_dir_durable(task_dir, 0o700)
    path = task_dir / run_id
    path.mkdir(exist_ok=False)
    os.chmod(path, 0o700)
    # Crash durability: the registered run directory name (parent) and the
    # directory itself survive a crash before the pre-launch inventory is read.
    fsync_directory(task_dir)
    fsync_directory(path)

    return run_id, path


def add_optional_ro_bind(args: list[str], path: str) -> None:
    if Path(path).exists():
        args.extend(["--ro-bind", path, path])


def archive_digest(entries: dict[str, str | None]) -> str:
    """sha256 hex of sorted lines f"{run_id}\\x00{sha256 or ''}\\n", concatenated.

    The same formula as infrastructure/validation/host_run_records.archive_digest.
    """
    lines = [f"{run_id}\x00{entries[run_id] or ''}\n" for run_id in sorted(entries)]
    return hashlib.sha256("".join(lines).encode("utf-8")).hexdigest()


def archive_inventory(
    task_id: str, own_run_id: str, *, run_root: Path | None = None
) -> dict:
    """Enumerate the task's archived host runs, excluding ``own_run_id``.

    Every directory ``<run_root>/<normalized task>/<RUN-id>`` whose name matches
    RUN_PATTERN is listed: with ``record.json`` present its entry is the sha256 of
    the record's bytes; without it the run is incomplete (entry None; its duration
    is unknown). Only the exact name ``record.json`` counts (write_json temp files
    never do). A missing task directory yields an empty inventory. Any OSError
    propagates (fail closed: the caller must not launch the run), and so does a
    record.json that is not a JSON object whose "run_id" equals its directory
    name: a malformed archived record blocks every later run of the task until
    the operator resolves it (intended; it is never attested as complete).

    ``digest`` = sha256 hex over the UTF-8 concatenation, in run-id order, of
    ``f"{run_id}\\x00{sha256 or ''}\\n"`` per listed run (see archive_digest).
    """
    root = RUN_ROOT if run_root is None else run_root
    task = normalize_task_id(task_id)
    task_dir = root / task
    entries: dict[str, str | None] = {}
    try:
        names = os.listdir(task_dir)
    except FileNotFoundError:
        names = []
    for name in names:
        if name == own_run_id or not RUN_PATTERN.fullmatch(name):
            continue
        run_path = task_dir / name
        if not stat.S_ISDIR(os.lstat(run_path).st_mode):
            continue
        record = run_path / "record.json"
        try:
            mode = os.lstat(record).st_mode
        except FileNotFoundError:
            entries[name] = None
            continue
        if not stat.S_ISREG(mode):
            raise OSError(f"archived record is not a regular file: {record}")
        data = record.read_bytes()
        try:
            parsed = json.loads(data)
        except ValueError as exc:
            raise ValueError(f"archived record is not valid JSON: {record}") from exc
        if not isinstance(parsed, dict) or parsed.get("run_id") != name:
            raise ValueError(f"archived record run_id does not match: {record}")
        entries[name] = hashlib.sha256(data).hexdigest()
    incomplete = sorted(r for r, digest in entries.items() if digest is None)
    return {
        "schema": ARCHIVE_INVENTORY_SCHEMA,
        "task_id": task,
        "run_id": own_run_id,
        "generated_at_utc": utc_now(),
        "total_runs": len(entries),
        "complete_runs": len(entries) - len(incomplete),
        "incomplete_run_ids": incomplete,
        "records": [[r, entries[r]] for r in sorted(entries)],
        "digest": archive_digest(entries),
    }


def read_closure_declaration(
    outputs: Path, task_id: str, argv: list[str], *, release: bool = False
) -> tuple[dict | None, str | None]:
    """Read and validate the run's closure declaration from protected storage.

    Only ``<outputs>/validation/generated/host-closure.json`` under the run
    directory is read (never the agent-writable worktree copy that
    publish_outputs makes at ``validation/generated/<RUN-id>/host-closure.json``),
    opened with O_NOFOLLOW and required to be a regular file with st_nlink == 1
    and at most CLOSURE_MAX_BYTES. Error strings never echo file contents.

    Returns (closure, None) with the embedded block {schema, task_id,
    argv_prefixes, shas, reason, file_sha256} (``declared_by`` is added by the
    caller), (None, None) if the job wrote no file, or (None, error). Every
    prefix must have length >= 2 and be a prefix of the declaring run's own
    ``argv``. On the release path (``release``) a declaration is refused.

    Permanence: ``shas: []`` closes every present and future SHA of the task.
    Closures are irrevocable; no host run may write a declaration except the
    intended terminal run; never smoke-test a declaring path on the host.

    Window: enforcement takes effect when the registry entry is published
    (its os.replace), not when the declaring record is written; launches between
    the declaring run's pre-launch inventory and that publication are neither
    inventoried by it nor refused. A consumer needing completeness
    up to the closure must use a post-closure refused launch (a probe), whose
    signed pre-launch inventory lists every run created before it.
    """
    path = outputs / CLOSURE_RELATIVE_PATH
    try:
        os.lstat(path)
    except FileNotFoundError:
        return None, None
    if release:
        return None, "closure declarations are not accepted for release validation"
    try:
        fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    except OSError:
        return None, "closure declaration cannot be opened (symlink or unreadable)"
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            return None, "closure declaration is not a regular file"
        if info.st_nlink != 1:
            return None, "closure declaration has additional hard links"
        if info.st_size > CLOSURE_MAX_BYTES:
            return None, f"closure declaration exceeds {CLOSURE_MAX_BYTES} bytes"
        with os.fdopen(fd, "rb", closefd=False) as stream:
            data = stream.read(CLOSURE_MAX_BYTES + 1)
    finally:
        os.close(fd)
    if len(data) > CLOSURE_MAX_BYTES:
        return None, f"closure declaration exceeds {CLOSURE_MAX_BYTES} bytes"
    try:
        value = json.loads(data)
    except ValueError:
        return None, "closure declaration is not valid JSON"
    if not isinstance(value, dict):
        return None, "closure declaration is not a JSON object"
    from infrastructure.validation import host_run_records as hrr

    if set(value) != hrr.CLOSURE_DECLARATION_KEYS:
        return None, "closure declaration has the wrong set of keys"
    # Field rules are shared with the verifier (hrr.validate_closure_block).
    problems = hrr.closure_field_problems(value, normalize_task_id(task_id))
    if problems:
        return None, problems[0]
    prefixes = value["argv_prefixes"]
    for prefix in prefixes:
        if argv[: len(prefix)] != prefix:
            return None, (
                "every closure argv prefix must be a prefix of the declaring run's argv"
            )
    shas = value["shas"]
    reason = value["reason"]
    return {
        "schema": CLOSURE_SCHEMA,
        "task_id": value["task_id"],
        "argv_prefixes": prefixes,
        "shas": shas,
        "reason": reason,
        "file_sha256": hashlib.sha256(data).hexdigest(),
    }, None


def load_archive_trust() -> dict | None:
    """Trusted attestation keys, or None when the trusted-keys file is absent."""
    from infrastructure.experiment_v3 import attest

    default = Path(attest.__file__).resolve().parents[1] / "keys" / "trusted_attestation_keys.json"
    return attest.load_trusted() if default.is_file() else None


class TaskLockError(RuntimeError):
    """The per-task advisory lock could not be acquired (fail closed)."""


class TaskLock:
    """Handle yielded by task_lock; ``release_error`` names an OSError class
    raised while releasing (the release itself never raises)."""

    release_error: str | None = None


@contextlib.contextmanager
def task_lock(task_id: str) -> Iterator[TaskLock]:
    """Exclusive per-task advisory lock (flock) in the runner-only registry dir.

    Serializes "closure check -> run directory creation -> pre-launch inventory"
    of every launch against closure publication of the same task, so a run
    registered before a closure's publication is created before it and is listed
    by every later (probe) inventory, and a request checking afterwards is
    refused. Never held while a job executes. An OSError on acquisition is fail
    closed: TaskLockError "task lock unavailable: <class>". Release never raises
    (it could otherwise be misread as failure of work done under the lock): an
    OSError from flock(LOCK_UN) or os.close is recorded in ``release_error`` of
    the yielded TaskLock.
    """
    path = closure_registry_root() / f"{normalize_task_id(task_id)}.lock"
    try:
        ensure_dir_durable(path.parent, 0o700)
        fd = os.open(path, os.O_RDWR | os.O_CREAT, 0o600)
    except OSError as exc:
        raise TaskLockError(f"task lock unavailable: {type(exc).__name__}") from exc
    handle = TaskLock()
    try:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX)
        except OSError as exc:
            raise TaskLockError(
                f"task lock unavailable: {type(exc).__name__}"
            ) from exc
        yield handle
    finally:
        for release in (lambda: fcntl.flock(fd, fcntl.LOCK_UN), lambda: os.close(fd)):
            try:
                release()
            except OSError as exc:
                if handle.release_error is None:
                    handle.release_error = type(exc).__name__


def write_closure_registry_entry(
    task_id: str, run_id: str, closure: dict
) -> tuple[dict, str | None]:
    """Write the signed registry entry of a declared closure.

    Returns ({path, sha256, status}, warning); status is "published" or
    "indeterminate". Called BEFORE the declaring run's
    record.json is written. The sha256 is that of the exact bytes serialized in
    memory (identical to the file). An OSError before os.replace is attempted
    (serialize, sign, temp write/fsync) propagates: no entry exists. Once the
    entry is published (also when os.replace raised but the destination holds the
    expected bytes) the closure is in effect: a later failure (directory fsync)
    is returned as the warning string, never raised. If os.replace raised and the
    destination cannot be read (any error, FileNotFoundError included, since a
    failed read proves nothing), the state is "indeterminate" (the entry may be
    live; warning names both exceptions). If it raised and the destination exists
    with other bytes, RuntimeError "registry entry path collision" (fail closed).
    Pre-publication failures are only those raised before os.replace is attempted.
    """
    from infrastructure.experiment_v3.attest import sign_with_service_key

    task = normalize_task_id(task_id)
    directory = closure_registry_root() / task
    # Pre-publication: a failure here (mkdir or parent fsync) leaves no entry.
    ensure_dir_durable(directory, 0o700)
    entry = {
        "schema": CLOSURE_REGISTRY_SCHEMA,
        "task_id": task,
        "run_id": run_id,
        "closure": closure,
        "recorded_at": utc_now(),
    }
    path = directory / f"{run_id}.json"
    data = json_bytes(sign_with_service_key(entry, "host-runner"))
    info = {
        "path": str(path),
        "sha256": hashlib.sha256(data).hexdigest(),
        "status": "published",
    }
    try:
        publish_json(path, data)
    except AmbiguousReplaceError as replace_exc:
        # os.replace raised: only a successful verification read can decide.
        try:
            on_disk = path.read_bytes()
        except OSError as read_exc:
            info["status"] = "indeterminate"
            return info, (
                "registry publication indeterminate: os.replace raised "
                f"{type(replace_exc.__cause__).__name__}; verification read raised "
                f"{type(read_exc).__name__}"
            )
        if on_disk != data:
            raise RuntimeError(
                f"registry entry path collision: {path} holds other bytes"
            ) from replace_exc
    try:
        fsync_directory(directory)
    except OSError as exc:
        return info, (
            "registry entry published; post-publication step failed: "
            f"{type(exc).__name__}"
        )
    return info, None


def _trusted_for_closures(cache: list) -> dict:
    """Trust file for verifying closure evidence; fail closed when unavailable."""
    from infrastructure.experiment_v3 import attest

    if not cache:
        cache.append(load_archive_trust())
    if cache[0] is None:
        raise attest.AttestationError("trusted-keys file unavailable")
    trust: dict = cache[0]
    return trust


def load_registry_entries(task_id: str) -> dict[str, tuple[dict, str]]:
    """Every verified registry entry of the task: run id -> (entry, file sha256).

    Any entry that is not a regular ``<RUN-id>.json`` file, fails attestation
    (REPO trust file), has the wrong schema, task or run id, or an invalid closure
    block raises RuntimeError "closure registry entry <name> is not verified:
    <reason>; launch refused (fail closed)".
    """
    from infrastructure.experiment_v3 import attest
    from infrastructure.validation import host_run_records as hrr

    task = normalize_task_id(task_id)
    directory = closure_registry_root() / task
    try:
        names = sorted(os.listdir(directory))
    except FileNotFoundError:
        return {}
    cache: list = []
    entries: dict[str, tuple[dict, str]] = {}
    for name in names:
        if name.endswith(".json") is False and ".json.tmp-" in name:
            continue  # an interrupted atomic write never counts (as for records)
        try:
            path = directory / name
            if not stat.S_ISREG(os.lstat(path).st_mode):
                raise ValueError("not a regular file")
            data = path.read_bytes()
            entry = json.loads(data)
            if not isinstance(entry, dict):
                raise ValueError("not a JSON object")
            attest.verify_record(entry, _trusted_for_closures(cache), "host-runner")
            if not name.endswith(".json") or not RUN_PATTERN.fullmatch(name[:-5]):
                raise ValueError("file name is not <RUN-id>.json")
            ok, reason = hrr.check_registry_entry(
                entry, task_id=task, run_id=name[:-5]
            )
            if not ok:
                raise ValueError(reason)
        except (attest.AttestationError, ValueError, OSError) as exc:
            raise RuntimeError(
                f"closure registry entry {name} is not verified: {exc}; "
                "launch refused (fail closed)"
            ) from exc
        entries[name[:-5]] = (entry, hashlib.sha256(data).hexdigest())
    return entries


def find_closure(
    task_id: str, argv: list[str], sha: str, *, run_root: Path | None = None
) -> dict | None:
    """The first closure forbidding this launch, as a refusal block.

    Authoritative source: the signed closure registry (load_registry_entries),
    independent of the run archive. A matching verified entry refuses the launch.
    Defense in depth: every archived record carrying a non-null ``closure`` must
    pass attestation and have a registry entry of the same run id with a
    byte-equal closure block, else RuntimeError "archived closure record <RUN-id>
    has no matching registry entry" (fail closed). Records without a closure are
    not attestation-checked and never block (legacy included). An unreadable or
    malformed record, or one whose run_id or task_id does not match, also refuses.
    """
    from infrastructure.experiment_v3 import attest
    from infrastructure.validation import host_run_records as hrr

    task = normalize_task_id(task_id)
    registry = load_registry_entries(task)
    for run, (entry, entry_sha) in registry.items():
        closure = entry["closure"]
        if hrr.closure_matches(closure, task, argv, sha):
            matched = next(p for p in closure["argv_prefixes"] if argv[: len(p)] == p)
            return {
                "declared_by": run,
                "closure_file_sha256": closure["file_sha256"],
                "matched_prefix": matched,
                "reason": closure["reason"],
                "registry_entry_sha256": entry_sha,
            }

    root = RUN_ROOT if run_root is None else run_root
    task_dir = root / task
    try:
        names = sorted(os.listdir(task_dir))
    except FileNotFoundError:
        return None
    cache: list = []
    for name in names:
        if not RUN_PATTERN.fullmatch(name):
            continue
        run_path = task_dir / name
        if not stat.S_ISDIR(os.lstat(run_path).st_mode):
            continue
        record_path = run_path / "record.json"
        try:
            mode = os.lstat(record_path).st_mode
        except FileNotFoundError:
            continue
        if not stat.S_ISREG(mode):
            raise OSError(f"archived record is not a regular file: {record_path}")
        try:
            record = json.loads(record_path.read_bytes())
        except ValueError as exc:
            raise ValueError(f"archived record is not valid JSON: {record_path}") from exc
        if not isinstance(record, dict) or record.get("run_id") != name:
            raise ValueError(f"archived record run_id does not match: {record_path}")
        if "task_id" in record and record["task_id"] != task:
            raise ValueError(f"archived record task_id does not match: {record_path}")
        if record.get("closure") is None:
            continue
        try:
            attest.verify_record(record, _trusted_for_closures(cache), "host-runner")
        except attest.AttestationError as exc:
            raise RuntimeError(
                f"archived record {name} is not verified: {exc}; "
                "launch refused (fail closed)"
            ) from exc
        marker = record.get("closure_registry_entry")
        if (
            record.get("succeeded") is False
            and isinstance(marker, dict)
            and marker.get("status") == "indeterminate"
        ):
            continue  # verified record of an indeterminate publication: the registry decides
        if name not in registry or registry[name][0]["closure"] != record["closure"]:
            raise RuntimeError(
                f"archived closure record {name} has no matching registry entry"
            )
    return None


def runner_provenance(runner_sha256: str) -> dict:
    """Runner code identity recorded on every record (normal and refusal)."""
    return {
        "runner_checkout_sha": git_text(REPO, "rev-parse", "HEAD"),
        "runner_checkout_dirty": bool(
            git_text(REPO, "status", "--porcelain", "--", "infrastructure")
        ),
        "runner_sha256": runner_sha256,
    }


def write_archive_inventory(task_id: str, run_id: str, run_dir: Path) -> dict:
    """Write the signed inventory file of the run and return the record block."""
    from infrastructure.experiment_v3.attest import sign_with_service_key

    inventory = archive_inventory(task_id, run_id)
    inventory_path = run_dir / ARCHIVE_INVENTORY_NAME
    write_json(inventory_path, sign_with_service_key(inventory, "host-runner"))
    return {
        "schema": inventory["schema"],
        "total_runs": inventory["total_runs"],
        "complete_runs": inventory["complete_runs"],
        "incomplete_run_ids": inventory["incomplete_run_ids"],
        "digest": inventory["digest"],
        # Authoritative membership (F2): identical to the signed file's pairs.
        "records": inventory["records"],
        "file_sha256": file_sha256(inventory_path),
        "path": str(inventory_path),
    }


def inventory_mount_args(inventory_path: Path) -> list[str]:
    """bwrap args mounting the signed inventory read-only inside the sandbox.

    Must follow ``--tmpfs /tmp``; bwrap creates the mount point in that tmpfs.
    """
    return [
        "--dir", SANDBOX_INVENTORY_DIR,
        "--ro-bind", str(inventory_path), SANDBOX_INVENTORY_PATH,
    ]


def inventory_env_args() -> list[str]:
    """bwrap args pointing the job at the inventory; must follow ``--clearenv``
    (bwrap applies --setenv/--clearenv in order, so an earlier setenv is lost)."""
    return ["--setenv", INVENTORY_ENV, SANDBOX_INVENTORY_PATH]


def require_gpu_device() -> None:
    if not Path("/dev/dxg").exists():
        raise RuntimeError("/dev/dxg is not available")


def build_bwrap_command(
    worktree: Path,
    argv: list[str],
    output_root: Path,
    inventory_path: Path | None = None,
) -> list[str]:
    if not argv:
        raise ValueError("argv must contain at least one argument")

    from infrastructure.experiment_v3.sandbox_runtime import require
    bwrap = require()

    require_gpu_device()

    args = [
        bwrap,
        "--die-with-parent",
        "--new-session",
        "--unshare-all",

        "--ro-bind", "/usr", "/usr",
        "--ro-bind", "/bin", "/bin",
        "--ro-bind", "/lib", "/lib",
    ]

    add_optional_ro_bind(args, "/lib64")
    add_optional_ro_bind(args, "/etc/ld.so.cache")
    add_optional_ro_bind(args, "/etc/ssl")
    add_optional_ro_bind(args, "/etc/ca-certificates")

    if not HOST_VENV.is_dir():
        raise RuntimeError(f"host runner virtual environment not found: {HOST_VENV}")

    args.extend([
        "--dir", "/home",
        "--dir", str(Path.home()),
        "--dir", str(Path.home() / ".cache"),
        "--dir", str(Path.home() / ".cache" / "ionmc-experiment"),
        "--dir", str(CACHE_ROOT.parent),
        "--dir", str(CACHE_ROOT),
        "--ro-bind", str(HOST_VENV), str(HOST_VENV),
    ])

    args.extend([
        "--ro-bind", "/sys", "/sys",
        "--proc", "/proc",
        "--dev", "/dev",
        "--dev-bind", "/dev/dxg", "/dev/dxg",

        "--ro-bind", str(worktree), "/workspace",
        "--bind", str(RUN_ROOT.parent / "host-cache"), "/cache",
        "--ro-bind", str(HOST_VENV), "/cache/venv",

        "--tmpfs", "/tmp",
        "--dir", "/tmp/home",
    ])
    if inventory_path is not None:
        args.extend(inventory_mount_args(inventory_path))
    args.extend([
        "--chdir", "/workspace",

        "--clearenv",
    ])

    # Only fresh directories in protected run storage are writable. Never bind
    # agent-writable output/cache trees: pre-existing hard links bypass ro mounts.
    common = Path(git_text(worktree, "rev-parse", "--path-format=absolute", "--git-common-dir"))
    args.extend(["--ro-bind", str(common), str(common)])
    args.extend(["--setenv", "GIT_WORK_TREE", "/workspace"])
    for relative in ("validation/generated", "benchmarks/generated"):
        from infrastructure.experiment_v3.common import safe_path
        output = safe_path(worktree, relative)
        if any(p.is_symlink() for p in [output, *output.parents] if p != worktree):
            raise ValueError("Validation output paths must not contain symlinks")
        if git_text(worktree, "ls-files", "--", relative):
            raise ValueError("Validation output directory contains committed files")
        output.mkdir(parents=True, exist_ok=True)
        fresh = output_root / relative
        fresh.mkdir(parents=True, exist_ok=False)
        args.extend(["--bind", str(fresh), "/workspace/" + relative])

    for key, value in SAFE_ENV.items():
        args.extend(["--setenv", key, value])
    if inventory_path is not None:
        args.extend(inventory_env_args())

    args.extend(["--", *argv])
    return args


def publish_outputs(worktree: Path, run_dir: Path) -> list[str]:
    """Publish each run under a new ID, without following destination links.

    Directory fds and O_NOFOLLOW keep concurrent path replacement from redirecting
    writes. Fresh files break inode aliases; no existing files are overwritten.
    """
    published = []
    directory_flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW

    def copy_contents(source, target_fd):
        for entry in source.iterdir():
            mode = entry.lstat().st_mode
            if stat.S_ISDIR(mode):
                os.mkdir(entry.name, dir_fd=target_fd)
                child = os.open(entry.name, directory_flags, dir_fd=target_fd)
                try:
                    copy_contents(entry, child)
                finally:
                    os.close(child)
            elif stat.S_ISREG(mode) and entry.stat().st_nlink == 1:
                out = os.open(entry.name, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
                              0o600, dir_fd=target_fd)
                with os.fdopen(out, "wb") as stream, entry.open("rb") as incoming:
                    shutil.copyfileobj(incoming, stream)
            else:
                raise ValueError("Generated outputs must be regular files/directories without links")

    for relative in ("validation/generated", "benchmarks/generated"):
        source = run_dir / "outputs" / relative
        if not source.exists():
            continue
        fd = os.open(worktree, directory_flags)
        try:
            for part in Path(relative).parts:
                try:
                    os.mkdir(part, dir_fd=fd)
                except FileExistsError:
                    pass
                child = os.open(part, directory_flags, dir_fd=fd)
                os.close(fd)
                fd = child
            os.mkdir(run_dir.name, dir_fd=fd)
            target = os.open(run_dir.name, directory_flags, dir_fd=fd)
            try:
                copy_contents(source, target)
            finally:
                os.close(target)
        finally:
            os.close(fd)
        published.append(str(worktree / relative / run_dir.name))
    return published


def json_bytes(value: dict) -> bytes:
    """The exact bytes write_json publishes for ``value``."""
    return (json.dumps(value, indent=2, sort_keys=True) + "\n").encode("utf-8")


class AmbiguousReplaceError(OSError):
    """os.replace itself raised: whether the final name exists is unknown.

    ``__cause__`` is the original exception; ``cleanup_error`` names an OSError
    class raised while removing the temp file afterwards (never masks this
    error). Failures before os.replace
    (temp write, fsync) are definite pre-publication failures and are raised
    unchanged.
    """

    cleanup_error: str | None = None


def publish_json(path: Path, data: bytes) -> None:
    """Pre-publication half of an atomic write: temp file, fsync, os.replace.

    A failure leaves no temp file. Success means the final name exists with
    ``data``; the directory fsync (fsync_directory) is separate. An os.replace
    failure raises AmbiguousReplaceError (the destination may or may not exist).
    """
    tmp = path.with_name(f"{path.name}.tmp-{os.getpid()}")
    try:
        with open(tmp, "xb") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    try:
        os.replace(tmp, path)
    except OSError as exc:
        ambiguous = AmbiguousReplaceError(str(exc))
        ambiguous.cleanup_error = None
        try:
            tmp.unlink(missing_ok=True)
        except OSError as cleanup:
            # Never let the cleanup mask the ambiguity of the replace failure.
            ambiguous.cleanup_error = type(cleanup).__name__
        raise ambiguous from exc
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def fsync_directory(directory: Path) -> None:
    """Post-publication half of an atomic write: make the rename durable."""
    fd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def write_json(path: Path, value: dict) -> None:
    """Publish ``value`` atomically (V3-INFRA-009 F1).

    The bytes go to ``<name>.tmp-<pid>`` in the same directory, are fsynced and
    then renamed onto the final name, so a reader (archive_inventory) never sees
    an empty or partial ``record.json``; a failed write leaves no final file.
    """
    publish_json(path, json_bytes(value))
    fsync_directory(path.parent)


def file_sha256(path: Path) -> str:
    """Streaming sha256 of a file (bounded memory; sparse files are fine)."""
    with open(path, "rb") as stream:
        if hasattr(hashlib, "file_digest"):
            return hashlib.file_digest(stream, "sha256").hexdigest()
        digest = hashlib.sha256()
        while chunk := stream.read(1 << 20):
            digest.update(chunk)
        return digest.hexdigest()


def output_manifest_sha256(outputs: Path) -> str | None:
    """sha256 over sorted "<relative path>\\0<file sha256>\\n" lines of produced
    output files; None if the run produced none."""
    if not outputs.is_dir():
        return None
    lines = []
    for path in sorted(p for p in outputs.rglob("*") if p.is_file() and not p.is_symlink()):
        digest = file_sha256(path)
        lines.append(f"{path.relative_to(outputs).as_posix()}\0{digest}\n")
    if not lines:
        return None
    return hashlib.sha256("".join(lines).encode("utf-8")).hexdigest()


def bounded_tail(text: str, max_chars: int) -> tuple[str, bool, int]:
    total_chars = len(text)

    if total_chars <= max_chars:
        return text, False, total_chars

    return text[-max_chars:], True, total_chars


def run_validation(
    task_id: str,
    argv: list[str],
    timeout_seconds: int,
    *,
    release_root: Path | None = None,
) -> dict:
    if timeout_seconds < 1 or timeout_seconds > MAX_TIMEOUT_SECONDS:
        raise ValueError(
            f"timeout_seconds must be between 1 and {MAX_TIMEOUT_SECONDS}"
        )

    ensure_runtime_dirs()
    if release_root is None:
        worktree = inspect_worktree(task_id)
    else:
        condition = json.loads((release_root / ".ionmc-condition.json").read_text())
        if (condition.get("experiment_id") != "experiment-v3"
                or git_text(release_root, "branch", "--show-current") != condition["integration_branch"]
                or git_text(release_root, "status", "--porcelain")):
            raise RuntimeError("Release validation requires a clean v2 integration checkout")
        worktree = {"path": release_root, "branch": condition["integration_branch"],
                    "sha": git_text(release_root, "rev-parse", "HEAD")}

    runner_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    sys.path.insert(0, str(REPO))
    from infrastructure.experiment_v3.attest import sign_with_service_key

    # V3-INFRA-010: runner_checkout_sha identifies the runner code that enforces
    # closures; a closure declared by an earlier succeeded run refuses this launch
    # (a signed refusal record is archived; nothing is executed).
    # Admission first, identically for launches and refusals: a failing storage
    # guard creates no run directory and no refusal archive.
    from infrastructure.experiment_v3.storage_guard import StorageGuard
    guard = StorageGuard(RUN_ROOT.parent)
    from infrastructure.experiment_v3.host_inputs import InputStore
    # Reclaim interrupted staging under its lock before testing free space.
    # Content objects and all archived run evidence remain untouched.
    with InputStore(RUN_ROOT.parent / "host-inputs", guard):
        pass
    guard.require()

    # Critical section (per-task lock, never held while the job runs): closure check,
    # run directory creation and the signed pre-launch inventory.
    with task_lock(task_id) as launch_lock:
        refusal = find_closure(task_id, argv, worktree["sha"])
        if refusal is not None:
            run_id, run_dir = create_run_dir(task_id)
            request = {
                "schema_version": 1,
                "run_id": run_id,
                "task_id": normalize_task_id(task_id),
                "worktree": str(worktree["path"]),
                "branch": worktree["branch"],
                "sha": worktree["sha"],
                "argv": argv,
                "timeout_seconds": timeout_seconds,
                "requested_at": utc_now(),
            }
            write_json(run_dir / "request.json", request)
            # No snapshot or input manifest exists for a refusal.
            record = {
                **request,
                "refused_by_closure": refusal,
                "succeeded": False,
                "exit_code": None,
                "timed_out": False,
                "launched": False,
                **runner_provenance(runner_sha256),
                "output_manifest_sha256": None,
                "run_directory": str(run_dir),
                "archive_inventory": write_archive_inventory(task_id, run_id, run_dir),
            }
            signed: dict = sign_with_service_key(record, "host-runner")
            write_json(run_dir / "result.json", signed)
            write_json(run_dir / "record.json", signed)
            return signed

        guard.require()  # again right before launch (admitted first, see above)
        run_id, run_dir = create_run_dir(task_id)
        provenance = runner_provenance(runner_sha256)

        # V3-INFRA-009: signed inventory of the task's other archived runs, taken
        # before launch (fail closed on any OSError) and covered by the record.
        archive_block = write_archive_inventory(task_id, run_id, run_dir)
        inventory_path = run_dir / ARCHIVE_INVENTORY_NAME

    # A release error after the run directory and inventory exist is reported, not
    # a failure (refusal records are written inside the lock and cannot carry it).
    lock_warning = (
        f"lock release failed: {launch_lock.release_error}"
        if launch_lock.release_error
        else None
    )

    request = {
        "schema_version": 1,
        "run_id": run_id,
        "task_id": normalize_task_id(task_id),
        "worktree": str(worktree["path"]),
        "branch": worktree["branch"],
        "sha": worktree["sha"],
        "argv": argv,
        "timeout_seconds": timeout_seconds,
        "requested_at": utc_now(),
    }

    write_json(run_dir / "request.json", request)

    from infrastructure.experiment_v3.host_snapshot import create
    snapshot = create(REPO, worktree["path"], worktree["sha"],
                      worktree["branch"], run_dir / "snapshot",
                      input_store=RUN_ROOT.parent / "host-inputs", guard=guard)
    input_manifest = run_dir / "input-manifest.json"
    input_manifest_hash = file_sha256(input_manifest)
    guard.require()
    # Positional on purpose: existing test stubs of build_bwrap_command take *a.
    bwrap_command = build_bwrap_command(
        snapshot, argv, run_dir / "outputs", inventory_path
    )

    started_wall = utc_now()
    started_mono = time.monotonic()

    timed_out = False

    try:
        proc = subprocess.run(
            bwrap_command,
            text=True,
            capture_output=True,
            timeout=timeout_seconds,
            check=False,
        )
        exit_code = proc.returncode
        stdout = proc.stdout
        stderr = proc.stderr
    except subprocess.TimeoutExpired as exc:
        timed_out = True
        exit_code = None
        stdout = exc.stdout or ""
        stderr = exc.stderr or ""

        if isinstance(stdout, bytes):
            stdout = stdout.decode(errors="replace")
        if isinstance(stderr, bytes):
            stderr = stderr.decode(errors="replace")

    after_sha = git_text(worktree["path"], "rev-parse", "HEAD")
    dirty_after = bool(git_text(worktree["path"], "status", "--porcelain"))
    unchanged = after_sha == worktree["sha"] and not dirty_after
    duration = time.monotonic() - started_mono
    finished_wall = utc_now()

    (run_dir / "stdout.txt").write_text(stdout, encoding="utf-8")
    (run_dir / "stderr.txt").write_text(stderr, encoding="utf-8")

    stdout_inline, stdout_truncated, stdout_total_chars = bounded_tail(
        stdout,
        MAX_INLINE_OUTPUT_CHARS,
    )

    stderr_inline, stderr_truncated, stderr_total_chars = bounded_tail(
        stderr,
        MAX_INLINE_OUTPUT_CHARS,
    )

    publication_error = None
    try:
        output_paths = publish_outputs(worktree["path"], run_dir)
    except (OSError, ValueError) as exc:
        output_paths = []
        publication_error = str(exc)

    succeeded = (not timed_out and exit_code == 0 and unchanged and publication_error is None)
    closure = None
    closure_error = None
    registry_entry = None
    registry_warning = None
    if succeeded:
        # A failed run's declaration is ignored; an invalid one fails the run closed.
        closure, closure_error = read_closure_declaration(
            run_dir / "outputs", task_id, argv, release=release_root is not None
        )
        if closure is not None:
            closure["declared_by"] = run_id
            publication: tuple[dict, str | None] | None = None
            publish_error: OSError | None = None
            release_error: str | None = None
            try:
                # Registry entry first: the closure exists from this write onward.
                # Under the task lock, so every run directory created before the
                # publication is listed by any later (probe) inventory.
                with task_lock(task_id) as publish_lock:
                    try:
                        publication = write_closure_registry_entry(
                            task_id, run_id, closure
                        )
                    except OSError as exc:  # classified by the call: pre-publication
                        publish_error = exc
                release_error = publish_lock.release_error
            except TaskLockError:
                closure = None
                closure_error = (
                    "closure registry write failed before publication: "
                    "task lock unavailable"
                )
            if publish_error is not None:
                closure = None
                closure_error = (
                    "closure registry write failed before publication: "
                    f"{type(publish_error).__name__}"
                )
            elif publication is not None:
                registry_entry, registry_warning = publication
                if release_error is not None:
                    lead = (
                        "registry entry published"
                        if registry_entry["status"] == "published"
                        else "registry publication indeterminate"
                    )
                    note = f"{lead}; lock release failed: {release_error}"
                    registry_warning = (
                        note if registry_warning is None else f"{registry_warning}; {note}"
                    )
                if registry_entry["status"] != "published":
                    # The closure may be live: keep it visible, but the declaring
                    # run is not usable as a witness.
                    succeeded = False
        if closure_error is not None:
            succeeded = False

    result = {
        "schema_version": 1,
        "run_id": run_id,
        "task_id": normalize_task_id(task_id),
        "worktree": str(worktree["path"]),
        "branch": worktree["branch"],
        "sha": worktree["sha"],
        "dirty_before": False,
        "execution_snapshot": str(snapshot),
        "input_manifest": str(input_manifest),
        "input_manifest_sha256": input_manifest_hash,
        "dirty_after": dirty_after,
        "sha_after": after_sha,
        "committed_state_unchanged": unchanged,
        "argv": argv,
        "started_at": started_wall,
        "finished_at": finished_wall,
        "duration_seconds": duration,
        "exit_code": exit_code,
        "timed_out": timed_out,
        "stdout_file": str(run_dir / "stdout.txt"),
        "stderr_file": str(run_dir / "stderr.txt"),
        "stdout": stdout_inline,
        "stderr": stderr_inline,
        "stdout_truncated": stdout_truncated,
        "stderr_truncated": stderr_truncated,
        "stdout_total_chars": stdout_total_chars,
        "stderr_total_chars": stderr_total_chars,
        "run_directory": str(run_dir),
        "output_paths": output_paths,
        "output_publication_error": publication_error,
        "succeeded": succeeded,
        "launched": True,
        **provenance,
        "closure": closure,
        "closure_error": closure_error,
        "closure_registry_entry": registry_entry,
        "closure_registry_warning": registry_warning,
        "task_lock_warning": lock_warning,
    }

    result["stdout_sha256"] = hashlib.sha256(stdout.encode("utf-8")).hexdigest()
    result["stderr_sha256"] = hashlib.sha256(stderr.encode("utf-8")).hexdigest()
    result["output_manifest_sha256"] = output_manifest_sha256(run_dir / "outputs")
    result["archive_inventory"] = archive_block

    # V3-INFRA-002: Ed25519 attestation by the service-held key (additive field).
    result = sign_with_service_key(result, "host-runner")

    write_json(run_dir / "result.json", result)
    write_json(run_dir / "record.json", result)
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--task-id", required=True)
    parser.add_argument(
        "--timeout-seconds",
        type=int,
        default=600,
    )
    parser.add_argument(
        "argv",
        nargs=argparse.REMAINDER,
        help="command argv, preferably after --",
    )

    args = parser.parse_args()

    argv = args.argv
    if argv and argv[0] == "--":
        argv = argv[1:]

    try:
        result = run_validation(
            task_id=args.task_id,
            argv=argv,
            timeout_seconds=args.timeout_seconds,
        )
    except Exception as exc:
        print(
            json.dumps(
                {
                    "status": "failed",
                    "error": str(exc),
                },
                indent=2,
            )
        )
        return 1

    print(json.dumps(result, indent=2))
    return 0 if result["succeeded"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

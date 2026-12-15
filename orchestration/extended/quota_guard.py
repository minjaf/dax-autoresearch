#!/usr/bin/env python3
"""Read Codex quota and supervise registered processes in this research project (Linux)."""
import argparse
import contextlib
import ctypes
import fcntl
import json
import os
from pathlib import Path
import secrets
import selectors
import signal
import subprocess
import sys
import time

FLOOR = 50
INTERVAL = 15
SCRIPT = Path(__file__).resolve()
BOOT = Path("/proc/sys/kernel/random/boot_id").read_text().strip()


def read_quota():
    # No thread/* or turn/* methods are used. Stderr may contain local account details.
    with subprocess.Popen(["codex", "app-server"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL, bufsize=0) as server:
        def send(payload):
            server.stdin.write((json.dumps(payload) + "\n").encode())
        buffer = bytearray()

        def receive(identifier):
            deadline = time.monotonic() + 20
            with selectors.DefaultSelector() as reader:
                reader.register(server.stdout, selectors.EVENT_READ)
                while time.monotonic() < deadline:
                    while b"\n" in buffer:
                        line, _, tail = buffer.partition(b"\n")
                        buffer[:] = tail
                        message = json.loads(line)
                        if message.get("id") == identifier:
                            if "result" not in message:
                                raise RuntimeError("rate-limit RPC returned an error")
                            return message["result"]
                    if not reader.select(max(0, deadline - time.monotonic())):
                        break
                    chunk = os.read(server.stdout.fileno(), 65536)
                    if not chunk:
                        raise RuntimeError("rate-limit RPC closed")
                    buffer.extend(chunk)
            raise TimeoutError("rate-limit RPC timed out")

        try:
            send({"id": 1, "method": "initialize", "params": {
                "clientInfo": {"name": "quota_guard", "version": "1.0"}, "capabilities": {}}})
            receive(1)
            send({"method": "initialized", "params": {}})
            send({"id": 2, "method": "account/rateLimits/read", "params": {}})
            return summarize(receive(2))
        finally:
            server.terminate()
            try:
                server.wait(timeout=3)
            except subprocess.TimeoutExpired:
                server.kill()


def summarize(result):
    bucket = result.get("rateLimits") or (result.get("rateLimitsByLimitId") or {}).get("codex") or {}
    windows = {}
    for name in ("primary", "secondary"):
        window = bucket.get(name) or {}
        used = window.get("usedPercent")
        if type(used) in (int, float) and 0 <= used <= 100:
            windows[name] = {"remaining_percent": 100 - used,
                             "duration_minutes": window.get("windowDurationMins"),
                             "resets_at": window.get("resetsAt")}
    blocked = (result.get("ordinaryUsageAllowed") is False or
               bucket.get("spendControlReached") is True or bool(bucket.get("rateLimitReachedType")))
    weekly = [w["remaining_percent"] for w in windows.values() if w["duration_minutes"] == 10080]
    if not weekly:
        raise RuntimeError("account returned no identifiable 10080-minute weekly quota window")
    remaining = min(weekly)
    return {"allowed": remaining > FLOOR and not blocked, "floor_percent": FLOOR,
            "weekly_remaining_percent": remaining, "weekly_at_or_below_floor": remaining <= FLOOR,
            "provider_blocked": blocked, "windows": windows}


def private_dir(project):
    state = project / ".quota"
    state.mkdir(mode=0o700, exist_ok=True)
    if state.is_symlink() or state.stat().st_uid != os.getuid() or state.stat().st_mode & 0o077:
        raise RuntimeError(".quota must be a private directory owned by this user")
    ignore = state / ".gitignore"
    try:
        with ignore.open("x") as ignored:
            ignored.write("*\n")
    except FileExistsError:
        pass
    return state


def save(path, data):
    temp = path.with_name(path.name + "." + secrets.token_hex(6))
    try:
        with temp.open("x") as out:
            json.dump(data, out)
            out.write("\n")
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def guarded(lock):
    @contextlib.contextmanager
    def hold():
        with lock.open("a") as file:
            fcntl.flock(file, fcntl.LOCK_EX)
            yield
    return hold()


def process_identity(pid):
    path = Path("/proc") / str(pid)
    stat = (path / "stat").read_text().rsplit(")", 1)[1].split()
    return {"uid": path.stat().st_uid, "pid": pid, "pgid": int(stat[2]), "sid": int(stat[3]),
            "started": int(stat[19]), "boot": BOOT}


def valid_group(record):
    # The registration can only identify this still-live session leader, including across reboot.
    try:
        pid = record["identity"]["pid"]
        if type(pid) != int or pid <= 1:
            return False
        current = process_identity(pid)
        argv = (Path("/proc") / str(pid) / "cmdline").read_bytes().split(b"\0")
        return (record["identity"] == current and current["uid"] == os.getuid() and
                current["sid"] == current["pgid"] == pid and
                len(argv) >= 5 and argv[1] == os.fsencode(SCRIPT) and argv[2] == b"_member" and
                argv[3] == str(record["id"]).encode())
    except (FileNotFoundError, ProcessLookupError, PermissionError, KeyError, TypeError, ValueError):
        return False


def groups(state):
    active = []
    for path in state.glob("job-*.json"):
        record = json.loads(path.read_text())
        if valid_group(record):
            active.append(record)
        else:
            path.unlink(missing_ok=True)
    return active


def signal_registered(records, sig):
    for record in records:
        if valid_group(record):
            try:
                os.killpg(record["identity"]["pid"], sig)
            except ProcessLookupError:
                pass


def stop_groups(state, records):
    save(state / "last-stop.json", {"time": int(time.time()), "jobs": [r["id"] for r in records]})
    signal_registered(records, signal.SIGTERM)
    deadline = time.monotonic() + 8
    while any(valid_group(r) for r in records) and time.monotonic() < deadline:
        time.sleep(0.25)
    signal_registered(records, signal.SIGKILL)


def checked_state(state):
    # Caller holds registry.lock. A weekly crossing is terminal for this run, even after reset.
    snapshot = read_quota()
    marker = state / "STOP"
    if snapshot["weekly_at_or_below_floor"] and not marker.exists():
        save(marker, {"time": int(time.time()), "weekly_remaining_percent":
                      snapshot["weekly_remaining_percent"], "reason": "weekly_at_or_below_50"})
    if marker.exists():
        snapshot["terminal_stop"] = True
        snapshot["allowed"] = False
        active = groups(state)
        if active:
            stop_groups(state, active)
    save(state / "last-check.json", {"time": int(time.time()), **snapshot})
    return snapshot


def watch(state):
    while True:
        with guarded(state / "registry.lock"):
            if (state / "STOP").exists():
                active = groups(state)
                if active:
                    stop_groups(state, active)
                return 0
            try:
                snapshot = checked_state(state)
                if snapshot.get("terminal_stop"):
                    return 0
            except (OSError, RuntimeError, ValueError) as error:
                save(state / "last-check.json", {"time": int(time.time()),
                                                 "error": type(error).__name__})
        time.sleep(INTERVAL)


def ensure_watch(state):
    with (state / "watch.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return
        # The child inherits this exact locked open-file description.
        with (state / "watch.log").open("ab") as log:
            subprocess.Popen([sys.executable, str(SCRIPT), "_watch", str(state), str(lock.fileno())],
                             stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                             pass_fds=(lock.fileno(),), start_new_session=True)


def member(token, pipe, args):
    # The session leader persists to authenticate the group until the command and its children exit.
    if os.read(pipe, 1) != b"+":
        return 1
    os.close(pipe)
    if ctypes.CDLL(None, use_errno=True).prctl(36, 1, 0, 0, 0) != 0:  # PR_SET_CHILD_SUBREAPER
        raise RuntimeError("could not become a child subreaper")
    signal.signal(signal.SIGTERM, lambda *_: None)
    proc = subprocess.Popen(args)
    result = proc.wait()
    try:
        while True:
            os.wait()
    except ChildProcessError:
        return result if result >= 0 else 128 - result


def launch(project, args):
    workdir = args.workdir.resolve(strict=True) if args.workdir else project
    # Preserve the three original Codex session directories across research phases.
    scientists = {(project.parent / "scientists" / name)
                  for name in ("genomics", "physiology", "student")}
    if workdir != project and project not in workdir.parents and workdir not in scientists:
        raise ValueError("working directory must be within the registered project")
    state = private_dir(project)
    if not args.command:
        raise ValueError("supply a command after --")
    cmd = args.command[1:] if args.command[0] == "--" else args.command
    if not cmd:
        raise ValueError("missing command")
    with guarded(state / "registry.lock"):
        if (state / "STOP").exists():
            raise RuntimeError("project is stopped; explicit user restart required")
        snapshot = checked_state(state)
        if not snapshot["allowed"]:
            reason = "weekly floor reached" if snapshot.get("terminal_stop") else "provider disallows usage"
            raise RuntimeError(reason)
        ensure_watch(state)
        token = secrets.token_hex(12)
        job_file = state / ("job-" + token + ".json")
        reader, writer = os.pipe()
        try:
            with contextlib.ExitStack() as files:
                log = files.enter_context((state / (token + ".log")).open("ab")) if args.detach else None
                keyboard = (files.enter_context(Path(args.input).open("rb")) if args.input
                            else (subprocess.DEVNULL if args.detach else None))
                proc = subprocess.Popen([sys.executable, str(SCRIPT), "_member", token, str(reader), *cmd],
                                        cwd=workdir, stdin=keyboard, stdout=log, stderr=log,
                                        start_new_session=True, pass_fds=(reader,))
                record = {"id": token, "identity": process_identity(proc.pid), "label": args.label,
                          "workdir": os.path.relpath(workdir, project)}
                save(job_file, record)
            with (state / "launches.jsonl").open("a") as ledger:
                ledger.write(json.dumps({"time": int(time.time()), **record}) + "\n")
                os.write(writer, b"+")
        finally:
            os.close(reader)
            os.close(writer)
    if args.detach:
        print(json.dumps({"job": token, "pid": proc.pid, "log": str(state / (token + ".log"))}))
        return 0
    try:
        return proc.wait()
    except KeyboardInterrupt:
        signal_registered([record], signal.SIGTERM)
        return 130
    finally:
        if proc.poll() is not None:
            job_file.unlink(missing_ok=True)


def main():
    os.umask(0o077)
    args = sys.argv[1:]
    if args and args[0] == "_member":
        return member(args[1], int(args[2]), args[3:])
    if args and args[0] == "_watch":
        os.fstat(int(args[2]))
        return watch(Path(args[1]))
    parser = argparse.ArgumentParser(description=__doc__)
    # Support both the private runtime and the public repository layout.
    root = SCRIPT.parent.parent
    if SCRIPT.parent.name == "extended":
        root = SCRIPT.parents[2] / "extended"
    parser.add_argument("--project", type=Path, default=root)
    subs = parser.add_subparsers(dest="action", required=True)
    subs.add_parser("status")
    subs.add_parser("jobs")
    subs.add_parser("watch-start")
    subs.add_parser("finish", help="stop this project after all registered jobs have finished")
    subs.add_parser("rearm", help="deliberately restart a stopped run after user authorization")
    start = subs.add_parser("run")
    start.add_argument("--label", default="research")
    start.add_argument("--workdir", type=Path, help="command working directory inside the project")
    start.add_argument("--detach", action="store_true")
    start.add_argument("--input", help="file to provide on standard input")
    start.add_argument("command", nargs=argparse.REMAINDER)
    parsed = parser.parse_args()
    project = parsed.project.resolve(strict=True)
    if parsed.action != "run":
        state = private_dir(project)
        with guarded(state / "registry.lock"):
            if parsed.action == "jobs":
                print(json.dumps(groups(state)))
                return 0
            if parsed.action == "finish":
                if groups(state):
                    raise RuntimeError("registered jobs remain active")
                if not (state / "STOP").exists():
                    save(state / "STOP", {"time": int(time.time()), "reason": "run_completed"})
                print((state / "STOP").read_text())
                return 0
            if parsed.action == "rearm":
                if not read_quota()["allowed"]:
                    raise RuntimeError("weekly quota or provider unavailable for restart")
                (state / "STOP").unlink(missing_ok=True)
            snapshot = checked_state(state)
            if parsed.action in ("watch-start", "rearm") and not snapshot.get("terminal_stop"):
                ensure_watch(state)
            print(json.dumps(snapshot, sort_keys=True))
            return 0 if snapshot["allowed"] else 2
    return launch(project, parsed)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"quota guard: {error}", file=sys.stderr)
        sys.exit(2)

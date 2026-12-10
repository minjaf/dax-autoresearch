#!/usr/bin/env bash
# Run a low-effort Luna worker through the signed-in Codex CLI.
set -euo pipefail
umask 077
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
project=$(realpath -e -- "${DAX_PROJECT:-$(dirname -- "$script_dir")}")
model=${DAX_WORKER_MODEL:-gpt-6-luna}
case "$model" in
    gpt-6-luna|gpt-5.6-luna) ;;
    *) echo "Choose a supported Luna model with DAX_WORKER_MODEL" >&2; exit 2 ;;
esac

detach=false
workdir=$project
while (( $# )); do
    case "$1" in
        --detach) detach=true; shift ;;
        --workdir) [[ $# -ge 2 ]] || exit 2; workdir=$(realpath -e -- "$2"); shift 2 ;;
        --) shift; break ;;
        *) break ;;
    esac
done
if (( $# != 2 )); then
    echo "Usage: cheap_worker.sh [--detach] [--workdir DIR] PROMPT_FILE FINAL_ANSWER_FILE" >&2
    exit 2
fi
if [[ ! -d "$workdir" || ("$workdir" != "$project" && "$workdir" != "${project%/}/"*) ]]; then
    echo "Working directory must be inside the project" >&2
    exit 2
fi
prompt=$(realpath -e -- "$1")
final=$(realpath -m -- "$2")
[[ -f "$prompt" && -r "$prompt" ]] || { echo "Unreadable prompt" >&2; exit 2; }
mkdir -p -- "$(dirname -- "$final")"
cd -- "$workdir"
command=(codex -a never exec --skip-git-repo-check --model "$model"
         -c 'model_reasoning_effort="low"' --sandbox workspace-write --cd "$workdir"
         --json --output-last-message "$final" -)
if [[ "$detach" == false ]]; then
    exec "${command[@]}" < "$prompt"
fi

# Keep the existing detached-job receipt and log location. A new session lets
# the provider finish after the launching terminal closes.
exec python3 - "$project" "$prompt" "${command[@]}" <<'PY'
import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile

project, prompt, *command = sys.argv[1:]
logs = Path(project) / ".quota"
logs.mkdir(mode=0o700, exist_ok=True)
if logs.is_symlink() or logs.stat().st_uid != os.getuid() or logs.stat().st_mode & 0o077:
    sys.exit("Worker log directory must be private and owned by the current user")
try:
    with (logs / ".gitignore").open("x") as ignore:
        ignore.write("*\n")
except FileExistsError:
    pass
with open(prompt, "rb") as source, NamedTemporaryFile(dir=logs, suffix=".log", delete=False) as log:
    child = subprocess.Popen(command, stdin=source, stdout=log, stderr=subprocess.STDOUT,
                             start_new_session=True)
    path = Path(log.name)
print(json.dumps({"job": path.stem, "pid": child.pid, "log": str(path)}))
PY

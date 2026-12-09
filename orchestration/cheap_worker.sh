#!/usr/bin/env bash
# Run a project worker using the low-effort Luna model and the shared quota guard.
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
project=${DAX_PROJECT:-$(dirname -- "$script_dir")}
model=${DAX_WORKER_MODEL:-gpt-6-luna}
case "$model" in
    gpt-6-luna|gpt-5.6-luna) ;;
    *) echo "Choose a supported Luna model with DAX_WORKER_MODEL" >&2; exit 2 ;;
esac
detached=()
workdir=$project
while (( $# )); do
    case "$1" in
        --detach) detached+=(--detach); shift ;;
        --workdir) [[ $# -ge 2 ]] || exit 2; workdir=$(realpath -e -- "$2"); shift 2 ;;
        --) shift; break ;;
        *) break ;;
    esac
done
if (( $# != 2 )); then
    echo "Usage: cheap_worker.sh [--detach] [--workdir DIR] PROMPT_FILE FINAL_ANSWER_FILE" >&2
    exit 2
fi
prompt=$(realpath -e -- "$1")
final=$(realpath -m -- "$2")
[[ -r "$prompt" ]] || { echo "Unreadable prompt" >&2; exit 2; }
mkdir -p -- "$(dirname -- "$final")"
exec python3 "$script_dir/quota_guard.py" --project "$project" run \
    --workdir "$workdir" --label "worker:$(basename -- "$prompt")" "${detached[@]}" --input "$prompt" -- \
    codex -a never exec --skip-git-repo-check --model "$model" \
        -c 'model_reasoning_effort="low"' --sandbox workspace-write --cd "$workdir" \
        --json --output-last-message "$final" -

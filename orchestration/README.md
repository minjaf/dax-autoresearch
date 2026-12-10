# Running researchers and workers on Linux

Start a worker from the project's private compute checkout with a signed-in Codex CLI. Paths to the prompt and final answer are relative to the launching directory. The worker runs inside the selected project subdirectory. Newly created outputs are private to the current user.

```sh
bash orchestration/cheap_worker.sh --workdir experiments/E01-atlas prompts/worker.md runs/worker-result.md
```

The launcher selects `gpt-6-luna` at low reasoning effort. Its foreground output is Codex JSONL, including the thread ID. It saves the final answer in the supplied path and returns the CLI exit status. Set `DAX_WORKER_MODEL=gpt-5.6-luna` to use the other supported Luna model, or `DAX_PROJECT` to select a different project root.

Add `--detach` to start a Linux session that can outlive the launching terminal. The receipt gives the job ID, PID and path to a private JSONL log. Detached launches require Python 3 and combine the CLI's stdout and stderr in that log.

## Resume an existing scientist or worker

Use the original private working directory, thread ID and researcher model. Give each continuation its own output and log paths. For a scientist review, with the prompt and output paths set to absolute paths:

```sh
umask 077
cd -- "$original_workdir"
codex -a never exec resume --skip-git-repo-check --model gpt-6.2-astra \
    -c 'model_reasoning_effort="ultra"' --json --output-last-message "$review" \
    "$thread_id" - < "$prompt" > "$log"
```

For a resumed worker, use its original Luna model and `model_reasoning_effort="low"`. The CLI reports provider-enforced limits directly. The three-round research protocol sets the study endpoint.

## Historical December 9 run

The initial run used `quota_guard.py` to stop when weekly allowance fell below 5%. The historical stop marker and logs are preserved privately. The December 10 continuation uses the direct CLI launch and resume paths above. They run independently of the historical stop and weekly usage readings.

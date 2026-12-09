# Running researchers and workers on Linux

Run these commands from the project checkout with Python 3.9+ and a signed-in Codex CLI. Each checkout uses a separate private process registry under `.quota/`. Use the same checkout for every phase that should share its quota watchdog. The registry's local Git ignore file excludes the state and logs from normal commits.

```sh
python3 orchestration/quota_guard.py status
python3 orchestration/quota_guard.py run --label researcher -- your-research-command
python3 orchestration/quota_guard.py run --label worker --input prompt.md -- your-worker-command
bash orchestration/cheap_worker.sh --detach --workdir experiments/E01-atlas prompt.md runs/worker-result.md
python3 orchestration/quota_guard.py jobs
```

Both launchers accept `--workdir DIR` within the project. The guard keeps one shared registry and changes the child’s working directory. The Luna wrapper also passes the same directory to Codex using `--cd`. Codex persists its thread, whose ID is reported in the JSONL output.

The first command calls the local Codex app-server `account/rateLimits/read` RPC. It opens no thread or turn. The launcher identifies the **10,080-minute weekly window** in either primary or secondary position. At **less than 5% weekly quota remaining**, it records a private `.quota/STOP`, sends TERM to verified project groups, waits eight seconds and uses KILL for groups still running. At exactly 5% a job may start. Shorter windows are displayed for context. A provider refusal pauses new launches. A missing weekly window or unavailable measurement blocks new launches and the watchdog retries. A verified weekly stop persists across resets. After the user deliberately authorizes a new run, use `python3 orchestration/quota_guard.py rearm` to clear it if the provider and weekly quota permit.

The independent watchdog checks every 30 seconds, including when no jobs are running. It can start explicitly with `python3 orchestration/quota_guard.py watch-start` and is started automatically by a job launch. Status checks and new launches also record a verified crossing. Monitoring ends when the terminal marker is present. The percentage can move between checks.

Run jobs in the foreground inside tmux, or add `--detach` before `--` to log the child process to `.quota/<job-id>.log`. The launcher records the Linux boot ID, UID, start time, session ID and process group of its dedicated supervisor. The supervisor stays with the command and its descendants. Launch child workers through this guard if they create separate sessions or process groups. Latest readings and quota stops are in `.quota/last-check.json` and `.quota/last-stop.json`.

`cheap_worker.sh` uses `gpt-6-luna` with low reasoning effort. Its stdout is Codex JSONL, and its second argument receives the final answer. The detached form prints the job ID and log path immediately. Set `DAX_WORKER_MODEL=gpt-5.6-luna` to select the other supported Luna model, or `DAX_PROJECT` to register work against a specific project root. Set `--project` before the subcommand when invoking the Python guard directly. The generic launcher preserves its command's stdin, stdout and exit status in the foreground.

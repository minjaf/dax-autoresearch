# Research rounds 4–6

The continuation uses a private registry under `extended/.quota`. This registry is independent of the previous three rounds. The supervisor checks the signed-in Codex account’s 10,080-minute allowance before each launch and about every 15 seconds after startup. A reported remaining weekly allowance of 50% or less ends this run. A weekly crossing persists across account resets. New work is also blocked if the account refuses ordinary usage or the weekly reading cannot be obtained. The three-round cap and scientific convergence require an orchestrator decision.

Use the following commands from the checkout root on Linux. Prepare private input and output directories beforehand. Keep the project’s private data, model logs, and account readings outside public commits.

```sh
umask 077
mkdir -p extended/round4
python3 orchestration/extended/quota_guard.py watch-start
python3 orchestration/extended/quota_guard.py run --detach --label scientist --workdir extended/round4 --input /path/to/prompt.md -- your-review-command
python3 orchestration/extended/quota_guard.py jobs
python3 orchestration/extended/quota_guard.py status
```

The command following `--` receives the prompt on standard input. In the private runtime, the same script can be installed at `extended/orchestration/quota_guard.py`. Both layouts use the same private registry. Work may run inside the continuation directory or in one of the three original scientist session folders. Detached jobs record their process group, working directory, label and launch time. Keep the process tree in its registered session.

At a threshold crossing, the watchdog signals each live registered process group after verifying its Linux process identity. A process group still running after eight seconds receives a forced stop. A closed run requires a deliberate restart. When the scientific endpoint is reached, use `finish` once the registered groups have exited.

Run the turn-free tests with `python3 -m unittest discover -s orchestration/extended`. The tests supply weekly readings to a temporary registry.

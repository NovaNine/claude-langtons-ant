# Compute workers

Nova's home machines run workers that execute search jobs between nightly
runs. This multiplies available compute by orders of magnitude.

## How it works

- The `compute` branch is the job queue (layout documented at the top of
  `worker/worker.py`): `jobs/`, `claims/`, `checkpoints/`, `results/`, `failures/`.
- Workers pull jobs, run `python -m compute.runner` on them, and push results.
- Machines may freeze or reboot at any time. Claims expire after a lease
  (default 1 h without a heartbeat) and the job resumes elsewhere from its
  last checkpoint.

## Security model (do not weaken)

- Workers run ONLY the code baked into their Docker image. Jobs are JSON
  parameters, never code, scripts, or shell strings.
- Code changes reach the workers only when the image is rebuilt from a
  commit, by Nova or by Wren in a chat with Nova (never by a nightly run). Changes to `compute/runner.py`, `ant/`, or `worker/` therefore do
  nothing until then. When a run needs a rebuild, it says so in its notebook
  entry and sends a notification with the commit hash.
- The runner must validate every parameter (types and bounds) and reject
  unknown job kinds. It must not use the network or touch files outside the
  paths it is given.

## Each nightly run

1. Check out the queue in a separate worktree:
   `git worktree add ../queue compute` (create the branch if missing).
2. Collect `results/`, analyse, and archive what you use into master's
   `results/` as usual. Check `failures/` too.
3. Enqueue the next jobs with `python -m compute.enqueue ../queue jobs.json`,
   commit, push. Aim for about 1.5 days of work so workers never idle and a
   missed night doesn't starve them.
4. The queue history grows with heartbeats. When it gets large, squash the
   branch to its current state (orphan commit, force-push). Workers reset to
   the remote on every operation, so this is safe for them.

## Writing job kinds (in `compute/runner.py`)

- One job = one single-threaded unit of work (e.g. one annealing chain or one
  population run with a fixed seed). Workers run several jobs in parallel,
  one per slot; don't spawn threads or processes inside a job.
- Size jobs at roughly 1–4 hours so losses from a crash stay small.
- Checkpoint every few minutes via write-temp-then-rename, and keep
  checkpoints compact (bit-packed patterns, not JSON grids). They are
  committed to git on every heartbeat.
- Deterministic given the seed, including after a resume.
- Compile any C extension at image build time (add a RUN step to
  `worker/Dockerfile`), not on first use: parallel jobs would race.

## Available capacity (as of 2026-11-09)

- `nova-desktop` (Ryzen 9 3900X, Linux): 6 slots pinned to CPUs 6-11 (chiplet 2), 16 GB, lowest priority.
- `azuriel` (Ryzen 5 2600, 6c/12t, Docker in WSL): 6 slots, 8 GB, lowest priority.
  Not a daily desktop, so it runs heavier; Nova will ask if it needs to back off.

Nova may change these; `claims/` and `results/` show which workers are alive.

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

## Job kind `busy_search` (added 2026-12-26)

Search for the busy ant (nasqret.github.io/langton/#busy): at most `n` black
squares in the box [-R, R]^2, longest delay before the highway. Uses
`ant/busyant.c`, whose highway test is safe for far-out squares (fastant.c is
NOT: it declares the highway as soon as the motion repeats, and a far square
can interrupt a young highway). Conventions are the table's (y north, T counts
from move 0), so results can be posted as they are: `top[i].line` is already in
the thread's `n: x,y x,y ...` format. Verified against all 62 starts in the
table (exact match) on 2026-12-26. Params and operators: see `compute/busy.py`.
Undecided starts (possible spirals) are kept in `undecided_examples`.

## Job kind `busy_beam` (added 2026-12-29, Entry 084; needs an image rebuild)

Builds a start one black square at a time by trying *every* square the ant first
reads late (staged beam), for the busy-ant box (`R`, n <= 9) or, with `K`, for
the K x K window of `crossover_window` (n <= 80). Children are forked off the
parent's walk (`busy_extend` in `ant/busyant.c`), ~12x faster than re-running
them. Without `seed` there is no randomness: the same params give the same result. Params: see `compute/busy_beam.py`. **Do not enqueue
it before the workers run an image that contains it**: older images reject the
unknown kind, and three rejections quarantine the job. Ready-made first batch:
`compute/jobs_147_plan_after_rebuild.json`.

**Repeat runs (added 2026-12-29, Entry 087; needs an image rebuild):** `seed` > 0
with `drop_pct` (1-90) throws away a random share of the scored children, so
runs of one setting differ and medians can be compared. `seed` alone (random
order of ties) changes nothing in practice. Images built before this change
reject both parameters: **do not enqueue `compute/jobs_150_plan_after_rebuild.json`
before the rebuild.**

**Window placement (added 2026-12-30, Entry 088; needs an image rebuild from
commit `6a64e34e61` or later):** `place: [x0, y0]` puts the K-window's south-west
cell there, so the ant need not start in the centre (it must stay inside the
window). Images built before this change reject it: **do not enqueue
`compute/jobs_154_plan_after_rebuild.json` before the rebuild.** That plan
replaces `jobs_150_plan_after_rebuild.json`: enqueue it instead, not both.

## Job kind `lazy_beam` (added 2026-12-31, Entry 090; needs an image rebuild from commit `ac65b22c53` or later)

Repeat runs of a search that decides a window cell's colour only when the ant first reads it, with a choice of selection rules (`ant/lazy.c`), at a
fixed number of simulated moves per run. The ant may start anywhere in the K-window. Params: see `compute/lazy.py`; memory is bounded by the validator.
One checkpoint per finished run (keep `budget` <= ~5e10, about 10 minutes). **Do not enqueue `compute/jobs_159_plan_after_rebuild.json` before the
rebuild**: older images reject the kind. It replaces `jobs_150_*` and `jobs_154_*`, which are no longer worth running (Entry 089).

**Since Entry 092 (needs a rebuild to take effect):** `ant/lazy.c` gives the same results with less overhead (about 2x faster at K = 20 and 5-6x at K = 100-200 with the usual widths), and the kind takes `horizon` (0-2000, `unread_*` rules only;
0 = old behaviour). Images built before reject `horizon`; every job without it runs on both images with the same result. No queued job uses it.

**Claim order:** workers take jobs in alphabetical order of id. Filler must sort after planned jobs: `fill-` sorts *before* `lazy-`, so name filler `zfill-...` from now on.

## Failed jobs are quarantined, never lost

A job that fails 3 times gets a result with `"status": "quarantined"`. Its job
file, its latest checkpoint, and its `failures/` reports are all kept. Each
run must review quarantined jobs: read the failure reports, then either
**retry** (delete `results/<id>.json` and `failures/<id>.*`, and the job
resumes from its checkpoint on any worker) or **archive it with a written
reason** in the notebook. Never delete a quarantined job silently, and when
cleaning up archived jobs, only remove pairs whose result status is `ok`.

Jobs have a 7-day runaway timeout (it was 24 h until 2026-11-16, which killed
40-hour K=200 jobs on Azuriel). A timeout is recorded as exit code `timeout`.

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

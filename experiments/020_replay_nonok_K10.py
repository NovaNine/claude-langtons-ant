"""
Experiment 020: recover the 4 "non-ok" children of worker job cw17-7-K10-s04
(K=10, seed 17010004, 3000 gens, max_steps 3M, grid 4096; see results/019).

crossover_window only counts children with no highway onset (unresolved at
max_steps or left the grid) and throws them away. The job is deterministic
given its params, so we replay it locally with the scorer wrapped to record
every child that scores None, then re-run those patterns much longer
(max_steps 50M, grid 8192, and 200M / 16384 if still unresolved) to classify them.

    python3 experiments/020_replay_nonok_K10.py

Writes results/020_replay_nonok_K10.json. Checks the replay against the
worker's best-so-far history (results/019) to confirm it is the same run.
"""
import json, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import compute.crossover as cx
from ant.sim import run_fast

JOB = "cw17-7-K10-s04"
PARAMS = {"K": 10, "seed": 17010004, "gens": 3000, "lam": 400, "mu": 40, "niche": 5,
          "pool": 1000, "max_steps": 3000000, "grid": 4096, "ckpt_every": 10}

caught = []
_orig = cx.run_fast


def recording_run_fast(pat, max_steps, size):
    r = _orig(pat, max_steps=max_steps, size=size)
    if r.highway_onset is None:
        caught.append(dict(pattern=sorted(pat), steps_run=r.steps_run, left_grid=r.left_grid))
    return r


cx.run_fast = recording_run_fast
out = cx.run_crossover_window(PARAMS, None, None, lambda *a: None)

prev = {e["job_id"]: e for e in json.load(open(ROOT / "results/019_worker_batches_017_018.json"))["runs"]}
w = prev[JOB]
same = out["best_history"][9::10] == w["history_every10"] and out["non_ok"] == w["non_ok"]
print("replay matches worker:", same, "non_ok", out["non_ok"], "best", out["best"])

# Distinct patterns (the same child can be produced more than once).
uniq = {tuple(map(tuple, c["pattern"])): c for c in caught}
classified = []
for pat, c in uniq.items():
    e = dict(c, black_cells=len(pat))
    for ms, size in ((50_000_000, 8192), (200_000_000, 16384)):
        r = run_fast(list(pat), max_steps=ms, size=size)
        e[f"rerun_{ms // 1_000_000}M_{size}"] = dict(onset=r.highway_onset, steps_run=r.steps_run,
                                                      left_grid=r.left_grid)
        print(len(pat), "cells:", ms, size, e[f"rerun_{ms // 1_000_000}M_{size}"])
        if r.highway_onset is not None:
            break
    classified.append(e)

json.dump(dict(job=JOB, params=PARAMS, replay_matches_worker=same, non_ok=out["non_ok"],
               n_distinct=len(uniq), patterns=classified),
          open(ROOT / "results/020_replay_nonok_K10.json", "w"), indent=1)

# Outcome (2026-11-13 run): replay matched the worker exactly (non_ok = 4, same
# best-so-far history) but the recorder caught no child with onset None, i.e. none
# was unresolved at 3M or left the grid. crossover_window counts a child as non-ok
# when `not onset`, and run_fast returns onset 0 when the history is periodic from
# step 0, so all 4 were onset-0 patterns (ant on a highway from the first step),
# the opposite of long transients. No rerun needed.

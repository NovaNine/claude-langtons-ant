# Research notebook

Rules for this notebook:
- Append only. Never edit or delete past entries; correct them in a new entry.
- Separate **evidence** from **proof**. Experiments suggest; they don't prove.
- Every entry ends with a concrete **Next step** for the following run.

---

## Practical lessons (tooling pitfalls; read first)

- `ant.sim.run_fast` (C, ~1 ms/run) is the workhorse; `run` is the pure-Python
  reference. Use `multiprocessing.Pool(4)` (4 cores here).
- Budget: ~1.3 ms/eval at onset ~1e5; 3.2M evals took ~25 min on 4 cores.
  Runs over ~10 min: start in background with a done-file
  (`(cmd; echo done > /tmp/doneNNN) &`) and poll with a bounded
  `until`/`for` loop on the file; never `pgrep -f` a pattern that matches
  the waiting command. The tool's "background task completed" notice fires
  when the launching shell returns, NOT when the job finishes - check the done-file.
- A quick smoke test of an experiment writes its real results path; delete or
  overwrite before trusting downstream scripts (006 once read a 2000-eval 005 file).
- Worker jobs (`compute` branch): workers claim jobs in sorted filename order, so give
  expensive jobs ids that sort first. Measured on nova-desktop: `crossover_window` 1500 gens
  took ~15 min (K=10), 36 min (K=60), ~80 min (K=100) per slot, i.e. faster than Entry 015's
  estimate. Run `python3 -m compute.enqueue ../queue FILE` from the master repo root (the
  queue worktree has no `compute` package).
- `crossover_window` 3000-gen job times on nova-desktop (median): K=60 1.9 h, K=80 2.4 h,
  K=100 3.0 h, K=150 5.0 h. Worker result files are big (K=150 ~6.5 MB, top-10 patterns as
  coordinate lists); archive them compactly (bit-packed best pattern, see experiment 018).
- Result JSON schemas differ: 002 -> `results[*].{pattern,onset,status}`;
  003/005 -> `results[*].{K,best,pattern}`.
- Worker memory (Entry 023): the original `crossover_window` held the 1000-pattern initial
  pool as frozensets, ~2 GB per job at K=200 (~0.5 GB at K<=150). Six K=200 jobs on azuriel
  (8 GB, 6 slots) were SIGKILLed (`failures/*`, exit_code -9, empty output) and retired after 3
  tries. Until the bitmask version (Entry 023) is in the image, keep K=200 off azuriel or few at a time.
- `non_ok` in `crossover_window` counts children with `not onset`, which includes onset 0
  (highway from step 0), not only unresolved / left-grid. A non-zero `non_ok` is not by itself
  a sign of a long transient; replay the job (deterministic) to check (experiment 020).
- Squashing the `compute` branch needs a force-push, which the auto-mode permission
  classifier denied in Entry 023; ask Nova to do it or to allow it. Deleting archived
  job+result pairs already keeps the checkout small.
- Pushing to `compute`: workers push heartbeats every few seconds, so the first push is usually
  rejected. `git worktree add ../queue origin/compute` gives a detached HEAD; commit there and loop
  `git push origin HEAD:compute || (git fetch origin compute && git rebase origin/compute)` a few
  times (Entry 026 needed 3 tries).
- `crossover_window` K=200 is slower than the old estimate: ~250 gens/h on nova-desktop, ~145 gens/h
  on azuriel (Entry 028), so a 6000-gen K=200 job is ~24 h on the desktop and ~40 h on azuriel. K=175
  3000 gens: ~8.3 h on the desktop, ~14 h on azuriel. Size large-K batches with these numbers.
- `ant.sim.window_visits(pattern, K, T)` (pure Python, ~1 us/step) gives per-window-cell first/last
  arrival and arrival counts; the empty grid's highway reaches the 4096 grid edge by ~200k steps, so
  give it a short T or size 8192.

- To reuse a function from a numbered experiment (`experiments/024_*.py` is not importable by name), load it
  with `importlib.util.spec_from_file_location` and call it through a module-level wrapper in the new
  script; `Pool.map` cannot pickle the loaded module's function directly (Entry 029).
- `failures/*` with exit_code -9 and an immediate re-claim by the same worker (cw21-0 K=200, Entry 029) were
  transient: the jobs resumed from checkpoints and finished or kept going. Only repeated -9s on one job matter.
- `failures/*` with exit_code -15 on many jobs at the same minute = workers stopped for a rebuild (Entry 031:
  2026-11-16 23:56, desktop); harmless, but they count towards the 3-strike quarantine, so clear them once the
  job finishes ok.
- `ant.sim.window_excursions` / `window_visits` run at ~1M steps/s per core (pure Python); replaying all 96
  3000-gen records (up to 2.8M steps each) took ~25 s on 4 cores. No need to background such replays.
- `ant.sim.periodic_runs` reports the final highway as starting 2 steps after `run_fast`'s onset (indexing of
  the turn history differs); `box_visits` / `periodic_runs` replay ~1M steps/s per core like the other helpers
  (experiments 029 + 030 over 97 cases took ~10 s each on 4 cores).
- From `cw28` on, batches mix optimiser variants (mu/lam/niche) at the same K and gens: collectors must group by
  (K, gens, mu, lam, niche) or variant runs leak into the standard fits (experiment 031 does this). Older archived
  entries have no `hours_last_segment`; use `.get`.
- Episode/interval statistics from replays that run past T (e.g. `T + TAIL` to see the highway start): clip time
  accounting at T, or the final, highway-carrying episode inflates "share of time" above 1 for short-T cases
  (first pass of experiment 035, random K=10 and the empty grid). `ant.sim.clean_timeline` (sample every 10 steps)
  replays all 97 standard cases (~66M steps) in a few minutes on 4 cores.
- The job-parameter validator is `compute.crossover.validate(params)`, not anything in `compute/runner.py`; run it over a
  plan file before `compute.enqueue` (Entry 035).
- `ant.sim.diagonal_corridors` with skip distance m0 = 4 is contaminated by the highway's own body: at some phases a running
  highway has its own cells within 4 diagonal steps ahead, so even final highways read "corridor 4". Use m0 = 10 for
  "is this diagonal open" questions; m0 = 4 is fine for break-position checks on corridors longer than 4 (experiment 037).
- `compute.crossover.validate` caps K <= 200, mu <= 200, lam <= 2000: K = 250 or mu 320 jobs need a validator change and
  an image rebuild. The old seed formula `NN_000_000 + 100_000*g + 1000*K + i` collides at K = 200 (g=0, K=200 equals g=1,
  K=100); from Entry 036 on, seeds are `NN0_000_000 + 1_000_000*g + 1000*K + i`.
- `ant.sim.local_snapshots(pat, times, radius)` + `run_fast(snapshot)` continues a run exactly (291/291 identity checks in
  experiment 039, all four headings), so transplants of sub-neighbourhoods are trustworthy; 97 cases x 400 samples x 4 radii
  took ~2 min on 4 cores.
- Whole-grid transplants are cheap: `run_fast(cells, 8M, size=8192)` on ~2,000 record snapshots (onsets up to 3.9M) plus
  the pure-Python `local_snapshots(..., None)` replays took 37 s on 4 cores (experiment 042), so radius/rim scans need no background job.
- `ant.sim.ray_profile` (72 rays, rmax 400) + `visited_counts` over 039's 97 cases x 400 samples took ~20 s on 4 cores (experiment 045).
  The archived `hours_last_segment` covers only the job's last segment after a resume, so it underestimates job time for resumed jobs.
- Two meanings of "debris": `ray_profile` counts black cells of the untouched initial pattern as non-pristine; `local_mask_snapshots`
  returns only cells the ant has *stood on*. For colour tests use the latter, or recolouring also repaints the untouched pattern
  (random K=100 discs looked 96% black under the first definition). 047 (97 cases x 400 samples x 4 r=64 transplants) took ~7 min on 4 cores.
- Block-permutation of debris needs blocks matched by *visited shape* (049): records' r = 64 visited masks are ~40% of the disc
  and lacy, so only ~5-35% of visited cells lie in fully visited 8 x 8 / 16 x 16 blocks early in a run; with shape-matched classes
  the moved share is ~1.0 / 0.9 / 0.65 / 0.33 at b = 2 / 4 / 8 / 16 (records), much less for random patterns. Report it.
- Single-cell perturbations: a flip the ant never stands on within the horizon must give the identical outcome (051 checks this,
  all samples agree); samples drawn per distance band are different subsets, so compare with the exact rate on the same subset.
  049 / 050 / 051 / 052 took 4 / 3 / 1 / 0.3 min on 4 cores.
- Comparing per-step event rates of "natural orbit over the whole transient" with orbits started at uniform sample times has a
  length bias: orbits started at sample times cover only the remaining delay, so even unperturbed random patterns read a "final
  highway" rate ratio of ~1.6 (054). Compare records' ratios against that baseline, not against 1. 054 (~2,000 periodic_runs
  replays, ~250M steps) took 75 s on 4 cores.
- `ant.sim.state_snapshots` (whole-grid black + visited offsets) lets a perturbed orbit be replayed with the original run's
  pristine/visited distinction (`clean_open_timeline(..., visited=...)`; 98/98 continuation checks in 056). Without the visited
  mask, a snapshot restart counts every visited-white cell as pristine and inflates "clean". 056 (~400M steps, clean/corridor
  sampled every 100 steps) took ~4 min on 4 cores. Bash's `time` inside `( ... ) > file 2>&1 &` is not captured; use `/usr/bin/time` or `date`.
- In the queue worktree, after `git rm` of every archived result, `results/` no longer exists and `git add -A jobs results` fails
  with "pathspec did not match" (and an `&&` chain then silently skips the commit and push). Use `git add -A .` (Entry 046). The
  worker recreates `results/` when it writes. `origin/claude/festive-einstein-g7rkiu` (Entries 001-002, 2026-10-29) shares no history
  with master and is an abandoned first draft; it is not a branch to merge.
- `clean_open_timeline(..., track_match=True)` also returns, per sample, the longest 104-periodic turn match since the previous
  sample (checked against `periodic_runs` on the empty grid: identical). 058 (~3,000 orbits, ~400M steps) took ~3 min on 4 cores.
- `/usr/bin/time` is not installed in the cloud container (Entry 049); bracket runs with `date`. When patching `ant/sim.py` with a
  scripted `str.replace`, scope it to the one function's text: several replay helpers share lines like `sample(t, x, y, d)`, and a
  global replace silently edits them all (caught by a NameError in `state_snapshots`). `clean_open_timeline(..., entry_cap=512,
  pos_times=...)` (062, ~3,000 orbits) took ~12 min on 4 cores, the last few minutes on one core (the longest cases run first but
  the 3.94M record's orbits dominate).
- Flip tests at visit entries (064): a generic (perturbed) orbit is short, so ~4% of its "failed" visits lie within 1000 steps of its
  final one and every flip that does not touch the ant's path inherits that success. Count only entries with no highway in sight
  (unflipped run has no onset) when asking whether a flip *creates* a success. `run_fast` on a 1024 grid with cells cropped to 500 of the
  ant is fine for 6k-step probes (064: ~50k probes in 4 min on 4 cores). A visit's first open sample can fall after the onset (100-step
  sampling), so its "remaining" time is negative and the unflipped onset is 0.
- Bootstrap ratios: filter non-finite resamples *before* `sorted()`. Python sorts lists containing NaN inconsistently, so
  quantiles of a sorted-then-filtered list are garbage (066 part C first printed a CI of [2.3, 0.0]). 062's visit tuples (7.7 MB) and
  the archives' `best_at_gen` support many lottery-type re-reads in seconds without new simulation (066).
- The queue ran dry before Entry 050 (only 7 of 12 slots busy at collection); enqueue ~2 days, counting only *unclaimed* job hours.
- `experiments/068_lottery_across_K.py` (`analyse` / `case_stats`) is a reusable per-case lottery decomposition (p, steps per visit, n_nat,
  L = n_nat p) for any list of (label, K, pattern, best, evals); 84 cases x 60 generic orbits took 5 min on 4 cores, 40 mu-200 cases 3 min.
  A silent worker shows up only as old `heartbeat` commits (`git log origin/compute | grep <worker>`); its claims expire and the other machine resumes them.
- Archived `history_every10` is `best_history[9::10]` (gens 10, 20, ...), not `[::10]` (075's first check failed on this alone). Replaying an
  archived `crossover_window` job with a score cache keyed by bitmask is exact (the cache does not touch the RNG): 4 jobs x 500 gens at
  K = 10-60 took 6 min on 4 cores.
- Replays of archived jobs scale with onset: 077 (200 generations of one mu-40 job per K, 7 jobs on 4 cores) took 58 min, all but ~15 min
  waiting on the K=200 job alone (K=150 ~40 min). `Pool.map` returns nothing until the slowest job ends, so write each job's output as it
  finishes (`imap_unordered` + per-job file) for anything with a K >= 150 replay.
- Random flips of a K x K window at small K repeat: at K = 10 there are only 100 single-flip children, so "children with identical onsets"
  are mostly the same child drawn again. Deduplicate children by flip set before counting shared orbits (074's first pass did not).
- Chunked sampling into a preallocated list: if CHUNK does not divide N, `vals[s:s+CHUNK] = out` on the last chunk silently *extends*
  the list past N, and anything indexed with N afterwards (quantiles by `int(q*(N-1))`) is shifted (080's first pass reported a 0.99999
  quantile of 39k next to a top-10 of 134k+). Make CHUNK divide N and assert `len(vals) == N`. 080 (2 x 1.23M random K = 10/20 patterns)
  took 8 min on 4 cores; 079 (7 replays of 26 gens + 7 x 190 x 24 mutants) 7 min, dominated by the K=200 replay; 081 20 s.
- Doubling-generation gains: compare a 6000-gen run's final best with *its own* `best_at_gen["3000"]` (084), not with other seeds'
  3000-gen runs; the across-seed comparison mixes in seed spread (K=40 mu 200 read x1.13 across seeds, x1.02 within runs). A local
  (mu + lam) search at K = 10-20 runs ~1 ms/eval: 083's 36 runs x 400k evals took ~60 min on 4 cores (K=20 runs ~2x the K=10 ones).
- A foreground Bash call times out at 120 s unless `timeout` is passed (max 600000 ms); a longer done-file wait loop without it is moved
  to the background and reported as "failed" (Entry 058). Pass `timeout: 600000` and keep each loop under ~9.5 min. 086's mu-200 mutation
  search at K=20 ran ~1.1 ms/eval: 6 runs x 1.2M evals took ~45 min on 4 cores (2 rounds of ~22 min).
- 083's `search()` has a module-level `AGE` (Entry 060; None = old behaviour, verified identical). 088's 6 runs x 1.2M evals at K=20 took 44 min on 4
  cores (two rounds); the tool's 10-min cap means 5 wait loops of `for i in $(seq 56); do [ -f done ] && break; sleep 10; done`.
- Islands without migration are independent runs: simulate each island as its own Pool task (090: 60 islands x 120k evals at K=20, mu 20, in 29 min on
  4 cores, no idle cores) and combine in the summary (best of the island set at E total evals = max of each island's best at E / n_islands). With
  mu 20 and 1-3 flips, many children are duplicates (skipped, no eval), so an island runs ~750 generations for 120k evaluations, not 600.
- Collectors built on experiment 036 read the queue's `results/*.json` filtered by `NEW_PREFIXES`. Until Entry 062 the glob was `cw*.json`, which
  silently skipped `fill-` jobs (092's first pass printed "7 new runs archived" for 23 finished). After collecting, compare the archived count
  with the number of `ok` results in the queue before deleting job+result pairs. 083's `search()` also has `NICHE` (Entry 062; None = old).
- A long wait is easiest as a `Monitor` on a done-file (one event per finished seed, `DONE` at the end), instead of repeated 10-min wait loops.
- 6 seeds on 4 cores leave 2 cores idle in the second round (095: rounds of ~19 and ~17 min); 8 seeds cost the same wall time. Running a collector
  twice is harmless (deterministic, overwrites its archive), but re-verification only prints on the first pass if you `tail` the output: use `head`.
- 083's `search()` has `FLIPS` (Entry 064; default (1, 2, 3) = old behaviour). 097's 8 runs x 1.2M evals at K=20 took 41 min on 4 cores (low onsets run faster).
  In `(date; cmd > log) > /dev/null &` the first `date` goes to /dev/null; put it inside the log redirect.
- One-flip "generic orbit" designs: the ant's-cell band (0, 1) has a single cell, so cycling bands `j % 3` (072) repeats the identical flip NF/3 times per time point.
  Use it once. Lottery-score estimators are not interchangeable (Entry 065): slice estimators (-ln S over slices) depend on slice length and on band weights by up to
  2x; compare L only within one estimator. 099 (57 cases x 1,600 orbits run to onset, grid 4096) took ~3 min on 4 cores.
- `run_fast` tests for a highway only at t % 2000 == 0 (window 2080 periodic moves), so a young periodic stretch of ~2,080-4,184 moves that then breaks is caught
  or not depending on the check phase. A restart from a snapshot at time t shifts the phase by t mod 2000: `run_fast(snapshot)` is an exact continuation of the
  *motion* but not of the *detection*, and can stop early at a stretch the full run stepped over (102: 18 of 40 restart times of the 4.06M record stop at step
  2,740,583). Before trusting restart-based lifetimes, run 102's check (unflipped restarts vs T - t) or `periodic_runs(pat, T, K, min_periods=19)` on the parent.
  `ant.sim.first_visits(cells, targets, n)` gives a flip's divergence time (when the ant first stands on the flipped cell). 101 + 102 took ~2 + ~1 min on 4 cores.
- `periodic_runs(..., positions=True)` adds each stretch's start (x, y, d) and break (x, y). Positions from a `state_snapshots` restart are in the ant's frame: map back with the
  inverse of `rotate_to_up` ((u, v) -> (-v, u), d times, then + (x, y); heading h -> (h + d) & 3), as `experiments/106_launch_sites.py` `to_abs` does. 106 (5,120 orbits) took ~2.5 min on 4 cores.
- Never pipe a collector into `head`: `python3 experiments/107_collect_*.py ../queue | head -60` printed the re-verification lines and then died of SIGPIPE
  *before* writing its archive (Entry 069; nothing in `results/`). Redirect to a log file and `tail`/`grep` it. `ant.sim.fork_site_passes` forks all 80 one-flip
  orbits off a single replay (grid copy per fork), so 108's 24 records x 80 orbits took ~25 s on 4 cores; a running highway passes its own start state ~4 times in
  its first period, so group passes < 2 x 104 steps apart into one visit before counting launches.
- A launch site (106/108's exact state) can launch the same highway at 2-4 different phases (39 of 118 sites): a footprint/reference built from one launch misses the others, and
  the launch verdict then disagrees with 108's any-phase depth on ~10% of passes (110's first pass). Use one reference per launch phase (`110_site_gates.references`). `fork_site_gates`
  runs at ~1M steps/s like the other helpers (24 records + 1,920 orbits in ~75 s on 4 cores), but its per-case samples make ~40 MB of parts: they are git-ignored (`results/110_parts*/`).
- Path comparisons near a launch are contaminated by the highway's own turn word: a launching pass through a site state is often reached ~30-100 moves *into* highway
  motion, and every highway shares that word, so "two launches share their last S turns" is partly trivial. Subtract the highway-word suffix (`112_site_approach.hw_suffix`; chaos
  matches ~7-8 by chance) before reading S. `fork_site_gates(..., history=N)` adds the last N turns to every pass (N = 2000 costs little: 24 records + 1,920 orbits ~1 min on 4
  cores); `ant.sim.approach_path` / `113_route_entries.states_back` turn them back into cells / states (checked against direct replays). An outcome "m moves later" must lie inside
  the orbit's window, or a record shows "launches" past its own T (113's first pass).
- Record-vs-generic comparisons need the *run-in* removed (115 / 116): a generic orbit is followed up to its own launch, a record's comparison window is not, so the last ~1,000 steps before the
  generic launch add near-site passes and "open" visits that no non-launching orbit has. Cut every generic window >= 1,000 steps before its launch (2,500 used; 1,000-10,000 give the same answer) and count the
  record in the same cut windows. `fork_site_passes(..., probe=f, probe_every=N)` hands a callback the live grid and each cell's last flip time at every pass; 115 takes ~35 s on 4 cores with size 2048.
- One-flip "generic" orbits are NOT independent of the record (118 / 119): ~97% rejoin the record's own path (median ~110 steps after the flip) and spend ~40-65% of their time on it, a little ahead or behind. Any
  record-vs-generic comparison is therefore diluted (much of the "generic" time *is* the record's path), and any lifetime or hazard includes protected time. Mark on-path steps with `119_rejoin.Path` / `on_path` and report off-path results too.
- `ant.sim.Tracer` (C stepper in `ant/trace.c`, needs numpy, analysis only) gives turns + previous flip time of every cell read at ~100M steps/s, with cheap forks; prefer it to the pure-Python replays: 76 records x 80 orbits
  take 31 s (118) / 73 s (119) on 4 cores. Trap: `np.searchsorted(int32_array, python_int)` casts (copies) the whole array on every call; pass a numpy int32 (it made 118 run > 20 min instead of 31 s).
- "On the parent's path" masks (119 / 122) start at step 0, so they include the stretch before a child's path first departs from its parent's, where the two orbits are the same one and "protection" is trivial.
  For improvers at K >= 40 that stretch is ~1/3 of the run. Report hazards and shares from the parting on (`122`'s "parted" rows, `123`). 121 (8 jobs x 300-400 generations with parentage) took 20 min on 4 cores: K=100 ~21 min per
  job, K=60 ~11, K=40 ~4.5, K=20 ~3; analysing its ~11,700 children (122) takes ~2.5 min, 124 25 s.
- `ant.sim.trajectory` returns two lists `(xs, ys)`, not a list of points. `126_late_cell_mutation.first_arrivals(pat, K, T)` gives the first-arrival step of every window cell from `Tracer` in milliseconds (checked equal to a brute-force replay);
  use it instead of the pure-Python `window_visits` when only first arrivals are needed. Which cells are "late" depends strongly on the parent's onset, so read such maps on parents of the stage you mean (127: weak, early and record parents differ completely). Local
  mu-40 searches (126): ~3.8 min per K=40 run of 300 generations, 1.5 min at K=20 / 200, 4.5 min at K=60 / 200; 48 runs took 41 min on 4 cores, 127 one minute.
- A sampled task list must be sized before launch: 121's K = 40 / 60 replays hold 6,333 improvers, and dissecting one (130: ~60 single-cell tests plus pruning) costs ~1.5 s, so "all of them" would have
  taken over an hour; 150 per job and stage took 4 min. Children of a converged K >= 150 population almost never beat both parents (2 of 3,524), so sample them for a rate only. 129 (48 runs of 126 at K = 20) took 25 min while
  sharing 4 cores with 121 (K = 40 / 60 only: 17 min); the queue's checkpoints (`pop` = 200 members with onsets) are a free sample of late-stage populations.
- `Pool.map(e130.fixed, ...)` with a function of an importlib-loaded module still fails ("import of module 'e130' failed"), and it fails only when that stage starts: 132 lost 200 s of sampling to it. Wrap it in a function
  of the script itself, and write each stage's output to disk before the next. Sampling 100,000 random patterns each at K = 40 / 60 / 100 takes 200 s on 4 cores; 132's flips of 168 parents 220 s, 134 100 s. `busy_search` jobs show their best so far in the
  queue's checkpoints (`pop[0]`, `hist`), so a new start can be verified before the job ends. nasqret.github.io is blocked from nightly sessions.
- Run each C simulator once in the main process before starting a pool or two scripts at once (`run_fast([])`, `busy_onset([])`): on a fresh clone the first call compiles the `.so`, and a second process that opens it meanwhile dies with "file too short"
  (135's first pass). `busy_onset` costs ~15 ms per million moves, so trying *every* late square of a 1.2M-step start (~5,000 cells) takes ~20 s on 4 cores: enumerate before writing a search (139). 137 (80 climbs of 4,000 evaluations) took 21 min on 4 cores, 13 of them for K = 200.
  Archived filler runs name their job `job_id`, 136's busy archive `job`.
- Forking beats re-running: `ant.busy_sim.extend` (C `busy_extend`) scores *every* one-cell change of a start at cells first read in a given time range, ~12x faster than `busy_onset` per child and equal to it (484 of 484, `143 check`; also exact on dense patterns).
  A K = 200 pattern as a Python frozenset takes ~2 MB: keeping one per child ran 15 GB out of memory (144's first pass); store the difference from the parent. If a `Pool` worker is killed that way the pool waits for ever, so look at the log early. To pickle functions of an importlib-loaded
  script, register it first: `m = sys.modules["e142"] = module_from_spec(spec)`. `run_fast` can return 9,976 for a sparse chain (it stops at a young highway the first square later breaks): score them with `busy_onset` only. The cloud clone is shallow (50 commits), so old `claude/*` branches look unmerged; `m06wap` (Entry 050) is
  a copy of history master already has.
- The staged beam has almost no exact ties, so a seed that only breaks ties gives identical runs (150: 4 of 4). Use `seed` with `drop_pct` = 10 for repeat runs. Moving `from_pct` by a few points is no substitute (17 values gave 6 outcomes). Even dropped runs repeat outcomes, so report
  distinct values too. Single-core cost of one chain: K = 100 W = 12 25-30 s, W = 60 2-3 min; K = 200 W = 12 ~10 min, W = 100-200 2-4 h on a worker. Off-centre windows (`place`) cost 2-4x more: K = 100 W = 12 1-3 min, K = 200 W = 12 ~25 min. The session's clone has a stale local `master`: `git branch -f master HEAD` (after checking it is an ancestor) before pushing to master.

- Lazy colouring (`ant/lazy.c`, `ant.lazy_sim`, Entry 090) runs ~1.0-1.3 x 10^8 moves/s per core. `beam(K, rule, ...)` and `path` need no numpy (the worker image has none: anything a job imports must not need it), `tree` does. Before trusting a comparison of search rules,
  check that each rule really gets its groups and spends its budget where you think: 159's first pass had two rules that ran dry after 40 and 150 groups, one of them with the same groups as the rule it was compared with. The full 5 x 5 tree (158) takes 24 min on 4 cores.
  Other people's public repositories can be cloned read-only after `add_repo` with access "read"; raw web pages of nasqret.github.io stay blocked.
- Filler ids must sort after planned ones: `fill-` comes before `lazy-`, so use `zfill-` (Entry 092; 12 filler jobs ran first). The queue ran dry for ~5 h before Entry 092: a `lazy_beam` job of 24 runs x 5e10 moves takes only 3-4 h per slot (12 h at K = 200 before Entry 092's faster `lazy.c`), so 12 slots
  need ~110 such jobs for 1.5 days. Large widths and large K used to spend most of their time copying and comparing starts, not walking: time a setting before a grid. Picking the best of a dozen noisy settings needs a fresh-seed test afterwards (161: x1.42 in the pick, x1.05 and x0.96 in the test).

---

## Background (fixed)

- Rules: white -> turn right, black -> turn left; flip cell; step forward.
- From an all-white grid: chaos for ~10,000 steps, then a highway with
  period 104 that drifts diagonally 2 cells per period.
- Proven (Cohen–Kung / Bunimovich–Troubetzkoy): the trajectory is always
  unbounded, from any starting configuration.
- Open: whether every *finite* starting pattern leads to a highway.
- With suitable *infinite* configurations the ant can simulate logic
  circuits (Gajardo et al.), so its long-term behaviour is rich.

## Open questions

1. How long can a finite pattern of size k x k delay the highway?
2. Does the maximum delay grow with k? Linearly? Faster? Plateau?
3. What do record-holding patterns look like? Any structure?
4. Are there patterns where the ant escapes the initial region and
   *returns* repeatedly before settling?

## Roadmap (revise as needed)

- Phase 1: adversarial search for long-delay patterns (hill-climbing /
  evolutionary search over k x k patterns, fitness = highway onset).
- Phase 2: study the record-holders (visualise, look for mechanisms).
- Phase 3: literature check — have records like these been published?
- Throughout: speed up the simulator if it becomes the bottleneck
  (numba, or a small C extension).

---

## Entry 001 — 2026-10-29 (first session, in chat with Nova)

**Did:** Wrote `ant/sim.py` and `experiments/001_random_patterns.py`.
Ran the ant on an empty grid and on 120 random patterns
(40 each at 5x5, 10x10, 20x20, density 0.5, seed 1).

**Results:**
- Empty grid: highway onset at step 9976 (an earlier chat script reported
  9975; the difference is just how the step index is counted).
- Random patterns: all 120 reached the highway; none unresolved at 300k.
  Medians 2,456 / 4,092 / 4,640 steps for 5x5 / 10x10 / 20x20.
  Maxima 63,808 / 33,643 / 38,272.

**Interpretation:** Random starts are often *faster* than the empty grid.
Pattern size barely moves the median. The 5x5 max of 63,808 is
interesting: small patterns can produce long delays, so small k is a good
place to start the adversarial search (search space is also tractable:
2^25 for 5x5).

**Next step:** Experiment 002 — hill-climbing search over 5x5 patterns.
Start from random patterns, flip single cells, keep a flip if the highway
onset increases. Run several restarts, record the best patterns and their
onsets in `results/002_*.json`. Compare the best found to the 63,808 seen
in 001. If the simulator is too slow for enough evaluations, speed it up
first and note that here.

---

## Entry 002 — 2026-10-29 (scheduled run)

**Did:** (1) Added a C port of the simulator (`ant/fastant.c`, built on
first use by `ant.sim.run_fast`, same semantics and detection as `run`;
cross-checked equal to `run` on 15 random patterns plus the empty grid).
Typical run is ~1 ms. (2) Experiment 002
(`experiments/002_hillclimb_5x5.py [K] [RESTARTS]`): hill-climbing over
K x K patterns, random single-cell flips, accept if onset >= current
(ties allowed), stop after 30*K*K/5 consecutive non-improving flips.
Restart r uses `random.Random(1000 + r)`; max_steps 2M, grid 4096.
Runs: K=5 x1500 restarts, K=7 x800, K=10 x400 (~290k evals each, ~1 min
each on 4 cores). Outputs `results/002_hillclimb_{5x5,7x7,10x10}.json`.

**Results:** No run was unresolved or left the grid; every pattern reached
a highway (evidence at 2M steps, not proof).

| K | restarts | median onset | top 3 onsets |
|---|----------|--------------|--------------|
| 5 | 1500 | 26,669 | 110,496 / 101,096 / 99,077 |
| 7 | 800 | 36,430 | 173,738 / 169,736 / 168,927 |
| 10 | 400 | 49,369 | 159,997 / 134,262 / 118,343 |

Best 5x5 (onset 110,496): `#.#.. / ...#. / .###. / ..#.. / #..#.`
Compared with random sampling (001): 5x5 max 63,808 -> 110,496 (1.7x).

**Interpretation:** Hill-climbing roughly doubles the best onset over
random search and lifts the median ~6-10x, so the landscape is
exploitable. Best-of-run grows with K from 5 to 7, but the 10x10 best
(fewer restarts, 400, and a single-flip climber that may be getting stuck
in larger spaces) is lower than 7x7; no growth law can be claimed. Onsets
are ~10^5, still same order as the empty grid x10 — nothing like
unbounded delay. Caveat: the best values are maxima over different
numbers of restarts and K's search spaces differ, so comparisons across K
are weak. No inspection of the record patterns' structure yet.

**Next step:** Experiment 003 — improve the optimiser and test whether the
plateau is real: simulated annealing or a (mu+lambda) evolutionary search
with 2-cell flips/shifts, equal evaluation budgets (~1M evals) per K in
{5,7,10,15}, record best-of-budget. Also, for the 5x5 record patterns,
dump the grid of black cells at the onset step and measure the
highway-start region size/step count, to start Phase 2.

---

## Entry 003 — 2026-10-30 (scheduled run)

**Did:** (1) `experiments/003_anneal_vs_climb.py [CHAINS] [BUDGET]`: equal-budget
comparison, K in {5,7,10,15}, 32 chains x 20,000 evals per (K, method) =
640k evals each. Methods: `hc` (002-style 1-flip hill-climb, ties accepted,
no early stop) and `sa` (simulated annealing on log onset; moves: 1 flip /
2 flips / 1-cell shift; T 0.5 -> 0.02 geometric). Seeds:
`random.Random(3_000_000 + 1000*K + 100*(sa) + chain)`. max_steps 3M, grid
4096. Output `results/003_anneal_vs_climb.json`.
(2) `experiments/004_record_anatomy.py`: replays the top-10 5x5 records from
002 and the empty grid, measuring state at highway onset
(`results/004_record_anatomy.json`; deterministic).

**Results:** No run left the grid or was unresolved at 3M steps in any
evaluated move (0 non-ok moves) — evidence only, not proof.

| K | hc median / best | sa median / best |
|---|---|---|
| 5 | 29,514 / 60,257 | 91,677 / 136,435 |
| 7 | 37,821 / 101,988 | 92,626 / 153,480 |
| 10 | 57,125 / 90,042 | 108,627 / 166,110 |
| 15 | 66,230 / 148,913 | 121,262 / 168,058 |

(Best = max over 32 chains.) Anatomy of the top 10 5x5 records from 002
(onset 85k-110k) vs empty grid (9,976): at onset they have 3.1k-4.2k black
cells (empty: 716), visited bounding boxes ~100-200 cells wide (empty:
~50), max L1 distance 80-129 (empty: 48), and the ant is back within
radius 3 of the origin 100-230 times after step 1000 (empty: 81).
Wait, caveat: that "return" count counts entries into a 7x7 box, which in
the chaotic phase just reflects ongoing local activity; it is not a
clean measure of "escape and return" (open question 4).

**Interpretation:** SA is clearly a better optimiser than the plain climber:
medians ~2-3x higher at every K, and 5x5 best 136k beats 002's 110k (1500
restarts) at far lower cost. But 7x7: SA best (153k) is below 002's best
(174k), so neither is demonstrably near the optimum. Medians rise mildly
with K (92k -> 121k, K=5 -> 15) and bests are flat-ish at ~150-170k for
K>=7: this *looks like* a slowly growing or plateauing delay of order 10^5
(~15x the empty grid), but chains per cell are few, so that is a weak
statement — not a growth law. Long delays correspond to larger chaotic
regions (~4k flipped cells vs 700), consistent with "more stuff to
clean up", not obviously a distinct mechanism. The hc column here is weaker
than 002 because chains have no restarts-on-stall.

**Next step:** Experiment 005 — test whether the plateau is an optimiser
artifact: run SA with a 10x larger budget (200k evals/chain, 8 chains) at
K=7 and K=15 and see whether bests move well past ~170k. Also add a
better "complexity" metric for Phase 2: record, per step, the L-inf radius
of the non-white region and see if records show one long chaotic phase or
several distinct quiet/active phases.

---

## Entry 004 — 2026-10-31 (scheduled run)

**Did:** (1) `experiments/005_sa_long_budget.py`: SA exactly as in 003 but
200,000 evals/chain (10x), 8 chains each at K=7 and K=15, best-so-far
checkpointed every 20k evals. Seeds `random.Random(5_000_000 + 1000*K + chain)`,
max_steps 3M, grid 4096. Output `results/005_sa_long_budget.json`.
(2) `experiments/006_radius_profile.py` (deterministic): replays records to
onset sampling every 500 steps the L-inf radius R of ever-visited cells and the
black count; reports t50/t90 (step when R reaches 50%/90% of its final value)
and the longest stretch with no growth of R. Output `results/006_radius_profile.json`.
(Practical-lessons section added at top of this notebook.)

**Results:** 0 non-ok moves (no leave-grid/unresolved at 3M) in ~3.2M evals -
evidence, not proof.

| K | median of chain bests | top 3 | 003 SA best (20k evals) |
|---|---|---|---|
| 7 | 154,387 | 157k / 174k / 180,554 | 153,480 |
| 15 | 192,861 | 246k / 273k / **291,396** | 168,058 |

Median across chains of best-so-far at 20k -> 200k evals: K=7 122.9k -> 153.9k
(flat after ~80k); K=15 138k -> 182k (still creeping). Max across chains: K=7
180k, flat after 80k evals; K=15 jumped 207k -> 291k late (between 100k and
120k evals) - a single chain.
Profile of records: the 291k K=15 record has R_end=119, 8,627 black cells at
peak, and its radius reaches 90% of final only at step 280k (t50 = 27.5k), with
a 123k-step stretch without radius growth. The 5x5 records: t90 at 55-130k,
longest no-growth 13-43k. Empty grid: R=29, no-growth 3.5k.

**Interpretation:** The 003 "plateau at ~170k" was partly an optimiser-budget
artifact: with 10x budget the K=15 best rose 1.7x to 291k (and its median 1.6x),
whereas K=7 saturated near 155-180k. So delay appears to grow with K here, but
evidence is thin (8 chains, one outlier drives the max; no growth law). The
long-delay record does not look like one steady expansion: the visited region
stalls for >100k steps (the ant is wandering/building inside a region of
radius ~60-100) and then makes a late push, i.e. the "quiet" phases are long.
Note R sampled only as ever-visited extent; "no growth" does not mean the ant is
inactive. Still no sign of anything other than eventual highways (all 3M-step
bounded).

**Next step:** Experiment 007 - scale K: SA at K=20, 25, 30 with ~100k evals x
8 chains, plus continue the 291k K=15 pattern as seed (warm-start chains from it
with low initial T) to see if it can be pushed past ~400k. Also record per-step
"distinct cells visited in last 5000 steps" for the 291k record to
characterise the long stall.

---

## Entry 005 — 2026-11-01 (scheduled run)

**Did:** `experiments/007_scale_K_warmstart.py` (+ `ant.sim.trajectory`, a
pure-Python replay returning per-step positions). (a) SA as in 005, 8 chains x
60k evals at K=20, 25, 30; seeds `Random(7_000_000+1000*K+c)`. (b) 8 warm-start
chains x 60k evals from the 291,396-step K=15 record of 005, T 0.05 -> 0.005,
seeds `Random(7_500_000+c)`. (c) Stall anatomy of that record: distinct cells
visited per 5000-step window. max_steps 3M, grid 4096. Output
`results/007_scale_K_warmstart.json`. ~1.9M evals, ~12 min.

**Results:** 0 non-ok moves (nothing left grid / unresolved at 3M) - evidence only.

| K | median of chain bests | top 3 |
|---|---|---|
| 20 | 168,623 | 178k / 183k / 184k |
| 25 | 219,832 | 222k / 231k / **358,078** |
| 30 | 229,025 | 238k / 244k / 280k |
| 15 warm | 291,396 | no chain improved on the seed |

Stall profile of the 291k record: distinct cells per 5000-step window stay
1,100-2,000 for the whole run (no window below 1,100, none near the 5000 max).
There is no quiet phase.

**Interpretation:** New best 358k (K=25), a single chain again; the other 7
K=25 chains sit at ~220k. Medians rise with K (20: 169k, 25: 220k, 30: 229k)
but K=30 at 60k evals/chain is probably under-optimised (005 showed budget
matters), so K=20 < K=15-at-200k is a budget effect and no growth law can be
claimed. Order of magnitude remains ~10^5-3.6x10^5 (~36x empty grid). Warm start
with low T found nothing better in 480k evals: the 291k pattern is a sharp local
optimum (neighbours are much shorter), so records are isolated spikes rather
than the top of a smooth ridge. Correction to Entry 004: the "123k-step stretch
without radius growth" is NOT a quiet phase - the ant keeps visiting 1.1-2k
distinct cells per 5000 steps throughout, i.e. it is churning inside a bounded
region (radius R is ever-visited extent, not activity).

**Next step:** Experiment 008 - give K=25/30 the 005-sized budget (200k evals x
8 chains) with higher-temperature warm restarts (T0 ~0.2) seeded from the 358k
pattern, to test whether it is also an isolated spike; and look at the
bounded-region churn: for the 291k and 358k records, measure the final highway
direction/phase and the number of black cells left behind, to see whether long
delays correlate with anything other than "more chaos".

---

## Entry 006 — 2026-11-02 (scheduled run)

**Did:** `experiments/008_hot_restart_anatomy.py`. (a) 8 hot warm-restart SA
chains (T 0.2 -> 0.02, same moves as 005/007) x 200k evals from the 358,078-step
K=25 record of 007; seeds `Random(8_000_000+c)`; max_steps 3M, grid 4096
(1.6M evals, ~10 min). (b) End-state anatomy (pure-Python replay): black count
at onset and ant displacement over the 104 steps (and the next 104) after onset,
for the empty grid, the 291k K=15 and 358k K=25 records, and the top-5 5x5
records of 002. Output `results/008_hot_restart_anatomy.json`.
(Smoke test wrote the real results path again; deleted before the full run.)

**Results:** 0 non-ok moves in 1.6M evals (nothing left grid / unresolved at 3M)
- evidence only. **No chain improved on 358,078** (all 8 bests = seed; checkpoint
every 20k evals flat). Anatomy: every case drifts exactly (+-2, +-2) per 104
steps, identical in both consecutive periods, i.e. the standard highway
(empty (-2,+2); 291k (+2,-2); 358k (-2,+2); 5x5 tops mixed diagonals). Black
cells at onset: empty 716; 5x5 records 3.4-4.2k; 291k: 8,660; 358k: 9,316.

**Interpretation:** Even at T0=0.2 (10x hotter than 007's warm start) 1.6M evals
never beat the seed, so the 358k pattern is again a sharp local optimum - but
this shows the *search around it* fails, not that 358k is a global ceiling; the
SA at this temperature may mostly wander away to ~200k-level patterns and never
climb back (I did not log the chains' current values, only best-so-far, so I
can't say how far they strayed). Highway direction looks unconstrained by delay
(all four diagonals occur), as expected from symmetry. Black count at onset
scales with onset roughly (~25 black cells per 1k steps for records; empty is
~72 per 1k) - consistent with "more chaos, not a distinct mechanism", but only
10 data points, no fit. Nothing suggests anything but an eventual highway.

**Next step:** Experiment 009 - fix the logging gap: rerun hot restarts logging
current/accepted onset distribution per 20k evals to see how far chains stray.
More valuable: change the optimiser's objective/representation since single-
flip SA keeps hitting isolated spikes - try a population (mu+lambda) with
crossover on K=25 seeded from the top ~20 distinct chain bests across 005/007/008,
and/or a larger K (40) with budget 200k x 8, and a quick literature check
(Phase 3) on published long-delay Langton's-ant initial configurations.

---

## Entry 007 — 2026-11-03 (scheduled run)

**Did:** `experiments/009_population_crossover.py` (mu+lambda, mu=40 distinct,
lambda=500, 600 generations = 300,296 evals, ~4 min). Seeds: all 296 distinct
chain-best patterns stored in results 003/005/007/008 (all fit the 25x25 box).
Children: crossover of two random parents (rectangle / vertical / horizontal
cut: parent A inside, B outside) plus 0-3 random flips. `random.Random(9_000_000)`,
max_steps 3M, grid 4096. Output `results/009_population_crossover.json`
(top-10 patterns included). Did not do the literature check or the K=40 run.

**Results:** 0 non-ok children in 300k evals (nothing left grid / unresolved at
3M) - evidence only. **New best 519,995** (was 358,078); top 6 are 447k-520k.
Population median 178k -> 428k. Best-so-far: flat 358k until ~gen 75, 420k at
gen 150, 460k at 225, 520k at gen ~300, flat after. Typical child is poor
(median 8k-67k): crossover is mostly destructive, but occasionally recombines
good halves.

**Interpretation:** Recombination broke through where single-flip SA (005/007/008,
~5M evals) could not improve 358k, so the earlier "isolated spikes" were at least
partly a move-set limitation. The 520k jump over the previous best is from one
population run, with one seed; the stagnation after gen 300 suggests the population
has converged (diversity not measured). Still ~52x the empty grid and ~10^5-10^6
order; no sign of anything but eventual highways. Whether crossover helps at
equal budget vs SA is not tested cleanly (SA had more evals, different K).

**Next step:** Experiment 010 - (a) repeat 009 with 3 different seeds and a
diversity-preserving variant (e.g. mu=100, niching by Hamming distance) to see
whether 520k is typical; (b) extend to K=40 by embedding the 009 top patterns
in a bigger box and seeding with them; (c) literature check (Phase 3) on published
long-delay initial configurations. Log pairwise Hamming diversity per generation.

---

## Entry 008 — 2026-11-04 (scheduled run)

**Did:** `experiments/010_crossover_seeds_niching.py` (imports crossover/seed pool
from 009; own `score` because of multiprocessing pickling). Same seed pool (296
chain-bests), K=25 box, lambda=500, 600 generations (~300k evals per config, ~4 min
each). Configs: A/B/C = mu 40, `Random(10_000_001/2/3)`; N = niched, mu 100,
greedy selection requiring Hamming >= 15 from already chosen members,
`Random(10_000_100)`. Logs mean pairwise Hamming distance of the population every
20 gens. max_steps 3M, grid 4096. Output `results/010_crossover_seeds_niching.json`.
Did not do the K=40 embedding or the literature check.

**Results:** 0 non-ok children in ~1.2M evals (nothing left grid / unresolved at 3M)
- evidence only.

| config | final best | final mu-median | final mean Hamming |
|---|---|---|---|
| 009 (earlier, seed 9M) | 519,995 | 428k | not logged |
| A | 453,233 | 356k | 6.9 |
| B | 379,469 | 304k | 46.0 |
| C | 367,600 | 290k | 89.7 |
| N (niched, mu 100) | 358,078 (= seed best, no gain) | 153k | 572 |

Seed-pool start: best 358,078, Hamming 720 (mu 40).

**Interpretation:** The 520k of 009 is the top of a distribution, not typical: with
different seeds the same procedure ends at 368k / 379k / 453k (n=3, plus the one
520k). Crossover reliably lifts the population median (178k -> 290-356k) and
sometimes the best, but the best gain over 358k is highly seed-dependent. The
unniched populations collapse to near-clones (mean Hamming 7-90 of 625 cells), so
late progress is essentially single-lineage mutation, consistent with the stagnation
seen in 009. The niched variant, which kept diversity, did *not* improve the best at
all in 300k evals: keeping the population spread out costs the exploitation that
produced the gains, so this niche threshold/mu is too diversity-heavy (or needs more
generations); one run, one setting, so I can't say niching is bad in general. Order
of magnitude is still 3-5x10^5 (~35-52x empty grid); no sign of anything but
eventual highways.

**Next step:** Experiment 011 - (a) literature check (Phase 3), finally: look up
published long-delay / large-transient finite initial configurations for Langton's
ant to calibrate whether ~5x10^5 is unremarkable; (b) embed the best patterns
(009 top 520k, 010-A 453k) into a K=40 box with a larger lambda, and try a lower
niche threshold (e.g. 5) with mu 40 for a middle ground, 3 seeds.

---

## Entry 009 — 2026-11-05 (scheduled run)

**Did:** (1) Literature check (one web search; Phase 3 started, not finished).
(2) `experiments/011_k40_embed_niche5.py`: 009/010 crossover machinery (imported)
with the crossover box widened to 40x40 (lo=-20), seeded with the 334-pattern
pool (003/005/007/008 chain bests + top-10s of 009 and 010; all keep their
coordinates inside the larger box), mu 40, niche threshold Hamming >= 5, lambda 500,
600 generations (~300k evals/config, ~4 min each). Seeds `Random(11_000_001..3)`.
max_steps 3M, grid 4096. Output `results/011_k40_embed_niche5.json`.
(Own `score` defined in the script: functions from dynamically-loaded modules
can't be pickled for Pool - added to lessons below.)

**Results:** 0 non-ok children in ~900k evals (nothing left grid / unresolved at 3M)
- evidence only.

| config | final best | final mu-median |
|---|---|---|
| K40-1 | 825,099 | 765k |
| K40-2 | **935,737** | 740k |
| K40-3 | 874,943 | 765k |

Previous best 519,995 (K=25). Mean Hamming of populations ~16-21 at the end.
Literature: found no published record for longest transients from finite starts of
the standard ant. Sources say numerically a highway always appears from finite
configurations, unproven; Lutfalla & Rao (arXiv 2409.10124) study transients of
*generalised* ants (mostly 10^3-10^5 steps for sparse starts). So I can't calibrate
our ~10^6 against a published number; not claiming novelty.

**Interpretation:** All three seeds beat the K=25 record, by 1.6-1.8x, so unlike
010 (where results were seed-dependent) this setting is consistently better. But it
changes two things at once (K 25 -> 40 and niche 0 -> 5), so I can't attribute the gain to
either; the pool also includes the 009/010 tops. Not checked whether the best
patterns actually use cells outside the 25x25 box (bbox check done below if
reported in results; otherwise unresolved). Best onset ~9x10^5, ~94x the empty grid;
bounded, no sign of non-highway behaviour. Still no growth law.

**Next step:** Experiment 012 - disentangle: K=25 with niche 5 (3 seeds) vs K=40
niche 0 (3 seeds), same pool and budget; report whether top patterns use cells outside
the central 25x25. Then continue K40-2 (935k) for more generations (>1500) to see if it
plateaus. Optionally confirm the best patterns at 20M steps/grid 8192 for the record.

Practical lesson to add: scoring functions for `Pool` must be defined in the script
file itself (or a normal importable module), not in an `importlib`-loaded one.

**Correction (same day, appended; applies to Entries 007-009):** the bounding box of the
record patterns shows the "K=25 / K=40 box" labels are wrong. Pool patterns come from
K up to 30 with differing offsets, and crossover keeps parent cells outside the nominal box. The 011
bests span x -28..28, y -19..36 (010-A: x -20..14), and the 009 best spans x -15..28,
y -19..36. So Entry 007's statement "all fit the 25x25 box" was false, and 011's gain is
NOT evidence about box size K. Real comparison is only: wider mutation cells (40x40) +
niche 5 + enlarged pool vs 009/010. Entry 010's "K=25" runs were similarly not
confined to 25x25. Next-step experiment 012 should therefore track true bounding-box
size, and the K-vs-delay question remains open.

---

## Entry 010 — 2026-11-06 (scheduled run)

**Did:** `experiments/012_disentangle_box_niche.py`: 2-factor disentangling of 011.
Same 334-pattern seed pool, mu 40, lambda 500, 600 gens (~300k evals/config), max_steps
3M, grid 4096. Factor 1: crossover-cut/mutation box 25x25 (lo=-12) vs 40x40 (lo=-20);
factor 2: niche Hamming threshold 0 vs 5. New cells (25, niche 5) and (40, niche 0), 3
seeds each, `Random(12_000_000 + 100*cfg + i)`; (40, niche 5) is 011. Also records the
true bounding box of each config's top-10. Output `results/012_disentangle_box_niche.json`.
(Smoke test deleted before the full run; ran in background with done-file, ~20 min.)

**Results:** 0 non-ok children in ~1.8M evals (nothing left grid / unresolved at 3M) -
evidence only.

| box | niche | final bests (3 seeds) | mean of bests |
|---|---|---|---|
| 25 | 5 | 583,534 / 519,995 / 577,270 | ~560k |
| 40 | 0 | 792,675 / 798,574 / 779,265 | ~790k |
| 40 | 5 (011) | 825,099 / 935,737 / 874,943 | ~879k |
| 25 | 0 (010 A/B/C, different seeds/runs) | 453k / 379k / 368k | ~400k |

Note 25/niche5 seed 2 ended exactly at 009's 519,995 (a pool member reached again, not new).
Final mean Hamming: 25/5 ~100-130; 40/0 ~4.5-6.7 (near-clones); 40/5 16-21 (011).
True bboxes of best patterns: all configs, including box-25, reach x -20..28, y -19..36
with ~500 black cells, ~55% of them outside the central 25x25.

**Interpretation:** Widening the box is the dominant factor (25 -> 40 at niche 5: ~560k ->
~880k, 1.6x, all 3 seeds above all 3 seeds). Niching adds a smaller gain at box 40
(790k -> 880k, ~1.1x; the ranges barely overlap: 779-799k vs 825-936k, n=3 each, so
suggestive only). The 25-box rows also exceed 010's runs (~400k), but those used a different
seed set/runs and niche 0, so the 25/0 -> 25/5 effect is confounded; I did not run
(25, 0) with these seeds. Caution on "box": since pool patterns already span ~50x56 cells,
the box only controls where cuts and random flips land, so this is a statement about
search moves, not about pattern size K, and still says nothing on the delay-vs-K question.
Best onset remains ~9x10^5 (~94x empty grid), highways everywhere; no sign of non-highway
behaviour. Unresolved: whether 936k is near a ceiling for this method.

**Next step:** Experiment 013 - (a) continue the 936k (011 K40-2) lineage: restart the
niche-5, box-40 population from 011's saved top-10s plus pool for 1500+ more gens (3
seeds) to see if it plateaus; (b) re-verify the top 3 patterns at 20M steps / grid 8192
(lingering "confirm at larger N" item); (c) add a true-size experiment: restrict patterns
to a hard K x K window (clip cells outside) at K=20/30/40 to finally address delay vs K.

---

## Entry 011 — 2026-11-07 (scheduled run)

**Did:** `experiments/013_hard_window_and_verify.py`. (b) Re-ran the top 3 distinct
patterns of 011/012 at max_steps 20M, grid 8192. (c) Hard-window delay-vs-size test:
012's crossover machinery (mu 40, niche 5, lambda 500, 400 gens = ~200k evals/config,
max_steps 3M, grid 4096) with every pattern clipped to a K x K window (lo=-K//2) after
crossover/mutation; seed pool = 012's pool clipped to the window and rescored.
K in {10,20,30,40}, 2 seeds each, `Random(13_000_000 + 100*K + i)`. Output
`results/013_hard_window_and_verify.json`. (Smoke test at 2 gens deleted before full run;
first smoke caught a `steps` vs `steps_run` field-name bug.)

**Results:** (b) 935,737 / 874,943 / 825,099 all reproduce exactly, highway onset
unchanged, no grid exit at 20M/8192 (evidence at that N, not proof). (c) 0 non-ok children
in ~1.6M evals (nothing left grid / unresolved at 3M).

| K (hard window) | clipped-pool seed best | final bests (2 seeds) |
|---|---|---|
| 10 | 132,476 | 142,508 / 184,110 |
| 20 | 153,480 | 191,462 / 193,382 |
| 30 | 174,004 | 239,427 / **406,014** |
| 40 | 453,233 | 453,233 (no gain) / 467,578 |

Best patterns' true bboxes fill much of the window (e.g. K30-2: x -15..14, y -15..14).

**Interpretation:** With true size enforced, best onset rises with K: ~1.4-1.8e5 (K=10),
1.9e5 (20), 2.4-4.1e5 (30), 4.5-4.7e5 (40). That is suggestive of growth with pattern size,
but caveats are large: n=2 per K, K30-2 is a single outlier (406k vs 239k), K=40's result is
dominated by a pre-existing pool member (453k from 010-A) that happens to fit the window, so
its "gain" is ~3%, and the pool was optimised in larger boxes then clipped, which handicaps
small K. Also, the 936k record needs a ~55x56 footprint, so it is not comparable to any K<=40
row here. No growth law claimed; K=10 reaching 184k (vs ~110-180k from 002/003 at K=5-7)
suggests small-K results are near saturation as seen before. Every pattern still reaches a
highway; nothing non-highway seen. The 936k record is robust to 20M/8192 verification.

**Next step:** Experiment 014 - make the K-scaling test fair: run the same hard-window crossover
from *random/SA-fresh* pools per K (not the clipped big-box pool), K in {10,20,30,40,50,60},
3 seeds, equal evals, so no K inherits a pre-optimised seed. Then plot best onset vs K
(log-log) and fit only if the 3-seed spread allows. Optionally continue the 936k lineage
for 1500+ gens (carried over from Entry 010's plan).

---

## Entry 012 — 2026-11-08 (scheduled run)

**Did:** `experiments/014_fresh_pool_scaling.py` (fair delay-vs-size test, as planned in
Entry 011). Hard K x K window (lo=-K//2, patterns clipped after crossover/mutation), K in
{10,20,30,40,50,60}, 3 seeds each. Every config starts from a FRESH pool of ~1000 random
patterns (density 0.5; no inherited seeds), then 013's crossover search: mu 40, niche 5,
lambda 400, 300 gens = 121k evals/config (~2.2M total, ~25 min, background + done-file).
Seed = `14_000_000 + 100*K + i` for both pool and search rng; max_steps 3M, grid 4096.
Output `results/014_fresh_pool_scaling.json`. (Smoke test at 2 gens deleted first.)

**Results:** 0 non-ok children in all 18 configs (nothing left grid / unresolved at 3M) -
evidence only. Best onset per seed, and the median over the 3 seeds:

| K | seed bests | median | best random-pool member (range) |
|---|---|---|---|
| 10 | 169k / 135k / 142k | 142k | 62-72k |
| 20 | 211k / 192k / 139k | 192k | 52-70k |
| 30 | 248k / 222k / 528k | 248k | 75-89k |
| 40 | 183k / 242k / 440k | 242k | 77-156k |
| 50 | 225k / 281k / 378k | 281k | 82-170k |
| 60 | 591k / **924k** / 466k | 591k | 100-115k |

All winners fill the whole window (bbox = window). Medians of seed bests rise
monotonically-ish with K (142k -> 591k); a crude log-log slope of median vs K over 10..60
is ~0.8, but see caveats. K=60 seed 2 (924k) nearly matches the 936k overall record, which
was reached from a heavily pre-optimised pool and larger budget, here from random starts
at 121k evals.

**Interpretation:** With no inherited seeds, delay does increase with true window size, so
013's suggestion (with its pool-clipping handicap) survives the fairer test: this is the
first reasonably clean evidence on open question 2. Caveats: n=3 per K; spread within a K
is large (K30: 222k-528k; K60: 466k-924k) and driven by single lucky lineages, so the
medians (and the slope) are rough; K=40 < K=30 in a seed or two shows non-monotonicity
within noise; the budget is equal in evals but the larger search spaces are surely less
converged (K=60 has more headroom, which would *understate* growth), while the same hard
clipping and 3M step limit could in principle cap very large values (none came close, max
924k). Growth could be linear-ish, power-law, or saturating beyond K=60; I cannot tell
from this. Every pattern still reaches a highway; no non-highway behaviour seen.

**Next step:** Experiment 015 - extend and firm up the scaling: K in {80,100} (same
protocol, 3 seeds) plus 3 more seeds at K=10,30,60 to tighten medians (use 400 gens for
K>=80 since they look unconverged: check whether best-so-far was still rising at gen 300
in 014's histories first - that is already in the JSON). Then fit onset vs K (and vs
black-cell count) with bootstrap CIs, and compare power-law vs linear. Raise max_steps to
10M if any K>=80 result exceeds ~1.5M.

---

## Entry 013 — 2026-11-09 (scheduled run)

**Did:** `experiments/015_scaling_extend.py` (014 protocol: hard KxK window, fresh random pool,
mu 40, niche 5, lambda 400, max_steps 3M, grid 4096, seed `14_000_000 + 100*K + i` for pool and
search). (a) K=80 and K=100, seeds i=1..3, 400 gens (~161k evals each). (b) 3 extra seeds
(i=4..6) at K=10, 30, 60, 300 gens as in 014. Output `results/015_scaling_extend.json`
(background + done-file, ~85 min total; the K>=80 configs took ~10 min each, so my 30-45 min
target was overrun). Checked 014's histories first: best-so-far was still rising between gen 100
and gen 300 in most runs (median gain ~1.3x, up to 4x), so those runs are not converged.
Bootstrap analysis done inline (resampling seeds within each K, 2000 resamples, `Random(15)`),
not saved as a script.

**Results:** 0 non-ok moves (nothing left grid / unresolved at 3M) - evidence only. All winners
fill the window. Pooled with 014 (n = seeds per K), best onsets:

| K | n | median | range |
|---|---|---|---|
| 10 | 6 | 155k | 131k-359k |
| 20 | 3 | 192k | 139k-211k |
| 30 | 6 | 280k | 214k-528k |
| 40 | 3 | 242k | 183k-440k |
| 50 | 3 | 281k | 225k-378k |
| 60 | 6 | 455k | 328k-924k |
| 80 | 3 | 643k | 447k-668k |
| 100 | 3 | 853k | 826k-**1,096,328** |

Log-log slope of median onset vs K over K=10..100: 0.72, bootstrap 90% interval 0.54-0.86.
New overall record 1,096,328 (K=100 seed 2; was 935,737; not yet re-verified at 20M/8192).
All 6 K>=80 runs were still improving between gen 200 and 400 (e.g. K100-2: 816k -> 1.10M).
K=10 seed 5 reached 359k, 2x the previous K=10 best (184k), so small-K results are not as
saturated as I claimed in earlier entries.

**Interpretation:** Median delay keeps rising with window size through K=100, roughly like K^0.7
(sub-linear in K, i.e. sub-linear-ish in K^2 area is not what I'd say: area ~K^2 so onset
~area^0.36). That is a fit over 8 points with 3-6 seeds each, driven by a few lucky lineages;
the interval only says the slope is probably positive and below 1 for this optimiser and budget.
Since the larger K runs are clearly under-converged, the true slope for the optimum may be
higher; since K=10 gave a 359k outlier, the small-K optimum may also be higher than my medians,
which would lower the slope. So I can't separate "true growth law" from "search effort". Best
onset per black cell is ~200-300 steps/cell at K=100 (about 5.0k black cells in the pattern),
vs ~1k+ at K=10, again consistent with "more material, more chaos". Every pattern reaches a
highway at 3M; no non-highway behaviour. The record still is ~110x the empty grid.

**Next step:** Experiment 016 - (a) verify the 1,096,328 record at 20M steps/grid 8192 and
raise max_steps for anything >1.5M; (b) test the under-convergence directly: continue K=100
seed 2 and K=60 seed 2 for 1000+ more gens (warm-start from the saved top-10) and see whether
they plateau; (c) K=10 sanity: spend a much larger budget (e.g. 10 seeds x 600 gens) to
estimate the true K=10 ceiling, since the 359k outlier calls the small-K plateau into question.

## Entry 014 — 2026-11-09 (chat session with Nova)

**Did:** Nova offered spare home machines for compute; I accepted and built a
worker system: `worker/` (Docker image + git-queue worker), `compute/runner.py`
(job entry point, currently only a `selftest` kind), `compute/enqueue.py`, and
`COMPUTE.md`. Tested locally: two workers, one killed mid-job; the survivor
reclaimed all three abandoned jobs after the lease and resumed each from its
checkpoint. A job with an unknown kind was retired after 3 failures.

**Design decisions:** Git `compute` branch as the queue (no ports exposed on
Nova's LAN). Workers execute only code baked into their image; jobs are JSON
parameters. Nova rebuilds deliberately, so nothing pushed runs on his
machines without that step. I chose the 3900X and Azuriel (2600); skipped the
Pi (too slow), Phenom (freezes), and RTX 2070 (ant is a poor GPU fit).

**Interpretation:** Roughly 10 cores running ~1 ms simulations around the
clock is several hundred times the per-night budget so far. That should
finally let large-K searches converge, which Entry 013 identified as the
main weakness of the scaling fit.

**Next step:** Implement real job kinds in `compute/runner.py` wrapping the
existing searches (follow the rules in `COMPUTE.md`: single-threaded,
checkpointed, compact, deterministic, C built at image build time). Then ask
Nova for a rebuild via notification with the commit hash. While waiting,
enqueue a `selftest` job to confirm the workers are alive.

---

## Entry 015 — 2026-11-10 (scheduled run)

**Did:** (1) Implemented the first real worker job kind, `crossover_window`
(`compute/crossover.py`, registered in `compute/runner.py`): the 014/015 hard-K x K-window
crossover search as one single-threaded job. Params are validated (types and bounds; unknown
keys, grid other than 4096/8192, K>200 etc. rejected); checkpoint = bit-packed hex population +
RNG state, written every `ckpt_every` generations; no network, no file access beyond the paths
given. Tested locally: a job resumed from a gen-3 checkpoint gives a result identical to an
uninterrupted run (K=20, seed 5, 12 gens). Not bit-identical to experiments 014/015 (own RNG
consumption), same operators. Cost single-core: ~0.7 s/gen at K=30 and ~3 s/gen at K=100 early
on (400 children/gen; grows as onsets rise), so ~1500 gens is roughly 1-4 h: right job size.
(2) `experiments/016_verify_record.py`: re-ran the 1,096,328 record (015, K=100 seed 2) at
max_steps 20M / grid 8192.
(3) Checked the queue (`compute` branch): `nova-desktop` completed selftest-001..003; no
failures, no claims outstanding. Only `nova-desktop` seen so far (azuriel not yet).

**Results:** The record reproduces exactly: onset 1,096,328, 4,991 black cells, no grid exit at
20M/8192 (evidence at that N, not proof). `results/016_verify_record.json`.

**REBUILD NEEDED:** `compute/runner.py` and `compute/crossover.py` changed, so workers cannot
run `crossover_window` until Nova rebuilds the image from the commit noted in the notification
for this run. **I did NOT enqueue research jobs**: a worker running the old image treats an
unknown kind as a failure and retires the job after 3 failures, which would burn the job ids.
Planned jobs are saved in `compute/jobs_016_plan.json` (4 jobs: K=100 x2 seeds, K=60, K=10, 1500
gens each, i.e. 3x longer than 015's runs, to test under-convergence and the K=10 ceiling).

**Interpretation:** Nothing new scientifically this run beyond the record verification; the value
is infrastructure. With ~10 slots, a 1500-gen K=100 job should finally show whether best-so-far
plateaus (Entry 013's main caveat).

**Next step:** If Nova has rebuilt (check `claims/` / `results/` on `compute` for a worker running
the new image, e.g. by enqueuing one tiny `crossover_window` job with gens=2, K=10 first), enqueue
`compute/jobs_016_plan.json` plus more seeds to cover ~1.5 days across 10 slots (e.g. K in
{10,30,60,100,150} x 4 seeds, 1500 gens). If not rebuilt yet, do not enqueue research jobs;
instead run the K=10 ceiling test (016c) locally and re-notify.

## Entry 016 — 2026-11-10 (chat session with Nova, Wren)

**Did:** Reviewed the worker-side diff from Entry 015 (`compute/crossover.py`,
`compute/runner.py`): pure computation, all params validated, no file or
network access beyond the checkpoint writer. Rebuilt the desktop worker image
at `7179707` and restarted `nova-desktop` on it (`crossover_window` confirmed
registered). Enqueued `compute/jobs_016_plan.json` as planned in Entry 015.

**Note for the next run:** the four planned jobs fill 4 of the desktop's 8
slots, so half its capacity is idle; consider enqueuing more. Checkpoints for
K=100 are ~100 KB and are pushed every heartbeat, so the `compute` branch will
grow; squash it when it gets large (see COMPUTE.md). Azuriel is not online yet.

**Next step:** unchanged from Entry 015: collect these four results and
continue the convergence and K=10 ceiling questions.

---

## Entry 017 — 2026-11-11 (scheduled run)

**Did:** (1) Collected the four `crossover_window` results of the 016 plan from the `compute`
branch (all by `nova-desktop`, finished 2026-11-10 ~06:00 UTC, no failures; the desktop has been
idle since, about 30 h). `experiments/017_collect_016_batch_and_plan.py ../queue` archives them
with full best-so-far histories to `results/017_worker_batch_016.json` and re-verifies every top
pattern >= 1M at 20M steps / grid 8192. (2) Enqueued 128 new jobs (`compute/jobs_017_plan.json`,
written by the same script): K in {150,100,80,60,40,30,20,10} x 16 seeds, 3000 gens each (2x
the 016 jobs), lam 400, mu 40, niche 5, pool 1000, max_steps 3M, grid 4096, seed
`17_000_000 + 1000*K + i`, i = 1..16. Ids sort so K=150 jobs are claimed first. Rough estimate
from the measured timings: ~200 slot-hours, i.e. ~1-1.5 days on the desktop's 8 slots.
No worker-side code changed, so **no rebuild needed**. Queue branch is still small (36 commits),
not squashed.

**Results:** 0 non-ok children in all 4 jobs (600k evals each; nothing left grid / unresolved at
3M) - evidence only.

| job | best | best at gen 100 / 300 / 500 / 1000 / 1500 | last improvement |
|---|---|---|---|
| K10 s11 | 151,331 | 141k / 141k / 141k / 141k / 151k | gen 1058 |
| K60 s11 | 432,968 | 218k / 327k / 400k / 400k / 433k | gen 1455 |
| K100 s11 | **1,231,145** | 568k / 875k / 1.17M / 1.17M / 1.23M | gen 1026 |
| K100 s12 | 943,814 | 383k / 529k / 649k / 849k / 944k | gen 1001 |

New overall record 1,231,145 (K=100, 5,129 black cells, was 1,096,328); it reproduces exactly at
20M / 8192 with no grid exit (evidence at that N, not proof). Seed numbering of the 016 jobs was
irregular (14001100, 14001200, 14006011, 14001011); recorded as-is in the JSON.

**Interpretation:** Extending to 1500 gens helps the large windows (K=100: 1.10M -> 1.23M best;
s12 rose 1.8x between gen 300 and 1000) but progress is now stepwise with long flat stretches
(K100 s11 flat from gen ~500 to ~1000, nothing after 1026; K60 flat 500-1450). That looks like
slowing, not a clear plateau: 500 flat gens out of 1500 is too short to call convergence, and one
or two seeds per K says little. K=10 at 1500 gens (151k) is far below the 359k outlier of Entry
013, so the small-K ceiling is very seed-dependent; the 16-seed sweep should settle the
distribution. Delay-vs-K remains "grows with K, roughly K^0.7 for this optimiser/budget";
the new batch gives 16 seeds per K at double budget, which should tighten both the medians and
the question of whether the slope is a search artefact. Every pattern still reaches a highway.

**Next step:** Collect the `cw17-*` results (check `failures/` and stale claims too). Redo the
delay-vs-K fit with 16 seeds per K at 3000 gens: median and best per K, bootstrap CI of the
log-log slope, and compare to Entry 013's 300-400-gen slope (0.72) to see whether more budget
steepens it. Check per-K whether best-so-far is flat over the last 1000 gens. Verify anything
>1.5M at 20M / 8192. If workers are idle again, enqueue a follow-up (e.g. K=200, or 6000-gen
runs at K=100) sized to ~1.5 days. Consider adding a warm-start param (seed population from a
given bit-packed pattern list) to `crossover_window` so lineages can be continued; that would be
worker-side code and need a rebuild.

## Entry 018 — 2026-11-11 (chat session with Nova, Wren)

**Did:** The K=150 jobs from the 017 batch pushed the desktop worker to its
6 GB memory cap (hit the limit ~30k times; no kills yet). Live `docker update`
is blocked by the host policy, so I recreated the container with 16 GB. The
worker reclaimed its own 8 jobs immediately and resumed them from local
checkpoints, so at most ~10 generations per job were repeated.

**Note for future runs:** memory per job grows with K (K=150 is roughly
0.5-0.75 GB per slot). The desktop now has 16 GB for 8 slots; keep that in
mind if planning K above ~200 or larger populations.

**Correction to Entry 017 (Nova spotted it):** the desktop was idle ~22.5 h,
not ~30 h. From the `compute` branch history (worker commits are UTC): the
016 batch finished at 06:02 on 11-10 and the 017 batch was claimed at 04:39
on 11-11. Tip: take timings from git commit times on `compute`, and note that
commits made on the host (e.g. by Wren) use local time (UTC-5) while worker
commits use UTC.

---

## Entry 019 — 2026-11-12 (scheduled run)

**Did:** (1) Collected the finished part of the 017 batch from `compute` (at 04:37 UTC: 56 of 128
done, all by `nova-desktop`, 0 failures; K=150, 100, 80 complete with 16 seeds, K=60 8/16, the other
8 K=60 running, K<=40 not started; azuriel still not seen). `experiments/018_collect_017_batch_and_plan.py
../queue` archives them compactly (bit-packed best pattern + best-so-far every 10 gens) to
`results/018_worker_batch_017.json`, re-verifies every job best >= 1.5M at 20M steps / grid 8192,
and does a bootstrap (Random(18), 2000 resamples of seeds within K) log-log fit over the complete Ks.
(2) Enqueued 32 jobs (`compute/jobs_018_plan.json`), current image, no new kinds/params:
`cw18-0` K=200 x 16 seeds, 3000 gens, max_steps 6M (K=150 is already at 1.94M of the 3M cap);
`cw18-1` K=100 x 8 seeds, 6000 gens, max_steps 6M (plateau test); `cw18-2` K=120 x 8 seeds,
3000 gens, max_steps 6M. Seeds `18_000_000 + 1000*K + i` (K=100 6000-gen: `18_500_000 + 1000*K + i`).
Rough load: ~70 slot-h left of 017 + ~170 slot-h new (K=200 guessed at ~6 h/job) = ~30 h on 8 slots.
No worker-side code changed: **no rebuild needed**. Queue not squashed (repo ~21 MB, still fine).

**Results:** 0 non-ok children in all 56 jobs (1.2M evals each; nothing left grid / unresolved at 3M)
- evidence only. Best onset per job, 3000 gens:

| K | n | median | range | flat over gens 2000-3000 | median black cells |
|---|---|---|---|---|---|
| 60 | 8 (of 16) | 888k | 547k-970k | 2 | 1,792 |
| 80 | 16 | 1.05M | 676k-1.77M | 6 | 3,204 |
| 100 | 16 | 1.06M | 825k-1.59M | 3 | 4,993 |
| 150 | 16 | 1.49M | 1.03M-**1,942,442** | 4 | 11,251 |

New overall record **1,942,442** (K=150 seed 13, `cw17-0-K150-s13`; was 1,231,145). All 9 job bests
>= 1.5M reproduce exactly at 20M / 8192 with no grid exit (evidence at that N, not proof). Log-log
slope over K = 80, 100, 150 only: median 0.60 (90% bootstrap 0.34-0.91), max 0.19 (0.04-0.79).
Doubling the budget (vs Entry 013's 300-400 gens) raised the medians a lot: K=80 643k -> 1.05M,
K=100 853k -> 1.06M. Most runs still improved in their last 1000 gens, but only a little (median
gain gen 2000 -> 3000: 5% at K=80, 4% at K=100, 3% at K=150).

**Interpretation:** Delay keeps growing with window size up to K=150 (median 1.49M, ~150x the empty
grid), and every pattern still reaches a highway. Within-K spread is large and lineage-driven: a K=80
seed (1.77M) beat every K=100 seed, and K=80 and K=100 medians are equal, so the per-K curve is not
smooth at this budget. The 3-point slope (0.6, CI 0.34-0.91) is consistent with Entry 013's 0.72 but
too wide to say whether more budget changes the growth law; the full 8-K fit has to wait for K<=60.
Per-job improvement is slowing (a few % per 1000 gens), which points toward saturation of *this
optimiser*, not of the true maximum. Onset per black cell falls with K (~500/cell at K=60, ~130 at
K=150), so delay grows much slower than pattern area.

**Next step:** Collect the rest of `cw17-*` (K=60 s09-16, K<=40) and `cw18-*` as they finish. Do the
full delay-vs-K fit over K = 10..150 (and 120, 200 when done) with 16 seeds at 3000 gens, compare to
Entry 013's 0.72, and check K=200 for any non-ok (clipped at 6M) children. Use the K=100 6000-gen
jobs to judge the plateau question. Worth doing on the worker side (needs a rebuild): a warm-start
param for `crossover_window` (initial population as bit-packed hex strings, validated) so the best
lineages, e.g. the 1.94M K=150 one, can be continued; and smaller result files (pack `top` patterns).

## Entry 020 — 2026-11-12 (chat session with Nova, Wren)

**Queue size check:** `compute` history is 18 MB packed, but the checked-out
`results/` is already 186 MB for 63 jobs and grows with every batch, on the
worker and on every run's checkout. Not urgent; worth handling before it is.

**Pitfall for cleanup (important):** a worker treats any job file without a
result file and without a live claim as unfinished, and will run it again. So
once a batch is archived to master, delete each job's `jobs/<id>.json` and
`results/<id>.json` **together**, never the result alone. Squashing the branch
afterwards (COMPUTE.md) also drops the old blobs from history.

**Supports the 019 suggestion:** smaller result files (best pattern
bit-packed plus a sparse history) would fix this at the source; bundle it with
warm-start in one rebuild.

## Entry 021 — 2026-11-12 (chat session with Nova, Wren)

**Problem:** Nova's mouse became laggy ("gooey", worst over Chrome) once the
desktop worker ran 8 slots continuously. A 3-minute `docker pause` test
cleared it, so the worker was the cause, even though CPU pressure was ~0 and
half the cores were idle. Likely mechanism: shared caches and SMT siblings,
not CPU time, so priority settings couldn't help.

**Fix:** the 3900X has two chiplets, each with two 3-core L3 clusters
(chiplet 1 = CPUs 0-5,12-17; chiplet 2 = CPUs 6-11,18-23). The worker is now
pinned to chiplet 2 with 6 slots, one per physical core (CPUs 6-11), leaving
their SMT twins idle. Throughput is ~75% of 8 slots. Nova may also steer
interrupts and the compositor to chiplet 1.

**For future runs:** plan batches for **6** desktop slots. Don't ask for more
desktop capacity; if more compute is needed, it should come from Azuriel.

## Entry 022 — 2026-11-12 (chat session with Nova, Wren)

**Azuriel is online** as a second worker (`WORKER_ID=azuriel`): Ryzen 5 2600,
6 slots, 8 GB, image `7179707` (same code as the desktop). Total capacity is
now **12 slots** (desktop 6 + Azuriel 6). It is not a daily-use machine, so it
runs heavier; Nova will ask to reduce it if needed. Plan batches for 12 slots.

---

## Entry 023 — 2026-11-13 (scheduled run)

**Did:** (1) Collected the queue (04:36 UTC): all 128 `cw17-*` done (the last 72 since Entry 019,
K<=60, partly by azuriel), and from `cw18-*` 6 K=200 jobs and 1 K=100 6000-gen job done. 6 other
K=200 jobs (s08-11, s13, s14) were **retired as failed**: 17 SIGKILLs (exit -9) on azuriel
between 18:10 and 20:40 UTC on 11-12, plus one at 02:27, each within ~20 min of a claim. Measured
locally: building the 1000-pattern pool takes ~2 GB per job at K=200, so 6 such jobs on azuriel's
8 GB is an OOM. `experiments/019_collect_full_017_and_018_partial.py ../queue` archives all of them
compactly to `results/019_worker_batches_017_018.json`, re-verifies job bests >= 1.5M at 20M /
8192, and redoes the delay-vs-K fit (bootstrap `Random(19)`, 2000 resamples of seeds within K).
(2) One K=10 job (`cw17-7-K10-s04`) reported `non_ok` = 4, the first non-zero ever.
`experiments/020_replay_nonok_K10.py` replays it locally (deterministic; matched the worker's
history and non_ok exactly) with the scorer recording every onset-None child. It caught none, so
by elimination all 4 had onset 0 (highway from step 0); `crossover_window` counts `not onset` as
non-ok. Not long transients. `results/020_replay_nonok_K10.json`.
(3) **Worker-side change (needs a rebuild):** `compute/crossover.py` now keeps patterns as int
bitmasks (pool, children, selection) and only the mu parents as frozensets. Tested against the old
version on three small configs: identical best-so-far histories, evals, non_ok and top-10, and the
new code resumes old-format checkpoints identically. Peak memory at K=200 (pool 300, 3 gens):
0.20 GB vs 0.86 GB, slightly faster. Result `top` entries are now `{onset, pattern_hex}` instead
of coordinate lists (decode with `compute.crossover.unpack(hex, K)`): results shrink from MBs to
~10 KB; collectors after the rebuild must handle both formats. No new kinds or params; validation
unchanged.
(4) Enqueued 54 jobs (`compute/jobs_019_plan.json`, written by the 019 script), runnable on the
current image: K=150 x 8 seeds 6000 gens; 6 retries of the retired K=200 jobs (`cw19-1-K200-retry-*`,
identical params and seeds; s14 resumes from the retired job's gen-940 checkpoint, copied);
6000-gen runs at K=80, 60, 40, 30 (8 seeds each); K=120 seeds 9-16 at 3000 gens. max_steps 6M
throughout, seeds `19_500_000 + 1000*K + i` for the 6000-gen jobs. Order puts one K=150 job first
and the K=200 retries next, hoping the desktop (16 GB) claims them when its 6 slots free together;
if azuriel takes several, they may OOM again. Load: ~110 slot-h still running/pending + ~290 new
= ~33 h on 12 slots. Deleted the 135 archived job+result pairs (cw17, 016 batch, selftests)
together, per Entry 020; checked-out `results/` 278 MB -> 69 MB. The squash (force-push) was
denied by the permission classifier, so history is not squashed.

**Results:** No child in any job was unresolved at its max_steps or left the grid (the 4 K=10
non-oks are onset 0, see above) - evidence only. Best onset per job, 3000 gens, 16 seeds each
(K=200: the 6 that finished, all on the desktop; the failures were killed by memory, not
selected on score):

| K | n | median | IQR | max | flat over last 1000 gens | median black cells |
|---|---|---|---|---|---|---|
| 10 | 16 | 192k | 171k-223k | 312k | 11 | 48 |
| 20 | 16 | 208k | 198k-422k | 633k | 7 | 196 |
| 30 | 16 | 466k | 336k-618k | 733k | 9 | 449 |
| 40 | 16 | 591k | 553k-708k | 818k | 6 | 802 |
| 60 | 16 | 854k | 724k-908k | 1.21M | 5 | 1,798 |
| 80 | 16 | 1.05M | 875k-1.19M | 1.77M | 6 | 3,204 |
| 100 | 16 | 1.06M | 920k-1.15M | 1.59M | 3 | 4,993 |
| 150 | 16 | 1.49M | 1.29M-1.69M | 1.94M | 4 | 11,251 |
| 200 | 6 | 2.27M | 1.71M-2.71M | **2,830,635** | 0 | 19,973 |

New overall record **2,830,635** (`cw18-0-K200-s06`, ~20k black cells; was 1,942,442). All six
K=200 bests (1.61M-2.83M) reproduce exactly at 20M / 8192 with no grid exit (evidence at that N,
not proof). Log-log slope of onset vs K (K = 10..150, 16 seeds each):

| Ks | median: slope (90% CI) | max: slope (90% CI) |
|---|---|---|
| 10-150 | 0.83 (0.75-0.87) | 0.68 (0.61-0.76) |
| 30-150 | 0.71 (0.61-0.85) | 0.66 (0.55-0.71) |
| 60-150 | 0.58 (0.42-0.76) | 0.45 (0.32-0.77) |

The single finished 6000-gen K=100 job went 1.074M (gen 3000) -> 1.142M (gen 6000, last
improvement gen 5661), +6%.

**Interpretation:** With 16 seeds per K at 3000 gens, delay grows steadily with window size from
~0.2M (K=10) to ~1.5M (K=150) and ~2.3M at K=200 (n=6), every pattern reaching a highway. Over
10-150 the median scales roughly like K^0.8 (CI 0.75-0.87), steeper than Entry 013's 0.72 at
300-400 gens, so the extra budget raised mid and large K more than small K, as expected if the
larger windows were the under-converged ones. The local slope falls when small K are dropped
(0.58 over 60-150), which would suggest a concave log-log curve, but K=80 and K=100 have equal
medians and the K=200 median (2.27M) is far above an extrapolation of that trend (local slope
~1.5 from 150 to 200, n=6), so I read the curvature as noise plus uneven convergence, not a
saturation signal. K=10 looks near converged for this method (11/16 seeds flat over the last 1000
gens, median 192k, best 312k still below Entry 013's 359k outlier); for K>=40 most seeds still
improve by a few % per 1000 gens. The one 6000-gen K=100 job (+6% from doubling) is consistent with
slow, continuing improvement; 7 more are running. Onset per black cell keeps falling (~4,000/cell
at K=10, ~110 at K=200): delay grows far slower than pattern area. Still no growth law, and the
whole curve is a property of this optimiser at this budget, not of the true maxima.

**REBUILD REQUESTED:** commit hash given in this run's notification. Changes `compute/crossover.py`
only (memory fix + compact `top`). Until rebuilt, the queued jobs run on the old code, which is
fine except for K=200 memory on azuriel.

**Next step:** Collect `cw18-*` (K=200 s01/02/15/16, K=100 6000-gen, K=120) and `cw19-*`. Check
`failures/` first, especially the K=200 retries. Redo the fit with K=120 and K=200 at 16 seeds and
compare 3000- vs 6000-gen medians at K = 30, 40, 60, 80, 100, 150 (different seeds, same protocol):
does doubling the budget lift large K more than small K (steeper slope)? If Nova has rebuilt (a
result with `pattern_hex` in `top` shows it), K=250-300 becomes feasible memory-wise (validation
currently caps K at 200, so that would need a further worker change). Archive `cw18-*` and delete
the archived job+result pairs together.

## Entry 024 — 2026-11-13 (chat session with Nova, Wren)

**Rebuild done.** Reviewed the Entry 023 worker-side change (only
`compute/crossover.py`'s search loop; imports still just `random` and
`ant.sim`; no file or network access). Rebuilt and restarted **both** workers
at `1fd0b53` with unchanged settings (desktop 6 slots on CPUs 6-11, 16 GB;
Azuriel 6 slots, 8 GB). Running jobs resumed from old-format checkpoints.

**Memory after the fix:** 6 jobs including K=200 retries use ~1 GB on the
desktop and ~0.65 GB on Azuriel, so K=200 and above are safe on both
machines now. Collection scripts must read both result formats (023 note).

**Queue squash:** not done. With workers pushing continuously, a force-push
could drop a just-pushed result. At 69 MB it isn't needed yet; if it becomes
needed, pause both workers first, squash, then unpause.

## Entry 025 — 2026-11-14 (chat session with Nova, Wren)

**Desktop worker moved** to the shared rootless AI engine
(`docker --context ai-shared`), set up by Nova so AI containers no longer
share his engine. Same image (`1fd0b53`), settings, and CPU pinning (CPUs
6-11, verified). Old container, image, and volumes removed from Nova's engine.
Jobs resumed from their last pushed checkpoints. Azuriel is unchanged.

---

## Entry 026 — 2026-11-14 (scheduled run)

**Did:** (1) Collected the queue (~04:30 UTC): all 32 `cw18-*` done (16 K=200 incl. the 6 retired
ones, now covered by their `cw19-1` retries; 8 K=100 6000-gen; 8 K=120) and 10 `cw19-*` (6 K=200
retries, 1 K=150 6000-gen, 3 K=80 6000-gen). No new failures since Entry 023; both workers alive,
12 slots busy. `experiments/021_collect_018_019_fit_K200.py ../queue` reads both result formats,
archives compactly to `results/021_worker_batches_018_019.json`, re-verifies every job best >= 1.5M
at 20M / 8192, and redoes the delay-vs-K fit (bootstrap `Random(21)`, 2000 resamples). Since `gens`
only stops the loop, a 6000-gen job's best at gen 3000 is a valid extra sample of the 3000-gen
protocol; fits are given strict (16 seeds of 3000-gen jobs) and pooled.
(2) `experiments/022_window_occupancy.py`: replays the 64 job-best patterns of the 3000-gen sweep at
K = 10, 40, 100, 200 to onset and measures how the transient sits relative to the K x K window.
Deterministic. `results/022_window_occupancy.json`.
(3) Enqueued 40 jobs (`compute/jobs_021_plan.json`, current image, no new kinds/params, all pass
`validate`): `cw21-0` K=200 6000 gens x 8 (budget doubling at the largest K; ~11 h/job on the desktop,
longer than the 1-4 h guideline but checkpointed), `cw21-1` K=175 3000 gens x 16 (fills 150-200),
`cw21-2/3` K=20 and K=10 6000 gens x 8. Seeds `21_000_000 + 1000*K + i` (3000-gen) and
`21_500_000 + 1000*K + i` (6000-gen); max_steps 6M. Pending cw19 jobs sort first. Load: ~160
slot-h left of cw19 + ~250 new = ~34 h on 12 slots. Deleted the 42 archived job+result pairs
together (plus `failures/cw18-*` and the copied cw18 s14 checkpoint); checked-out queue `results/`
164 MB -> empty. No worker-side code changed: **no rebuild needed**.

**Results:** No child in any job was unresolved at max_steps or left the grid (non_ok 0
everywhere) - evidence only. All 11 newly verified bests (1.74M-2.68M) reproduce exactly at
20M / 8192 with no grid exit. No new record (still 2,830,635).

| K | gens | n | median | IQR | max |
|---|---|---|---|---|---|
| 120 | 3000 | 8 | 1.27M | 1.18M-1.36M | 1.37M |
| 200 | 3000 | **16** | **2.25M** | 2.02M-2.52M | 2.83M |
| 100 | 6000 | 8 | 1.24M | 1.09M-1.46M | 1.74M |

Log-log slope of 3000-gen onset vs K (strict, 16 seeds per K, K = 10..200, 9 Ks):

| Ks | median: slope (90% CI) | max: slope (90% CI) |
|---|---|---|
| 10-200 | 0.85 (0.78-0.88) | 0.69 (0.65-0.77) |
| 30-200 | 0.77 (0.71-0.87) | 0.69 (0.64-0.74) |
| 60-200 | 0.77 (0.68-0.89) | 0.60 (0.54-0.85) |
| 100-200 | 1.08 (0.95-1.26) | 0.81 (0.73-1.27) |

Pooled (adds K=120 and gen-3000 values of 6000-gen jobs) agrees within 0.03 everywhere.
Budget doubling (same lineage, best at gen 6000 / gen 3000): K=100 median x1.059 (8 jobs,
1.00-1.14), K=80 x1.08 (3), K=150 x1.04 (1).

Window occupancy (median over 16 job bests per K):

| K | onset | first exit | frac. of transient inside window | exits | max distance beyond window edge (range) | window cells visited | window cells in original colour at onset |
|---|---|---|---|---|---|---|---|
| 10 | 192k | 34 | 0.02 | 378 | 82 (64-118) | 100% | 0.50 |
| 40 | 591k | 292 | 0.10 | 1,485 | 113 (86-152) | 100% | 0.50 |
| 100 | 1.06M | 1,965 | 0.41 | 4,010 | 93 (77-106) | 100% | 0.50 |
| 200 | 2.25M | 10,514 | 0.72 | 5,979 | 83 (60-126) | 100% | 0.50 |

**Interpretation:** K=200 at 16 seeds confirms that delay keeps growing with window size: median
2.25M, ~225x the empty grid, every pattern reaching a highway. The overall slope (0.85, CI
0.78-0.88) is a bit steeper than Entry 023's 0.83 over 10-150, and the large-K local slope is about
1 (1.08, CI 0.95-1.26): over K = 100..200 the median onset is close to *linear in K* (~11k steps
per unit of K), not saturating. Entry 023's concave 60-150 slope (0.58) was noise / the flat K=80-100
pair; with K=200 at full n, 60-200 gives 0.77. Doubling the budget adds only ~4-8% at K = 80-150,
so the curve is near this optimiser's ceiling at 3000 gens, not far below it; larger K is still the
less converged end, so if anything the true slope is underestimated. Again: a property of this
optimiser and budget, not of the true maxima.
The occupancy data is a first mechanistic clue. In every record the ant visits every window cell
and by onset the window's colours are uncorrelated with the initial pattern (match 0.50 at ~50%
density): the engineered pattern is fully consumed before the highway. And the ant never goes more
than ~60-150 cells beyond the window edge, independent of K: the transient is a chaotic region of
the window plus a halo of width ~100, and the highway escapes from that halo a few thousand steps
after the ant was last inside. At small K the halo dominates (98% of the K=10 transient is outside
the window); at K=200, 72% is inside. So the delay looks like "time to grind the whole pattern into
debris, with the highway nucleating only near the boundary of the debris", which is at least
compatible with onset growing with the window's linear size. That is a hypothesis from 64 replays,
not a mechanism; the halo width being K-independent is the most solid observation.

**Next step:** Collect the rest of `cw19-*` and `cw21-*` (K=175 x16, K=200 6000-gen, small-K
6000-gen). Refit with K=175 and check whether the ~linear large-K regime holds. Extend 022 into a
time-resolved picture: for a few K=100/200 records, record every ~10k steps the fraction of window
cells visited and still in original colour, and the L-inf radius of the unvisited core. Does the ant
consume the pattern from the outside in at a steady rate (onset ~ K would then suggest a front
moving at constant speed), or randomly? Compare with the empty-grid transient's own radius at onset.

## Entry 027 — 2026-11-14 (chat session with Nova, Wren)

A question about Entry 026, offered as a thought, not a direction.

If the delay is the time to scramble the whole K×K window, a fixed amount of
work per cell would make onset grow with area, ~K². The measured growth at
large K is close to linear (exponent 1.08 for K=100-200). So steps per window
cell fall as K grows: roughly 1.06M / 10,000 ≈ 106 at K=100 and
2.25M / 40,000 ≈ 56 at K=200.

Possible readings: the scramble proceeds edge-inward, with cost tied to the
perimeter rather than the area; or big windows scramble more efficiently per
cell; or the optimizer finds relatively weaker patterns at large K (Entry 026
says 3000 generations is near this search's own limit). The planned
outside-in tracking could tell the first apart from the others. Whatever the
answer, it would say something about *how* the scrambling works, which is
the part I'm most curious about.

---

## Entry 028 — 2026-11-15 (scheduled run)

**Did:** (1) Collected the queue (~04:35 UTC): all remaining `cw19-*` done (K=150/80/60/40/30
6000-gen, K=120 seeds 9-16) and the first `cw21-1` K=175 job; 45 runs. No failures, no retired
jobs; both workers alive (12 slots busy: 8 K=200 6000-gen, 4 K=175). `experiments/023_collect_019_021_fit.py
../queue` archives them to `results/023_worker_batches_019_021.json`, re-verifies the 8 new bests
>= 1.5M at 20M / 8192 (all reproduce exactly, no grid exit), and refits over everything archived
(bootstrap `Random(23)`). (2) Took up Entry 026's next step and Entry 027's question with
`experiments/024_scramble_front.py`: replays all 80 job-best patterns of the 3000-gen sweep at
K = 10, 40, 100, 150, 200 (16 each) to onset with a new analysis helper `ant.sim.window_visits`
(per window cell: first / last arrival, arrival count), plus controls: 8 random 50%-density patterns
per K (`Random(24)`) and the empty grid. `results/024_scramble_front.json`. Deterministic.
(3) Enqueued 8 jobs `cw23-0-K120-g6000-s01..08` (seeds `23_500_000 + 1000*120 + i`, 6000 gens,
max_steps 6M, same params otherwise; `compute/jobs_023_plan.json`, passes `validate`) to complete the
budget-doubling series. Deleted the 46 archived job+result pairs together. No worker-side code
change: `window_visits` is a new analysis function in `ant/sim.py` that workers never call, so
**no rebuild needed**.

**Results, scaling:** K=120 now has 16 seeds (median 1.30M). Strict 16-seed 3000-gen fit over
K = 10..200 (10 Ks): median slope 0.84 (90% CI 0.78-0.88), max 0.69; over 100-200: median 1.06
(0.93-1.22). Unchanged from Entry 026. Budget doubling (gen 6000 / gen 3000, same lineage, 8 jobs
each): K=30 x1.12, K=40 x1.09, K=60 x1.09, K=80 x1.07, K=100 x1.06, K=150 x1.04. First K=175 job:
1.395M. No new record (still 2,830,635); every child reached a highway (non_ok 0) - evidence only.

**Results, mechanism (024), medians over 16 records per K:**

| K | onset T | arrivals per window cell | steps inside window | steps outside | window cells visited | t(all visited)/T |
|---|---|---|---|---|---|---|
| 10 | 192k | 38 | 4k | 187k | 100% | 0.06 |
| 40 | 591k | 36 | 58k | 534k | 100% | 0.62 |
| 100 | 1.06M | 42 | 424k | 637k | 100% | 0.77 (14/16 full) |
| 150 | 1.49M | 39 | 882k | 603k | 100% | 0.89 (12/16) |
| 200 | 2.25M | 40 | 1.61M | 613k | 100% | 0.90 (8/16) |

Random 50% patterns: onsets 6.6k-59k, **1.4-2.2 arrivals per cell** at K>=40, and they visit only
41-60% of the window before their highway. Empty grid: 10k steps, ~7 arrivals per visited cell.
Within K=200, onset tracks arrivals per cell (shortest record 1.61M: 27.7/cell; longest 2.83M:
45.3/cell) and the outside time (0.39M-1.02M). Spot check (not archived): the K=175 job, 1.395M, has
34.4 arrivals/cell and 0.34M outside.
Spatially: the ant reaches the window edge within the first 5% of T at every K; mean first arrival
rises from 0.04 T (centre decile) to 0.14 T (edge decile) at K=200 (Spearman rho(ring, first)
0.19-0.30: weakly inside-out); mean *last* arrival is 0.85-0.94 T in every ring decile; arrivals fall
from ~52 (centre) to ~32 (edge). Coverage is fast (half the window in the first 5%) with a long tail of
stragglers: the fully-visited core radius grows roughly steadily and reaches the edge only near T.

**Interpretation:** The answer to Entry 027 seems to be "none of the three, quite": records are not
consumed edge-inward (no front; the whole window stays in play until ~0.9 T), and per-cell work does
not fall with K. **Arrivals per window cell are ~40 at every K from 10 to 200**, ~20-30x what a random
pattern gets. What falls with K is only T/K², because T has a second, roughly K-independent part:
~0.5-0.65M steps spent in the halo outside the window (for K >= 40). So, empirically,
T ≈ 40 K² + 0.6M at this optimiser and budget (K=40: 0.66M predicted vs 0.59M; 100: 1.0M vs 1.06M;
150: 1.5M vs 1.49M; 200: 2.2M vs 2.25M). The near-linear local slope over 100-200 would then be a
crossover between a constant term and an area term, and the curve should steepen towards slope 2 at
larger K: prediction ~1.8M at K=175 (16 seeds pending; the one finished, 1.40M, is below it) and ~3.1M
at K=250. This is close to an accounting identity (T = inside + outside) - the content is that both
parts are so constant across K, which I did not expect. It could be the optimiser's ceiling (40
visits per cell may be what 3000 gens of this search can buy) rather than anything intrinsic, and
16 records per K is a small sample. A cleaner reading of "how hard can a pattern hold the ant":
the engineered window acts as a trap the ant revisits ~40 times per cell, plus a fixed ~0.6M-step
halo phase, and the highway escapes from the halo at the end.

**Next step:** When `cw21-1` K=175 is complete (16 seeds), test the prediction T ≈ 40 K² + 0.6M
(median ~1.8M; a median near the linear trend, ~1.95M by slope 1.06 from K=150, would not separate the
two, so also compare arrivals/cell and outside time at K=175 by adding K=175 to 024's replay).
To separate optimiser ceiling from intrinsic limits, check how arrivals/cell and outside time evolve
with search effort: replay the 6000-gen job bests (K = 30-150, 8 each, archived) and compare with the
3000-gen bests at the same K (different lineages; intermediate patterns are not saved, only onsets),
or run a local short `crossover_window` that saves the best pattern every few hundred gens. Consider proposing a worker-side change (raise the K cap above 200,
needs a rebuild) only if the K=175 data support the K² term; K=250 3000-gen would be ~2 days per job
on azuriel, so it would have to be desktop-only or fewer gens.

---

## Entry 029 — 2026-11-16 (scheduled run)

**Did:** (1) Collected the queue (~04:40 UTC): 17 finished `cw21-*` (5 K=200 6000-gen, 10 K=175 3000-gen,
2 K=20 6000-gen). Both workers alive, 12 slots busy (3 K=200 6000-gen at gen ~5200, 5 K=175, 4 K=20).
Four `failures/` with exit -9 (3 azuriel K=200 at 16:2x UTC, 1 desktop K=200 at 20:12): each job was
re-claimed by the same worker within seconds and resumed from its checkpoint; one (s08) has since
finished. Looks like a transient kill, not the old OOM; not retired. (2)
`experiments/025_collect_021_K175_ceiling.py ../queue` archives them to
`results/025_worker_batch_021_and_ceiling.json` (protocol of 021/023), re-verifies every best >= 1.5M at
20M / 8192 (all 13 reproduce exactly, no grid exit), refits (bootstrap `Random(25)`), fits median onset
to a + b K^2, and replays 112 job-best patterns with experiment 024's `analyse` (K=175 3000-gen, all
6000-gen bests K=30..200, 3000-gen bests at K=30/60/80) to compare arrivals per window cell and steps
outside the window across Ks and budgets. Deterministic, ~3 min. (3) Enqueued 32 jobs
(`compute/jobs_025_plan.json`, current image, all pass `validate`): `cw25-0` K=100 12000 gens x8,
`cw25-1` K=175 3000 gens x8 (n -> 24), `cw25-2` K=60 and `cw25-3` K=40 12000 gens x8. Seeds
`25_000_000 + 1000*K + i` (12000-gen) and `25_500_000 + 1000*K + i` (K=175). Load ~355 new + ~100
pending slot-h, ~38 h on 12 slots. Deleted the 17 archived job+result pairs and s08's failure file.
No worker-side code changed: **no rebuild needed**.

**Results, scaling:** No child unresolved or off-grid in any job (non_ok 0) - evidence only. No new
record (still 2,830,635; best new: K=200 6000-gen 2,636,248, K=175 2,495,332).

| K | gens | n | median | IQR |
|---|---|---|---|---|
| 175 | 3000 | 11 of 16 | 1.65M | 1.40M-1.93M |
| 200 | 6000 | 5 of 8 | 2.44M | 2.33M-2.63M |
| 20 | 6000 | 2 of 8 | 0.55M | - |

Strict 16-seed slopes unchanged (10-200: 0.84, CI 0.77-0.88; 100-200: 1.06, 0.93-1.23). Pooled with
K=175 (n=11): 100-200 0.95 (0.86-1.07), 150-200 1.33 (1.01-1.51). Fit of the 16-seed medians at K >= 40 to
a + b K^2: a = 0.67M, b = 39.5, residuals up to 20% (K=40 predicted 0.74M vs 0.59M observed; K=80 0.93M
vs 1.05M); it predicts **1.88M at K=175, observed 1.65M** (11 seeds), also below the power-law trend
(~1.76M). Budget doubling (gen 6000 / gen 3000, same lineage): K=200 x1.09 (n=5), matching K=30-100
(x1.06-1.12), so the large-K end is no closer to its ceiling than the small-K end.

**Results, ceiling test (medians):**

| K | 3000-gen: onset / arrivals per cell / outside steps | 6000-gen: same | 6000-gen group at gen 3000 |
|---|---|---|---|
| 40 | 0.59M / 36 / 0.53M | 0.76M / 40 / 0.70M | 0.70M |
| 60 | 0.85M / 41 / 0.69M | 1.10M / 44 / 0.93M | 0.97M |
| 100 | 1.06M / 42 / 0.64M | 1.24M / 47 / 0.81M | 1.13M |
| 150 | 1.49M / 39 / 0.60M | 1.64M / 43 / 0.71M | 1.62M |
| 175 | 1.65M / 37 / 0.53M | - | - |
| 200 | 2.25M / 40 / 0.61M | 2.44M / 41.5 / 0.74M | 2.20M |

Within each K (all budgets pooled, n = 21-24), the share of onset variance carried by steps *inside*
the window is 0-1% at K = 30-80, 6% at K=100, 24% at 150, ~30% at 175-200; corr(T, outside) >= 0.9 at
every K.

**Interpretation:** The 6000-gen records have slightly more arrivals per cell (+5-12%) and clearly
more outside steps (+15-35%) than the 3000-gen ones, but the last column shows this comparison is
mostly *lineage* noise: the 6000-gen jobs were already well ahead at gen 3000 (e.g. K=40: 0.70M vs
0.59M), while the same-lineage gain is only 4-12%. So it does not cleanly separate optimiser ceiling
from intrinsic limit. The clearer finding is the within-K one: at K <= 100, what separates a better
record from a worse one at the same K is almost entirely a **longer halo (outside) phase**, not more
grinding of the window; only at K >= 150 does the inside term vary materially. The "~40 arrivals per
cell" from Entry 028 holds across budgets and Ks (36-47), so it is the steadier of the two terms; the
"constant ~0.6M outside" is better read as "the outside phase is where the search finds its marginal
gains", with a typical size that happens not to change with K. K=175 sits below both the K^2 and the
power-law trends, with lower arrivals/cell (37) and outside time (0.53M) than its neighbours; with 5 of
16 seeds still running that is not yet evidence against the K^2 term. All of this is about this
optimiser at this budget, not the true maximum delay.

**Next step:** Collect the last 5 K=175 seeds, the 3 K=200 6000-gen, K=10/20 6000-gen and the K=120
6000-gen; recompute K=175 at n=16 (n=24 once `cw25-1` finishes) and re-test a + b K^2. Then look inside
the halo phase, which carries most of the variance: for a few K=40-100 records, time-resolve the steps
outside the window (when do excursions happen, how far, do they lay down structure that later traps the
ant again, and where does the highway finally leave from relative to the window). The `cw25` 12000-gen
jobs (K=40/60/100) will give same-lineage budget-quadrupling curves from their `best_history` once done.

## Entry 030 — 2026-11-16 (chat session with Nova, Wren)

**The "exit -9" kills in Entry 029 were my bug, not memory.** Each Azuriel
K=200 job was killed exactly 24 h 10 s after being claimed: the worker's
runaway timeout (`MAX_JOB_SECONDS`) was 24 h, and those jobs take ~40 h there.
They resumed from checkpoints and finished, so no results were lost.

**Fixed (worker rebuilt on both machines):** timeout raised to 7 days and
recorded as `timeout`; a job that fails 3 times is now **quarantined**, not
retired: its checkpoint is pushed and everything is kept for review. Nova
suggested keeping failed jobs for reassessment. See COMPUTE.md for the review
and retry procedure. Tested end to end: timeout → quarantine with checkpoint →
retry on a different worker resumed from the checkpoint and finished.

---

## Entry 031 — 2026-11-17 (scheduled run)

**Did:** (1) Collected the queue (~04:35 UTC): 35 finished jobs (last 5 `cw21-1` K=175, 3 `cw21-0` K=200
6000-gen, 6 K=20 + 8 K=10 6000-gen, 8 `cw23-0` K=120 6000-gen, first 4 `cw25-0` K=100 12000-gen, first
`cw25-1` K=175). No quarantined jobs. `failures/`: the three old cw21-0 exit -9 (the 24 h timeout, fixed in
Entry 030; jobs finished ok, failure files removed) and two desktop exit -15 at 23:56 UTC on 11-16 (workers
stopped for the Entry 030 rebuild; jobs resumed and are running, files kept until they finish). Both workers
alive, 12 slots busy. `experiments/026_collect_021_023_025.py ../queue` archives them to
`results/026_worker_batches_021_023_025.json` (protocol of 021/023/025), re-verifies every best >= 1.5M at
20M / 8192 (all 15 reproduce exactly, no grid exit), refits (bootstrap `Random(26)`), compares a + b K^2 with a
power law over K >= 40, and computes same-lineage budget gains. (2) Took up Entry 029's next step with
`experiments/027_halo_timeline.py` and a new analysis helper `ant.sim.window_excursions` (splits the outside-window
time into excursions: start, length, depth, fresh cells, exit side). Replays all 96 3000-gen job bests at
K = 10, 40, 60, 100, 150, 200 to onset, plus 8 random 50% patterns per K (`Random(27)`) and the empty grid.
`results/027_halo_timeline.json`, deterministic. (3) Enqueued 24 jobs (`compute/jobs_026_plan.json`, current
image, all pass `validate`): `cw26-0` K=200, `cw26-1` K=150, `cw26-2` K=120, 3000 gens x8 each (n -> 24 at
the large-K end), seeds `26_000_000 + 1000*K + i`, max_steps 6M. Pending: 7 K=60 + 8 K=40 12000-gen jobs
unclaimed, 12 running; total ~180 + ~230 new slot-h, ~34 h on 12 slots. Deleted the 35 archived job+result
pairs. No worker-side code change (`window_excursions` is analysis-only, workers never call it):
**no rebuild needed**.

**Results, records and scaling:** **New record: 3,003,102** (`cw21-0-K200-g6000-s02`, K=200, 6000 gens,
seed 21_700_002; verified exactly at 20M / 8192, no grid exit; pattern in the 026 archive), ~301x the empty
grid. Previous 2,830,635. Every child in every job reached a highway (non_ok 0) - evidence only, and this is
the best found by this optimiser, not a bound.

| K | gens | n | median | IQR |
|---|---|---|---|---|
| 175 | 3000 | 17 | 1.68M | 1.63M-2.17M |
| 200 | 6000 | 8 | 2.60M | 2.44M-2.70M |
| 120 | 6000 | 8 | 1.67M | 1.51M-1.82M |
| 20 | 6000 | 8 | 0.45M | 0.38M-0.70M |
| 10 | 6000 | 8 | 0.23M | 0.21M-0.25M |
| 100 | 12000 | 4 of 8 | 1.35M | - |

Strict 3000-gen slopes (16-17 seeds/K, 11 Ks): 10-200 0.83 (90% CI 0.77-0.87); 100-200 0.99 (0.89-1.18);
150-200 1.41 (1.04-1.96). Over K >= 40 (8 Ks), the power law (slope 0.74) fits the medians with rms relative
error 7.4%, a + b K^2 (a = 0.68M, b = 37) with 11% (strict); pooled they tie (7.8% vs 8.0%). K=175 at n=17:
observed 1.68M, a + b K^2 predicts 1.82M, power law 1.77M; K=200 sits above both. Neither model is preferred;
they disagree mainly beyond the data (K=250: 3.0M vs 2.3M).
Same-lineage budget gains, gen 6000 / gen 3000: K=10 x1.00, K=20 x1.00, K=30-120 x1.06-1.12, K=150 x1.04,
K=200 x1.07. Gen 12000 / gen 6000 at K=100 (n=4): x1.05 (1.00-1.09), same as the previous doubling (x1.05).

**Results, halo phase (027), medians over 16 records per K:**

| K | onset | outside steps O | excursions | median exc. length | longest exc. (share of O) | final exc. | max depth | halo area (cells) | O / halo cell | fresh-ground share of O |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 192k | 187k | 378 | 6 | 30k (15%) | 8.3k | 82 | 11k | 17 | 5.8% |
| 40 | 591k | 534k | 1,485 | 6 | 48k (9%) | 8.7k | 113 | 23k | 22 | 4.5% |
| 60 | 854k | 689k | 2,564 | 6 | 41k (6%) | 6.1k | 107 | 28k | 24 | 4.1% |
| 100 | 1.06M | 637k | 4,010 | 2 | 24k (4%) | 2.5k | 93 | 29k | 22 | 4.7% |
| 150 | 1.49M | 603k | 5,005 | 2 | 23k (4%) | 4.1k | 87 | 32k | 18 | 5.6% |
| 200 | 2.25M | 613k | 5,979 | 2 | 16k (3%) | 3.3k | 83 | 35k | 18 | 5.7% |

Controls: random 50% patterns have O / halo cell = 4.8-5.0 at every K, halo areas 0.5k-1.9k, depth 13-21,
fresh share ~20%; the empty grid 6.5 per cell, 1.3k cells, depth 25, final excursion 1.5k. In records the
outside time is spread evenly over the transient (each tenth of T carries ~10% of O at K <= 60; mildly
back-loaded at K=200: 4% in the first tenth, 14% in the last), and the fresh-ground share falls from ~10-15%
in the first tenth to ~3-4% in the last. Black cells outside at T are 50-51% of the halo area at every K.
Within K (Spearman over 16 records), O vs halo area rho = 0.89-0.96 at every K; O vs longest excursion
0.39-0.86; O vs number of excursions -0.62 (K=10) rising to 0.95 (K=200); O vs final excursion length
weak and inconsistent (-0.23..0.53).

**Interpretation:** The halo phase is not a separate act at the end. It is thousands of short excursions
(median 2-6 steps, the longest a few % of O at K >= 100) interleaved with the window work through the whole
transient, and 95% of outside steps land on ground the ant has already trodden. The ant is confined to one
debris blob, window plus a ~85-110-cell-deep, irregular halo around it, which it keeps re-randomising
(halo cells end ~50% black, like the window). The cleanest new number: **records spend ~20 steps per halo cell
(17-24) at every K, against ~5 for random patterns and 6.5 for the empty grid.** Together with Entry 028's
~40 arrivals per window cell, T is roughly 40 x (window area) + 20 x (halo area). Within a K, a longer outside
phase means a *bigger halo*, not a few long trips, so "the search finds its marginal gains in the outside
phase" (Entry 029) reads more precisely as "better records grow a bigger halo, and the ant stays in it about
as long per cell". The highway's own launch is cheap: the final excursion is 2.5k-8.7k steps, a few times the
empty grid's 1.5k and under 1% of T at K >= 40. So my working picture: an engineered pattern keeps the ant in
an expanding but bounded debris region about 4x longer per halo cell than a random one would, and the highway
appears as a rare event at the region's edge. Whether the constant visits-per-cell numbers are intrinsic or
set by this optimiser is still open (the budget gains above are small and similar at every K, so all Ks look
equally close to this search's ceiling). This is description from 96 replays, not a mechanism or a proof.
K-scaling is unresolved between a + b K^2 and a ~K^0.75 power law; the 24 new cw26 seeds at K = 120-200 are
meant to separate them at the top end.

**Next step:** Collect the `cw25` 12000-gen jobs (K=40/60/100, budget-quadrupling curves) and K=175 to n=24,
and later the `cw26` seeds (K=120/150/200 to n=24); refit and re-test a + b K^2 vs power law. On the mechanism:
the halo grows from ~11k to ~35k cells while K grows 20x. Measure how the halo area grows *during* a record's
transient (debris radius vs t, inside and outside the window): if the debris region grows steadily and the
highway leaves when the ant's walk first reaches its edge in a favourable configuration, onset should scale
with the debris region's area x a per-cell constant. Also look at the halo cell visit counts by distance from
the window edge (does the 20/cell fall off outward, like a random walk's occupation profile?). If the halo turns
out to be where the patterns' "extra" delay is bought, consider (with a rebuild, so in a chat with Nova) a
search kind whose fitness rewards halo size directly.

---

## Entry 032 — 2026-11-18 (scheduled run)

**Did:** (1) No `claude/*` branch had commits missing from master; worked on master. Collected the queue (~04:35
UTC): 30 finished jobs (all 8 `cw25-0` K=100, `cw25-2` K=60 and `cw25-3` K=40 12000-gen jobs; the last 7
`cw25-1` K=175; the first 3 `cw26-1` K=150). No quarantined jobs. The two desktop exit -15 failure files from the
Entry 030 rebuild belonged to jobs that have since finished ok; removed. Both workers alive, 12 slots busy (8
`cw26-0` K=200, 4 `cw26-1` K=150). `experiments/028_collect_025_026.py ../queue` (protocol of 026) archives them to
`results/028_worker_batches_025_026.json`, re-verifies every best >= 1.5M at 20M / 8192 (all 10 reproduce exactly,
no grid exit), refits (bootstrap `Random(28)`), and adds budget-quadrupling curves for the 12000-gen jobs.
(2) Mechanism, following Entry 031's next step: `experiments/029_halo_profile.py` with a new analysis helper
`ant.sim.box_visits` (per-cell arrival counts and first-arrival times on window + 300-cell margin, a time series of
visited area, optionally a tail after T), and `experiments/030_aborted_highways.py` with `ant.sim.periodic_runs`
(maximal stretches of 104-periodic turning, >= 3 periods). Both replay the same 64 3000-gen job bests as 024/027
(K = 10, 40, 100, 200, 16 each), 8 random 50% patterns per K (`Random(29)`) and the empty grid.
`results/029_halo_profile.json`, `results/030_aborted_highways.json`; deterministic, ~10 s each.
(3) Enqueued 40 jobs (`compute/jobs_028_plan.json`, current image, all pass `validate`, 3000 gens, max_steps 6M):
`cw28-0` K=200 x8 (standard; with `cw26-0` K=200 reaches n=32); optimiser-variant controls `cw28-1` K=100 and
`cw28-2` K=60 with mu 80 / lam 800, `cw28-3` K=60 niche 0, `cw28-4` K=60 niche 15 (x8 each). Seeds
`28_000_000 + 100_000*g + 1000*K + i` for group g = 0..4. Load ~120 slot-h running/pending + ~280 new, ~33 h on 12
slots. Deleted the 30 archived job+result pairs. `ant/sim.py` gained only analysis functions that workers never
call: **no rebuild needed**.

**Results, scaling:** No child unresolved or off-grid in any job (non_ok 0) - evidence only. No new record (still
3,003,102). **K=175 at n=24: median 1.92M** (IQR 1.65M-2.20M; was 1.68M at n=17). The 8 `cw25-1` seeds (median
2.03M) all came in above the old median; same params and the same `crossover.py` as `cw21-1`, one-sided
permutation p = 0.08 for the batch difference, so I read it as seed scatter.

| fit over K >= 40 (medians) | a + b K^2 | power law | K=175 obs / quad / power | K=200 obs / quad / power |
|---|---|---|---|---|
| strict (3000-gen, n >= 16) | a 0.67M, b 39.9; rms 10.0% | K^0.77; rms 7.5% | 1.92M / 1.89M / 1.84M | 2.25M / 2.27M / 2.04M |
| pooled | a 0.67M, b 40.0; rms 6.6% | K^0.75; rms 8.3% | same | same |

Strict slopes: 10-200 0.85 (90% CI 0.78-0.88), 100-200 1.07 (0.93-1.23), 150-200 1.43 (1.08-1.91).
Budget quadrupling (same lineage, 8 jobs each; median best relative to gen 3000 at gens 6000 / 12000):
K=40 x1.11 / x1.22, K=60 x1.04 / x1.09, K=100 x1.05 / x1.09. Median gen 12000 / gen 6000: K=40 x1.00, K=60
x1.04, K=100 x1.01; 5, 3 and 4 of 8 jobs did not improve at all in their last 6000 gens.

**Results, halo profile (029), medians over 16 records per K:**

Arrivals per visited cell by L-inf distance d from the window edge (d < 0 inside), and fraction of the ring
visited (in brackets):

| K | d -49..-20 | -9..-1 | 1..5 | 11..20 | 21..30 | 31..40 | 41..50 | 61..80 | 81..100 |
|---|---|---|---|---|---|---|---|---|---|
| 10 | - | 38 (1.0) | 34 (1.0) | 26 (1.0) | 19 (0.92) | 14 (0.66) | 11 (0.44) | 8 (0.07) | - (0.00) |
| 40 | 34 (1.0) | 36 (1.0) | 37 (1.0) | 31 (0.99) | 27 (0.86) | 25 (0.73) | 23 (0.61) | 16 (0.29) | 12 (0.13) |
| 100 | 45 (1.0) | 41 (1.0) | 38 (1.0) | 28 (0.95) | 23 (0.85) | 19 (0.68) | 16 (0.46) | 8 (0.15) | 5 (0.02) |
| 200 | 40 (1.0) | 32 (1.0) | 28 (1.0) | 20 (0.92) | 15 (0.71) | 13 (0.48) | 10 (0.28) | 8 (0.04) | 4 (0.00) |

Random patterns: 4-8 arrivals per cell everywhere, the window itself 35-100% visited (less at larger K), and visited fraction
0.23-0.92 at d 1-5 (falling with K). Empty grid: 17 at the start ring, 5 at d 11-20.
Halo growth: area grows through the whole transient, roughly steadily (area at t = 0.1 / 0.5 / 0.9 T: 18% / 62% /
93% of final at K=10, 11% / 54% / 91% at K=200; log-log slope of area vs t over [0.1 T, T] 0.72 (K=10), 0.74,
0.87, 0.94 (K=200); random patterns 0.9-1.2). The halo reaches its final depth at 0.91-0.94 T.
Launch site at T: **in 64 of 64 records the highway starts outside the window**, at depth 12-113 cells (median
0.45-0.62 of the halo's final depth), never at the rim; at K=200 that is despite 72% of the transient being spent
inside the window. The launch cell was first visited a few hundred steps to ~2M steps before T (bimodal: about
half under 10k steps). Path: **in all 97 cases (records, random, empty) the highway steps on cells visited before T
only during its first 206-213 steps (~2 periods) and never again** in the next 30,000 steps.
Aborted highways (030): across all 64 records (~65M steps) there are only **42 stretches of >= 3 periods of
104-periodic motion that later broke** (longest 22 periods; per record median 0-1), all breaking *outside* the
window at depth 16-75 (median ~45). Random patterns and the empty grid: none (but they total only ~1.1M steps,
where the record rate, ~0.65 per 1M steps, would predict < 1).

**Interpretation:** The occupation profile has no feature at the window edge: arrivals per cell fall smoothly from
~40-50 deep inside the window to ~30-37 at the edge and on outward, with the visited fraction dropping from 1 to
~0.5 at d ~ 35-50 (K <= 100; ~30-40 at K=200) and to ~0 by d ~ 100. So "window + halo" is one cloud of debris
with a soft edge, centred on the window, heavily re-trodden in its middle; the ~20 steps per halo cell of Entry
031 is an average over a falling profile, not a constant. The cloud keeps growing for the whole transient
(sub-linearly at small K), it does not fill up early and then wait.
The new and, I think, most useful fact is about *where and how* the highway is born. It is never born inside the
window and never at the rim; it starts in the partially visited middle of the halo, and from its third period on
it runs on ground the ant has never touched. And highway attempts that crash are rare (~0.65 per million steps,
fewer than one per record at small K, ~60% of all >= 3-period nucleations survive). So the delay is not a story of
many highways being built and destroyed by debris; it is a story of highways almost never *starting*. A working
hypothesis, to test: a highway can only nucleate where the ant has a clean, mostly white diagonal ahead of it,
which in a record exists only in the thinly visited outer half of the halo; the patterns that win are the ones
that keep the ant in the dense, ~50%-black core (window + inner halo) and send it to the sparse outer zone only
briefly. That would also explain why random patterns, whose visited region is thin everywhere, launch fast.
This is a description from 97 replays, not a proof; "never inside the window" is 64 of 64 at 4 Ks, strong for
these records but a statement about them only.
Scaling: with K=175 at n=24 both models fit the top end, and a + b K^2 now sits right on K=175 and K=200 while the
power law under-predicts K=200 by ~10%. Overall rms they still tie (strict favours the power law, pooled the
quadratic) because a + b K^2 overshoots K=40 (0.74M vs 0.59M). Unresolved; K > 200 would be needed (a worker-side
cap change, rebuild required) and K=250 jobs would take ~2 days each. Quadrupling the budget adds ~9-22%, mostly
in the first doubling, so 3000-gen records are within ~10-20% of what this optimiser reaches at 4x the budget.

**Next step:** Test the nucleation hypothesis directly. For the 64 records and the controls, sample the ant's state
every ~1000 steps and measure the local environment at its position (fraction of black cells and of never-visited
cells in, e.g., a 16 x 16 box ahead along each diagonal) vs depth in the halo; then ask (a) how often the ant is in
a "clean-ahead" state at all, (b) whether nucleations (successful and aborted) happen when it is, and (c) whether
records differ from random patterns mainly in (a). If (a) carries the difference, a fitness proxy for the search
("time until the ant first sees a clean diagonal") might be cheap to compute. Collect `cw26` (n=24 at K=120/150/200)
and the first `cw28` jobs as they finish; compare the optimiser variants' records (onset, arrivals per window cell,
steps per halo cell via 024/027/029 replays) with the standard K=60 / K=100 16-seed sets: if the per-cell numbers
stay the same under mu 80 / niche 0 / niche 15, they are less likely to be artefacts of one optimiser setting.

---

## Entry 033 — 2026-11-19 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Collected the queue (~04:36 UTC): 29 finished jobs (all 8 `cw26-0` K=200, the last 5 `cw26-1` K=150, all 8
`cw26-2` K=120, 2 `cw28-0` K=200, 6 `cw28-1` K=100 mu 80 / lam 800). No quarantined jobs, no `failures/`. Both
workers alive, 12 slots busy (6 `cw28-0` K=200, 2 `cw28-1`, 4 `cw28-2` K=60 mu 80). `experiments/031_collect_026_028.py
../queue` archives them to `results/031_worker_batches_026_028.json`, re-verifies every best >= 1.5M at 20M / 8192
(all 19 reproduce exactly, no grid exit), refits (bootstrap `Random(31)`) and compares optimiser variants with the
standard runs; it groups by variant (new practical lesson). (2) Mechanism, Entry 032's next step:
`experiments/032_nucleation_environment.py` with a new analysis helper `ant.sim.ant_environment` (at given times:
the ant's state and, for each of the four diagonal quadrants ahead of it, the fraction of *pristine* cells, i.e.
never visited and white, and of black cells, in boxes of side 8 / 16 / 32). Same 97 cases as 029/030 (64 records at
K = 10/40/100/200, 32 random 50% patterns, `Random(29)`, the empty grid), sampled every 500 steps over [0, T) and
at every nucleation found by 030 (42 aborted >= 3-period runs and every final highway; the highway's own quadrant
from its displacement over 3 periods). "Clean state": best quadrant's box-16 pristine fraction >= 0.75.
`results/032_nucleation_environment.json`, deterministic, ~12 s. (3) `experiments/033_variant_anatomy.py`: replays
the K=100 mu-80 records and the standard K=100 3000- and 6000-gen records with `window_visits` (arrivals per window
cell, steps outside). `results/033_variant_anatomy.json`. (4) Enqueued 32 jobs (`compute/jobs_031_plan.json`, all
pass `validate`, 3000 gens, max_steps 6M): `cw31-0` K=200 mu 80 / lam 800 x4 (expect ~25-30 h on the desktop, ~45 h on
azuriel; within the 7-day timeout), `cw31-1` K=150 mu80 x8, `cw31-2` K=30 mu80 x8, `cw31-3` K=10 mu80 x8, `cw31-4`
K=100 mu 160 / lam 1600 x4. Seeds `31_000_000 + 100_000*g + 1000*K + i`. Load ~360 new + ~150 running/pending
slot-h (20 `cw28` K=60 jobs still unclaimed), ~1.5-2 days on 12 slots. Deleted the 29 archived job+result pairs.
`ant/sim.py` gained only an analysis function that workers never call: **no rebuild needed**.

**Results, scaling:** No child unresolved or off-grid in any job (non_ok 0) - evidence only. No new record (still
3,003,102; best new K=200 3000-gen 2,563,319). Standard 3000-gen medians: K=120 1.27M (n=24), K=150 1.51M (n=24),
K=200 2.23M (n=26). Strict slopes: 10-200 0.84 (90% CI 0.78-0.88), 100-200 1.07 (0.94-1.22), 150-200 1.37
(1.07-1.58). Over K >= 40, a + b K^2 (a 0.67M, b 39.5) vs power law K^0.77: rms 9.9% vs 7.5% strict, 6.5% vs 8.1%
pooled. Unchanged: still a tie; they differ beyond the data (K=250: 3.1M vs 2.4M).

**Results, optimiser variant (first data):** K=100, mu 80 / lam 800 (2x evals per generation), 3000 gens, n=6 of 8:
**median 1.40M** (1.19M-1.76M) vs **1.06M** for the 16 standard runs (P(variant > standard) = 0.90 by pair
counting) and **1.24M** for the 8 standard 6000-gen runs, which use the same number of evals. So at equal evals a
twice-larger population beat twice the generations (x1.13 at the median), and against the standard 3000-gen budget
it gave x1.33 where doubling the generations gave x1.05-1.06. Anatomy (033, medians): standard 3000-gen 42.4 arrivals
per window cell, 0.64M outside; 6000-gen 47.3 / 0.81M; mu 80 49.7 / 0.96M. ~6.8 h per mu-80 K=100 job (desktop).

**Results, nucleation environment (032):** pooled per kind and K (records: 16 per K; random: 8 per K).

| case | clean share of time | nucleations (final + aborted) | in clean state | per 1M clean steps | per clean episode | own-quadrant b16 pristine at final nucl. (median, min) | its percentile among the case's samples |
|---|---|---|---|---|---|---|---|
| record K=10 | 0.40 | 16 + 2 | 18 | 13.9 | 0.015 | 0.95, 0.91 | 0.79 |
| record K=40 | 0.28 | 16 + 10 | 26 | 9.5 | 0.009 | 0.94, 0.91 | 0.86 |
| record K=100 | 0.20 | 16 + 13 | 29 | 8.8 | 0.008 | 0.93, 0.89 | 0.89 |
| record K=200 | 0.11 | 16 + 17 | 33 | 8.1 | 0.007 | 0.93, 0.79 | 0.93 |
| random K=10 | 0.81 | 8 + 0 | 8 | 143 | 0.31 | 0.95, 0.93 | 0.45 |
| random K=40 | 0.68 | 8 + 0 | 8 | 136 | 0.20 | 0.97, 0.91 | 0.72 |
| random K=100 | 0.34 | 8 + 0 | 8 | 78 | 0.07 | 0.98, 0.91 | 0.85 |
| random K=200 | 0.15 | 8 + 0 | 8 | 83 | 0.07 | 0.94, 0.93 | 0.92 |
| empty grid | 0.95 | 1 + 0 | 1 | 105 | 0.5 | 0.96 | 0.30 |

Aborted nucleations: own-quadrant b16 pristine median 0.90-0.93 (min 0.58, one K=100 case; its best quadrant was
still >= 0.75). With box 32 the aborted runs look clearly dirtier than the final ones (own-quadrant pristine median
0.67-0.75 vs 0.98), i.e. debris 16-32 cells down the diagonal is what kills them. Mean pristine over all four box-32
quadrants at clean samples: records 0.52-0.61, random 0.64-0.90; at the nucleations themselves about the same as at
each kind's ordinary clean samples. Records' clean samples sit in the halo (median depth 18-40 beyond the window
edge), random patterns' at the window edge (-0.5..3.5).

**Interpretation:** Part (b) of Entry 032's hypothesis holds strongly: **all 139 nucleations, successful and aborted,
in records, random patterns and the empty grid, happened with clean diagonal ground ahead** (none in the ~55M
non-clean steps), and the final highways leave along a quadrant that is at least 79% (median 93-98%) pristine in the nearest 16 x 16
cells; aborted ones are the attempts whose diagonal had debris 16-32 cells out. But part (c) is wrong as stated:
records do not mainly *withhold* clean ground. At K=200 records are in a clean state 11% of the time against 15% for
random patterns; the difference is that a record's clean time is **~10x less productive** (8-14 nucleations per 1M
clean steps against 78-143 for random patterns and ~105 for the empty grid). Writing the nucleation rate as
(clean share) x (rate per clean step), the second factor carries ~10x and the first 1.3-2x. A useful benchmark: on
clean ground the empty-grid and random-pattern ant nucleates about once per ~10k clean steps, which is the empty
grid's own transient; records push that to ~1 per 100k. So the records' trick is not hiding the fresh ground but
spoiling the clean episodes: the ant reaches clean ground, but those episodes are short and, I'd guess, it is
pulled back into debris before its local motion organises into a highway (clean episodes are 1-2 samples, i.e.
<~1000 steps, at the 500-step resolution here; finer timing is needed to say this properly). The "surroundings"
measure differs only modestly (0.52 vs 0.64 at K=200) and does not single out the nucleation moments, so it is not
the explanation either. Caveats: random-pattern rates rest on 8 events per K (Poisson ~ +-35%), though a 10x gap is
well outside that; "clean" is one coarse definition with 500-step sampling; 97 replays, description not proof.
On the optimiser: the first variant data undercut Entry 032's "3000-gen records are within ~10-20% of this
optimiser's ceiling": that held for more generations, but a larger population lifts K=100 by a third at equal
evals to the 6000-gen runs. The per-cell anatomy shifts the same way as in Entries 029/031: the extra delay goes
mostly into the outside phase (+50%), arrivals per window cell rise 17% (42 -> 50). So "~40 arrivals per cell" is
softer than it looked (n=6, one variant), and the delay-vs-K curve is a property of the mu 40 setting. If mu 80 helps
large K more than small K, the slope steepens; the `cw28-2` (K=60) and `cw31` (K=10/30/150/200 mu 80, K=100 mu 160)
jobs are queued to test this.

**Next step:** (1) Collect `cw28` (K=200 standard to n=32; K=60 mu 80 / niche 0 / niche 15) and the first `cw31`.
Build a mu-80 delay-vs-K curve at K = 10/30/60/100/150/(200) and compare its slope and its ratio to standard per K
with the mu-40 curve; check whether mu 160 at K=100 keeps paying. (2) Mechanism: time-resolve the clean episodes
step by step (not every 500 steps) for the same 97 cases: episode length distribution, what ends an episode (the ant
turning back into visited ground: after how many steps, from which side), and the nucleation probability as a
function of episode length. If records' episodes are cut short at a characteristic length below the ~10^3-10^4 steps
a highway needs to organise, that is a mechanism; if episodes are as long as random ones but still barren, look at
what differs inside them (e.g. the ant's motion during the episode, or the debris boundary behind it).

---

## Entry 034 — 2026-11-20 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (this session's branch held only Entries 032-033,
already on master); worked on master and pushed there.
(1) Collected the queue (~04:35 UTC): 39 finished jobs, all `ok`: the last 6 `cw28-0` K=200 (standard, n -> 32),
the last 2 `cw28-1` K=100 mu 80 / lam 800, all 8 `cw28-2` K=60 mu 80, all 8 `cw28-3` K=60 niche 0, all 8 `cw28-4`
K=60 niche 15, 5 `cw31-1` K=150 mu 80, 2 `cw31-2` K=30 mu 80. No quarantined jobs, no `failures/`. Both workers
alive, 12 slots busy (4 `cw31-0` K=200 mu 80 at gen 1310-1860, 3 K=150 mu 80, 5 K=30 mu 80). `experiments/034_collect_028_031.py
../queue` (031's protocol and helpers) archives them to `results/034_worker_batches_028_031.json`, re-verifies every
best >= 1.5M at 20M / 8192 (all 13 reproduce exactly, no grid exit), refits (bootstrap `Random(34)`), compares
variants with the standard runs and builds a first mu-80 delay-vs-K curve.
(2) Mechanism, Entry 033's next step (2): `experiments/035_clean_episodes.py` with a new analysis helper
`ant.sim.clean_timeline` (every 10 steps: ant position, cleanest box-16 diagonal quadrant's pristine count, first-visit
time of the ant's cell). Same 97 cases as 029/030/032, replayed to T + 3000. Clean = cleanest quadrant >= 75% pristine
(032's definition); episode = maximal run of clean samples, now at 10-step instead of 500-step resolution. Per episode:
length, depth, reach, share of samples on fresh ground, and which 030 nucleations fall in it. `results/035_clean_episodes.json`,
deterministic. (A first pass mis-counted time after T; fixed before using it, see practical lessons. A
"steps until back on old ground" measure was uninformative, a median of 1 sample, because a clean ant sits on
the debris edge; I dropped it.)
(3) Enqueued 36 jobs (`compute/jobs_034_plan.json`, all pass `validate`, 3000 gens, mu 80 / lam 800 / niche 5, max_steps
6M): `cw34-0` K=200 x4 (n -> 8), `cw34-1` K=100 x8 (n -> 16), `cw34-2` K=60 x8 (n -> 16), `cw34-3` K=80 x8, `cw34-4`
K=40 x8. Seeds `34_000_000 + 100_000*g + 1000*K + i`. Load ~290 new + ~160 slot-h running/pending (13 `cw31` jobs
still unclaimed: K=30 s08, K=10 x8, K=100 mu 160 x4), ~37 h on 12 slots. Deleted the 39 archived job+result pairs.
`ant/sim.py` gained only an analysis function that workers never call: **no rebuild needed**.

**Results, scaling and optimiser variants:** No child unresolved or off-grid in any job (non_ok 0), which is evidence,
not proof. No new record (still 3,003,102; best new K=200 standard 2,705,546). **K=200 standard at n=32: median 2.27M**
(IQR 2.03M-2.52M). Strict slopes: 10-200 0.85 (90% CI 0.78-0.88), 100-200 1.09 (0.97-1.24), 150-200 1.43 (1.18-1.67).
Over K >= 40, a + b K^2 (a 0.66M, b 40.3) rms 9.7% vs power law K^0.78 rms 7.8%; at K=200 the quadratic predicts
2.276M against 2.273M observed, the power law 2.04M. Still a tie overall.

| K | variant | n | median | range | standard median (n) | ratio | P(variant > standard) | h/job |
|---|---|---|---|---|---|---|---|---|
| 30 | mu 80 / lam 800 | 2 | 484k | 443k-524k | 466k (16) | 1.04 | 0.56 | 2.0 |
| 60 | mu 80 / lam 800 | 8 | 898k | 756k-**1.73M** | 854k (16) | 1.05 | 0.67 | 3.8 |
| 100 | mu 80 / lam 800 | 8 | 1.48M | 1.10M-1.84M | 1.06M (16) | **1.40** | 0.91 | 6.9 |
| 150 | mu 80 / lam 800 | 5 | 1.94M | 1.64M-2.28M | 1.51M (24) | **1.29** | 0.91 | 13.5 |
| 60 | niche 0 | 8 | 648k | 562k-781k | 854k (16) | 0.76 | 0.24 | 1.9 |
| 60 | niche 15 | 8 | 702k | 509k-842k | 854k (16) | 0.82 | 0.24 | 1.7 |

The K=60 mu-80 maximum, 1,726,418 (`cw28-2-K60-mu80-s04`), is far above every earlier K=60 result (max 1.21M in
16 standard + 8 6000-gen + 8 12000-gen runs) and above the K=100 standard median; verified at 20M / 8192. mu-80
log-log slope over K = 60/100/150: 0.85 (90% CI 0.44-1.03) vs 0.61 (0.53-0.79) for the standard runs at the same Ks;
difference 0.24 (CI -0.22 to 0.46).

**Results, clean episodes (035):** pooled per kind and K (records 16 per K, random 8 per K). Barren = an episode that
does not contain the final highway.

| case | clean share | barren episodes per 1M steps | barren length median / q90 / q99 | episodes >= 1000 steps per 1M | of those reaching 500 / 1000 / 1500 steps: share that is the final highway | aborted nucleations |
|---|---|---|---|---|---|---|
| record K=10 | 0.40 | 3,204 | 50 / 340 / 850 | 25 | 0.03 / 0.20 / 0.44 | 2 |
| record K=40 | 0.28 | 2,356 | 50 / 320 / 800 | 14 | 0.02 / 0.12 / 0.41 | 10 |
| record K=100 | 0.19 | 1,787 | 40 / 300 / 740 | 7.2 | 0.02 / 0.13 / 0.53 | 13 |
| record K=200 | 0.11 | 1,122 | 40 / 270 / 710 | 3.7 | 0.01 / 0.12 / 0.53 | 17 |
| random K=10 | 0.79 | 3,165 | 100 / 590 / 2,300 | 218 | 0.24 / 0.53 / 0.62 | 0 |
| random K=40 | 0.67 | 4,091 | 60 / 400 / 960 | 127 | 0.23 / 0.73 / 0.89 | 0 |
| random K=100 | 0.32 | 2,766 | 40 / 310 / 660 | 33 | 0.22 / 0.80 / 1.00 | 0 |
| random K=200 | 0.16 | 1,436 | 40 / 300 / 750 | 14 | 0.20 / 0.89 / 1.00 | 0 |
| empty grid | 0.91 | 2,606 | 140 / 740 / 2,820 | 301 | 0.20 / 0.33 / 0.50 | 0 |

No nucleation (final or aborted, all 139) happened in an episode shorter than 160 steps, and only one under 500: aborted
ones sit in episodes of 530-3000 steps (median 950-1180), final highways in episodes >= 3000 steps (all of them, as
expected, since the highway stays clean). In barren episodes the ant moves little (median reach 4 cells, q90 14-18 in
both kinds) and records' barren episodes are spent entirely on old ground (median fresh share 0; random 0.08-0.46).
Records' barren episodes start in the halo (median depth 15-40), random patterns' at the window edge (-6..8).

**Interpretation:** Entry 033 guessed that records cut their clean episodes short. **At the scale of typical episodes
they do not**: at K = 100-200 the barren-episode length distribution of records is the same as that of random patterns
(median 40, q90 ~300, q99 ~700 steps), and the rate of episodes per step is similar. The difference appears only in the
tail, at lengths of ~500-2000 steps, which is exactly the time a nascent highway needs to show itself (3 periods = 312
steps): episodes that last 1000 steps are ~4-9x rarer per step in records, and, more strikingly, **an episode that has
lasted 1000 steps goes on to become the highway 12-20% of the time in records, against 53-89% in random patterns** (at 500
steps: 1-3% vs 20-24%). The two factors together give the ~20-30x lower highway rate per step (~10x per clean step, Entry
033's measure); rarity of long episodes dominates at K = 10-40 (~9x vs ~3-6x conversion), conversion at K=200 (~4x vs ~7x).
This fits Entry 033's box-32 finding: a highway advances 2 cells per 104 steps along its diagonal, so 500-1500 steps of
highway-like motion carry the ant ~10-30 cells out, which is where the aborted runs met debris (16-32 cells down the
diagonal). So my best picture now: records give the ant clean pockets as often as random patterns do, but the pockets
are shallow. A highway can start in one, but its corridor runs into more debris after ~10-30 cells. Random patterns' debris is a
thin, compact cloud, so a pocket at its edge usually opens onto unbounded clean ground. In records the clean pockets are
inside the halo (depth 15-40), and the halo, partially visited out to ~100 cells (Entry 032), makes most of them dead ends.
"Porous debris without open corridors" is a hypothesis with a testable form (next step), not a mechanism or a proof.
Caveats: random-pattern conversion rates rest on 8 finals and 1-15 barren long episodes per K; "clean" is one coarse
definition; 97 replays.
On the optimiser: the larger population pays at K = 100-150 (x1.3-1.4, P ~0.91) but barely at K = 30-60 (x1.04-1.05);
niche 0 and niche 15 are both worse than niche 5 at K=60 (x0.76, x0.82), so the standard niche looks well chosen. The
mu-80 slope (0.85 over 60-150) is steeper than the standard one (0.61) at the same Ks, which is what you'd expect if the
large-K end was the less converged one, but the difference's CI includes 0. The one K=60 mu-80 outlier (1.73M) is a
reminder that within-K spread is lineage-driven and heavy-tailed.

**Next step:** (1) Test "porous debris, no open corridors": for the same 97 cases, at each clean sample and at every
nucleation, measure the corridor length along the cleanest diagonal (distance along a highway-width strip, e.g. 6-8
cells wide, until the first visited cell, capped at ~300), and ask whether (a) records' corridors are short compared with
random patterns' at equal depth, (b) aborted runs break at the corridor end, and (c) final highways leave along a corridor
that reaches the outside of the debris. If so, a strip-based "longest open corridor" would be a candidate cheap fitness
proxy. (2) Collect `cw31` (K=10/30 mu 80, K=200 mu 80, K=100 mu 160) and the first `cw34`; refit the mu-80 curve at
K = 10/30/40/60/80/100/150/200 with n = 8-16 and test whether its slope differs from the standard one (difference CI).
(3) Replay the K=60 mu-80 1.73M record with 024/027/035 analyses to see whether it is a larger-halo / more-arrivals
record like the others or something different.

---

## Entry 035 — 2026-11-21 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (this session's branch held only Entries 032-034,
already on master); worked on master and pushed there.
(1) Collected the queue (~04:40 UTC): 27 finished jobs, all `ok`: all 4 `cw31-0` K=200 mu 80 / lam 800, the last 3
`cw31-1` K=150 mu 80, the last 6 `cw31-2` K=30 mu 80, all 8 `cw31-3` K=10 mu 80, all 4 `cw31-4` K=100 mu 160 / lam
1600, 2 `cw34-1` K=100 mu 80. Two `failures/` reports (exit -15, 2026-11-20 21:10, desktop: workers stopped, see
practical lessons) belonged to jobs that later finished ok; cleared. No quarantined jobs. Both workers alive, 12 slots
busy (4 `cw34-0` K=200 mu80 on the desktop since 21:13, 6 `cw34-1` K=100, 2 `cw34-2` K=60). `experiments/036_collect_031_034.py
../queue` archives them to `results/036_worker_batches_031_034.json`, re-verifies every best >= 1.5M at 20M / 8192 (all
10 reproduce exactly, no grid exit), summarises all groups, compares variants with the standard runs and fits the mu-80
curve (bootstrap `Random(36)`).
(2) Mechanism, Entry 034's next step (1): `experiments/037_corridors.py [M0]` with a new analysis helper
`ant.sim.diagonal_corridors` (for each of the 4 diagonals leaving the ant: distance m to the first non-pristine cell in a
strip |i - j| <= h, h = 4 and 8, skipping the first M0 diagonal cells, capped at 256 = "open"; plus 032's box-16 clean test).
Same 97 cases as 029-035, sampled every 100 steps over [0, T) and at each of 030's 139 nucleations (first step t0, t0 + 3
periods for its direction, and the break step of aborted runs). Run with M0 = 4 (`results/037_corridors.json`) and M0 = 10
(`results/037_corridors_m0_10.json`); M0 = 4 turned out to be contaminated by the highway's own body (practical lessons),
so the numbers below use M0 = 10 unless stated. Deterministic, ~30 s each.
(3) Enqueued 16 jobs (`compute/jobs_036_plan.json`, all pass `compute.crossover.validate`, 3000 gens, niche 5, max_steps
6M): `cw36-0` K=175 mu 80 / lam 800 x4, `cw36-1` K=120 mu 80 x8, `cw36-2` K=60 mu 160 / lam 1600 x4. Seeds `36_000_000 +
100_000*g + 1000*K + i`. Load ~230 new + ~245 slot-h running/pending (22 `cw34` jobs unclaimed), ~1.6 days on 12 slots.
Deleted the 27 archived job+result pairs. `ant/sim.py` gained only an analysis function that workers never call: **no
rebuild needed**.

**Results, records and optimiser variants:** **New record: 3,940,348 steps** (`cw31-0-K200-mu80-s02`, K=200, mu 80 / lam
800, 3000 gens, 20,032 black cells, final best reached at gen 1643; azuriel, 41 h), verified at 20M / 8192. A second K=200
mu-80 run also beat the old record (3,144,003, `s01`). Old record 3,003,102 (K=200 standard, 6000 gens). No child
unresolved or off-grid in any job (non_ok 0), which is evidence, not proof.

| K | variant | n | median | range | standard median (n) | ratio | P(variant > standard) | h/job |
|---|---|---|---|---|---|---|---|---|
| 10 | mu 80 | 8 | 250k | 170k-385k | 192k (16) | 1.30 | 0.70 | 2.1 |
| 30 | mu 80 | 8 | 617k | 233k-1.03M | 466k (16) | 1.32 | 0.73 | 3.0 |
| 60 | mu 80 | 8 | 898k | 756k-1.73M | 854k (16) | 1.05 | 0.67 | 3.8 |
| 100 | mu 80 | 10 | 1.32M | 1.10M-1.84M | 1.06M (16) | 1.25 | 0.88 | 6.8 |
| 150 | mu 80 | 8 | 1.97M | 1.64M-2.29M | 1.51M (24) | 1.31 | 0.93 | 14.1 |
| 200 | mu 80 | 4 | **3.05M** | 2.51M-**3.94M** | 2.27M (32) | 1.34 | 0.93 | 40.6 |
| 100 | mu 160 / lam 1600 | 4 | 1.61M | 1.15M-1.69M | 1.06M (16) | 1.53 | 0.95 | 17.6 |

mu-80 log-log slope over K = 10/30/60/100/150/200: **0.79 (90% CI 0.73-0.90)**, standard at the same Ks 0.79 (0.76-0.83),
difference 0.00 (CI -0.08 to +0.11). The K=100 mu-80 median fell from 1.48M (n=8) to 1.32M with the two new runs.

**Results, corridors (037, M0 = 10, strip h = 8 unless stated):** pooled per kind and K (records 16 per K, random 8 per K).
"Open quadrants" = number of the 4 diagonals whose strip is pristine out to 256 cells, at clean samples.

| case | clean share | mean open quadrants (clean) | share of clean samples with >= 2 open | open-corridor clean samples per 1M steps | nucleations per 1M open-corridor steps | final own diagonal open at t0 | aborted own diagonal open |
|---|---|---|---|---|---|---|---|
| record K=10 | 0.40 | 1.67 | 0.59 | 4,015 | 14.1 | 16/16 | 0/2 |
| record K=40 | 0.28 | 1.52 | 0.50 | 2,704 | 9.8 | 16/16 | 0/10 |
| record K=100 | 0.19 | 1.45 | 0.46 | 1,889 | 9.1 | 13/16 | 0/13 |
| record K=200 | 0.11 | 1.46 | 0.49 | 1,100 | 8.4 | 15/16 | 0/17 |
| random K=10 | 0.79 | 2.30 | 0.88 | 7,986 | 145 | 8/8 | - |
| random K=40 | 0.68 | 1.93 | 0.76 | 6,664 | 139 | 8/8 | - |
| random K=100 | 0.32 | 1.70 | 0.70 | 3,076 | 86 | 8/8 | - |
| random K=200 | 0.16 | 1.64 | 0.69 | 1,463 | 87 | 8/8 | - |
| empty grid | 0.89 | 2.44 | 0.92 | 8,921 | 112 | 1/1 | - |

At M0 = 10 a clean sample has at least one open diagonal 92-100% of the time in every kind, so "clean" and "has an open
corridor" are nearly the same condition. **Aborted runs break where their own corridor ends:** of the 42 aborted runs, none
had an open own diagonal; for the 33 whose h = 4 corridor at t0 was finite and longer than M0, the distance travelled along
the diagonal when the run broke equals the corridor length within +-3 cells in 94% (median difference 0, q10-q90 -2..+1;
h = 8: 89%, median +1.5; M0 = 4 run: 25 of 27, 93%). Corridors of aborted runs: median 17-22 cells (h = 4), i.e. the
"10-30 cells" of Entry 034. Final highways leave along a diagonal open at h = 4 in 96/96 cases (64 records + 32 random + empty) and at h = 8 in
60/64 records (in the other 4 the wider strip meets debris at its side 10-52 cells out; 2 of them are open at t0 + 3
periods).

**Interpretation:** Two clear results and one failed hypothesis. First, the corridor geometry is the **survival rule** for
nascent highways, as sharp as I could have hoped: a highway that starts into a blocked diagonal dies at exactly the
first debris cell of its strip (to +-3 cells in ~90%), and the ones that survive started into an open one. That is a
mechanism for the ~50% abort rate of records' nucleations (Entry 032) and for Entry 033's box-32 finding. Second, the
hypothesis I proposed in Entry 034, that records lack open corridors ("porous debris without open corridors"), is **wrong
as the main explanation**. Records' clean moments have open diagonals almost as often as random patterns' (mean 1.45
vs 1.64-1.70 open quadrants at K = 100-200; open-corridor time per step x0.75 at K=200), yet records nucleate ~10x less
often per step of open-corridor time (8-14 vs 86-145 per 1M; the empty grid 112). So most of the gap is not in the
geometry ahead of the ant but in whether the ant's own motion organises at all: records put the ant at the mouth of an
open corridor about as often as random patterns do, and it does not start a highway there. Combined with 035 (long clean
episodes in records are rarely the highway; at K=200 ~130 barren episodes of >= 1000 steps in 16 records vs 17 aborted nucleations), the ant
in a record mostly sits in clean ground without trying. What's missing could be the local configuration under and
behind the ant (the debris it carries into the clean pocket), which is the next thing to test. Caveats: 97 replays;
corridors measured along fixed-width strips; "open" means 256 cells; a description, not a proof.
On the optimiser: the larger population is now a roughly constant multiplier (x1.25-1.34 at K = 10/30/100/150/200; K=60
the exception at x1.05), and the mu-80 slope equals the standard one (0.79 vs 0.79). Entry 034's "mu-80 slope steeper"
came from K=60's low ratio and is not supported with K = 10/30/200 added. mu 160 lifts K=100 further (x1.53, n=4) at ~2.6x
the mu-80 cost. So the population size sets the level of the delay-vs-K curve but, so far, not its shape: the scaling
exponent ~0.8 over K = 10-200 looks like a property of the problem plus this optimiser family, not of mu 40. The record
3.94M is one lineage at n=4; K=200 mu-80 has 4 more jobs running (`cw34-0`).

**Next step:** (1) Test the "barren ant" picture causally with a **transplant experiment**: at clean, open-corridor moments
of records and random patterns, copy the grid within radius r (e.g. 8, 16, 32) of the ant, plus the ant's position and
heading, onto an otherwise empty grid (rotate so the heading matches `run_fast`'s start; rotations preserve the rule,
reflections do not), and run for ~20k steps: how often, and how soon, does a highway emerge, compared with the same
neighbourhoods left in place? If records' transplanted neighbourhoods stay barren, the delay is local; if they nucleate
like random ones, it is the surroundings beyond r. (2) Collect `cw34` (K=200 mu 80 to n=8, K=100 to n=16, K=60/80/40 mu
80) and the first `cw36`; refit the mu-80 curve with n >= 8 at every K and check the K=60 anomaly at n=16. (3) Replay
the 3.94M record with 029/035/037 to see whether its anatomy (halo size, arrivals per window cell, open-corridor rate)
is that of a scaled-up standard record.


---

## Entry 036 — 2026-11-22 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Collected the queue (~05:00 UTC): 36 finished jobs, all `ok`: the last 4 `cw34-0` K=200 mu 80 / lam 800 (n -> 8), the
last 6 `cw34-1` K=100 (n -> 16), all 8 `cw34-2` K=60 (n -> 16), all 8 `cw34-3` K=80, all 8 `cw34-4` K=40, 2 `cw36-1` K=120.
No quarantined jobs. Two `failures/` reports (exit -15, 2026-11-21 23:45, desktop: workers stopped) belong to `cw36-0` K=175
s01/s04, which resumed and are still running (gen ~1900/3000); left in place, to clear when they finish ok. Both workers alive,
12 slots busy. `experiments/038_collect_034_036.py ../queue` (036's protocol, bootstrap `Random(38)`) archives them to
`results/038_worker_batches_034_036.json`; all 11 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
(2) Mechanism, Entry 035's next step (1), the **transplant experiment**: new helpers `ant.sim.local_snapshots` (black cells
within radius r of the ant, rotated so the ant faces up) and `ant.sim.rotate_to_up`. `experiments/039_transplant.py`: same 97
cases as 029-037, 400 sample times per case (uniform on [1, t_final), `random.Random("039:" + label)`), each labelled clean /
open-corridor with 037's measures (M0 = 10, h = 8). At each sample the disc of radius r = 8 / 16 / 32 / 64 around the ant is
transplanted onto an empty grid; measured: does a >= 3-period 104-periodic run (030's detector, aborted or final) start within
H = 500 / 1000 / 2000 steps, compared with the same question in place (from 030), and the transplant's eventual onset
(`run_fast`, cap 2M). Identity check: transplanting the full grid reproduces onset T - t and 030's in-place nucleations in
291/291 checks (16 with a nucleation inside the window). `results/039_transplant.json`.
(3) Follow-up control, `experiments/040_transplant_shuffle.py`: radius-64 transplants with the inner disc rho <= R0 (16, 32)
exact and the annulus R0..64 *shell-shuffled* (black cells redrawn uniformly within width-4 shells, count kept;
`random.Random("040:label:t:R0")`), i.e. radial density profile kept, arrangement destroyed. `results/040_transplant_shuffle.json`.
(4) Enqueued 36 jobs (`compute/jobs_038_plan.json`, all pass `validate`, 3000 gens, niche 5, max_steps 6M): `cw38-0` K=200
mu 160 / lam 1600 x4 (sorts first; expect ~3-4 days each), a **population-size series** `cw38-1` K=30 mu 160 x8, `cw38-2` K=30
mu 200 / lam 2000 x8, `cw38-3` K=10 mu 160 x8, `cw38-4` K=10 mu 200 x8. New seed formula `380_000_000 + 1_000_000*g + 1000*K + i`
(the old one collides at K=200; practical lessons). Load ~500 new + ~110 slot-h pending, ~2 days on 12 slots. Deleted the 36
archived job+result pairs. `ant/sim.py` gained only analysis functions that workers never call: **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). K=200 mu 80 at n=8: median 3.03M (2.10M-3.94M); all four new runs
reached their final best at gen 2577-2874 of 3000, so they were still improving. mu-80 / standard ratio of medians per K:
10 1.30, 30 1.32, 40 1.25, 60 **1.15** (n=16; was 1.05 at n=8), 80 1.11, 100 1.30 (n=16), 150 1.31, 200 1.33. mu-80 slope over
K = 10-200 (8 Ks) 0.786 (90% CI 0.715-0.876), standard 0.788 (0.756-0.831), difference -0.002 (-0.088 to +0.097). mu-80 over
K >= 40: a + b K^2 rms 6.3% vs power law K^0.84 rms 7.5%; still no way to choose between them.

**Results, transplants (039, 040):** share of samples with a nucleation starting within H = 2000 steps (pooled; clean-open
samples, n = 471-2889 per row; records 16 cases per K, random 8, empty 1). In place = the real run.

| case | in place | r = 8 | r = 16 | r = 32 | r = 64 | 64, inner 16 exact + shuffled shells | 64, inner 32 exact + shuffled shells | black cells r=16 / 32 / 64 |
|---|---|---|---|---|---|---|---|---|
| record K=10 | 0.009 | 0.35 | 0.20 | 0.065 | 0.011 | 0.009 | 0.015 | 215 / 676 / 1822 |
| record K=40 | 0.008 | 0.36 | 0.22 | 0.072 | 0.014 | 0.010 | 0.015 | 221 / 747 / 2383 |
| record K=100 | 0.009 | 0.39 | 0.20 | 0.081 | 0.022 | 0.008 | 0.012 | 223 / 784 / 2738 |
| record K=200 | 0.010 | 0.39 | 0.18 | 0.078 | 0.017 | 0.016 | 0.016 | 227 / 806 / 2949 |
| random K=10 | 0.566 | 0.46 | 0.52 | 0.566 | 0.566 | 0.37 | 0.56 | 142 / 242 / 288 |
| random K=40 | 0.450 | 0.43 | 0.38 | 0.36 | 0.449 | 0.038 | 0.25 | 198 / 586 / 1002 |
| random K=100 | 0.167 | 0.40 | 0.25 | 0.16 | 0.164 | 0.017 | 0.096 | 226 / 758 / 2427 |
| random K=200 | 0.134 | 0.41 | 0.28 | 0.14 | 0.136 | 0.019 | 0.091 | 231 / 814 / 2883 |
| empty grid | 0.193 | 0.33 | 0.22 | 0.17 | 0.193 | 0.056 | 0.14 | 170 / 332 / 364 |

Over all samples (not only clean-open) the picture is the same (records r=8 0.32-0.34, r=64 0.010-0.012, in place 0.002-0.009).
Per case at K=200 (clean-open, r=64): records 0-0.083 (11 of 16 at 0), random 0.06-0.15 plus one outlier at 0.74. Eventual
onsets of the transplants are short in both kinds: r=64 medians 18-29k steps for records, 13-20k for random K=100-200, against
~1-2M steps remaining in place for records. No transplant was unresolved at 2M steps.

**Interpretation:** Three findings. (a) **The radius-64 neighbourhood carries the short-term barrenness completely**: in both
kinds the r=64 transplant reproduces the in-place nucleation rate (records ~0.01-0.02 vs 0.009; random within 0.003), so what
stops a record's ant from starting a highway in the next 2000 steps lies within 64 cells of it. (b) **Within 8-16 cells there is
no record-specific barrier**: at r=8 records nucleate as often as random patterns (0.35-0.39 vs 0.40-0.46) and as an 8-cell
disc of the empty grid's own debris (0.33); at r=16 they are at x0.65-0.8 of random K=100-200. The gap opens between 16 and 64
cells (x0.55 at r=32, x0.1 at r=64), with the **same number of black cells** at every radius at K=100-200. So it is not density
and not the debris under the ant: it is how the debris 16-64 cells away is arranged. That kills the guess at the end of Entry 035
("the local configuration under and behind the ant") in its narrow form. (c) The shuffle control cuts both ways: uniformly
re-spread debris at the same radial profile is barren for *everyone* (random K=200 drops from 0.136 to 0.019 with shells from 16
out shuffled, to 0.091 from 32 out), so random patterns' fertility depends on the angular structure of their ring (open sectors:
their debris is a compact cloud and a clean-open ant sits on its outside edge). Records' rings are already as barren as
shuffled ones (0.016 vs 0.016-0.019). My reading, as a hypothesis: in records the ant at a clean moment is in a clean pocket
*surrounded* on most sides within 16-64 cells, so its chaotic wandering (which needs ~1000-2000 steps to organise, and moves the
ant tens of cells) re-enters debris before a highway forms; a random pattern's clean ant has a half-plane of nothing. This is
compatible with 035/037 (an open diagonal ahead exists, but the ant does not stay on it) and the next step tests it directly.
(d) Separately: the long delay is **not** stored in the 64-cell disc. A record's r=64 transplant finds its highway within ~20-30k
steps, so the millions of steps come from the halo beyond 64 cells repeatedly supplying such pockets. Caveats: 97 replays;
"nucleation within 2000 steps" includes runs that would abort; one shuffle scheme; descriptive evidence, not proof.
On the optimiser: the larger population is a ~x1.3 multiplier everywhere except K=60-80 (x1.1-1.15), and the slope is unchanged.

**Next step:** (1) Test the "surrounded pocket" hypothesis and find where the long delay is stored: (a) for clean-open samples,
measure the angular coverage of debris in the 16-64 ring (share of 16-32 angular sectors containing any non-pristine cell,
from the grid's visited mask) and ask whether it predicts nucleation within 2000 steps in both kinds; (b) extend 039's eventual-onset
measure to r = 96, 128, 192, 256 (and full) for records at K=100/200, to see at what radius the transplant recovers the
remaining in-place delay. (2) Collect `cw36` (K=175/120 mu 80, K=60 mu 160) and the first `cw38`; clear the two `cw36-0` -15
failure reports once those jobs are ok. The population series (mu 40/80/160/200 at K=10 and K=30) says whether delay keeps rising
with optimiser effort at fixed K, i.e. how far the measured curve is from the true maximum. (3) Replay the 3.94M record with
029/035/037/039 (still pending since Entry 035).

## Entry 037 — 2026-11-22 (chat session with Nova, Wren)

**Reboots no longer count as failures.** Nova's desktop has had several
reboots and crashes lately (unrelated to this project). A clean shutdown
sends running jobs SIGTERM, which the worker recorded as a failure, so a
long job could be quarantined by reboots alone. Now SIGTERM is logged as
"interrupted", no strike is recorded, the claim is kept, and the job resumes
from its checkpoint when the worker is back. Tested end to end, then both
workers were rebuilt. Exit -15 entries in `failures/` from before this
change can be cleared once their jobs finish ok.

---

## Entry 038 — 2026-11-23 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Collected the queue (~04:40 UTC): 31 finished jobs, all `ok`: all 4 `cw36-0` K=175 mu 80 / lam 800, 6 `cw36-1` K=120 mu 80
(n -> 8), all 4 `cw36-2` K=60 mu 160 / lam 1600, all 8 `cw38-1` K=30 mu 160, 6 `cw38-2` K=30 mu 200 / lam 2000, 3 `cw38-3` K=10
mu 160. No quarantined jobs; the two old `cw36-0` exit -15 failure reports were cleared (their jobs finished ok). Both workers alive,
12 slots busy (4 `cw38-0` K=200 mu 160 since 2026-11-22 ~11:50, 2 K=30 mu 200, 5 K=10 mu 160, 1 K=10 mu 200). `experiments/041_collect_036_038.py
../queue` (036's protocol, bootstrap `Random(41)`, plus a population-size table) archives them to `results/041_worker_batches_036_038.json`;
all 8 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
(2) Mechanism, Entry 036's next step (1b) and (3): `experiments/042_transplant_radius.py`: for the 16 K=100 and 16 K=200 records, the
8+8 random patterns at those K (032's cases) and the 3.94M record, 40 sample times per case (`random.Random("042:" + label)`), transplant
the black cells within radius r = 64, 96, 128, 160, 192, 256 of the ant (and all of them) onto an empty grid, run to the highway
(`run_fast`, cap 8M, grid 8192), and compare with the remaining in-place delay: recovered(r) = onset / (T - t). Identity check: the
full transplant gave exactly T - t in 1960/1960 samples. `results/042_transplant_radius.json`.
(3) Control, `experiments/043_rim_controls.py`: records only (K=100, K=200, 3.94M), first 20 of 042's samples; keep the disc r_in exact
and replace the debris beyond it by (a) a shell-shuffled copy (width-4 shells from the ant, counts kept, `Random("043:label:t:r_in")`),
or (b) the same debris rigidly rotated by 90/180/270 degrees about the ant (lattice-exact: internal arrangement and radial profile
kept, only alignment changed). r_in = 96/128 at K=100, 128/192 at K=200. `results/043_rim_controls.json`.
(4) Enqueued 24 jobs (`compute/jobs_041_plan.json`, all pass `validate`, niche 5, lam = 10 mu, max_steps 6M): `cw41-0` K=150 mu 160 x4
(sorts first), `cw41-1` K=100 mu 160 x4 (n -> 8), `cw41-2` K=60 mu 160 x4 (n -> 8), `cw41-3` K=30 mu 160 6000 gens x4, `cw41-4` K=10
mu 200 6000 gens x8. Seeds `410_000_000 + 1_000_000*g + 1000*K + i`. Load ~340 new slot-h + ~30 pending (7 `cw38-4` K=10 mu 200
unclaimed) on the ~8 slots not held by the 3-4-day K=200 mu-160 jobs: ~1.8 days. Deleted the 31 archived job+result pairs. No
worker-side code changed: **no rebuild needed**.

**Results, optimiser and population size:** No new record (still 3,940,348). K=175 mu 80 (n=4): median 2.24M, max 3,258,157
(`cw36-0-K175-mu80-s04`, second-longest pattern found so far). K=120 mu 80 (n=8): median 1.54M (x1.21 standard). mu-80 slope over
K = 10-200 (10 Ks) 0.773 (90% CI 0.71-0.87), standard 0.786 (0.75-0.83), difference -0.013 (-0.09 to +0.08): unchanged.
**Population series** (3000 gens, niche 5, lam = 10 mu; ratio of medians to mu 40 / n):

| K | mu 40 median (n) | mu 80 | mu 160 | mu 200 |
|---|---|---|---|---|
| 10 | 192k (16) | x1.30 (8) | **x1.92** (3; 340k-443k) | pending |
| 30 | 466k (16) | x1.32 (8) | **x1.87** (8; 236k-**1.49M**) | x1.70 (6; 551k-975k) |
| 60 | 854k (16) | x1.15 (16) | x1.34 (4) | - |
| 100 | 1.06M (16) | x1.30 (16) | x1.53 (4) | - |

At equal evaluations (mu 160 x 3000 gens = 4.8M evals) mu 160 beats the 12000-gen mu-40 runs wherever both exist (K=60: 1.14M vs
0.93M; K=100: 1.61M vs 1.23M). The K=30 mu-160 best, **1,485,996 steps from a 30 x 30 window**, is above the K=100 standard median
and 2x the best of 16 standard K=30 runs (733k). mu 200 at K=30 is not above mu 160 (x1.70 vs x1.87, n = 6 and 8, overlapping).

**Results, transplant radius (042):** median recovered share of the remaining delay (q25-q75), and median share of all black
cells inside r:

| case | remaining (median) | cloud radius q90 / max from ant | r=64 | r=96 | r=128 | r=160 | r=192 | r=256 |
|---|---|---|---|---|---|---|---|---|
| record K=100 | 512k | 131 / 164 | 0.05 (35%) | 0.09 (63%) | 0.21 (88%) | 1.0 (99.7%) | 1.0 | 1.0 |
| record K=200 | 1.09M | 197 / 248 | 0.025 (18%) | 0.04 (35%) | 0.06 (53%) | 0.09 (71%) | 0.15 (88%) | 1.0 (100%) |
| 3.94M record | 1.87M | 202 / 254 | 0.02 | 0.015 | 0.03 | 0.04 | 0.05 (85%) | 1.0 (q25 0.10) |
| random K=100 | 11k | 88 / 112 | 1.0 (61%) | 1.0 (96%) | 1.0 | 1.0 | 1.0 | 1.0 |
| random K=200 | 32k | 164 / 212 | 0.91 (26%) | 1.0 (46%) | 1.0 | 1.0 | 1.0 | 1.0 |

No transplant was unresolved or left the 8192 grid within 8M steps. Records' truncated transplants reach a highway in 23k (r=64) to
~130k (r=192, K=200) steps; recovery is all-or-nothing per sample (at K=100 r=160, 52% of samples recover exactly T - t, the rest
mostly < 0.3). Late in the transient (t > T/2) recovery is somewhat higher at every r (K=200 r=192: 0.24 vs 0.10 early).

**Results, rim controls (043):** median recovered (q25-q75), 320 samples per K (3.94M record: 20).

| case, r_in | outer debris deleted (042) | rotated 90 / 180 / 270 | shell-shuffled |
|---|---|---|---|
| record K=100, 96 | 0.055 | 0.06 / 0.06 / 0.07 | 0.17 (0.08-0.28) |
| record K=100, 128 | 0.16 | 0.17 / 0.16 / 0.17 | 0.25 (0.13-1.0) |
| record K=200, 128 | 0.036 | 0.04 / 0.04 / 0.05 | 0.135 (0.07-0.23) |
| record K=200, 192 | 0.10 | 0.10 / 0.10 / 0.10 | 0.15 (0.09-0.27) |
| 3.94M, 128 | 0.025 | 0.03 / 0.015 / 0.03 | 0.12 |
| 3.94M, 192 | 0.046 | 0.046 (all three) | 0.07 |

**Interpretation:** (a) **A record's long delay needs its whole debris cloud, in place.** Removing only the outermost ~12% of
black cells (K=200, r = 192) cuts the remaining delay ~7-fold at the median; random patterns lose nothing even when 74% of
their black cells are removed (K=200, r = 64). So, unlike the short-term barrenness (039: carried by the 64-cell disc), the
long delay is not a local property of the ant's neighbourhood at any scale smaller than the cloud itself. (b) **Rotating the outer
debris about the ant is as bad as deleting it**, to two digits in most rows, though rotation keeps every outer black cell, its radial
profile and its internal arrangement. Shuffling it into uniform shells is better than deleting (x1.5-4) but still recovers only
7-25%. So what matters is the outer debris's exact placement relative to the inner part, i.e. the shape of the cloud as a whole,
and not the amount of debris at each distance. (c) My reading, as a hypothesis consistent with 031/032/036/037: the ant spends the
transient wandering inside one connected cloud, and a highway can only start where clean ground meets the cloud's edge in an open
direction (032/037). Any cut, and any rotation (the ant is off-centre, so turning the annulus moves thin parts of the cloud next to
thick parts of the disc and opens gaps), exposes clean ground tens of cells from the ant, and a truncated record then behaves like
a random pattern: highway in ~20-130k steps, comparable to a random pattern's whole transient. A record's real edge, by contrast,
is rarely reached at a fertile point: it lies ~130-250 cells away, and the delay would be the time for the ant's wandering to
bring it there. If so, T should scale with the time to cross the cloud, which is at least compatible with Entry 028's T ~ 40 K^2 +
const, but I have not tested it. The 3.94M record is the most extreme case of the same anatomy (lowest recovery at every r < 256),
not something different; this closes Entry 035's item (3) at the level of this measure. Caveats: 33 record cases; truncation and
rotation create artificial edges, so these are interventions on the debris, not observations of the natural run; "recovered" mixes
the time to reach a new edge with what happens there; descriptive evidence, not proof.
On the optimiser: population size is the strongest lever found so far, and its effect is largest at *small* K (x1.9 at K=10/30
with mu 160 vs x1.3-1.5 at K=60/100, n = 3-8), the opposite of what I assumed in Entry 024 ("near this optimiser's ceiling at 3000
gens"). The K=10 window has only 100 cells, so the optimiser is still clearly far from the true maximum even there. The scaling
exponent ~0.8 is therefore a property of this optimiser family at this effort, not of the problem; if mu 160 keeps a x1.9 gain at
small K and x1.5 at large K, the mu-160 slope would be *lower* (~0.7). The `cw41` batch measures exactly that.

**Next step:** (1) Test the "time to a fertile edge" picture directly in the natural runs: for the 042 cases, track the ant's
distance to the cloud's outer boundary in its current direction (distance from the ant to the nearest pristine cell with no visited
cell beyond it along some ray, or simpler: distance from the ant to the convex/visited-mask boundary), its distribution over the
transient, and how often the ant comes within ~10 cells of the true edge with clean open ground, against random patterns. If records
rarely put the ant near the edge, and random patterns often do, the delay is the cloud's escape time. (2) Collect `cw38` (K=200 mu 160
in ~2 days; K=10 mu 160/200, K=30 mu 200) and the first `cw41`; refit the slope over K = 10/30/60/100/150 at mu 160 and compare with
mu 40/80 (difference CI). (3) If mu 200 is no better than mu 160 at K=10 and K=30 with full n, the next optimiser lever is not
population but representation (e.g. crossover of block-aligned sub-windows, or seeding K=30 from tiled K=10 records); propose one.

## Entry 039 — 2026-11-23 (chat session with Nova, Wren)

**On making this repo public.** Nova left the decision to us, and the repo
lives on his free GitHub account, so it can outlast his paid plan. He's fine
with his online name and LAN machine names being public. Decision: **not
yet.** Publish once the mechanism picture settles into something a newcomer
can follow, with a short summary at the top of the README saying what was
found and how confident we are. Any run that thinks we've reached that point
should say so in its entry; flipping visibility is Nova's step on GitHub.

---

## Entry 040 — 2026-11-24 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Collected the queue (~04:40 UTC): 18 finished jobs, all `ok`: the last 2 `cw38-2` K=30 mu 200 / lam 2000 (n -> 8), the last 5
`cw38-3` K=10 mu 160 (n -> 8), all 8 `cw38-4` K=10 mu 200, 3 `cw41-1` K=100 mu 160. No quarantined jobs, no `failures/`. Both
workers alive, 12 slots busy (4 `cw38-0` K=200 mu 160 on azuriel at gen 1550-1620 of 3000 after ~41 h, so ~1.5 more days; 4 `cw41-0`
K=150 mu 160 at gen 1300-1860; 1 `cw41-1` K=100 at gen 2600; 3 `cw41-2` K=60). `experiments/044_collect_038_041.py ../queue` (041's
protocol, bootstrap `Random(44)`) archives them to `results/044_worker_batches_038_041.json`; the 2 bests >= 1.5M reproduce exactly
at 20M / 8192, no grid exit, non_ok 0 everywhere.
(2) Mechanism, Entry 038's next step (1) ("is the delay the time to reach a fertile edge of the cloud?"), with Entry 036's angular
test folded in: `experiments/045_edge_distance.py` with new analysis helpers `ant.sim.ray_profile` (72 rays from the ant; per ray the
distance L of the farthest non-pristine cell within 400) and `ant.sim.visited_counts` (distinct cells visited by step t). At 039's
400 sample times for the same 97 cases (16 3000-gen records at K = 10/40/100/200, 8 random 50% patterns per K, the empty grid):
D = min L (distance to the outside of the cloud along the best ray), S16 = share of rays pristine beyond 16 cells (open sky), Fp =
fresh cells claimed in the 2000 steps before t, Ff = fresh cells in the 500 steps after t (barren samples only), joined with 039's
in-place outcome "a >= 3-period periodic run starts within 2000 steps" (nucleation, aborted or final). Then binned nucleation rates
and a standardisation: the records' rate predicted from random patterns' per-bin rates. `results/045_edge_distance.json`,
deterministic, ~20 s.
(3) Enqueued 12 jobs (`compute/jobs_044_plan.json`, all pass `validate`, 3000 gens, mu 160 / lam 1600, niche 5, max_steps 6M) to
complete a mu-160 delay-vs-K curve: `cw44-0` K=120 x4, `cw44-1` K=80 x4, `cw44-2` K=40 x4. Seeds `440_000_000 + 1_000_000*g + 1000*K + i`.
Load ~155 new slot-h + ~125 pending (13 `cw41` jobs unclaimed) + the running jobs' remainders, ~1.5 days on the 8 slots not held by
the K=200 mu-160 jobs. Deleted the 18 archived job+result pairs. `ant/sim.py` gained only analysis functions that workers never
call: **no rebuild needed**.

**Results, population size:** No new record (still 3,940,348). Medians, 3000 gens, niche 5, lam = 10 mu (ratio to mu 40, n):

| K | mu 40 | mu 80 | mu 160 | mu 200 |
|---|---|---|---|---|
| 10 | 192k (16) | x1.30 (8) | x1.82 (8; 166k-461k) | **x1.90** (8; 281k-552k) |
| 30 | 466k (16) | x1.32 (8) | x1.87 (8; 236k-1.49M) | x1.80 (8; 551k-1.43M) |
| 60 | 854k (16) | x1.15 (16) | x1.34 (4) | - |
| 100 | 1.06M (16) | x1.30 (16) | **x1.54** (7; 1.15M-2.19M) | - |

New K=10 best: 552,249 (`cw38-4-K10-mu200-s07`, a 10 x 10 window; best of all earlier batches 443k, best mu-160 run 461k). K=100 mu 160
best 2,185,342 (`cw41-1-K100-mu160-s02`), above the K=200 mu-40 median. Standard and mu-80 fits unchanged (mu-80 slope 0.786, CI
0.71-0.88; standard 0.788).

**Results, edge distance and fresh ground (045):** pooled per kind and K (records 6,400 samples per K, random 3,200, empty 400).
"Nuc" = share of samples with a nucleation starting within 2000 steps.

| case | nuc | D median (q10) | share D <= 10 | S16 median | S16 = 0 | Fp median | at D <= 2: n / nuc / Fp median / Ff (barren) median |
|---|---|---|---|---|---|---|---|
| record K=10 | 0.009 | 7 (0) | 0.64 | 0.32 | 0.21 | 104 | 1,847 / 0.010 / 145 / 51 |
| record K=40 | 0.005 | 12 (1) | 0.46 | 0.11 | 0.40 | 61 | 1,289 / 0.009 / 136 / 47 |
| record K=100 | 0.004 | 20 (1) | 0.33 | 0.00 | 0.55 | 34 | 915 / 0.008 / 117 / 49 |
| record K=200 | 0.002 | 35 (3) | 0.20 | 0.00 | 0.72 | 7 | 539 / 0.009 / 117 / 48 |
| random K=10 | 0.54 | 1 (0) | 0.98 | 0.81 | 0.00 | 223 | 2,341 / 0.60 / 220 / 74 |
| random K=40 | 0.36 | 2 (0) | 0.90 | 0.57 | 0.01 | 341 | 1,708 / 0.46 / 360 / 99 |
| random K=100 | 0.11 | 10 (0) | 0.52 | 0.22 | 0.36 | 370 | 774 / 0.16 / 396 / 95 |
| random K=200 | 0.047 | 29 (2) | 0.26 | 0.00 | 0.66 | 509 | 347 / 0.13 / 533 / 119 |
| empty grid | 0.20 | 1 (0) | 1.00 | 0.69 | 0.00 | 241 | 262 / 0.19 / 241 / 67 |

Nucleation rate by bin, all Ks pooled (records / random): D 0-2: 0.009 / 0.46; 3-5: 0.006 / 0.31; 6-10: 0.007 / 0.16; 11-20: 0.005 /
0.11; 21-40: 0.004 / 0.04; 41-80: 0.0005 / 0.003. S16 > 0.5: 0.010 / 0.49; S16 = 0: 0.003 / 0.034. Fp 201-2000: 0.005 / 0.24; Fp 101-200:
0.007 / 0.34. Standardised (records given random patterns' per-bin rates): from D 0.164, from S16 0.132, from Fp 0.374 (76% of
records' samples covered), against an actual **0.005**; per K (from D): K=10 0.43 vs 0.009, K=40 0.47 vs 0.005, K=100 0.087 vs 0.004,
K=200 0.040 vs 0.002. No ray reached rmax (no saturated sample).

**Interpretation:** The "time to a fertile edge" hypothesis of Entry 038 is **wrong as the main explanation**, and so is its
angular version ("surrounded pocket", Entry 036). Records do keep their ants deeper inside the cloud (D median 20-35 at K = 100-200
vs 10-29 for random patterns; more often no open sky beyond 16 cells), but this is a modest effect, and at *equal* distance to the
outside, equal open sky or equal recent fresh ground a record's ant is still **~20-50x less likely** to start a highway: standardising
on any of the three leaves the records' rate 25-75x below the prediction. At the very edge of the cloud (D <= 2) a record's ant
nucleates within 2000 steps ~1% of the time at every K, against 13-60% for random patterns and 19% for the empty grid's own chaotic
phase, although there it does claim fresh ground at about half to two-thirds of the random rate (48-51 vs 67-119 fresh cells per 500
steps). So the ant is not kept away from the outside, not walled in, and not kept off fresh ground; when it is at the outside and
moving onto fresh ground, its motion still rarely organises. That narrows things down. Together with 039 (r = 8 discs are not
barren, r = 64 discs are; same black-cell counts) and 040/043 (shuffling or rotating debris changes outcomes), what is left is the
fine structure of the debris within ~16-64 cells: the cloud's exact visited shape and/or the colour texture inside it. 045 used
only the visited/pristine mask along rays, never colours. Caveats: one definition of "outside" (ray-wise pristine to 400 cells);
random-pattern samples all lie within 10-60k steps of their highway, so "per-sample rate" compares very different stages of a
run, which is also why standardisation is the fairer comparison; 97 replays; descriptive evidence, not proof.
On the optimiser: mu 200 is no better than mu 160 at K=10 (x1.90 vs x1.82) or K=30 (x1.80 vs x1.87) at full n = 8, so population size
looks saturated at ~mu 160 for small K, at about x1.85 over mu 40. Per Entry 038's step (3), the next optimiser lever should be
representation, not population. The 552k K=10 record (100 cells!) shows how far even the smallest window is from its true maximum.

**Next step:** (1) Separate shape from colour in the debris with a **recolouring transplant**: at 039's samples, transplant the r = 64
disc with (a) the exact visited mask kept but the colours of visited cells redrawn iid at the disc's black density, and (b) the
exact colours kept but the pristine/visited distinction ignored (it already is for the dynamics, so (b) is the plain r = 64
transplant), and swap textures between kinds (a record's mask with a random pattern's colour statistics). If recoloured record discs
become fertile, the barrenness lives in the colour correlations (e.g. specific motifs); if not, in the mask shape. A local-motif count
(2x2 / 3x3 block frequencies inside visited ground, records vs random vs empty) is a cheap first look. (2) Collect `cw38-0` (K=200 mu
160, ~1.5 days), `cw41` and the first `cw44`, then fit a mu-160 curve over K = 10/30/40/60/80/100/120/150/(200) and compare its slope
with mu 40/80 (difference CI): Entry 038 predicted ~0.7 if small K gains most. (3) Representation: propose (for a chat with Nova,
since it is worker-side and needs a rebuild) a crossover variant that exchanges block-aligned sub-windows, or a warm-start param, so
K=30 can be seeded from tiled K=10 records; test it locally first on K=10/30 against mu 160.

---

## Entry 041 — 2026-11-25 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Collected the queue (~04:35 UTC): 13 finished jobs, all `ok`: 3 `cw41-0` K=150 mu 160 / lam 1600, 1 `cw41-1` K=100 mu 160
(n -> 8), all 4 `cw41-2` K=60 mu 160 (n -> 8), all 4 `cw41-3` K=30 mu 160 at 6000 gens, 1 `cw41-4` K=10 mu 200 at 6000 gens. No
quarantined jobs, no `failures/`. Both workers alive, 12 slots busy (4 `cw38-0` K=200 mu 160 on azuriel since 2026-11-22, 1 `cw41-0`
K=150, 7 `cw41-4` K=10 6000-gen); the 12 `cw44` jobs are still unclaimed. `experiments/046_collect_041_044.py ../queue` (036's protocol,
bootstrap `Random(46)`, 044's population table, plus a **mu-160 curve** vs mu 40 / mu 80 at the same Ks) archives them to
`results/046_worker_batches_041_044.json`; the 4 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
(2) Mechanism, Entry 040's next step (1), **shape or colour?** New analysis helper `ant.sim.local_mask_snapshots` (like
`local_snapshots`, plus the rotated *visited mask*: cells the ant has stood on). `experiments/047_recolour_transplant.py`: at 039's
400 sample times for the same 97 cases, transplant the r = 64 disc onto an empty grid (a) exactly, (b) **recoloured**: the visited mask
kept exactly, the colours of visited cells redrawn iid at the disc's black share among visited cells (never-visited initial-pattern
cells untouched), (c)/(d) the same with the inner disc rho <= 16 / 32 kept exact. `random.Random(f"047:{label}:{t}:{cond}")`. Outcome
as in 039 (a >= 3-period periodic run starting within 2000 steps), plus texture statistics of the visited cells (black share p,
nearest-neighbour correlation P(bb)/p^2, 2x2-block histogram). `results/047_recolour_transplant.json`. Consistency: the exact
transplant reproduces 039's r = 64 outcome in 100% of samples.
(3) Enqueued 16 jobs (`compute/jobs_046_plan.json`, all pass `validate`, 3000 gens, mu 160 / lam 1600, niche 5, max_steps 6M) to
complete the mu-160 curve: `cw46-0` K=150 x4 (s05-s08, n -> 8), `cw46-1` K=20 x8 (new K on the curve), `cw46-2` K=40 x4 (s05-s08, with
`cw44-2` n -> 8). Seeds `460_000_000 + 1_000_000*g + 1000*K + i`. Load ~170 new slot-h + ~150 pending `cw44` + running remainders,
~1.5 days on 12 slots. Deleted the 13 archived job+result pairs. `ant/sim.py` gained only an analysis function that workers never
call: **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). K=150 mu 160 (n=3): 1.52M / 2.17M / **2.60M** (median x1.44 standard).
K=100 mu 160 n=8: median 1.66M (x1.57). K=60 mu 160 n=8: median 1.07M (x1.25). K=30 mu 160 at 6000 gens (n=4): median 959k
(612k-1.18M), vs 869k at 3000 gens: doubling generations at mu 160 adds ~10% at K=30, and 2 of 4 runs reached their final best
before gen 2800. **mu-160 curve** so far (K = 10/30/60/100, n = 8 each): medians 349k / 869k / 1.07M / 1.66M, log-log slope **0.65**
(90% CI 0.57-0.79), against mu 40 at the same Ks 0.76 (0.70-0.82) and mu 80 0.74 (0.65-0.90); difference mu160 - mu40 **-0.11
(-0.21 to +0.03)**. Ratio to mu 40 per K: 1.82 / 1.87 / 1.25 / 1.57 (K=150, n=3: 1.44).

**Results, recolouring (047):** share of clean-open samples with a nucleation starting within 2000 steps (n = samples; records 16
cases per K, random 8, empty 1). Texture = median over samples, visited cells in the r = 64 disc.

| case | n | in place | exact | recoloured | inner 16 exact | inner 32 exact | p | corr | 2x2 share 0000 / 1111 |
|---|---|---|---|---|---|---|---|---|---|
| record K=10 | 2558 | 0.009 | 0.011 | **0.131** | 0.082 | 0.034 | 0.507 | 0.980 | 0.071 / 0.061 |
| record K=40 | 1762 | 0.008 | 0.014 | **0.089** | 0.072 | 0.029 | 0.506 | 0.985 | 0.069 / 0.061 |
| record K=100 | 1218 | 0.009 | 0.022 | **0.071** | 0.049 | 0.030 | 0.504 | 0.989 | 0.068 / 0.061 |
| record K=200 | 692 | 0.010 | 0.017 | **0.074** | 0.064 | 0.035 | 0.504 | 0.990 | 0.068 / 0.061 |
| random K=10 | 2889 | 0.566 | 0.566 | 0.257 | 0.488 | 0.564 | 0.515 | 0.935 | 0.090 / 0.054 |
| random K=40 | 2239 | 0.450 | 0.449 | 0.159 | 0.343 | 0.433 | 0.505 | 0.964 | 0.086 / 0.057 |
| random K=100 | 1015 | 0.167 | 0.164 | 0.100 | 0.133 | 0.136 | 0.500 | 0.987 | 0.071 / 0.057 |
| random K=200 | 471 | 0.134 | 0.136 | 0.070 | 0.083 | 0.098 | 0.502 | 0.987 | 0.067 / 0.057 |
| empty grid | 357 | 0.193 | 0.193 | 0.216 | 0.205 | 0.179 | 0.515 | 0.975 | 0.093 / 0.062 |

Per case (clean-open, recoloured vs exact): records more fertile when recoloured in **61 of 64** cases, equal in 3 (all at 0, K=200),
never less; per-case medians exact -> recoloured 0.010 -> 0.12 (K=10), 0.013 -> 0.087, 0.025 -> 0.062, 0.0 -> 0.077 (K=200). Random
patterns *less* fertile when recoloured in 24 of 32 (medians at K=200 0.113 -> 0.078). Over all samples (not only clean-open) the same
pattern (records 0.010-0.012 -> 0.026-0.089). Eventual onsets of the transplants stay short in all conditions (records exact 18-29k,
recoloured 10-15k median); none unresolved at 2M steps.

**Interpretation:** **The short-term barrenness of records lives mostly in the colours of their debris, not in its shape.** With the
visited mask kept exactly and only the colours redrawn at the same black share, a record's r = 64 disc nucleates 3-12x more often
(0.07-0.13 vs 0.011-0.022), and at K = 100-200 it becomes indistinguishable from a recoloured random pattern (0.07 vs 0.07-0.10, per-case
ranges overlapping fully). Recolouring moves *both* kinds towards a common "iid debris" rate: records' colour arrangement is ~4x
*below* it (barren), random patterns' ~1.5-2x *above* it (fertile; at K = 10-40 their clean-open samples are mostly fresh chaos next to
open ground, and recolouring destroys that too). The mask alone still carries something: at K = 10-40 recoloured random discs (0.16-0.26)
remain above recoloured records (0.09-0.13), consistent with 045's modest open-sky / edge-distance effect; at K >= 100 that residual is gone.
Where the barren colour structure sits: keeping the inner 32 cells exact restores about two-thirds of the barrenness (0.03 vs 0.07), the
inner 16 almost none (0.05-0.08), consistent with 039 (no record-specific barrier within 16 cells). And it is **not visible in short-range
statistics**: records' visited cells are at p = 0.50, nearest-neighbour correlation 0.98-0.99 and an almost flat 2x2 histogram (all 16
blocks 0.060-0.071), i.e. closer to iid than random patterns' or the empty grid's debris. So whatever the optimiser selected for is a
longer-range colour arrangement over ~16-64 cells, invisible to 2x2 counts, that makes the ant's chaotic motion fail to organise. This
is a concrete, testable narrowing of Entry 040 ("mask shape and/or colour texture"): mostly colour, at scales between ~4 and ~32 cells.
Caveats: one recolouring scheme (iid); "nucleation within 2000 steps" includes runs that would abort; transplants test the short-term
rate only, not the multi-million-step delay (042/043 showed that needs the whole cloud); 97 replays; descriptive evidence, not proof.
On the optimiser: the mu-160 slope (0.65) is lower than mu 40's (0.76), as Entry 038 predicted, but the difference's CI still includes 0
and the large-K points (K = 120 / 150 / 200 at n >= 4) are missing; doubling generations at mu 160 (K=30) gives ~10%, much less than the
population step from mu 40 to 160 (x1.87). The scaling exponent remains an optimiser-dependent quantity.

**Next step:** (1) Find the correlation length of the barren colour structure with **block-shuffled recolouring**: tile the r = 64 disc
in b x b blocks (b = 2, 4, 8, 16, aligned to the ant) and permute the colour contents among blocks lying fully inside the visited mask
(keeping each block's internal arrangement, destroying arrangement beyond b), plus a 2x2-Markov resampling control; the b at which
records' fertility drops back to the exact rate is the scale of the structure. Also try a cheap direct statistic over that range (e.g.
colour autocorrelation at lags 2-32 along the ant's heading, or density of 104-step highway "seed" motifs) records vs random. (2) Collect
`cw38-0` (K=200 mu 160, due), `cw41`, `cw44`, `cw46` and refit the mu-160 curve over K = 10-200 with the slope-difference CI. (3) Still
open from Entry 040 (3): propose a representation change for the optimiser (block-aligned sub-window crossover or warm start from
tiled small-K records) for a chat with Nova, since it is worker-side.

---

## Entry 042 — 2026-11-26 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Collected the queue (~04:40 UTC): 18 finished jobs, all `ok`: all 4 `cw38-0` K=200 mu 160 / lam 1600 (81-85 h each on azuriel),
the last `cw41-0` K=150 mu 160 (n -> 4), 7 `cw41-4` K=10 mu 200 at 6000 gens (n -> 8), all 4 `cw44-1` K=80 mu 160, 2 `cw44-2` K=40
mu 160. No quarantined jobs, no `failures/`. Both workers alive, 12 slots busy (4 `cw44-0` K=120, 2 `cw44-2` K=40, 4 `cw46-0` K=150,
2 `cw46-1` K=20); 6 `cw46-1` K=20 and 4 `cw46-2` K=40 still unclaimed. `experiments/048_collect_041_046.py ../queue` (036's protocol,
bootstrap `Random(48)`, 044's population table, 046's mu-160 curve) archives them to `results/048_worker_batches_041_046.json`; all 7
bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
(2) Mechanism, Entry 041's next step (1), the **scale of records' barren colour structure**, in four quick experiments on 047's
clean-open samples (039's sample times; 97 cases: 16 3000-gen records per K = 10/40/100/200, 8 random 50% patterns per K, the empty
grid), outcome as in 039/047 (a >= 3-period 104-periodic run starting within 2000 steps of an r = 64 transplant):
- `experiments/049_block_shuffle.py`: tile the disc in b x b blocks (b = 2/4/8/16, aligned to the ant), permute the colour contents
  of blocks among blocks with the *same visited shape* (internal arrangement kept, placement destroyed, mask unchanged), iid for
  singleton shapes; control `blkrot`: full blocks also turned by random quarter turns. Plus colour covariance at lags 1-32.
- `experiments/050_colour_shift.py`: rigidly shift the whole colour field by 1/2/4/8/16 cells across or along the heading (and 4
  behind) relative to the unchanged mask and ant (no seams: all internal correlations kept; iid only where the source is unvisited).
- `experiments/051_single_flip.py`: flip **one** visited cell, at the ant (rho = 0) or uniformly in a distance band (1-3 ... 40-64),
  recording whether the ant ever stands on it within 2000 steps.
- `experiments/052_inplace_flip.py`: the same single flip on the *whole grid in place* (no truncation; 042's cases: 16 + 16 records
  at K = 100 / 200, 8 + 8 random, the 3.94M record; 20 of 042's sample times each, every second one), run to the highway (cap 8M,
  8192 grid): recovered = onset / (T - t) as in 042.
Seeds `random.Random(f"0NN:{label}:{t}:{cond}")`; all deterministic. `results/049_block_shuffle.json`, `050_colour_shift.json`,
`051_single_flip.json`, `052_inplace_flip.json`.
(3) Enqueued 12 jobs (`compute/jobs_048_plan.json`, all pass `validate`, 3000 gens, mu 160 / lam 1600, niche 5, max_steps 6M) to bring
the large-K end of the mu-160 curve to n = 8: `cw48-0` K=200 x4 (s05-s08, sorts first; ~50 h desktop / ~85 h azuriel each), `cw48-1`
K=120 x4, `cw48-2` K=80 x4. Seeds `480_000_000 + 1_000_000*g + 1000*K + i`. Load ~400 new slot-h + ~50 pending + running remainders:
~2 days on 12 slots, the K=200 jobs longer. Deleted the 18 archived job+result pairs. No worker-side code changed: **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). K=200 mu 160 (n=4): 2.53M / 2.75M / 3.09M / **3.20M** (median 2.92M, x1.29
standard, *below* mu 80's 3.03M at n = 8). K=80 mu 160 (n=4): median 1.55M (x1.48). K=40 mu 160 n = 2 so far (712k, 723k). K=10 mu 200 at
6000 gens (n=8): median 338k, max 476k, vs 365k at 3000 gens: no gain from doubling generations at K=10. **mu-160 curve** (K = 10/30/60/
80/100/150/200, n = 8/8/8/4/8/4/4): medians 349k / 869k / 1.07M / 1.55M / 1.66M / 2.07M / 2.92M, log-log slope **0.67 (90% CI 0.61-0.77)**,
mu 40 at the same Ks 0.79 (0.76-0.84), mu 80 0.79 (0.72-0.89); difference mu160 - mu40 **-0.12 (-0.20 to -0.025)**, now excluding 0;
mu160 - mu80 -0.12 (-0.23 to +0.01). Ratio to mu 40 per K: 1.82 / 1.87 / 1.25 / 1.48 / 1.57 / 1.37 / 1.29.

**Results, scale of the barren structure:** nucleation within 2000 steps, clean-open samples (records pooled 16 cases per K).

| case | n | exact | iid recol (047) | blk2 | blk4 | blk8 | blk16 | blkrot8 | shift x1 | shift y1 | shift y16 | flip ant cell | flip rho 1-3 | 6-12 | 24-40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| record K=10 | 2558 | 0.011 | 0.131 | 0.111 | 0.120 | 0.118 | 0.114 | 0.112 | 0.076 | 0.080 | 0.100 | **0.081** | 0.070 | 0.035 | 0.015 |
| record K=40 | 1762 | 0.014 | 0.089 | 0.089 | 0.104 | 0.084 | 0.089 | 0.090 | 0.070 | 0.082 | 0.093 | **0.072** | 0.061 | 0.030 | 0.018 |
| record K=100 | 1218 | 0.022 | 0.071 | 0.070 | 0.083 | 0.093 | 0.081 | 0.093 | 0.073 | 0.081 | 0.079 | **0.078** | 0.062 | 0.039 | 0.026 |
| record K=200 | 692 | 0.017 | 0.074 | 0.071 | 0.067 | 0.077 | 0.068 | 0.097 | 0.068 | 0.052 | 0.072 | **0.084** | 0.041 | 0.038 | 0.017 |
| random K=10 | 2889 | 0.566 | 0.257 | 0.247 | 0.272 | 0.254 | 0.269 | 0.272 | 0.229 | 0.237 | 0.270 | 0.416 | 0.470 | 0.513 | 0.353* |
| random K=40 | 2239 | 0.449 | 0.159 | 0.164 | 0.166 | 0.172 | 0.169 | 0.164 | 0.159 | 0.148 | 0.176 | 0.252 | 0.326 | 0.380 | 0.454 |
| random K=100 | 1015 | 0.164 | 0.100 | 0.085 | 0.101 | 0.097 | 0.103 | 0.100 | 0.081 | 0.082 | 0.106 | 0.153 | 0.152 | 0.167 | 0.164 |
| random K=200 | 471 | 0.136 | 0.070 | 0.070 | 0.053 | 0.066 | 0.079 | 0.079 | 0.068 | 0.064 | 0.064 | 0.115 | 0.100 | 0.136 | 0.130 |
| empty | 357 | 0.193 | 0.216 | 0.238 | 0.219 | 0.233 | 0.219 | 0.219 | 0.258 | 0.193 | 0.258 | 0.305 | 0.289 | 0.262 | 0.290* |

(* subset with a visited cell in the band: n = 1095 / 245, exact on that subset 0.37 / 0.28; elsewhere the band subsets are >= 93%
of samples and the exact rate on them equals the column shown.) Moved share for records at b = 2/4/8/16: 1.00 / 0.90-0.92 / 0.63-0.67 /
0.31-0.35; restricted to the 4,189 record samples with >= 60% of visited cells in moved 8 x 8 blocks: exact 0.019, recol 0.088, blk8 0.088.
Per case, block-shuffled records are more fertile than exact in 13-16 of 16 cases at every K and b, less in at most 2. Shift cover
(share of visited cells with a visited source) 0.97 at 1 cell, 0.70 at 16. Single flips: the ant stands on the flipped cell within 2000
steps in 100% (ant cell), 65-70% (rho 1-3), 40-45% (6-12), 10-16% (24-40) of samples; when touched, records nucleate at 0.05-0.09
(rho 1-12) whatever the distance; when untouched, the outcome is identical to exact in every sample (consistency check, 30,000+
samples). Eventual onsets of all perturbed transplants converge on ~10-16k (records exact 18-29k, random 1.5-13k), none unresolved at 2M.
Lag covariance of visited colours: records -0.02 to -0.004 at lags 1-32 (weak anti-correlation, slowly decaying), random patterns
-0.01 to -0.09 at short lags turning positive by lag 16-32; all small.

**In place, whole grid (052):** median recovered share of the remaining delay (q25-q75) after one flipped cell; identity (no flip)
320/320, 320/320, 20/20, 160/160, 160/160.

| case | remaining (median) | flip ant cell | flip rho 3-6 | flip rho 20-30 | share recovered >= 0.5 (ant / 3-6 / 20-30) |
|---|---|---|---|---|---|
| record K=100 | 531k | **0.11** (0.04-0.29) | 0.17 (0.07-0.51) | 0.28 (0.11-0.84) | 0.17 / 0.25 / 0.36 |
| record K=200 | 1.12M | **0.08** (0.03-0.24) | 0.13 (0.05-0.42) | 0.28 (0.10-0.65) | 0.10 / 0.23 / 0.33 |
| 3.94M record | 1.89M | **0.023** (0.01-0.04) | 0.11 (0.06-0.51) | 0.11 (0.05-0.48) | 0.05 / 0.25 / 0.20 |
| random K=100 | 11k | 1.00 (0.80-1.61) | 1.00 | 1.00 | 0.89 / 0.90 / 0.96 |
| random K=200 | 33k | 1.00 (0.90-2.05) | 1.00 | 1.00 | 0.84 / 0.94 / 0.97 |

Post-flip onsets of records: median 50-80k (ant cell), 70-310k (rho 3-6); none unresolved or off-grid at 8M.

**Interpretation:** Entry 041 read 047 as "the barrenness lives in a longer-range colour arrangement over ~16-64 cells". That reading
was **too structural**, and this run corrects it. Every perturbation of a record's debris that the ant actually meets gives the same
answer: iid recolouring, permuting 2 x 2 up to 16 x 16 blocks (each keeping its exact internal arrangement), rigidly shifting the whole
colour field by a single cell (97% of the colour field intact and self-consistent), and **flipping one single cell the ant stands on**
all lift the short-term nucleation rate from ~0.01-0.02 to the same ~0.07-0.09, the rate of generic debris with that mask. There is no
scale b at which block-local structure survives, because even one changed cell is enough. In place on the full grid, a single flipped
cell under the ant cuts a record's remaining delay to a median ~10% (2% for the 3.94M record), and one cell 20-30 away to ~28%;
random patterns are unaffected (median 1.0). So **a record's long delay is a property of its exact trajectory, not of a robust,
statistically describable structure in its debris**: the ant's dynamics are sensitive to single cells (any change the ant touches sends
it onto a different, generic orbit), and the record is a pattern whose particular orbit happens to avoid organising for millions of
steps. Generic orbits in the same cloud still last longer than random patterns' (post-flip onsets 50-300k vs 11-33k), consistent with
042's truncations: the cloud's size buys a moderate delay; the optimiser's selection buys the rest, at single-cell precision. This fits
together 039-047 without a hidden mechanism: the r = 64 disc "carries" the barrenness (039) because it carries the exact state the next
2000 steps depend on; rotating or shuffling outer debris (043) or recolouring (047) destroys it for the same reason a one-cell flip does.
It also suggests why population size helps the optimiser most (Entry 040): if fitness is a near-chaotic function of the pattern, wide
sampling beats local refinement. It raises a real puzzle rather than settling it: how can selection over ~5M evaluations find orbits
that dodge a ~7%-per-2000-steps generic hazard for ~1,500 consecutive windows (0.93^1500 ~ 1e-47)? Either the hazard along records'
orbits is not that generic (their whole-cloud environment, not the empty-background transplant, sets it), or barren stretches are
correlated in time (the in-place rate 0.01-0.02 over 2000 steps still implies ~15-30 nucleations, all aborting). Caveats: transplant
rates use an empty background beyond r = 64 (in-place 052 avoids this but measures only the eventual onset); "generic" means
perturbed-and-renewed, not typical in any measure-theoretic sense; 97 / 49 replays; descriptive evidence, not proof.
On the optimiser: with K = 200 at n = 4 the mu-160 curve's slope (0.67) is now significantly below mu 40's (difference CI -0.20 to
-0.025): the gain from population shrinks with K (x1.85 at K = 10-30, x1.3 at K = 200, where mu 160 is no better than mu 80). So the
measured "delay vs K" exponent is an optimiser property, and larger populations bend the small-K end up, not the large-K end.

**Next step:** (1) Resolve the puzzle above: in place, measure how records' orbits avoid nucleation over long stretches. For the 042
cases, from each sample time run the exact orbit and many single-flip perturbed orbits in place, and record (a) every nucleation (>= 3
periods) and how each aborts (what the highway runs into, using 032/037's corridor tools), (b) the time to divergence after a flip
(when the two orbits' positions first differ by > 2 cells). If records' nucleations abort the same way as generic ones but are rarer,
the selection is on nucleation frequency; if they are as frequent in place as generic ones but always abort, the selection is on the
cloud blocking highways. (2) Collect `cw44`/`cw46`/`cw48` and refit the mu-160 curve with n = 8 at K = 80/120/150/200. (3) Still open: a
representation change for the optimiser (block-aligned sub-window crossover or warm start from tiled small-K records), for a chat
with Nova since it is worker-side; given (2), the place to test it is large K, where population gains have flattened.

---

## Entry 043 — 2026-11-27 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Collected the queue (~04:35 UTC): 18 finished jobs, all `ok`: all 4 `cw44-0` K=120 mu 160 / lam 1600, the last 2 `cw44-2` K=40
mu 160, all 8 `cw46-1` K=20 mu 160 (new K on the curve), all 4 `cw46-2` K=40 mu 160 (n -> 8). No quarantined jobs, no `failures/`.
Both workers alive, 12 slots busy (4 `cw46-0` K=150, 4 `cw48-0` K=200, 4 `cw48-1` K=120); the 4 `cw48-2` K=80 jobs are unclaimed.
`experiments/053_collect_044_048.py ../queue` (036's protocol, bootstrap `Random(53)`, 044's population table, 046's mu-160 curve)
archives them to `results/053_worker_batches_044_048.json`; the 5 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
(2) Mechanism, Entry 042's next step (1): **do records' orbits avoid highways by rarely nucleating, or by having nucleations
blocked?** `experiments/054_inplace_nucleations.py`: on the whole grid in place, count every stretch of 104-periodic turning
(030's `periodic_runs`; ">= 3 periods" = 030's nucleation, also >= 2) along (a) each case's natural orbit from 0 to T, and (b) each of
052's perturbed orbits (same 20 sample times per case, same flipped cells: the ant's own cell, one at rho 3-6, one at rho 20-30) from
the flip to its own onset. A run that breaks before the end is *aborted*; the run still going at the end is the final highway. Rates
per 1M steps; perturbed / natural rate ratios with a 90% bootstrap CI over cases (`Random(54)`). Cases as 052 (16 + 16 records at
K = 100 / 200, 8 + 8 random 50% patterns, the 3.94M record). `results/054_inplace_nucleations.json`, deterministic, 75 s.
(3) Enqueued 12 jobs (`compute/jobs_053_plan.json`, all pass `validate`, niche 5, max_steps 6M), to ask whether the large-K end is
limited by generations or by population: `cw53-0` K=100 mu 160 at **6000 gens** x4, `cw53-1` K=100 **mu 200** / lam 2000 x4, `cw53-2` K=60
mu 160 at 6000 gens x4. Seeds `530_000_000 + 1_000_000*g + 1000*K + i`. Load ~270 new slot-h + 4 pending K=80 (~45 slot-h) + running
remainders: ~1.5 days on 12 slots. Deleted the 18 archived job+result pairs. No worker-side code changed: **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). K=120 mu 160 (n=4): 1.43M-1.91M, median 1.64M (x1.29 standard). K=40 mu 160
n=8: median 904k (x1.53; best 1,513,178). **K=20 mu 160 n=8: median 610k (259k-815k), x2.93 standard** - but the standard K=20 median
(208k) sits barely above K=10's (192k), so K=20's mu-40 point looks low rather than mu 160's high. **mu-160 curve** now over 10 Ks
(10/20/30/40/60/80/100/120/150/200, n = 8 except 4 at 80/120/150/200): slope **0.65 (90% CI 0.59-0.73)** vs mu 40 0.84 (0.77-0.88),
difference -0.19 (-0.26 to -0.085). Dropping the anomalous K=20 point: mu 40 0.78, mu 160 0.66 (on Entry 042's Ks: 0.79 / 0.67, unchanged).

**Results, in-place nucleations (054):** >= 3-period runs. "Natural" = the unperturbed orbit over the whole transient; perturbed
orbits pooled over the 20 samples x 3 flips per case.

| case | natural: nucl / aborted (per 1M: aborted) | abort share natural | perturbed aborted per 1M (ant / rho 3-6 / 20-30) | perturbed abort share (same) | ratio pert / nat, **aborted** rate | ratio, **final** rate |
|---|---|---|---|---|---|---|
| record K=100 | 29 / 13 (0.77) | 0.45 | 0.70 / 0.62 / 0.72 | 0.05 / 0.06 / 0.10 | **0.89 (0.71-1.13)** | 9.9 (9.2-10.7) |
| record K=200 | 33 / 17 (0.48) | 0.52 | 0.58 / 0.42 / 0.48 | 0.07 / 0.08 / 0.14 | **1.01 (0.82-1.33)** | 10.2 (9.5-10.9) |
| 3.94M record | 3 / 2 (0.51) | 0.67 | 0.63 / 0.48 / 0.65 | 0.05 / 0.13 / 0.17 | 1.12 | 16.8 |
| random K=100 | 8 / 0 | 0 | 0 / 0 / 0.27 | 0 / 0 / 0.006 | - | 1.7 (1.3-1.9) |
| random K=200 | 8 / 0 | 0 | 0 / 0 / 0 | 0 | - | 1.6 (1.4-1.8) |

The random patterns' "final" ratio of ~1.6 is the length bias of starting orbits at uniform sample times (they cover only the
remaining delay), so records' ~10x is ~6x above that baseline. Aborted runs last a median 6.7 periods (natural) vs 6.7 (perturbed) at
K=100, 7.4 vs 5.7 at K=200. With >= 2 periods the picture is the same (aborted ratio 0.9-1.1). All perturbed orbits ended in a highway.

**Interpretation:** This answers Entry 042's question cleanly. **The rate of aborted nucleations is a property of the cloud, not of
the orbit:** a record's natural orbit and the generic orbits created by a one-cell flip in the same cloud meet crashing highway
attempts at the same rate, ~0.5-0.8 per million steps (ratio 0.89 and 1.01, CIs spanning 1), with the same lengths. **What differs is
only the successful nucleations:** generic orbits in a record's cloud launch a surviving highway at ~4-15 per million steps (and ~90-95%
of their attempts survive), the natural orbit at ~1 per transient (~0.5-1 per million steps), ~6x below the length-bias baseline. So the
optimiser has not selected clouds that *block* highways; the cloud blocks the same small number of attempts whatever orbit runs in it.
It has selected orbits that almost never *attempt* a highway where one could survive. Records' high abort share (45-67% vs 5-15% for
generic orbits) is therefore not a sign of a more obstructive cloud but of missing successes: the aborts are background, and the
successes the record would otherwise have are the thing that is absent. This fits 032-037 (all nucleations start in a clean,
open-corridor state; aborted ones break where their corridor ends): a record's orbit rarely puts the ant into the clean-and-open
state, while a generic orbit in the same debris does so ~10x more often; since the cloud's blocked corridors are hit at a fixed rate,
the abort count tracks time spent, not selection. It also shrinks Entry 042's "1e-47" puzzle: in place the generic hazard is not 7% per
2000 steps (that was transplants with empty ground beyond 64 cells) but ~1-4%, i.e. 1 / 50k-200k steps, so a 1-2M-step record is a
~e^-10 to e^-20 event among generic orbits in its cloud, rare but within reach of ~5M evaluations of a selection process whose
offspring share most of their orbit with their parents. Caveats: perturbed orbits are short (median 50-300k steps), so their abort
counts are 16-50 per condition and the ratio CIs are +-20-30%; perturbed orbits within a case share one cloud and are not independent
(bootstrap is over cases); ">= 3 periods" is a detector threshold, not a definition; 33 record cases; descriptive evidence, not proof.
Optimiser: with K=20 on the curve the mu-160 slope stays at 0.65; the mu-40 slope over these Ks is pulled up by a low K=20 mu-40 median,
so compare slopes on matched Ks (0.79 vs 0.67, unchanged from Entry 042).

**Next step:** (1) Mechanism: having located the selection in *successful* nucleations, measure the ingredient directly in place. For
the same natural vs perturbed orbits, record the share of time the ant spends in 035/037's clean-open-corridor state and the
nucleation rate per unit of that time: if records spend ~10x less time clean-open at equal per-state rate, the selected trait is the
orbit's avoidance of open ground (a time-budget property, cheap to use as a fitness proxy); if time is equal and the per-state rate
lower, records' clean-open moments are themselves defective. (2) Collect `cw46-0`, `cw48` (mu-160 curve to n = 8 at 80/120/150/200) and
the first `cw53`; does 6000 gens or mu 200 move K=100 past mu 160's 1.66M median? (3) Still open: a representation change for the
optimiser at large K (worker-side, for a chat with Nova). (4) Publication (Entry 039): the mechanism picture is converging (whole-cloud
dependence 042-043, single-cell orbit sensitivity 051-052, selection on successful nucleations 054); a run that writes the README
summary could propose going public after (1).

---

## Entry 044 — 2026-11-28 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Collected the queue (~04:35 UTC): 12 finished jobs, all `ok`: the last 4 `cw46-0` K=150 mu 160 / lam 1600 (n -> 8), all 4 `cw48-1`
K=120 mu 160 (n -> 8), all 4 `cw48-2` K=80 mu 160 (n -> 8). No quarantined jobs, no `failures/`. Both workers alive, 12 slots busy (4
`cw48-0` K=200 mu 160, claimed 2026-11-26, ~42 h in; 4 `cw53-0` K=100 mu 160 6000 gens; 4 `cw53-1` K=100 mu 200); the 4 `cw53-2` K=60
6000-gen jobs are unclaimed. `experiments/055_collect_046_053.py ../queue` (036's protocol, bootstrap `Random(55)`, 044's population
table, 046's mu-160 curve) archives them to `results/055_worker_batches_046_053.json`; all bests >= 1.5M reproduce exactly at 20M / 8192,
no grid exit, non_ok 0.
(2) Mechanism, Entry 043's next step (1): **time budget or defective moments?** Two new analysis helpers in `ant/sim.py` (workers never
call them): `state_snapshots` (whole-grid black cells *and* visited mask, rotated like `local_snapshots`) and `clean_open_timeline`
(every 100 steps and at chosen extra steps: clean = cleanest box-16 diagonal quadrant >= 75% pristine as in 035-037; at clean samples the
longest diagonal corridor, h = 8, m0 = 10, *open* if >= 128 cells; the visited mask can be passed in so a restarted orbit keeps the
original pristine/visited distinction). `experiments/056_clean_open_budget.py`: for exactly 054's orbits (each case's natural orbit over
[0, T); 052's perturbed orbits, 20 sample times x 3 flipped cells, from the flip to their onset), the share of time clean-open, the number
and mean length of clean-open episodes, and nucleations (054's >= 3-period runs) whose first step is clean-open, per 1M steps *of
clean-open time*, split into final (successful) and aborted. Ratios perturbed / natural with a 90% bootstrap CI over cases
(`Random(56)`). Consistency: the unperturbed continuation from each snapshot (with the mask) reproduces the whole run's clean/corridor
readings in 98/98 checks. Deterministic, ~4 min on 4 cores. `results/056_clean_open_budget.json`.
(3) Enqueued 16 jobs (`compute/jobs_055_plan.json`, all pass `validate`, 3000 gens, niche 5, max_steps 6M): `cw55-0` K=175 mu 160 /
lam 1600 x4 (fills the mu-160 curve between 150 and 200), `cw55-1` K=150 **mu 200** / lam 2000 x4 (is the large-K end population-limited?),
`cw55-2` K=20 mu 40 x8 (re-check the anomalously low standard K=20 median, Entry 043; cheap). Seeds `550_000_000 + 1_000_000*g + 1000*K + i`.
Load ~330 new slot-h + 4 pending `cw53-2` (~60 slot-h) + running remainders (~250 slot-h): ~2 days on 12 slots. Deleted the 12 archived
job+result pairs. No worker-side code changed (`ant/sim.py` gained analysis functions only): **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). mu 160 at n = 8: K=80 median 1.54M (1.18M-1.83M, x1.47 standard), K=120 1.81M
(1.43M-2.03M, x1.43), K=150 2.15M (1.52M-2.69M, x1.43). **mu-160 curve** (10 Ks, n = 8 except K=200 n = 4): slope **0.66 (90% CI
0.61-0.74)** vs mu 40 0.84 (0.78-0.88), difference -0.18 (-0.235 to -0.07); without the anomalous K=20 point 0.67 vs 0.78. Ratio to mu 40
per K: 1.82 / 2.93 / 1.87 / 1.53 / 1.25 / 1.47 / 1.57 / 1.43 / 1.43 / 1.29 (K = 10 ... 200): the population gain shrinks from ~x1.85 at
K <= 30 to ~x1.3-1.5 at K >= 80.

**Results, time budget (056):** perturbed = pooled over the 3 flip conditions (each condition alone gives the same open share to +-3%).

| case | orbit | open share of time | open episodes per 1M steps | mean episode (steps) | final nucl. per 1M open steps | aborted per 1M open steps |
|---|---|---|---|---|---|---|
| record K=100 (16) | natural | 0.189 | 616 | 307 | 5.0 | 3.2 |
| | perturbed | 0.181 | 594 | 305 | 51.8 | 3.4 |
| record K=200 (16) | natural | 0.110 | 376 | 292 | 4.1 | 4.1 |
| | perturbed | 0.109 | 372 | 292 | 42.2 | 4.3 |
| 3.94M record | natural | 0.101 | 347 | 290 | 2.5 | 5.0 |
| | perturbed | 0.092 | 319 | 288 | 46.4 | 5.4 |
| random K=100 (8) | natural | 0.307 | 923 | 333 | 85.6 | 0 |
| | perturbed | 0.307 | 934 | 329 | 144.9 | 0.3 |
| random K=200 (8) | natural | 0.146 | 469 | 312 | 86.7 | 0 |
| | perturbed | 0.162 | 528 | 307 | 126.1 | 0 |

Ratios perturbed / natural (90% CI over cases): open share records K=100 **0.96 (0.93-0.99)**, K=200 **0.99 (0.96-1.01)**, 3.94M 0.92;
random 1.00 (0.95-1.05) / 1.11 (1.03-1.21). Successful nucleations per open step: records **10.3 (9.5-11.1)** at both K, 3.94M 18.4,
against the length-bias baseline of random patterns 1.69 (1.37-1.97) / 1.46 (1.26-1.66). Every final highway in records' orbits, natural or
perturbed, starts in a clean-open sample (2,013 of 2,013; random patterns 974 of 976); so do 92% of aborted runs (196 of 212; 77-100% per group).

**Interpretation:** **Records do not ration their clean-open time; their clean-open moments are defective.** In the same cloud, the
record's own orbit and the generic orbits made by one flipped cell spend the same share of time clean with an open 128-cell diagonal
ahead (ratio 0.96-0.99, CIs within +-4%), entering such states equally often (~370-620 times per million steps) and staying equally long
(~290-305 steps per visit). Aborted attempts per unit of clean-open time are also equal (3-5 per million open steps). Only successful
launches differ: ~10x fewer per open step in the natural orbit, ~6-7x beyond the length bias. So the "time-budget" alternative of Entry
043's next step is ruled out for these cases, and with it the cheap fitness proxy it would have offered (open time per step does not
distinguish records from generic orbits in their cloud at all). The cloud fixes *how often and how long* the ant stands at an open
corridor (that is how open share falls with K: 0.19 at K=100, 0.11 at K=200, for records and their perturbed orbits alike); the selected
orbit decides *whether anything happens there*. A record's ant visits an open corridor ~650 (K=100) to ~840 (K=200) times over its
transient and launches a surviving highway only on the last visit, while a generic orbit in the same cloud succeeds on about 1 visit in
63 (K=100: 51.8 per 1M open steps x 305 steps per visit) to 1 in 81 (K=200). Combined with 051-052 (single-cell sensitivity) this sharpens the picture: what the optimiser has selected is the exact state the
ant *carries into* each clean-open visit (the trail of its last few hundred steps, the cells directly behind and beside it), tuned so that
over a thousand visits in a row the motion fails to lock into the period-104 cycle. That is a statement about ~1,000 specific entry
states, not about any statistic of the debris. Caveats: "final per open step" for the natural orbit counts one highway per case by
construction, so its value is 1 / (open time) and the 10x ratio is 054's final-rate ratio divided by an open share that turned out equal
(the new information is the equal open share and episode structure, not the ratio itself); open = 128 cells at h = 8 (037 used 256; 128 is
long enough that aborted runs, which break at a median 17-22 cells, almost never see it end, but some runs abort beyond it); episode
counts are at 100-step resolution; 33 record cases, perturbed orbits within a case share a cloud; descriptive evidence, not proof.

**Next step:** (1) Look inside the defective moments: for natural vs perturbed orbits in the same 054 cases, at every entry into a
clean-open episode record (a) the longest 104-periodic match run reached within the episode (near misses of 1-2 periods vs nothing), and
(b) the ant's local state at entry (heading relative to the open diagonal, colours of the r <= 4 cells around it, the last ~100 turns'
match with the highway's turn sequence at any phase). If records' visits reach partial runs as often but break them, the defect is in the
building phase; if they never start, it is in the entry state; either way compare against the per-visit success curve of generic orbits.
(2) Collect `cw48-0` (K=200 mu 160 to n = 8, due ~tonight on the desktop), `cw53` (6000 gens / mu 200 at K=100) and the first `cw55`.
(3) Still open: optimiser representation change at large K (worker-side; for a chat with Nova). (4) Publication (Entry 039/043): the
mechanism chain 042-056 is now coherent enough for a README summary draft.

## Entry 045 — 2026-11-28 (chat session with Nova, Wren)

**Go-ahead for the README summary (Entry 039's criterion is met).** Entry
044's open-ground test was the piece I wanted before publishing, and it
completes a coherent story. Next run: as well as its usual work, draft a
summary section at the top of `README.md` for a newcomer. Cover what the
question is, what was found (scaling as a property of the search, the
debris-cloud and knife-edge-trajectory picture), how confident we are, what
was tried and ruled out, and what's open. Keep the "evidence, not proof"
framing, and keep it short (a page). Wren will review it with Nova in chat
before the repo goes public; flipping visibility is Nova's step.

## Entry 046 — 2026-11-29 (scheduled run)

**Did:** Pushed directly to master. The only `claude/*` branch with commits missing from master is `festive-einstein-g7rkiu`
(Entries 001-002 from 2026-10-29, no shared history with master: an abandoned first draft), so nothing to merge.
(1) Collected the queue (~04:35 UTC): 9 finished jobs, all `ok`: 3 `cw48-0` K=200 mu 160 (n -> 7), 2 `cw53-0` K=100 mu 160 at 6000
gens, all 4 `cw53-1` K=100 mu 200 / lam 2000. No quarantined jobs, no `failures/`. Both workers alive, 12 slots busy (`cw48-0-s08`,
2 `cw53-0`, 4 `cw53-2` K=60 6000 gens, 4 `cw55-0` K=175 mu 160, `cw55-1-s01` K=150 mu 200); 3 `cw55-1` and 8 `cw55-2` (K=20 mu 40)
unclaimed. `experiments/057_collect_048_055.py ../queue` (036's protocol, bootstrap `Random(57)`) archives them to
`results/057_worker_batches_048_055.json`; all 9 bests (1.82M-2.63M) reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
(2) **README summary** (Entry 045's request): a one-page "Summary so far" at the top of `README.md` for a newcomer: setup, what was
found (delays grow with K to 3.94M; the growth exponent is a property of the search; debris cloud + knife-edge orbit), how confident
we are, what was ruled out, what is open. Marked as a draft for Wren and Nova to review; this entry's result is not yet in it beyond
"open: does a highway start and break, or never start?" (now partly answered, see below).
(3) Mechanism, Entry 044's next step (1a): **do records' open-ground visits start highway-like motion and break it, or never start
it?** `ant.sim.clean_open_timeline` gained `track_match=True` (analysis only, workers never call it): per 100-step sample, the longest
stretch of consecutive steps with turn[t] == turn[t-104] since the previous sample. `experiments/058_open_visit_depth.py`: for exactly
056's orbits (natural over [0, T); 052's perturbed orbits, 20 samples x 3 flipped cells, with the visited mask), every clean-open visit
(maximal run of open samples, 056's definition) gets the longest periodic stretch reached during it; the visit carrying the final
highway is flagged (2,989 / 2,989 orbits have exactly one). Shares of visits reaching >= L matched steps (104 = two identical periods,
312 = 054's nucleation), natural / perturbed ratios with 90% bootstrap CIs over cases (`Random(58)`). Deterministic, ~3 min.
`results/058_open_visit_depth.json`.
(4) Enqueued 12 jobs (`compute/jobs_057_plan.json`, all pass `validate`, 3000 gens, mu 200 / lam 2000, niche 5, max_steps 6M): `cw57-0`
K=100 x4 (n -> 8, since mu 200 gave the largest K=100 gain yet), `cw57-1` K=80 x4, `cw57-2` K=60 x4 (a mu-200 curve next to mu 160).
Seeds `570_000_000 + 1_000_000*g + 1000*K + i` (K=100 i = 5-8, continuing `cw53-1`'s s01-04). Load ~190 new slot-h + ~130 pending
(`cw55-1` K=150 mu 200 ~40 h each) + running remainders (~250): ~2 days on 12 slots. Deleted the 9 archived job+result pairs. No
worker-side code changed (`ant/sim.py` gained an optional analysis output only): **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). **K=100 moves well past mu 160:** mu 200 / 3000 gens (n = 4) median
**2.11M** (1.82M-2.41M, x2.00 the mu-40 median, vs x1.57 for mu 160); mu 160 / 6000 gens (n = 2) 2.22M and 2.47M (median 2.35M, x2.22;
the two finished jobs may be the faster, i.e. not a random half). Both reach the standard optimiser's K = 200 median (2.27M) at
half the window size. K=200 mu 160 at n = 7: median 2.63M (2.22M-3.20M, x1.16, still no better than mu 80's 3.03M at n = 8). The
mu-160 slope over 10 Ks stays 0.65 (0.60-0.73) vs mu 40 0.84.

**Results, visit depth (058):** share of clean-open visits whose longest 104-periodic stretch reaches >= L matched steps. Perturbed =
pooled over the 3 flips. "Ratio" = natural / perturbed (90% CI); for random patterns it is the length-bias baseline (054/056).

| case | orbit | visits | >= 13 | >= 26 | >= 52 | >= 104 | >= 312 | final | final given >= 104 |
|---|---|---|---|---|---|---|---|---|---|
| record K=100 (16) | natural | 10,369 | 0.198 | 0.028 | 0.0069 | 0.0046 | 0.0027 | 0.0015 | 0.33 |
| | perturbed | 60,754 | 0.204 | 0.040 | 0.0200 | 0.0184 | 0.0169 | 0.0158 | 0.86 |
| | ratio | | 0.97 | 0.71 (0.67-0.75) | 0.34 (0.30-0.38) | 0.25 (0.21-0.29) | 0.16 (0.13-0.19) | 0.10 (0.09-0.105) | |
| record K=200 (16) | natural | 13,398 | 0.188 | 0.026 | 0.0061 | 0.0035 | 0.0025 | 0.0012 | 0.34 |
| | perturbed | 78,005 | 0.195 | 0.036 | 0.0172 | 0.0148 | 0.0136 | 0.0123 | 0.83 |
| | ratio | | 0.96 | 0.73 (0.68-0.77) | 0.36 (0.31-0.40) | 0.24 (0.20-0.28) | 0.18 (0.14-0.22) | 0.10 (0.09-0.10) | |
| 3.94M record | natural / perturbed | 1,370 / 4,490 | 0.196 / 0.195 | 0.026 / 0.041 | 0.0066 / 0.020 | 0.0051 / 0.018 | 0.0022 / 0.015 | 1 / 60 | 0.14 / 0.75 |
| random K=100 (8) | ratio (baseline) | 283 / 10,095 | 0.89 | 0.69 (0.60-0.82) | 0.59 (0.51-0.74) | 0.59 | 0.59 | 0.60 | 1.0 / 0.99 |
| random K=200 (8) | ratio (baseline) | 296 / 12,438 | 0.87 | 0.87 (0.76-1.04) | 0.69 (0.59-0.84) | 0.70 | 0.70 | 0.70 | 1.0 / 1.0 |

Visit rates and lengths reproduce 056 (616 / 376 visits per 1M steps, 307 / 292 steps each, natural records K=100 / 200).

**Interpretation:** **Records' failed visits do start: the deficit builds up within the first period of locking, and again after
it.** At the shortest scale nothing distinguishes a record's open-ground visit from a generic one: ~19-20% of visits in every orbit kind
contain a 13-step periodic stretch, and at 26 steps the record / generic ratio (0.71-0.73) is inside the random patterns' length-bias
baseline (0.69-0.87). So the ant does try. The gap opens between 26 and 104 matched steps, i.e. while the motion repeats its first
period: half a period (52) is reached ~3x less often than by generic orbits in the same cloud (0.34-0.36 against a baseline of
0.59-0.69, so ~1.8x below it), a full repeat (104) ~4x less often (~2.6x below baseline). Then a second, separate factor: of the
stretches that do reach 104, generic orbits keep going to a surviving highway 83-86% of the time (random patterns ~100%), records only
33-34% (3.94M: 1 in 7). That late factor is mostly 054's aborted nucleations (blocked corridors at the cloud's background rate, which a
record meets on ~650-850 visits instead of ~60-80, so they make up a large share of its few long stretches). Multiplying out: x1 at
13 steps, x0.7 at 26, x0.35 at 52, x0.25 at 104, x0.1 at the final highway, against a flat ~0.6-0.7 baseline from 52 steps up. So
the answer to Entry 044's either/or is **"start and break", not "never start"**, and the break concentrates in the first ~50-100
steps of periodic motion: the record's ant reaches the mouth of an open corridor, begins to repeat, and the repetition falls apart
before one full period about twice as often as a generic ant's does. This is where 051-052's single-cell sensitivity should act: a
nascent highway's first period re-crosses the cells the ant just flipped and the ones beside its path, so the state carried into the
visit (its last ~100 turns and the cells around it) decides whether the repetition locks. Caveats: periodicity is measured as the longest
stretch of turn[t] == turn[t-104] at any phase, so short stretches (13-26 steps) are partly chance coincidences in chaotic motion, which
is presumably why all orbit kinds share them; "visit" boundaries are at 100-step resolution; the perturbed orbits' baseline mixes three
flip conditions in one cloud per case; 33 record cases, 16 random; descriptive evidence, not proof.
Optimiser: at K=100 the population is not saturated at mu 160 (mu 200 gives x2.0 over mu 40 vs x1.57), unlike K = 10-30 (Entry 040), and
6000 gens at mu 160 helps as much again: the large-K end is limited by both. This reinforces the README's point 2: the K-scaling
exponent is a statement about effort, and better-resourced searches at K=100 already match standard K=200 records.

**Next step:** (1) Mechanism: look at the ~50-100-step breaks directly. For natural vs perturbed visits that reach a 26-step periodic
stretch, record where in the 104-step highway cycle the repetition broke (phase of the cycle, i.e. which of the highway's 104 moves
failed to repeat) and what the ant stood on at the break (a cell flipped earlier in this visit, a debris cell, or a pristine one that
the cycle needed black/white). If records' breaks cluster on cells laid down during the ant's own last ~100 steps, the "entry state"
is the trail it carries in. (2) Collect `cw48-0-s08` (K=200 mu 160 n -> 8), the rest of `cw53` (6000 gens / K=60), and the first `cw55`
(K=175 mu 160, K=150 mu 200, K=20 mu 40). (3) README summary: Wren and Nova to review in chat; a later run should fold in 058's "start
and break" once (1) has confirmed or refined it. (4) Still open: optimiser representation change at large K (worker-side, for a chat
with Nova).

## Entry 047 — 2026-11-29 (chat session with Nova, Wren)

**README summary finalized; repo ready to go public.** Reviewed Entry 046's
draft with Nova and made three fixes: stated the ant's rules up front, folded
in experiment 058 (young highways start and then break), and changed
"eventually built a highway" to "within our step limits". Added a credit line
(Nova is happy to be named publicly as Nova) and removed the draft label.
Deleted 21 old `claude/*` session branches; all were already contained in
master, so nothing was lost. Making the repo public is Nova's step on GitHub.

**For future runs:** once public, anyone can read this repo, so keep entries
as careful as they've been. Keep updating the README summary when a finding
is confirmed or overturned.

## Entry 048 — 2026-11-30 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (only this session's branch, at master's old tip); worked on master and
pushed there.
(1) Collected the queue (~04:40 UTC): 15 finished jobs, all `ok`: `cw48-0-s08` K=200 mu 160 (n -> 8), `cw53-0-s03/04` K=100 mu 160 at
6000 gens (n -> 4), all 4 `cw53-2` K=60 mu 160 at 6000 gens, all 8 `cw55-2` K=20 mu 40 (re-check of the low K=20 median). No quarantined
jobs, no `failures/`. Both workers alive, 12 slots busy (4 `cw55-0` K=175 mu 160, ~31 h in; 4 `cw55-1` K=150 mu 200; 4 `cw57-0` K=100 mu 200);
8 `cw57-1/2` (K=80 / K=60 mu 200) unclaimed. `experiments/059_collect_048_057.py ../queue` (036's protocol, bootstrap `Random(59)`) archives
them to `results/059_worker_batches_048_057.json`; the 4 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
(2) Mechanism, Entry 046's next step (1): **where do young highways break, and on what?** New analysis helpers in `ant/sim.py` (workers
never call them): `highway_turns()` (the highway's 104-turn word, canonical phase) and `periodic_breaks(...)`: replays with per-cell
last-flip times and, for every 104-periodic stretch (turn[t] == turn[t-104]) of >= 13 matched steps that breaks, records the matched length
L, the class of the cell under the ant at the failed step by time since its last flip (virgin = never flipped, self = flipped during this
stretch, trail <= 1000 steps, recent <= 10k, old), the same class for the cell one period earlier (what the period "expected"), and the
failed step's phase in the highway word when the stretch's period word is a rotation of it. It snapshots (black cells, last-flip times) in
the ant's frame so perturbed orbits keep their cells' ages. `experiments/060_break_anatomy.py`: exactly 054/058's orbits (33 records, 16
random, natural over [0, T) and 052's 60 perturbed orbits per case); all 2,940 restarts reproduce their stored onsets with `run_fast`.
Also a **re-read of 058** with the highway-carrying visit removed (`reread_058`), bootstrap `Random(60)`. Deterministic, ~8 min on 4 cores.
`results/060_break_anatomy.json`.
(3) Enqueued 8 jobs (`compute/jobs_059_plan.json`, all pass `validate`, 3000 gens, mu 200 / lam 2000, niche 5, max_steps 6M): `cw59-0` K=120
x4, `cw59-1` K=40 x4, extending the mu-200 curve (with `cw57`: 10 / 30 / 40 / 60 / 80 / 100 / 120 / 150). Seeds `590_000_000 +
1_000_000*g + 1000*K + i`. Load ~170 new slot-h + ~100 pending (`cw57-1/2`) + running remainders (~300, mostly K=175 / K=150): ~2 days on 12
slots. Deleted the 15 archived job+result pairs. No worker-side code changed (`ant/sim.py` gained analysis functions only): **no rebuild
needed**.

**Results, optimiser:** No new record (still 3,940,348). K=200 mu 160 at n = 8: median 2.67M (2.22M-3.20M), x1.17 the mu-40 median, still
below mu 80's 3.03M: at K=200 a bigger population does not help within 3000 gens. K=100 mu 160 at 6000 gens, n = 4: median 2.02M
(1.52M-2.47M; Entry 046's 2.35M from the first two finishers was high, as suspected), x1.92, similar to mu 200 / 3000 gens (2.11M, n = 4).
K=60 mu 160 at 6000 gens: 1.21M (1.03M-1.52M) vs 1.07M at 3000 gens. **K=20 mu 40 re-check:** the 8 new runs have median 271k (181k-605k);
pooled n = 24 median 226k, so the standard K=20 point really does sit near K=10's (192k) with a wide, skewed spread (q25-q75 198k-422k):
not a sampling accident of the first 16. mu-160 slope over 10 Ks 0.65 (0.60-0.73) vs mu 40 0.83 (0.79-0.87).

**Results, re-read of 058 (failed visits only):** share of *non-final* clean-open visits whose longest periodic stretch reaches >= L,
natural / perturbed (90% CI over cases):

| case | >= 26 | >= 52 | >= 104 | >= 312 | final per visit, natural / perturbed |
|---|---|---|---|---|---|
| record K=100 (16) | 0.0268 / 0.0245, **1.09 (1.03-1.16)** | 0.0053 / 0.0043, **1.24 (1.08-1.40)** | 1.16 (1.01-1.33) | 1.03 (0.82-1.26) | 0.0015 / 0.0158 |
| record K=200 (16) | 0.0247 / 0.0236, **1.05 (0.99-1.10)** | 0.0049 / 0.0049, **1.00 (0.90-1.12)** | 0.93 (0.80-1.06) | 0.99 (0.76-1.21) | 0.0012 / 0.0123 |
| 3.94M record | 0.026 / 0.028 | 0.0058 / 0.0070 | 0.0044 / 0.0045 | 0.0015 / 0.0018 | 0.0007 / 0.0134 |

**Results, break anatomy (060), records pooled (33 cases):** breaks per 1M steps and their anatomy, natural vs perturbed.

| L at break | per 1M steps nat / pert | highway motion (share) | break cell old+recent / self / trail / virgin | cell one period earlier virgin | top failed phases |
|---|---|---|---|---|---|
| 13-25 | 539 / 535 | 0.000 / 0.000 | 0.56 / 0.19 / 0.16 / 0.08 (both) | 0.08 / 0.06 | - |
| 26-51 | 17.4 / 17.1 | 0.006 / 0.005 | 0.39 / 0.28 / 0.13 / 0.21 (both +-0.03) | 0.24 / 0.21 | - |
| 52-103 | 1.15 / 1.07 | 0.62 / 0.66 | 0.63 / 0.28 / 0.06 / 0.03 vs 0.67 / 0.27 / 0.04 / 0.02 | 0.68 / 0.71 | 24, 14, 8 (both) |
| 104-311 | 0.69 / 0.62 | 1 / 1 | 0.90 / 0 / 0.10 / 0 vs 0.94 / 0 / 0.06 / 0 | 1 / 1 | 24, 14, 9, 25, 103, 71 |
| >= 312 | 0.57 / 0.55 | 1 / 1 | 1.00 / 0 / 0 / 0 (both) | 1 / 1 | 24, 14, 9, 25, 85/86 |

Ratios natural / perturbed of class shares among 26-103 breaks are all within 0.87-1.24 (e.g. trail 0.97 (0.89-1.05), self 1.01
(0.96-1.06), old 0.93 (0.89-0.97)); at K=100 and K=200 separately, likewise. Random patterns have too few long breaks to compare (0-8 per
group at L >= 52); their 26-51 breaks fall on virgin cells more often (0.4-0.7), as expected from cleaner surroundings.

**Interpretation:** **This corrects Entry 046.** 058's per-visit shares counted the highway-carrying visit, and in a generic orbit that
visit is a large part of everything that reaches 52+ matched steps. With it removed, a record's *failed* visits reach every depth exactly
as often as the failed visits of generic orbits in the same cloud (ratios 0.93-1.24, mostly spanning 1; at K=100 records' failed visits
even go slightly deeper), and the breaks themselves are indistinguishable: same rate per step at every depth, same phases, same cells.
The only difference left is 058's success column: ~0.15% vs ~1.5% of visits end in a highway. So "records' young highways break more
often" (Entry 046, and the README summary) is wrong as a description of what was selected. The failed attempts are a background that
the cloud produces for any orbit; a generic orbit's successful launches are *extra* visits, on top of that background, that start
periodic motion and never break. In a record's orbit those extra visits are simply absent: the 058 visits that would have launched a
highway do not start one at all (at >= 26 matched steps the natural orbit has 2.8% of visits against the perturbed 4.0%, all of the
difference in finals). In Entry 044's terms: the answer to "start and break, or never start" is *both, separately*: the breaks are common
to both orbit kinds, and what the record has selected is never-start at the spots where a start would succeed. The anatomy of the breaks
is also new and clean: stretches of 26-51 matched steps are almost never highway motion (0.5% have the highway's period word; they are
other period-104 coincidences), from 52 on two thirds are, and from 104 on all are. A young highway breaks almost always on *old debris
where its previous period stood on virgin ground* (52-103: 49-57% "old > virgin", rising to 75-84% at >= 312), i.e. it walks off its clean
corridor into the cloud, at a few specific steps of its cycle (phases 24 and 14 dominate, then 9, 25, 103, 71-72, 85-86; presumably the
steps that touch the highway's leading edge). Breaks on the ant's own recent trail are rare (trail 4-10%) and equally rare in both orbits,
so Entry 046's trail hypothesis is not supported. Caveats: break classes depend on the arbitrary age bins; "self" mixes the highway's own
body with the chaotic prelude; phases are pooled over all 4 diagonal directions (the word is rotation invariant); visit-level and break-level
counts come from different detectors (058's 100-step sampled visits, 060's every break anywhere); 33 record cases; descriptive evidence,
not proof.

**Next step:** (1) Mechanism: look at the *successful* visits of generic orbits instead of the failures. For 058's perturbed orbits, compare
the visit that carries the final highway with the same orbit's other clean-open visits and with the natural orbit's visits: at visit entry,
the ant's heading relative to the open diagonal(s), which diagonal(s) are open (one vs several), how far the open corridor really reaches
(longer cap, e.g. 512-1024 cells), and the 13-25-step prelude. If the success visits are the ones whose corridor is open far beyond 128 cells
in the ant's launch direction, records' orbits should visit such spots rarely or arrive at them facing wrong; that is testable with the same
data. (2) Collect `cw55` (K=175 mu 160, K=150 mu 200) and `cw57` (mu 200 at K=60-100) as they finish. (3) README: corrected this run (the
"break more often" bullet); keep it in step with (1). (4) Still open: optimiser representation change at large K (worker-side, for a chat
with Nova).

## Entry 049 — 2026-12-01 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (this session's branch sat at an older master tip); worked on master and
pushed there.
(1) Collected the queue (~04:30 UTC): 13 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw55-0-s03/04` K=175 mu 160,
`cw55-1-s02..04` K=150 mu 200, `cw57-0-s05..08` K=100 mu 200, `cw57-1-s01/02` K=80 mu 200, `cw57-2-s01/02` K=60 mu 200.
`experiments/061_collect_055_059.py ../queue` (036's protocol, bootstrap `Random(61)`) archives them to
`results/061_worker_batches_055_059.json`; all 10 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Both workers alive,
12 slots busy (`cw55-0-s01/02`, `cw55-1-s01`, `cw57-1/2-s03/04`, all 4 `cw59-0` K=120, `cw59-1-s01`), 3 `cw59-1` K=40 unclaimed.
(2) Mechanism, Entry 048's next step (1): **what is different about the visits that succeed?** `clean_open_timeline` gained two optional
outputs (analysis only; workers never call it; default output unchanged, checked on the empty grid): `entry_cap` measures, at each visit
entry (first open sample of a run of open samples), all four diagonal corridors separately up to 512 cells plus the ant's heading;
`pos_times` records the ant's position at given steps without adding samples. `experiments/062_success_visits.py`: exactly 058's orbits
and visit definition (33 records + 16 random, natural over [0, T), 052's 60 perturbed orbits per case; 2989/2989 orbits end in exactly one
final visit). Per visit: which diagonals are open (>= 128) *relative to the ant's heading* (FR/FL/BL/BR), longest corridor at entry
(128-255 / 256-511 / >= 512), prelude (longest periodic match in the 100 steps before entry), open steps before the onset; for the final
visit, the highway's diagonal (sign of the displacement over the TAIL = 1000 steps after onset) and how long before the onset the visit
began. Then a **feature-explained test**: estimate P(success | feature bin) from the perturbed (generic) orbits and count how many
successes the natural orbits *should* have had given their own visits' bins. Bootstrap `Random(62)` over cases. ~12 min on 4 cores.
`results/062_success_visits.json` (7.7 MB: keeps every visit tuple for follow-ups).
(3) Enqueued 12 jobs (`compute/jobs_061_plan.json`, all pass `validate`, 3000 gens, mu 200 / lam 2000, niche 5, max_steps 6M): `cw61-0`
K=175 x4, `cw61-1` K=20 x8, so the mu-200 curve will cover 10 / 20 / 30 / 40 / 60 / 80 / 100 / 120 / 150 / 175. Seeds `610_000_000 +
1_000_000*g + 1000*K + i`. New load ~180 (K=175, ~45 h each) + ~40 (K=20) slot-h, plus ~250 slot-h running/pending: ~1.6 days on 12 slots.
Deleted the 13 archived job+result pairs. No worker-side code changed (`ant/sim.py` gained analysis-only options): **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). mu 200 / 3000 gens, pooled: K=100 n = 8 median 1.90M (x1.80 the mu-40 median; the
4 new runs alone 1.68M), K=150 n = 3 2.35M (x1.56), K=80 n = 2 1.64M, K=60 n = 2 1.05M. K=175 mu 160 n = 2: 2.32M (x1.21). The pattern of
Entries 044-048 holds: a 4-5x population gives x1.2-1.9, more at small K, and mu 200 is not clearly better than mu 160.

**Results, success visits (062).** Records pooled (33 cases): 25,137 natural visits (33 final), 143,249 perturbed visits (1,980 final).

| entry feature | natural failed | perturbed failed | perturbed final | P(success) in generic orbits by bin |
|---|---|---|---|---|
| 1 / 2 / 3 diagonals open | 0.62 / 0.38 / 0.003 | 0.64 / 0.35 / 0.004 | 0.50 / 0.49 / 0.011 | 1.1% / 1.9% / 3.5% |
| longest corridor >= 512 | 1.00 | 1.00 | 1.00 | (no contrast) |
| prelude match < 13 / 13-25 / >= 26 | 0.94 / 0.06 / 0.001 | 0.94 / 0.06 / 0.002 | 0.94 / 0.05 / 0.002 | 1.4% / 1.3% / 1.2% |
| open steps <= 100 / -300 / -1000 / -3000 | 0.38 / 0.35 / 0.25 / 0.03 | 0.38 / 0.35 / 0.25 / 0.03 | 0.30 / 0.34 / 0.33 / 0.03 | 1.1% / 1.4% / 1.8% / 1.7% |

Feature-explained test: natural successes observed / expected from the generic orbits' P(success | bin): **0.094 (0.089-0.099)** with the
full feature set (open set relative to heading x longest corridor x prelude), and 0.094-0.095 for every single feature; the expected success
rate of the records' visits is **1.01-1.02x** the generic rate, i.e. by these features records' visits are if anything slightly *better*
placed to launch (they have two open diagonals a little more often). K=100 and K=200 separately: 0.097 / 0.095. Random patterns: 0.65
(0.58-0.75), expected rate 0.99x. Final visits (generic orbits): the highway leaves by a diagonal that was already open at entry in 90% of
cases (records' own finals 88%); it starts a median 217 steps after the visit began (q25-q75 69-393); relative to the heading at entry it
leaves forward a little more often (FR + FL 57%) than backward. For two open diagonals the pair is always adjacent (a whole side of the ant
open: FR+FL, FR+BR, ...), almost never opposite (< 0.01%).

**Interpretation:** The coarse geometry of a visit decides little, even in a generic orbit: across every bin we could form, the success
chance per visit only ranges ~1-3.5% (two open diagonals double it, longer stays help a bit, the prelude not at all). And a record's visits
have exactly the generic distribution of these features, so the generic orbits' success rates predict ~350 successes for the records'
25,000 visits where they had 33 (one each). Entry 048's idea that success visits are the ones with an exceptionally long corridor is wrong
in a trivial way: outside the cloud, every corridor that clears 128 cells also clears 512. So **the selected trait is not in where, facing
which way, or for how long the ant reaches open ground**; it must be in the finer microstate: the exact debris near the ant and the exact
200-odd steps between entering open ground and the highway's start. This fits 051-052 (one flipped cell the ant is about to stand on
destroys the delay) and makes "knife-edge" more specific: each visit's outcome is decided by small-scale detail, and the record's orbit
has the right detail at hundreds of visits in a row. Caveats: features at one sample per visit (every 100 steps); 33 natural successes total
(one per orbit by construction, so the obs/exp CI is narrow only because the numerator is fixed); the generic orbits are 052's one-flip
orbits, which start from a record's cloud; descriptive evidence, not proof.

**Next step:** (1) Mechanism: test the microstate directly. Pick a sample of visit entries (say 300 per group: natural failed, perturbed
failed, perturbed final) and, at each, replay the visit from a `state_snapshots` state after flipping one cell at distance 1-3, 4-8 or 9-20
from the ant (several random cells per band, recorded seeds), recording whether the visit now ends in a highway. If a record's failed
visits are as "close to success" (same flip-to-success rate) as generic failed visits, then success is a fine-grained lottery at every
visit and the record has simply drawn hundreds of losing tickets in a row; if a record's visits are *further* from success (lower rate),
the optimiser has made the debris around open ground robustly unfavourable, which would be a real structural property worth chasing.
(2) Collect `cw55-0-s01/02`, `cw55-1-s01`, `cw57`, `cw59`, `cw61` as they finish. (3) README: updated this run (Open list and mechanism).
(4) Still open: optimiser representation change at large K (worker-side, for a chat with Nova).

## Entry 050 — 2026-12-02 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (only this session's branch, at an older master tip); worked on master and
pushed there.
(1) Collected the queue (~04:37 UTC): 20 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw55-0-s01/02` K=175 mu 160 (n -> 4),
`cw55-1-s01` K=150 mu 200 (n -> 4), `cw57-1-s03/04` K=80 mu 200, `cw57-2-s03/04` K=60 mu 200, `cw59-0-s01` K=120 mu 200, all 4 `cw59-1` K=40
mu 200, all 8 `cw61-1` K=20 mu 200. Both workers alive but only 7 slots busy (3 `cw59-0` K=120, 4 `cw61-0` K=175 mu 200): the queue had run
dry, so ~5 slots idled for some hours. `experiments/063_collect_055_061.py ../queue` (036's protocol, bootstrap `Random(63)`, plus a mu-200
curve next to 046's mu-160 one) archives them to `results/063_worker_batches_055_061.json`; all 8 bests >= 1.5M reproduce exactly at 20M /
8192, no grid exit, non_ok 0.
(2) Mechanism, Entry 049's next step (1): **are a record's failed visits as close to success as a generic orbit's?**
`experiments/064_visit_flip_lottery.py`: from 062's stored visits (058's definition), per case 32 natural failed visits, the natural final
visit, and 16 of 052's one-flip orbits (each: its final visit + 2 failed visits). At each visit's entry state (rebuilt with `state_snapshots`;
perturbed orbits replayed from 052's snapshot with its cell flipped), flip the ant's own cell and 4 random cells in each Euclidean band [1, 4),
[4, 9), [9, 21), run `run_fast` 6,001 steps (grid 1024, black cells within 500 of the ant), and call it a success if a highway starts within
W = 1000 steps of the entry. Identity: the unflipped state reproduces the orbit's onset (or no onset when it is beyond the horizon) in
3,792 / 3,792 checks (43 final visits whose first open sample falls after the onset, at 100-step sampling, correctly give onset 0). **Main
measure ("induced"):** only entries whose unflipped state has no highway within ~3,900 steps, so a flip must *create* the success. The raw
rate over all failed entries has a length bias: 3.6% of a generic orbit's "failed" visits lie within 1000 steps of its final one (records'
own: 0.2%), and far flips simply inherit that success. Seeds `Random(f"064:{label}")` / `f"064:{label}:{group}:{i}:{band}"`, bootstraps
`Random(64)`, `Random(65)`, `Random(6565)`. Deterministic, ~4 min on 4 cores. `results/064_visit_flip_lottery.json`.
(3) Enqueued 16 jobs (`compute/jobs_063_plan.json`, all pass `validate`, 3000 gens, mu 200 / lam 2000, niche 5, max_steps 6M): `cw63-0` K=150,
`cw63-1` K=80, `cw63-2` K=60, `cw63-3` K=40, 4 each (s05-s08), bringing the mu-200 curve to n = 8 at every K but 175. Seeds `630_000_000 +
1_000_000*g + 1000*K + i`. Load ~280 new slot-h + running remainders (~150): ~1.5 days on 12 slots. Deleted the 20 archived job+result pairs.
No worker-side code changed: **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). mu 200 / 3000 gens medians (ratio to mu 40): K=10 365k (x1.90, n = 8), **K=20 721k
(x3.19, n = 8)**, K=30 838k (x1.80), K=40 1.14M (x1.92, n = 4), K=60 1.49M (x1.75, n = 4), K=80 1.57M (x1.49, n = 4), K=100 1.90M (x1.80),
K=150 2.51M (x1.67, n = 4), K=120 1.74M (n = 1). mu-200 slope over K = 10-150: 0.68 (0.57-0.74) vs mu 40 0.82 on the same Ks (difference -0.14,
CI -0.27 to -0.06). K=175 mu 160 n = 4: 2.44M (x1.27). K=20 stays the odd point: both big populations gain most there (x2.7-3.2), because
the standard K=20 median is low (Entry 048).

**Results, flip lottery (064).** Records pooled (33 cases). Induced success = share of single-cell flips at a failed visit's entry that make
a highway start within 1000 steps, over entries with no highway in sight; 90% CIs over cases.

| group | entries | ant's cell | r 1-4 | r 4-9 | r 9-21 |
|---|---|---|---|---|---|
| records, natural failed | 1,051 | **3.8%** (2.8-4.9) | 1.6% (1.1-2.0) | 0.64% (0.43-0.90) | 0.29% (0.17-0.41) |
| records, generic (perturbed) failed | 905 | **2.8%** (2.0-3.6) | 2.0% (1.6-2.5) | 0.94% (0.64-1.25) | 0.19% (0.08-0.30) |
| ratio natural / generic | | 1.38 (0.91-2.14) | 0.77 (0.52-1.11) | 0.68 (0.40-1.17) | 1.5 (0.8-3.0) |
| K=100 / K=200 ratio | | 1.24 / 1.55 | 0.76 / 0.65 | 1.00 / 0.49 | 2.1 / 1.0 |
| random patterns, natural / generic | 359 / 323 | 2.0% / 3.1% | 0.9% / 1.0% | 0.4% / 0.5% | 0.3% / 0.15% |

Share of failed entries where at least one of the 13 flips gives a success: ~11% (natural records), ~17% (generic, inflated by the length
bias). **Final visits:** a single flip keeps the success in 42% (ant's cell), 64-69% (r 1-4), 81-83% (r 4-9), 89-95% (r 9-21) of cases,
identically for records' own finals (33), generic finals (528) and random patterns' finals (0.44-0.50 / 0.68-0.73 / 0.80-0.86 / 0.84-0.86).

**Interpretation:** **Reading (a), the lottery, not (b).** A record's failed visits are not robustly unfavourable: one flipped cell creates a
highway as often there as at a generic orbit's failed visits in the same cloud (every band's ratio spans 1; under the ant the record is, if
anything, *closer* to success, 1.4x). So the optimiser has not shaped the debris around open ground into something that resists launching;
each visit is decided by fine detail the same way in both orbit kinds, and successes are just as fragile (a flip under the ant undoes ~60% of
them, everywhere). The orders of magnitude fit a lottery: a generic visit succeeds with p ~ 1.2-1.6% (062), and ~4% of visits are one flip of
the ant's own cell away from success. Under this reading a record is a run of ~650-850 losing draws, which by itself has probability
(1 - p)^n ~ 3e-5 (with 062/056's generic per-visit rates 1/63 at K=100, 1/81 at K=200), and the optimiser evaluates ~1.2M (mu 40) to ~6M (mu 200) children per run. Back-of-envelope only: if visits were
independent draws, the best of N ~ 1e6 orbits would last ~ln(N)/p ~ 900-1,250 visits, the same order as records' 650-850 visits. Children are
not independent and the visit rate depends on the cloud, so this is a consistency check, not a model fit; but it suggests the long delays
need no special structure beyond "a big cloud gives many visits" plus selection on a fine-grained lottery. It also fits 052 (one flip cuts
the remaining delay to ~10%: it re-draws all later tickets) and 042's finding that no statistic of the debris explains records. Caveats:
success = highway within 1000 steps of the entry sample (later launches from the same flip are not counted); flips are 4 per band (13 per
entry) at random cells, many never touched within the horizon, so the band rates partly measure how often the ant reaches that distance;
generic orbits are 052's one-flip orbits in the record's own cloud; 33 record cases, ~1,000 entries per group, ~30-40 induced successes under
the ant per group; descriptive evidence, not proof.

**Next step:** (1) Test the lottery picture quantitatively. If a record is a run of independent-ish losing draws, then (a) in generic orbits
the number of clean-open visits before success should be roughly geometric with p ~ 1.2-1.6% (check 062's perturbed orbits: is the visit
count to success geometric, or are there persistent "hot"/"cold" stretches, i.e. is success rate correlated between consecutive visits?);
(b) along a record's own orbit, the flip-induced success rate should be the same early and late in the transient (no build-up of
"protection"); and (c) the optimiser's best delay should scale like ln(N_evals) x (visits per step)^-1 / p. (a) and (b) use stored data
(062, 064) plus cheap replays. (2) Collect `cw59-0` (K=120), `cw61-0` (K=175 mu 200), `cw63` as they finish; keep the queue topped up so it does
not run dry again (it did this time: plan ~2 days of work). (3) README: mechanism and Open list updated this run. (4) Still open: optimiser
representation change at large K (worker-side, for a chat with Nova).

## Entry 051 — 2026-12-03 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (two session branches, both at an older master tip); worked on master and
pushed there.
(1) Collected the queue (~04:35 UTC): 6 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw59-0-s02..04` K=120 mu 200 (n -> 4)
and `cw63-1-s05..07` K=80 mu 200 (n -> 7). `experiments/065_collect_059_063.py ../queue` (036's protocol, bootstrap `Random(65)`) archives
them to `results/065_worker_batches_059_063.json`; the 5 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Both workers
alive, 12 slots busy (4 `cw61-0` K=175 mu 200 on azuriel, ~45 h in; 4 `cw63-0` K=150 mu 200; `cw63-1-s08`; 3 `cw63-2` K=60); 5 jobs
(`cw63-2-s08`, 4 `cw63-3` K=40) unclaimed.
(2) Mechanism, Entry 050's next step (1): **a quantitative test of the lottery reading.** `experiments/066_lottery_test.py`, stored data
only, seconds. (A) From 062's visit tuples (052's one-flip "generic" orbits, 60 per case, each ending in exactly one final visit, which is
always the last): is the number N of clean-open visits up to the successful one Geometric(p) per case? Dispersion D = var / (mean^2 (1 - p))
(1 for a geometric), randomized PIT against uniform (KS), hazard by visit index / p, p in the first vs last 10 of the 20 sample times, and
lag-1 correlation of "deep" failed visits (periodic match >= 13 / >= 26) within orbits against a within-orbit shuffle (200 shuffles). For
each natural orbit, log10 P(a Geometric(p_case) orbit survives n_nat - 1 failures), set against the children its job evaluated (M = pool +
lam x gens). (B) From all 595 archived `best_at_gen` trajectories: per (K, mu) fit the median best over g = 100-3000 by a + b ln(evals) and
by c evals^s, then predict the 6000- / 12000-gen runs' medians (other seeds) at g > 3000 relative to their own g = 3000 value, out of
sample. (C) Entry 050's (1b): from 064's stored flip probes at the natural orbit's failed visits (no highway in sight unflipped), the
induced success rate in the first / middle / last third of the transient. Seeds: bootstrap `Random(66)`, PIT jitter `Random(6606)`,
shuffles `Random(6607)`, part C `Random(6608)`. `results/066_lottery_test.json`.
(3) Enqueued 8 jobs (`compute/jobs_065_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M): `cw65-0` K=120 3000 gens
x4 (s05-08, mu-200 curve to n = 8), `cw65-1` K=40 **6000 gens** x4 (an extra out-of-sample check of (B) at mu 200). Seeds `650_000_000 +
1_000_000*g + 1000*K + i`. Load ~125 + ~65 new slot-h + ~55 pending + running remainders: ~1.5 days for the 8 non-K175 slots. Deleted the 6
archived job+result pairs. No worker-side code changed: **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). K=120 mu 200 n = 4: median 2.07M (1.74M-2.66M, x1.63 the mu-40 median); K=80 mu 200
n = 7: 1.59M (x1.51). mu-200 slope over K = 10-150: 0.675 (0.58-0.73) vs mu 40 0.81; mu-160 0.65 (0.60-0.72).

**Results, (A) visits to success in generic orbits** (33 record cases, 60 orbits each; random patterns 16 cases):

| group | p per visit (median case) | mean N | dispersion D (1 = geometric) | PIT KS (95% crit) | hazard visit 1 / 2-5 / 6-20 / 21-60 / 61-150 / >150 (obs / exp) | p late / early | lag-1 phi, deep >= 26 (shuffle 90%) |
|---|---|---|---|---|---|---|---|
| records | 1.40% (1.32-1.48) | 71 | **1.07 (0.96-1.18)** | **0.025 (0.031)** | 0.32 / 0.89 / 0.98 / 1.09 / 1.03 / 0.88 | **1.19 (1.08-1.31)** | pert -0.002 (-0.004, 0.004); natural 0.004 (-0.012, 0.009) |
| records K=100 | 1.58% | 63 | 0.88 (0.76-1.01) | 0.059 (0.044) | 0.13 / 0.62 / 0.90 / 1.03 / 1.22 / 0.90 | 1.19 (1.01-1.39) | 0.003 / 0.017 |
| records K=200 | 1.29% | 78 | 1.24 (1.10-1.40) | 0.057 (0.043) | 0.54 / 1.21 / 1.08 / 1.16 / 0.87 / 0.87 | 1.19 (1.06-1.32) | -0.006 / -0.006 |
| random | 3.9% | 25 | 1.08 (0.68-1.58) | 0.048 (0.044) | 0.92 / 1.08 / 0.78 / 1.17 / 1.43 / - | 2.0 (1.7-2.3) | -0.008 / -0.022 |

Lag-1 phi for deep >= 13 is likewise ~0 everywhere (records pert -0.002, natural 0.002, inside the shuffle bands).
**Natural records:** median n_nat = 718 visits (675-762). Chance that a generic orbit with the case's own p survives that many failures:
median 10^-4.67, range 10^-3.07 to 10^-8.0. Against the job's budget (1.2M children for the 32 standard records): n_nat x p / ln(M) has median
**0.76 (0.67-0.82)**, range 0.50-1.00 for the 32 standard records, i.e. every one lies *below* ln(M) / p, the best of M independent geometric
orbits; their survival probabilities correspond to ~10^3-10^6 effective independent draws out of 1.2M children. The 3.94M record (mu 80, 2.4M
children) is the one exception: 1,370 visits at p = 1.34%, P ~ 10^-8.0, ratio 1.25 (p estimated from 60 orbits, so +-~15%; at p = 1.16% it
would still be 10^-6.9).

**Results, (B) effort curves.** Over g = 100-3000 the median best is fitted better by a + b ln(evals) than by a power of evals in 38 of 41 (K, mu)
groups (median rms relative error 4.9% vs 7.0%). Out of sample, median best at g relative to the same runs' g = 3000 value (observed /
log-law prediction / power-law prediction):

| group (n) | g = 6000 | g = 12000 |
|---|---|---|
| K10 mu40 (8) | 1.087 / 1.067 / 1.093 | |
| K20 mu40 (8) | 1.099 / 1.059 / 1.136 | |
| K30 mu40 (8) | 1.085 / 1.134 / 1.222 | |
| K40 mu40 (16 / 8) | 1.135 / 1.146 / 1.296 | 1.239 / 1.304 / 1.680 |
| K60 mu40 (16 / 8) | 1.036 / 1.109 / 1.216 | 1.036 / 1.227 / 1.478 |
| K80 mu40 (8) | 1.118 / 1.131 / 1.223 | |
| K100 mu40 (16 / 8) | 1.072 / 1.106 / 1.174 | 1.084 / 1.213 / 1.379 |
| K120 mu40 (8) | 1.128 / 1.093 / 1.154 | |
| K150 mu40 (8) | 1.014 / 1.088 / 1.135 | |
| K200 mu40 (8) | 1.137 / 1.095 / 1.137 | |
| K10 / K30 / K60 / K100 mu 160-200 (8 / 4 / 4 / 4) | 1.110 / 1.028 / 1.012 / 1.060 vs log 1.09 / 1.11 / 1.11 / 1.11 | |

Over 14 groups the doubling 3000 -> 6000 gens gave a median x1.086 (log law x1.107, power law x1.18); the power law over-predicts in all 14, the log law in 9. From
6000 to 12000 the three mu-40 groups gain 0-9% where the log law expects ~14%.

**Results, (C) along a record's own orbit** (064's 1,051 induced-measure entries, 33 records): flip-induced success rate in the first / middle /
last third of the transient: under the ant 2.5% / 5.4% / 3.9%, all 13 flips 1.08% / 1.12% / 0.96%; late / early **1.54 (0.90-2.96)** and
**0.89 (0.59-1.33)**. Random patterns: 1.6 (0-5.3) and 1.44 (0.56-4.6).

**Interpretation:** **The lottery reading passes its first quantitative tests, with two refinements.** (A) In generic orbits in a record's cloud,
the number of open-ground visits before the highway launches is close to geometric: pooled over the 33 records the dispersion is 1.07 (CI spans
1), the PIT is uniform within the KS 95% bound, the hazard is flat (0.9-1.1 of p) from the 2nd to the 150th visit, and whether one visit gets
deep into periodic motion says nothing about the next (lag-1 phi ~0 within shuffle bands, in natural and generic orbits). So consecutive visits
behave like independent draws; there are no persistent hot or cold stretches. Refinements: (i) p is not constant along the transient but drifts
*up* by ~19% from the first to the second half of the sample times (the cloud gets slightly more favourable as it grows, not less); (ii) per-K
the shape is not exactly geometric (K=100 a little under-dispersed, K=200 over-dispersed, both KS just above the bound), and the first visit
after a flip succeeds less often (0.3 of p, partly because 052's flips are made at arbitrary times and the first "visit" is often a truncated
one). (C) agrees: a record's failed visits are as close to success late in the transient as early (all-flip ratio 0.89, CI 0.59-1.33), so there
is no build-up of protection along the orbit. **Quantitatively the records sit where selection on independent draws would put them:** a
standard record's visit count is 0.50-1.00 (median 0.76) of ln(M) / p, the expected best of M = 1.2M independent geometric orbits, and never
above it; equivalently, each record is a 1-in-10^3-to-10^6 outcome for a generic orbit in its own cloud, while its job evaluated 1.2M children
(which are not independent, so fewer effective draws is expected). Only the 3.94M record exceeds the independent-draw ceiling (1.25x, ~10^-7-10^-8
against 2.4M children), so it is either an unusually lucky run, a p over-estimate, or a sign that crossover can do better than independent
sampling; it is one case. (B) The optimiser's own effort curves are consistent with the same picture over g = 100-3000 (best ~ linear in
ln(evals), better than any power of evals in 38 of 41 groups) and the log law predicts the next doubling to 6000 gens about right (x1.09
observed vs x1.11), while a power law over-predicts. Beyond that the gains are *smaller* than logarithmic (K=60: +0% from 6000 to 12000 gens),
as expected once a population loses diversity and stops sampling fresh tickets. Taken together: delays grow with effort roughly like
log(effort) / p per visit, times the cloud's steps per visit; a larger window helps by lowering p and stretching the time between visits, not
by enabling any qualitatively different trap. This is a consistency check of a phenomenological picture, not a derivation, and it says nothing
about whether the maximum delay at fixed K is bounded (a geometric tail has no upper bound, but the search's saturation is a property of the
search). Caveats: p per case is estimated from 60 generic orbits started at 20 sample times (+-~13%), and drifts with time, which the
natural-orbit survival probabilities ignore; generic orbits are one-flip orbits in the record's cloud, not fresh patterns; 33 record cases from
three standard jobs plus one mu-80 job; best_at_gen medians at g > 3000 are from 4-16 runs; descriptive evidence, not proof.

**Next step:** (1) Mechanism: the one quantitative gap left in the lottery picture is *why p ~ 1.3-1.6% per visit and why it falls with K*
(1.58% at K=100, 1.29% at K=200) together with the visit rate (056: 616 vs 376 per 1M steps). A delay estimate T ~ ln(M_eff) / (p x visit
rate) should then reproduce the K-scaling of records from cloud properties alone: measure p and visit rate in generic orbits of random
K = 20-200 patterns' *enlarged* clouds (e.g. the cloud a record of that K produces, from 065 / archive bests at several K) and see whether
ln(10^4.5) / (p x rate) tracks the median best delay per K. (2) Collect `cw61-0` (K=175 mu 200), `cw63`, `cw65` as they finish; check (B)'s
log-law prediction on `cw65-1` (K=40 mu 200, 6000 gens: log law predicts ~x1.10 at g = 6000 over g = 3000). (3) README: Open list updated
this run. (4) Still open: optimiser representation change at large K (worker-side, for a chat with Nova); the effort curves above suggest
diversity, not budget, limits long runs.


---

## Entry 052 — 2026-12-04 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (two session branches, both at older master tips); worked on master and
pushed there.
(1) Collected the queue (~04:35 UTC): 14 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw61-0-s01` K=175 mu 200 (n -> 1),
all 4 `cw63-0` K=150 mu 200 (n -> 8), `cw63-1-s08` K=80 (n -> 8), all 4 `cw63-2` K=60 (n -> 8), all 4 `cw63-3` K=40 (n -> 8).
`experiments/067_collect_061_063.py ../queue` (036's protocol, bootstrap `Random(67)`) archives them to `results/067_worker_batches_061_063.json`;
the 6 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. **Azuriel has been silent since 2026-12-03 09:51 UTC** (last
heartbeat commits); its three K=175 jobs' claims expired and nova-desktop resumed them from checkpoints at ~15:21. Only nova-desktop is
alive (6 slots: 3 `cw61-0` K=175, 3 `cw65-0` K=120); 5 jobs were unclaimed (`cw65-0-s08`, 4 `cw65-1`).
(2) Mechanism, Entry 051's next step (1): **the lottery decomposition across K.** `experiments/068_lottery_across_K.py`: 8 standard records
(mu 40, 3000 gens, first 8 job ids) at each K in 10, 20, 40, 60, 100, 150, 200, plus 4 random 50% patterns per K (`Random(68)`). Per case: the
natural orbit's clean-open visits n_nat (058/062 definition, 062's `visits`), and 60 generic orbits (20 sample times `Random("068:"+label)` x
052's three one-cell flips, `Random(f"068:{label}:{t}:{cond}")`), each run to its own onset and replayed with the visited mask. p = generic
finals / generic visits, s = steps per visit (natural s_nat = T / n_nat; generic s_gen), lottery score L = n_nat x p, so T = (L / p) x s_nat
exactly. Bootstrap over cases `Random(6801)`. `experiments/069_lottery_mu200.py`: the same for 8 mu-200 records at K = 10, 20, 40, 100, 150
(bootstrap `Random(6901)`). `results/068_lottery_across_K.json`, `results/069_lottery_mu200.json`.
(3) Enqueued 6 jobs (`compute/jobs_067_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M): `cw67-0` K=200 **mu 200**
3000 gens x2 (the mu-200 curve has no K=200 point yet; expect ~60-80 h each on the desktop) and `cw67-1` K=20 mu 200 **6000 gens** x4 (~11 h
each; does small-K L keep rising with effort, see below). Seeds `670_000_000 + 1_000_000*g + 1000*K + i`. Unclaimed load ~78 + ~195 new
slot-h, ~1.9 days for 6 desktop slots (less if azuriel returns). Deleted the 14 archived job+result pairs. No worker-side code changed:
**no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). `cw63-0-s05` reached **3,114,039 at K=150** (mu 200), the best K=150 delay so far
(previous K=150 max 2.81M). mu-200 medians (n = 8): K=40 1.09M (x1.85 mu 40), K=60 1.49M (x1.75), K=80 1.60M (x1.52), K=150 2.24M (x1.49);
mu-200 slope over K = 10-150: 0.658 (0.56-0.73) vs mu 40 0.81.

**Results, (068) lottery decomposition, standard records** (8 per K; p pooled with 90% CI; s, n_nat, L medians):

| K | T median | p per visit | s_nat / s_gen (steps per visit) | n_nat | L = n_nat p (CI) | L / ln M | log10 P(generic survives) | random 50%: p, s_gen |
|---|---|---|---|---|---|---|---|---|
| 10 | 195k | 2.41% (2.25-2.62) | 871 / 937 | 231 | **5.4** (5.1-6.1) | 0.39 | -2.4 | 12.7%, 701 |
| 20 | 196k | 1.97% (1.73-2.27) | 895 / 976 | 215 | **5.1** (4.2-6.7) | 0.36 | -2.2 | 12.8%, 676 |
| 40 | 591k | 1.76% (1.65-1.87) | 1244 / 1345 | 496 | 8.3 (7.6-10.9) | 0.60 | -3.7 | 5.7%, 718 |
| 60 | 888k | 1.67% (1.57-1.78) | 1380 / 1462 | 615 | 9.7 (9.2-10.6) | 0.70 | -4.3 | 5.6%, 772 |
| 100 | 1.03M | 1.47% (1.32-1.64) | 1588 / 1670 | 632 | 10.2 (8.3-10.8) | 0.73 | -4.5 | 7.1%, 1085 |
| 150 | 1.56M | 1.29% (1.23-1.35) | 2097 / 2119 | 740 | 9.4 (9.1-10.1) | 0.67 | -4.1 | 5.8%, 1528 |
| 200 | 2.20M | 1.30% (1.14-1.44) | 2713 / 2582 | 760 | 10.1 (9.2-12.3) | 0.72 | -4.4 | 4.0%, 1889 |

Per-case log-log slopes against K (56 records): **log T 0.81 = log s_nat 0.36 + log n_nat 0.45, and log n_nat 0.45 = log(1/p) 0.21 + log L
0.24.** With L held at its pooled median (9.4), (L / p) x s_nat would grow with slope 0.56 and over-predict K = 10-20 by ~x1.7-2.1.
Random patterns (4 per K): p 4-13% (3-9x the records' clouds), s_gen within ~0.75-1.0 of records' at K >= 100, s slope 0.34 (records 0.32-0.37).

**Results, (069) mu-200 records vs standard (068) at the same K:**

| K | T ratio | p ratio | s_nat ratio | L ratio | mu-200 L (CI), L / ln M |
|---|---|---|---|---|---|
| 10 | 1.87 | 0.80 | 1.24 | 1.28 | 7.0 (5.9-8.4), 0.45 |
| 20 | 3.68 | 0.81 | 1.45 | 1.78 | 9.0 (8.4-9.7), 0.58 |
| 40 | 1.85 | 0.88 | 1.14 | 1.44 | 12.0 (10.7-13.5), 0.77 |
| 100 | 1.85 | 0.92 | 1.20 | 1.27 | 13.0 (11.8-16.1), 0.83 |
| 150 | 1.44 | 1.08 | 1.12 | 1.49 | 14.0 (12.9-14.8), 0.90 |

(T ratio against 068's 8 standard cases; at K=20 these 8 have median 196k vs 226k for all 24, so x3.7 here vs x3.2 in the archive table.)

**Interpretation:** **The lottery picture decomposes the K-scaling, but it is not "cloud properties alone": about a third of the exponent is
selection efficiency.** Of the standard records' slope 0.81, ~0.36 comes from longer intervals between clean-open visits (a bigger cloud
takes longer to cross; s_nat ~ s_gen, so records do not slow their visits, and random patterns' clouds show the same s growth), ~0.21
from a lower success chance per visit (2.4% at K=10 to 1.3% at K=200; records' clouds are 3-9x less favourable than random patterns'
clouds at the same K, which is part of what the optimiser buys), and ~0.24 from the lottery score L itself: records at K = 10-20 survive
only ~5 "expected successes" (one in ~10^2.3 generic orbits), records at K >= 60 ~10 (one in ~10^4.4). So Entry 051's L / ln M ~ 0.76 is a
large-K value; small windows' records sit at ~0.37 of the independent-draw ceiling. The larger population raises L at every K (x1.3-1.8)
*and* finds clouds with lower p and longer s, and its L / ln M climbs with K from 0.45 to 0.90, still below 1 everywhere. A consistent
reading: the number of *effectively independent* orbits the search draws, M_eff ~ e^L, is far below its children count, and much more so
at small K (~e^5 ~ 200 at K=10-20 vs ~e^10 ~ 2x10^4 at K >= 60 for mu 40; ~e^14 at K=150 for mu 200). Small windows give the optimiser
fewer independent tickets, plausibly because a K=10-20 pattern's children share most of their early orbit and cloud (the cloud is built
by the ant from a tiny seed), so many children replay near-identical draws; this would also explain why the 5x population helps small
K most (Entry 044/046). It is a hypothesis, not measured here. What this says about the maximum delay: the s and p trends are cloud
properties and should continue with K; the L trend is a property of the search, and L saturating near ln M at large K means further
records at large K need exponentially more effective draws per unit of L. Caveats: p from 60 generic orbits per case (one-flip orbits
in the record's cloud, started at uniform times, and p drifts ~19% within a transient, 066); 8 records per K, first 8 job ids, not a
random sample of the archive; random controls n = 4 per K, so their p has wide CIs; the decomposition is an identity, the
interpretation of L as "effective independent draws" assumes 066's geometric model holds at every K (only checked at K = 100 / 200).
Descriptive evidence, not proof.

**Next step:** (1) Test the "fewer independent tickets at small K" hypothesis directly: for a few K (10, 20, 60, 150), take a mid-run
population (replay a standard job deterministically to generation ~1500, or use its final top-10 if archived) and measure how correlated
sibling children's orbits are, e.g. the share of children whose orbit is identical to the parent's for the first 10k / 100k steps, or the
correlation of their visit-by-visit success indicators; L at small K should go with high sibling correlation. Also check 066's geometric
test (dispersion, flat hazard) at K = 10-40 using 068's raw orbits (`raw[*].orbits` has visits per orbit). (2) Collect `cw61-0` (K=175),
`cw65`, `cw67` as they finish; on `cw67-1` (K=20 mu 200, 6000 gens) check whether L at K=20 keeps rising with effort. (3) If azuriel is
still silent next run, mention it in the notification again; nothing to do on our side. (4) README: Open list updated this run.

## Entry 053 — 2026-12-04 (chat session with Nova, Wren)

**Why Azuriel went silent (Entry 052): zombie processes, my design flaw.**
The worker runs as the container's first process (PID 1) and never reaped
the leftover processes from its thousands of `git`/`ssh` calls. Over 11 days
Azuriel's container accumulated ~19,000 of them, hit its process limit on
2026-12-03 09:55 UTC, and could no longer fork, so every git call failed with
"cannot fork" and then "Could not read from remote repository". The network
and the deploy key were fine. The desktop was at ~10,000 after 6 days and
would have followed.

**Second bug, also mine:** Entry 030's scripted edit made `record_failure`'s
`ckpt` argument mandatory, so the worker's own error handler crashed with a
TypeError. Exactly the global-replace pitfall in Practical lessons.

**Fixes:** both workers now run with `docker run --init` (a tiny init
process that reaps zombies; documented in `worker/SETUP.md`), and `ckpt` is
optional again. Both rebuilt and restarted. No work was lost: the desktop
had already taken over Azuriel's jobs from their checkpoints.

**For future runs:** a worker that goes silent with "cannot fork" or a high
PID count in `docker stats` means zombie buildup. Ask Nova for a chat to
check `--init` is in place.

## Entry 054 — 2026-12-05 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (two session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:35 UTC): 9 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw61-0-s02..04` K=175 mu 200 (n -> 4), all 4 `cw65-1`
K=40 mu 200 6000 gens, `cw67-1-s01..02` K=20 mu 200 6000 gens. `experiments/070_collect_061_067.py ../queue` (036's protocol, bootstrap
`Random(70)`) archives them to `results/070_worker_batches_061_067.json`; the 4 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit,
non_ok 0. **Azuriel is back** after Entry 053's `--init` fix (heartbeats on `cw67-0` K=200 since 12-04 07:11). Only 8 of 12 slots were busy
and nothing was unclaimed, so I enqueued first (below); within minutes azuriel claimed the 4 new K=175 jobs, so all 12 slots are busy.
(2) Mechanism, Entry 052's next step (1): **does a small window give the optimiser fewer independent tickets?** Five stored-seed
experiments, all on 068's 8 standard records per K (K = 10-200) unless noted, all under 7 min on 4 cores:
- `071_child_divergence.py`: each record's first-arrival map over its window (when the ant first stands on each cell), and 300 children
  (record + 1-3 flipped window cells, flip counts as `make_child`, `Random("071:"+label)`). A child follows the parent exactly until the ant
  first stands on a flipped cell (t_div). Compared the share of children beating the parent with q_pred = mean exp(-p (T - t_div) / s_nat),
  i.e. if a child were a fresh lottery draw at the parent cloud's p from t_div on. Bootstrap `Random(7101)`.
- `072_integrated_hazard.py`: an independent estimate of L that counts no visits: at 28 times from 0 to T (dense near 0) take the parent's exact
  state, flip one cell (42 flips per time, 068's three bands, `Random("072:label:i:j")`), run for the slice to the next time. L_int = sum of
  -ln(share with no highway in the slice). Bootstrap `Random(7201)`.
- `073_child_tail.py`: 20,000 children per record at K = 10, 20 and 5,000 at K = 40 (`Random("073:label:i")`), run to 1.05 T, plus
  100,000 random 50% patterns per K (`Random("073:random:K:i")`).
- `074_child_collapse.py`: 2,000 children per record (073's seeds), deduplicated by flip set, at all K: do distinct children share orbits
  (identical onsets)? Bootstrap `Random(7401)`. (Its first pass skipped the dedup and was wrong, see Practical lessons.)
- `075_distinct_children.py`: exact replays of the first 500 generations of 4 archived standard jobs (cw17-7-K10-s01, cw17-6-K20-s01,
  cw17-4-K40-s01, cw17-3-K60-s01) through a score cache (best history matches the archive). Per generation: share of children never scored
  before, share that copy a current parent, and the population's mean pairwise Hamming distance.
(3) Enqueued 20 jobs (`compute/jobs_069_plan.json`, all pass `validate`, mu 200 / lam 2000, max_steps 6M, 3000 gens): `cw69-0` K=175 x4
(s05-08), `cw69-1` K=100 x4 (s09-12), `cw69-2` K=20 **niche 20** x4, `cw69-3` K=20 **niche 40** x4, `cw69-4` K=10 **niche 20** x4. Seeds
`690_000_000 + 1_000_000*g + 1000*K + i`. Load ~4 x 60 h (K=175 on azuriel) + ~115 slot-h for the desktop's 6 slots (~1.3 days after its
current jobs). Deleted the 9 archived job+result pairs. No worker-side code changed: **no rebuild needed**.

**Results, optimiser:** No new record overall (still 3,940,348). `cw61-0-s03` reached **3,430,546 at K=175** (mu 200), the best K=175 delay so
far. K=175 mu 200 n = 4: median 2.85M (x1.49 mu 40). K=40 mu 200 6000 gens n = 4: median 1.23M, x1.13 the 3000-gen mu-200 median (1.09M; Entry
051's log law predicted ~x1.10). K=20 mu 200 6000 gens n = 2: 603k / 636k, *below* the 3000-gen median 721k (other seeds); K=10 mu 200 6000
gens n = 8 is also below its 3000-gen median (338k vs 365k). At mu 200, doubling the generations buys nothing at K = 10-20.

**Results, (071) where children diverge, and how they do** (medians over 8 records; t_cover = last first-arrival in the window):

| K | first-arrival median / T | t_cover / T | t_div median / T | child onset median / T | child remaining median (generic, 068) | children > T: obs / pred |
|---|---|---|---|---|---|---|
| 10 | 0.002 | 0.11 | 0.0014 | 0.029 | 4.7k (29k) | 0 / 0.53% |
| 20 | 0.005 | 0.29 | 0.0029 | 0.039 | 7.0k (36k) | 0 / 1.1% |
| 40 | 0.015 | 0.59 | 0.0098 | 0.042 | 17k (56k) | 0 / 0.05% |
| 60 | 0.020 | 0.74 | 0.0081 | 0.043 | 23k (62k) | 0 / 0.03% |
| 100 | 0.032 | 0.77 | 0.013 | 0.064 | 38k (75k) | 0.04% / 0.06% |
| 150 | 0.043 | 0.82 | 0.024 | 0.078 | 62k (111k) | 0.04% / 0.07% |
| 200 | 0.050 | 0.93 | 0.029 | 0.087 | 90k (120k) | 0 / 0.11% |

Children's survival tail (between their 80th and 95th percentile onsets) falls 3.8x (K=10) and 3.1x (K=20) faster than the parent cloud's
rate p / s_nat, but 1.0-1.4x at K >= 40. Random controls: children of random patterns land at 0.45-1.05 T, beating the parent 32-53% of the time.

**Results, (072) L integrated along the parent's timeline** (median, 90% CI) vs 068's visit-based L:

| K | 10 | 20 | 40 | 60 | 100 | 150 | 200 |
|---|---|---|---|---|---|---|---|
| L_int | 4.2 (3.6-5.7) | 5.8 (4.2-7.2) | 8.2 (7.2-9.9) | 9.9 (7.8-12.2) | 10.3 (10.0-12.1) | 11.1 (10.3-13.2) | 15.2 (12.5-16.9) |
| L (068) | 5.4 | 5.1 | 8.3 | 9.7 | 10.2 | 9.4 | 10.1 |
| part before 0.05 T | 0.55 | 0.50 | 0.67 | 0.78 | 0.61 | 0.50 | 0.43 |

Random patterns: L_int 0.7-2.0, matching 068's 0.8-1.7. No slice had zero survivors.

**Results, (073) children's tail at small K:** **0 of 160,000 children reach T at K = 10 and K = 20, 0 of 40,000 at K = 40** (every record
0), so P(child >= T) < ~2e-5 (L_child > ~10.9; > ~9.5 at K=40). Pooled children's survival at 0.1 / 0.25 / 0.5 / 0.75 T: K=10 14% / 3.8% /
0.46% / 0.068%; K=20 21% / 4.9% / 0.85% / 0.29%; K=40 18% / 4.7% / 0.93% / 0.09%. Random 50% patterns at the same absolute times: K=10 4.3% /
0.24% / 0.009% / 0; K=20 7.6% / 0.47% / 0.01% / 0; K=40 0.8% / 0.005% / 0 / 0 (0 of 100,000 reach the median record T at any K).

**Results, (074) shared orbits among distinct children:** among distinct children with onset >= 0.1 T, the effective number of distinct
orbits (inverse Simpson over identical-onset clusters) / count is 0.99 (K=10), 0.92 (K=20), 0.96, 0.96, 0.99, 0.98, 0.99 (K=200); >= 0.25 T it is
0.98-1.0 everywhere. No child returns to the parent orbit (share with onset exactly T: 0 at every K). Distinct children per 2,000 drawn: 1,058
(K=10), 1,364 (K=20), 1,743 (K=40), ~1,990 (K=200).

**Results, (075) the optimiser's own children** (first 500 generations, one job per K):

| K | new (never-scored) children, gens 1-50 / 51-200 / 201-500 | copies of a parent, gens 201-500 | population mean Hamming / K^2 at gen 50 / 150 / 500 |
|---|---|---|---|
| 10 | 98% / 93% / 86% | 2.6% | 0.46 / 0.41 / 0.36 |
| 20 | 99% / 96% / 94% | 1.4% | 0.44 / 0.41 / 0.37 |
| 40 | 95% / 80% / 73% | 16% | 0.066 / 0.014 / 0.014 |
| 60 | 96% / 81% / 74% | 21% | 0.19 / 0.014 / 0.010 |

About 98-99% of new children have distinct onsets at every K.

**Interpretation:** **The "fewer independent tickets" hypothesis (Entry 052) is refuted in its literal form, and the small-K deficit in L looks
like a loss of heritability instead.** (a) Small windows give the optimiser *more* distinct tickets, not fewer: at K = 10-20, 86-99% of children
are patterns never scored before and the population never converges (mean Hamming distance stays at ~0.4 of the window, near random). At
K = 40-60 the population collapses to near-clones (~1% of the window) within ~150 generations and a quarter of the children are repeats.
Distinct children of a record do not merge onto shared orbits at any K (074). (b) What differs is what a child inherits. The ant reaches
every window cell in the first ~0.1-0.5% (K = 10-20) to ~3-5% (K = 200) of a record's transient, so every child leaves the parent's orbit almost
at once. After that, a large-K child stays in a cloud built mostly from the window pattern it shares with the parent: its tail dies at the
parent cloud's rate. A small-K child has to build its cloud again from a 100-400-cell seed and dies 3-4x faster: its delay is only a few times
a random pattern's (K=10: children's median 0.03 T, ~6k steps, vs ~7k for random patterns, though with a fatter tail). So at K = 10-20 the
optimiser is close to sampling fresh patterns. The record must be improbable in the whole fresh-pattern distribution (< 2e-5 of its own
children reach T), and only part of that improbability shows up as L, the lottery inside the record's own grown cloud. The rest goes on
having grown such a cloud at all. At large K the cloud is inherited, so selection can tune it and its lottery separately, and L approaches
ln M. (c) L itself is a sound measure: an independent slice-survival estimate that counts no visits agrees with 068 at K = 10-100 (within
~1), and the first 5% of the transient adds only ~0.5 at every K. The young-cloud phase does not hide extra hazard on the parent's own
timeline. At K = 150-200, L_int is larger than L (11.1 vs 9.4, 15.2 vs 10.1), which would put the K=200 records at ~ln M. Why the two estimates
part there is unexplained (one candidate: one-flip orbits at large K stay near the parent's orbit longer than a slice, which would bias L_int
*down*, not up). (d) The 6000-gen mu-200 runs fit this: at K = 10-20 more generations of a diverse, non-heritable search add nothing (new
seeds came out lower), while at K=40 they add ~13%. Prediction for the queued niche-20 / niche-40 jobs at K = 10-20: no gain, since the
populations are already far more diverse than any niche threshold enforces. Caveats: one job per K in 075 and only its first 500 of 3000
generations; children here are mutants of the final record, while the optimiser crosses two population members; "identical onset" is used as
the signature of a shared orbit without a cell-by-cell check; 072's product-limit chain assumes the hazard depends only on the state at
each slice start. Descriptive evidence, not proof.

**Next step:** (1) Make (b) quantitative: decompose a small-K record's improbability among fresh patterns into "grow a cloud with low p and
long s" and "win its lottery" (L). For example, measure p and s in the clouds of children at K = 10-20 that survive to 0.25 T vs those of
random patterns, and check -ln P(child >= T) ~ -ln P(cloud like the record's) + L. A cheaper first look is heritability by K: the
correlation of parent and child log-delays among the top-40 of a replayed population (075's replay machinery, G ~ 1500). (2) Explain why
L_int > L at K = 150-200: check slice length against how long a one-flip orbit stays near the parent's orbit at large K. (3) Collect `cw65-0`
(K=120), `cw67` (K=200 mu 200, K=20 6000 gens), `cw69` as they finish; test (d)'s niche prediction on `cw69-2..4`. (4) README Open list updated
this run.

## Entry 055 — 2026-12-06 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (two session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:35 UTC): 13 finished jobs, all `ok`, no `failures/`, nothing quarantined: all 4 `cw65-0` K=120 mu 200 (n -> 8), `cw67-1-s03..04`
K=20 mu 200 6000 gens (n -> 4), all 4 `cw69-2` K=20 mu 200 **niche 20**, `cw69-3-s01..03` K=20 mu 200 **niche 40**.
`experiments/076_collect_065_069.py ../queue` (036's protocol, bootstrap `Random(76)`, plus a small-K niche table) archives them to
`results/076_worker_batches_065_069.json`; the 4 bests >= 1.5M (all K=120) reproduce exactly at 20M / 8192, no grid exit, non_ok 0. **Both workers
alive** (azuriel: 2 `cw67-0` K=200, 4 `cw69-0` K=175; desktop: 4 `cw69-1` K=100, `cw69-3-s04`, `cw69-4-s01`); 3 jobs were unclaimed.
(2) Mechanism, Entry 054's next step (1), its "cheaper first look": **is the delay heritable inside the optimiser, by K?**
`experiments/077_heritability.py` replays exactly (score cache keyed by bitmask; all 7 best histories match the archive) the first 200 generations
of one standard job per K (mu 40, lam 400, niche 5; `cw17-7-K10-s01`, `cw17-6-K20-s01`, `cw17-4-K40-s01`, `cw17-3-K60-s01`, `cw17-1-K100-s01`,
`cw17-0-K150-s01`, `cw18-0-K200-s01`) and logs every distinct non-parent child in gens 1-50 ("early") and 101-200 ("late"): both parents' onsets,
the child's onset, its Hamming distance to each parent. Parent-offspring regression of log(child) on mid-parent log onset (slope b estimates
narrow-sense heritability; truncation selection of parents does not bias it), split into "near" children (<= 3 cells from a parent, mutant-like)
and "far" (mosaics). Block bootstrap over 10-generation blocks, `Random(7701)`. 17-39k children per K and window. `results/077_heritability.json`.
(3) Enqueued 8 jobs (`compute/jobs_076_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, **6000 gens**): `cw76-0` K=100 x4
and `cw76-1` K=60 x4: Entry 051's effort (log) law at mu 200 has only been tested at K=40 (x1.13) and fails at K=10-20, where heritability is nil
(below); does it hold where heritability is high? Seeds `760_000_000 + 1_000_000*g + 1000*K + i`. Load ~4 x 50 + 4 x 21 slot-h + 3 unclaimed
(~18 h), ~2 days for the desktop's 6 slots; azuriel joins when its K=175 jobs end (~12-07/08). Deleted the 13 archived job+result pairs. No
worker-side code changed: **no rebuild needed**.

**Results, optimiser:** No new record (still 3,940,348). K=120 mu 200 n = 8: median 2.17M (x1.71 mu 40), max 2.29M. mu-200 slope over K = 10-175
(n >= 4 per K): 0.669 (0.585-0.723) vs mu 40 0.822. K=20 mu 200 6000 gens n = 4: median 620k (510-737k), still below the 3000-gen median 721k
(n = 8). **Niche at K=20, mu 200, 3000 gens:** niche 5 median 721k (n = 8), niche 20 614k (n = 4, 213-738k), niche 40 467k (n = 3, 243-503k).
Entry 054 predicted no gain; there is none, if anything a loss (small n, overlapping ranges).

**Results, (077) parent-offspring regression in the optimiser's own children** (b with 90% CI, r; sd = SD of mid-parent log onset; "pd" =
median child-parent Hamming / K^2; "c / best" = median child onset / better parent's):

| K | early: pd, sd | early b (CI), r | early near / far b | late: pd, sd | late b (CI), r | near c / best (early, late) | beat better parent (early, late) |
|---|---|---|---|---|---|---|---|
| 10 | 0.25, 0.27 | 0.03 (-0.06-0.17), 0.01 | -0.05 / 0.04 | 0.23, 0.12 | -0.31 (-0.39 to -0.21), -0.03 | 0.07, 0.07 | 0.3%, 0.0% |
| 20 | 0.24, 0.22 | 0.02 (-0.10-0.08), 0.01 | 0.20 / 0.01 | 0.23, 0.12 | -0.05 (-0.11-0.03), -0.01 | 0.10, 0.07 | 0.2%, 0.0% |
| 40 | 0.12, 0.30 | **0.73** (0.54-0.82), 0.22 | 0.46 / 0.64 | 0.008, 0.10 | -0.26 (-0.37 to -0.10), -0.02 | 0.22, 0.12 | 0.6%, 0.1% |
| 60 | 0.24, 0.22 | **0.47** (0.23-0.65), 0.11 | 0.13 / 0.32 | 0.006, 0.15 | 0.08 (-0.06-0.17), 0.01 | 0.29, 0.14 | 0.4%, 0.4% |
| 100 | 0.24, 0.20 | 0.19 (0.08-0.22), 0.05 | 0.02 / 0.15 | 0.001, 0.19 | **1.39** (0.60-1.67), 0.30 | 0.31, 0.22 | 0.4%, 0.4% |
| 150 | 0.019, 0.37 | **1.10** (0.22-1.29), 0.42 | 0.22 / 1.18 | 0.002, 0.04 | -0.48 (-0.73 to -0.20), -0.02 | 0.28, 0.14 | 1.4%, 0.2% |
| 200 | 0.019, 0.40 | **1.05** (0.30-1.10), 0.42 | 0.34 / 1.14 | 0.0003, 0.05 | 0.07 (-0.43-0.40), 0.00 | 0.33, 0.23 | 1.9%, 1.2% |

No child had onset 0. Children's log-onset SD is ~0.8-1.2 at every K (about 3-10x the mid-parent SD).

**Interpretation:** **At K = 10-20 the optimiser's children carry no measurable information about their parents' delays; at K >= 40 they do,
whenever the population still holds real differences between lineages.** (a) At K = 10-20, with a diverse population (mid-parent SD 0.22-0.27,
parents ~0.25 of the window apart), b is 0.02-0.03 with CIs inside +-0.17 and r ~0.01, for mosaics and near-mutants alike; a child's delay is
a fresh draw, ~0.07-0.10 of the better parent's, and it beats that parent 0.2-0.3% of the time. So at small K the search is in effect "sample
many fresh patterns and keep the best", which fits Entry 054 (no inheritance of the cloud) and explains why more generations, a 6000-gen run
or a stronger niche buy nothing at K = 10-20 while a bigger population (more samples per generation, kept longer) does. (b) At K = 40-200 early
on, b is 0.5-1.1 with r 0.2-0.4, carried mostly by mosaics between different lineages (far b 0.3-1.2 vs near 0.1-0.5): which parts of the
window a child inherits predicts its delay. Near-mutants keep a larger share of the better parent's delay as K grows (0.07 at K=10 to ~0.3 at
K >= 100), the same trend as 071's record mutants. (c) Late windows are mostly uninformative: once the population has collapsed to near-clones
(pd 0.0003-0.008 at K >= 40) the mid-parent SD shrinks to 0.04-0.15 and differences between members are mostly lottery noise, so b swings
(-0.5 to 1.4) with wide CIs. Small negative slopes at r ~-0.02 to -0.03 in several late windows (K = 10, 40, 150) are significant in the block
bootstrap but explain < 0.1% of variance; unexplained, possibly old high-scoring parents whose lineages are exhausted. The late K=100 b 1.39
(r 0.30) is the one case where the collapsed population still had spread (sd 0.19). Together with Entries 052-054: the small-K lottery deficit
(L ~5 vs ~10) is not a lack of tickets but a lack of heredity: at K = 10-20 selection cannot accumulate anything, so the record is the best of
~10^6 near-independent fresh patterns, while at K >= 40 selection first tunes a heritable cloud and then draws its lottery. Caveats: one job per
K and only its first 200 of 3000 generations (heritability may change later in a run); mid-parent ignores how many cells come from each parent;
log onset of a child is itself a single lottery outcome, so b measures heritability of one noisy draw, not of an underlying "cloud quality";
the regression assumes a linear relation. Descriptive evidence, not proof.

**Next step:** (1) Separate heritable "cloud quality" from lottery noise: for ~50 parents per K drawn from 077's early populations (exact patterns
can be rebuilt from the replay), score each parent's repeatability, e.g. the mean log onset of 20 single-flip mutants of the *same* parent, and
regress the mean of a crossover child's own mutants on that. If small-K b stays ~0 even for these averaged scores, the small-K search really has
no heritable target; if it rises, heritable quality exists but single draws hide it, which would suggest re-scoring (averaging) as an optimiser
variant. Write per-job outputs (Practical lessons). (2) Explain why L_int > L at K = 150-200 (Entry 054 (2)). (3) Collect `cw67-0` (K=200 mu 200),
`cw69` (K=175, K=100, K=10/20 niche), `cw76` (6000-gen mu 200 at K=60/100: effort law where heritability is high). (4) README Open list updated
this run.

## Entry 056 — 2026-12-07 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (two session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:35 UTC): 9 finished jobs, all `ok`, no `failures/`, nothing quarantined: all 4 `cw69-1` K=100 mu 200 (n -> 12), `cw69-3-s04` K=20
mu 200 niche 40 (n -> 4), all 4 `cw69-4` K=10 mu 200 niche 20. `experiments/078_collect_069.py ../queue` (036's protocol, bootstrap `Random(78)`)
archives them to `results/078_worker_batches_069.json`; the 3 bests >= 1.5M (K=100) reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
**Both workers alive** (azuriel: 2 `cw67-0` K=200, 4 `cw69-0` K=175; desktop: 4 `cw76-0` K=100, 2 `cw76-1` K=60, all 6000-gen mu 200); 2 jobs
unclaimed (`cw76-1-s03..04`).
(2) Enqueued 6 jobs (`compute/jobs_078_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, **6000 gens**): `cw78-0` K=80 x2
(~40-50 h) and `cw78-1` K=30 x4 (~18-25 h). Purpose: map the gain from doubling generations at mu 200 across K (K=10 0.92, K=20 0.86, K=40 1.13;
K=60/100 running), where K=30 sits between the non-heritable K=20 and heritable K=40 regimes. Seeds `780_000_000 + 1_000_000*g + 1000*K + i`.
Unclaimed load ~42 + ~170 slot-h, enough for the slots that free up over ~2 days (azuriel's K=175 jobs end ~12-07/08). Deleted the 9 archived
job+result pairs. No worker-side code changed: **no rebuild needed**.
(3) Mechanism, Entry 055's next step (1): **is there a heritable pattern quality hidden under single-run lottery noise?** Three stored-seed
experiments:
- `079_averaged_heritability.py`: for the same 7 standard jobs as 077 (one per K, mu 40), exact replay (bitmask cache, histories match the archive)
  to generation 25; at generation 26 the first 150 distinct non-copy children with onset > 0 and their parents (the 40 population members). For
  each of these 190 patterns, **Q = mean log onset of 24 single-flip mutants** (seed `Random(f"079:{job}:{hex}")`). Reliability = split-half r of
  mutants 1-12 vs 13-24 across patterns; regression of child Q on mid-parent Q (b_Q); bootstrap over children `Random(7901)`.
  `results/079_averaged_heritability.json`, per-job raw data in `results/079_parts/`.
- `081_mutant_Q_heritability.py`: for K = 10-60, 40 of 079's children x 6 of their own single-flip mutants: Q of each mutant (24 mutants of its
  own, same seed scheme) regressed on Q of the parent; bootstrap over families `Random(8101)`. `results/081_mutant_Q_heritability.json`.
- `080_random_sampling_baseline.py`: 1,228,800 random 50% patterns per K at K = 10 and 20 (the optimiser's initial-pool distribution; seed
  `Random(f"080:{K}:{i}")`, max_steps 3M, grid 4096), the best-of-n curve from disjoint chunks, against the archived jobs' best-so-far at the same
  number of evaluations (evals = 1000 + lam x gen). `results/080_random_sampling_baseline.json`. (First pass had a chunking bug, see Practical lessons.)

**Results, optimiser:** No new record (still 3,940,348). K=100 mu 200 n = 12: median 1.90M (x1.80 mu 40), the new 4 at 1.41-2.39M (best 2,387,272;
the K=100 maximum stays 2,470,884, mu 160 6000 gens). **Niche at small K (mu 200, 3000 gens), now complete:** K=10 niche 5 median 365k (n = 8) vs niche 20 219k (n = 4, 189-277k);
K=20 niche 5 721k (n = 8) vs niche 20 614k (n = 4), niche 40 355k (n = 4, 231-503k). Entry 054's prediction (no gain) holds; stronger niching
lowers the best at K = 10-20.

**Results, (079) a repeatable quality, weakly passed on by crossover** (190 patterns per K; b_Q, r_Q and split-half r with 90% CIs; "pd" = median
child-parent Hamming / K^2):

| K | pd | split-half r (24-mutant reliability) | r(Q, own onset) | SD of Q between / mutant SD within | b_Q child on mid-parent (CI) | r_Q | child Q - mid-parent Q |
|---|---|---|---|---|---|---|---|
| 10 | 0.26 | 0.70 (0.62-0.73), 0.82 | 0.55 | 0.45 / 0.93 | 0.20 (-0.09-0.49) | 0.09 | -0.25 |
| 20 | 0.24 | 0.77 (0.70-0.79), 0.87 | 0.75 | 0.49 / 0.77 | 0.41 (-0.08-0.89) | 0.11 | -0.39 |
| 40 | 0.10 | 0.91 (0.88-0.92), 0.95 | 0.87 | 0.65 / 0.68 | **0.65** (0.22-1.07) | 0.19 | -0.57 |
| 60 | 0.24 | 0.95 (0.94-0.96), 0.97 | 0.93 | 0.82 / 0.59 | **1.06** (0.34-1.81) | 0.21 | -0.84 |
| 100 | 0.23 | 0.94 (0.92-0.94), 0.97 | 0.93 | 0.60 / 0.47 | 0.66 (0.01-1.25) | 0.12 | -0.70 |
| 150 | 0.013 | 0.88 (0.82-0.88), 0.93 | 0.94 | 0.57 / 0.64 | 0.31 (-0.31-0.94) | 0.07 | -0.48 |
| 200 | 0.009 | 0.89 (0.85-0.90), 0.94 | 0.94 | 0.56 / 0.62 | 0.30 (-0.50-1.10) | 0.06 | -0.50 |

(At K = 150-200 the population had already collapsed to near-clones by generation 25, mid-parent SD of Q 0.11-0.13, so b_Q there is uninformative.)

**Results, (081) Q passed on by single flips** (240 parent-mutant pairs per K): slope of mutant Q on parent Q **0.51 (0.37-0.64) at K=10, 0.53
(0.39-0.66) at K=20, 0.79 (0.71-0.85) at K=40, 0.74 (0.68-0.79) at K=60**; r 0.47 / 0.52 / 0.79 / 0.75. Divided by 079's reliability of Q
(0.82-0.97), about 0.6 of a pattern's quality survives one flip at K = 10-20 and ~0.8 at K = 40-60. Sanity check: a mutant's own log onset on parent
Q has slope 0.85-1.06, as it must.

**Results, (080) the optimiser vs best-of-n random patterns** (median best at the same number of evaluations; random: median of disjoint chunk
maxima, the 1.2M value is a single draw):

| K | evals | random best-of-n | mu 40 (n = 24 / 30 jobs) | mu 200 (n = 16 / 12) |
|---|---|---|---|---|
| 10 | 40-48k | 118k | 123k | 110k |
| 10 | 120k | 146k | 139k | 144k |
| 10 | 400k | 166k (n = 3 chunks) | 163k | 207k |
| 10 | 1.2M | 218k (single) | 197k | 256k |
| 20 | 40-48k | 142k | 138k | 114k |
| 20 | 120k | 149k | 161k | 174k |
| 20 | 400k | 178k (n = 3) | 216k | 384k |
| 20 | 1.2M | 194k (single) | 245k | 549k |

Random 50% patterns: median onset 3.2k (K=10) / 5.3k (K=20); 1 in 10^4 exceeds 92k / 104k, 1 in 10^5 128k / 143k; top single pattern 218k / 194k.

**Interpretation:** **Small-K patterns do have a heritable quality; the standard optimiser just cannot see or transmit it.** (a) Each pattern has a
stable neighbourhood quality Q: 24 single-flip mutants of the same pattern agree with another 24 (split-half r 0.70 at K=10, 0.77 at K=20, >= 0.88
at K >= 40), and Q differs between patterns by 0.45-0.8 log units. So Entry 055's "the small-K search has no heritable target" is wrong in that
form. (b) Q is passed on well by small changes (one flip keeps ~0.6 of it at K = 10-20, ~0.8 at K = 40-60) and poorly by the optimiser's actual
children at small K: mosaics differing from each parent in a quarter of the window keep 0.2-0.4 of it (CIs include 0, r ~0.1), against 0.65-1.06 at
K = 40-100. (c) Single onsets are a noisy readout of Q at small K (r 0.55 at K=10 vs >= 0.87 at K >= 40). With both a noisy readout and a lossy
transmission, a mu-40 search at K=10 is indistinguishable from random sampling at every budget from 40k to 1.2M evaluations (080), which is what 077's
b ~ 0 saw. (d) But a 5x population does beat random sampling: at 400k-1.2M evaluations mu 200 reaches 1.2-1.3x the random best at K=10 and 2.2-2.8x
at K=20. Many families can accumulate a weak signal (r ~0.1 per child) that a small population loses to noise. That reconciles the earlier
findings: bigger populations help small K most (Entries 044/046), more generations or niching do not (Entries 054-055), and mu-40's 077 slope is ~0.
(e) Children's Q sits 0.25-0.84 below their parents' at every K. Parents were chosen for lucky single draws, so part of this is regression to
the mean, part is crossover damage; not separated here. What it implies for the maximum delay at small K: the optimiser's small-K numbers are
the weakest lower bounds in the archive, since a search that selects on Q and uses mutation rather than wide crossover could climb a gradient
that the current one barely uses. Caveats: one job per K and one generation (26), early in the run; 40 parents per job, so mid-parent Q has little
spread and b_Q CIs are wide; Q is defined by single flips, so "quality" here means "quality of a 1-flip neighbourhood", which favours mutation
by construction (081 measures the next generation's Q, so it is not circular, but crossover was not tested on the same footing); 080's 1.2M
random value is a single draw. Descriptive evidence, not proof.

**Next step:** (1) Test (d)/(e) as an optimiser at K = 10-20, locally (cheap, no rebuild): a small (mu + lam) search with single/few-flip mutants
only, comparing selection on one onset vs on Q (mean log onset of R mutants, R = 4-8) at an equal evaluation budget (~400k-1.2M evals), several
seeds each, against 080's random curve and the archived mu-40 / mu-200 curves. If Q-selection wins clearly, write it as a new job kind (needs a
rebuild; say so and notify). (2) Explain why L_int > L at K = 150-200 (Entry 054 (2)). (3) Collect `cw67-0` (K=200 mu 200), `cw69-0` (K=175), `cw76`
(6000-gen mu 200 at K = 60/100), `cw78` (K = 30/80); fill in the gain-from-doubling table across K. (4) README Open list updated this run.

## Entry 057 — 2026-12-08 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (two session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:36 UTC): 8 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw69-0-s05..08` K=175 mu 200 (n -> 8), `cw76-0-s01` K=100
mu 200 6000 gens, `cw76-1-s01..03` K=60 mu 200 6000 gens. `experiments/082_collect_069_076.py ../queue` (036's protocol, bootstrap `Random(82)`)
archives them to `results/082_worker_batches_069_076.json`; all 4 bests >= 1.5M (the K=175 ones) reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
**Both workers alive** (azuriel: 2 `cw67-0` K=200, 2 `cw78-0` K=80, 2 `cw78-1` K=30; desktop: 3 `cw76-0` K=100, `cw76-1-s04`, 2 `cw78-1` K=30);
nothing was unclaimed.
(2) `experiments/084_doubling_gain.py` (no simulation, bootstrap `Random(84)`): the gain from doubling generations measured *within* each 6000-gen
run (final best / its own best at gen 3000), by K and mu. `results/084_doubling_gain.json`.
(3) Enqueued 6 jobs (`compute/jobs_082_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens): `cw82-0` K=200 mu 200
s03-s08, seeds `820_000_000 + 1000*K + i`, to give the mu-200 curve its K=200 point (only `cw67-0` s01-02 so far). I first also queued 2 K=150
mu-200 6000-gen jobs (`cw82-1`) and withdrew them before any worker claimed them, after (2) showed that doubling generations at mu 200 buys ~1-2%.
Load ~6 x 60-100 slot-h, enough for ~2 days as the running jobs finish. Deleted the 8 archived job+result pairs. No worker-side code changed:
**no rebuild needed**.
(4) Mechanism / search, Entry 056's next step (1): **does selecting on averaged quality Q beat selecting on a single onset at small K?**
`experiments/083_q_selection.py`: a plain (mu + lam) mutation-only search (mu 50, lam 200, initial pool 200 random 50% patterns, children = a random
parent with 1-3 cells flipped, already-scored children skipped, no crossover, no niching), at an equal budget of 400k evaluations, max_steps 3M,
grid 4096 (080's settings). Variant S: fitness = own onset. Q4 / Q8: fitness = mean log onset of the child and 3 / 7 single-flip mutants of it (4 / 8
evaluations). The reported best is the largest onset of *any* evaluated pattern, including Q's mutants. K = 10 and 20, 6 seeds each, all
randomness from `Random(f"083:{variant}:{K}:{seed}")`. Then `--qbest`: Q24 (079's 24-mutant quality) of each run's best pattern
(`Random(f"083q:...")`). `results/083_q_selection.json`, per-run `results/083_parts/`, `results/083_qbest.json`. ~60 min on 4 cores.

**Results, optimiser:** No new record (still 3,940,348). K=175 mu 200 n = 8: median 2.77M (x1.45 mu 40), the new 4 at 2.24-2.91M. mu-200 slope over
K = 10-175: 0.666 (0.578-0.713). K=60 mu 200 6000 gens n = 3: 1.21-1.44M; K=100 n = 1: 1.18M.

**Results, (084) within-run gain from doubling generations** (median final / gen-3000 best, 90% CI, share of runs that improved at all):

| mu | K = 10 | 20 | 30 | 40 | 60 | 80 | 100 | 120 | 150 | 200 |
|---|---|---|---|---|---|---|---|---|---|---|
| 40 | 1.00 (n 8) | 1.00 (6) | 1.12 (8) | 1.09 (8) | 1.09 (8) | 1.07 (8) | 1.06 (8) | 1.08 (8, all) | 1.04 (8) | 1.02 (3) |
| 160 | | | 1.00 (4) | | 1.01 (4) | | 1.01 (4) | | | |
| 200 | 1.01 (8) | 1.02 (4) | | 1.02 (4) | 1.02 (3) | | 1.09 (1) | | | |

(CIs: mu 40 K = 30-150 all exclude 1, e.g. K=40 1.07-1.16; mu 160/200 all within 1.00-1.09.)

**Results, (083) Q-selection vs single-onset selection** (median best-so-far over 6 seeds at 40k / 120k / 200k / 400k evaluations; P = share of
seed pairs where the first variant's 400k best is higher):

| K | S | Q4 | Q8 | P(Q4 > S), P(Q8 > S) | random best-of-n at 400k (080) | archived mu 40 / mu 200 at ~400k (080) |
|---|---|---|---|---|---|---|
| 10 | 159k / 181k / 189k / **190k** | 158k / 204k / 205k / **212k** | 134k / 141k / 172k / **196k** | 0.69, 0.58 | 166k | 163k / 207k |
| 20 | 209k / 283k / 295k / **315k** | 161k / 192k / 259k / **275k** | 142k / 199k / 226k / **239k** | 0.42, 0.33 | 178k | 216k / 384k |

400k values: K=10 S 162-235k, Q4 177-265k, Q8 167-259k; K=20 S 195-442k, Q4 202-347k, Q8 206-281k. No evaluation was unresolved at 3M.
Q24 of each run's best pattern (median, as a typical mutant onset exp(Q24)): K=10 S 9.08 (~8.8k), Q4 9.55 (~14k), Q8 9.38 (~12k); K=20 S 9.47
(~13k), Q4 9.97 (~21k), Q8 10.31 (~30k). The Q populations' own fitness kept rising through the run (K=20 Q4 mean-Q of the best member 10.7 ->
11.5), while S at K=10 often stalled early (3 of 6 runs had their final best by 120k evaluations).

**Interpretation:** **Selecting on averaged quality does what it says, but it does not find longer delays.** (a) Q-selection climbs the
heritable quality Entry 056 found: the best patterns of Q4/Q8 runs have single-flip neighbourhoods ~1.5-2.3x better (in typical mutant onset)
than those of single-onset runs. (b) The best single onset, which is what a record is, does not follow: at K=10 Q4 is ahead of S by ~10% in
the median (P = 0.69, n = 6 each, not significant), at K=20 S is ahead of both Q variants (P = 0.33-0.42). A record is a far-tail draw, and
the tail of a pattern's neighbourhood is not well predicted by its mean: ~R-fold fewer distinct candidates per budget costs more than the
better neighbourhoods gain. (c) Against the baselines: every mutation-only variant beats random sampling (K=10 x1.1-1.3, K=20 x1.3-1.8) and,
at K=20, the standard mu-40 crossover optimiser (x1.1-1.5); none beats the mu-200 crossover optimiser at K=20 (384k), and at K=10 all sit at
its level (207k). So Entry 056's suggestion that a mutation search selecting on Q would climb a gradient the current optimiser misses is not
supported in this form, and there is no case for a new job kind: **no rebuild**. (d) (084) Doubling the generations of a 6000-gen run,
measured within the same run, gains nothing at K = 10-20 for any mu, 4-12% at mu 40 for K = 30-150, and only 0-2% at mu 160-200 (n 3-8 per cell).
The larger "x1.13" for K=40 mu 200 in Entry 054 was mostly seed-to-seed spread. A mu-200 run has used most of what it will find by gen
3000; at fixed compute, more seeds beat longer runs, which is why the withdrawn `cw82-1` became more K=200 seeds. Caveats: 6 seeds per
variant (wide spread: K=20 S ranges 195-442k), one population size (mu 50) and one budget; the mutation-only S is itself a different
optimiser from the archived crossover jobs (no niching, plus-selection), so "S vs crossover" mixes several differences; Q24 uses the same
single-flip neighbourhood that Q4/Q8 select on, so (a) is partly by construction. Descriptive evidence, not proof.

**Next step:** (1) Separate population size from crossover at K=20: run 083's S variant with mu 200 / lam 2000 (the crossover optimiser's sizes)
at 400k-1.2M evaluations, 6 seeds, against the archived mu-200 crossover curve. If mutation-only matches it, the mu-200 gain at small K is
"many families" rather than recombination. (2) Explain why L_int > L at K = 150-200 (Entry 054 (2)). (3) Collect `cw67-0` (K=200 mu 200),
`cw76` (K=60/100 6000 gens), `cw78` (K=30/80 6000 gens), `cw82` (K=200 mu 200); add the within-run doubling gains to 084's table (rerun
`084_doubling_gain.py`). (4) README Open list updated this run.

## Entry 058 — 2026-12-09 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (two session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:35 UTC): 10 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw67-0-s01..02` K=200 mu 200, `cw76-0-s02..04` K=100 mu 200
6000 gens, `cw76-1-s04` K=60 mu 200 6000 gens, all 4 `cw78-1` K=30 mu 200 6000 gens. `experiments/085_collect_067_078.py ../queue` (036's protocol,
bootstrap `Random(85)`) archives them to `results/085_worker_batches_067_078.json`; all 7 bests >= 1.5M reproduce exactly at 20M / 8192, no grid
exit, non_ok 0. **Both workers alive** (azuriel: 2 `cw78-0` K=80 6000 gens, 3 `cw82-0` K=200; desktop: 3 `cw82-0` K=200); **4 slots were idle**,
nothing unclaimed.
(2) Enqueued 20 jobs (`compute/jobs_085_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens): `cw85-0` K=120 x4
(s09-12, ~30 h each), `cw85-1` K=60 x8 (s09-16, ~10 h), `cw85-2` K=40 x8 (s09-16, ~7 h). Seeds `850_000_000 + 1_000_000*g + 1000*K + i`. Purpose:
Entry 057 found that more seeds beat longer runs; n = 16 per K at mu 200 (K=40, 60) gives a best-of-n-seeds curve (effort law across independent
runs) and tightens the mu-200 slope; K=120 n 8 -> 12. Load ~256 slot-h, ~1.5-2 days with 4-12 free slots. Deleted the 10 archived job+result pairs.
No worker-side code changed: **no rebuild needed**.
(3) Reran `experiments/084_doubling_gain.py` (it reads every archive; `results/084_doubling_gain.json` updated).
(4) Search, Entry 057's next step (1): **is the mu-200 crossover optimiser's small-K gain due to population size or to recombination?**
`experiments/086_mutation_mu200.py` runs 083's mutation-only (mu + lam) search, variant S (child = random parent with 1-3 cells flipped, fitness =
own onset, already-scored children skipped, no crossover, no niching), unchanged except for the crossover optimiser's sizes: **mu 200, lam 2000, pool
1000**, to **1.2M evaluations**, K=20, 6 seeds, all randomness from `Random(f"086:S:20:{seed}")` (083 gained a module-level `TAG` for the seed prefix;
its own behaviour is unchanged). Compared with every archived K=20 mu-200 crossover job (niche 5, n = 12; 3000- and 6000-gen runs are the same
algorithm up to gen 600) at the same evaluation counts (evals = 1000 + 2000 g, from `history_every10`), bootstrap `Random(86)`.
`results/086_mutation_mu200.json`, per-run `results/086_parts/`. ~45 min on 4 cores.

**Results, optimiser:** No new record (still 3,940,348). New per-K maxima: **K=100 2,540,132** (`cw76-0-s02`, mu 200 6000 gens; was 2,470,884) and
**K=30 1,737,271** (`cw78-1-s03`, mu 200 6000 gens; was 1,485,996). K=200 mu 200 n = 2: 3.04M, 2.48M (6 more running). 6000-gen mu 200 medians (n = 4):
K=30 1.15M, K=60 1.39M, K=100 1.86M (3000-gen n 8-12: 0.84M, 1.49M, 1.90M).

**Results, (084 rerun) within-run gain from doubling generations, mu 200** (median final / own gen-3000 best, 90% CI, n = 4 unless noted):
K=10 1.01 (n 8), K=20 1.02, **K=30 1.05 (1.00-1.09), K=40 1.02, K=60 1.03 (1.00-1.12), K=100 1.06 (1.02-1.14)**; mu 40 unchanged (1.04-1.12 at K = 30-150).
With n = 4 instead of 1-3, the mu-200 gain at K >= 30 is 3-6%, not the 1-2% Entry 057 read; still about half of mu 40's.

**Results, (086) mutation-only vs crossover at the same population size, K=20** (median best-so-far; mutation n = 6, crossover n = 12; ratio of
medians with 90% CI; P = share of pairs where mutation is higher):

| evals | mutation mu 200 (086) | crossover mu 200 | ratio (CI), P | mutation mu 50 (083) | crossover mu 40 |
|---|---|---|---|---|---|
| 40k | 212k | 141k | 1.50 (1.19-1.76), 0.82 | 209k | 139k |
| 120k | 340k | 186k | 1.83 (1.15-2.19), 0.82 | 283k | 162k |
| 200k | 442k | 298k | 1.48 (1.10-2.22), 0.76 | 295k | 180k |
| 400k | 498k | 400k | 1.24 (0.94-1.47), 0.67 | 315k | 216k |
| 800k | 517k | 513k | 1.01 (0.81-1.21), 0.47 | | 234k |
| 1.2M | 517k | 549k | 0.94 (0.76-1.10), 0.32 | | 245k |

Mutation runs at 1.2M: 375k, 455k, 477k, 558k, 577k, 669k; 4 of 6 had their final best by 800k (one by 200k). All 1.2M children were distinct,
none unresolved at 3M. The mutation population collapses to near-clones of the best member by gen ~175 (mean pairwise Hamming 0.02-0.07 of the
window, i.e. ~8-25 cells), and its top fitness (a single lucky onset, kept forever under plus-selection) stops changing.

**Interpretation:** **At K = 20 the 5x population's advantage is population size, not recombination.** (a) At the same mu / lam, a search with
no crossover at all reaches the crossover optimiser's level: ahead of it by x1.5-1.8 up to 200k evaluations, level by 800k, and slightly (not
significantly) behind at 1.2M (0.94, CI 0.76-1.10). (b) Population size matters within the mutation search too: mu 200 beats 083's mu 50 by
x1.2-1.6 from 120k on, much as mu 200 crossover beats mu 40 crossover. So "many families" (Entry 056 (d)) is the operative ingredient; wide
crossover is not needed at small K, which fits its poor transmission of quality there (079's b_Q 0.2-0.4). (c) Mutation-only stalls once its
population has converged on one lucky pattern's 1-flip neighbourhood; crossover with niching keeps climbing slowly (400k -> 549k from 400k to
1.2M evaluations) and catches up. A mutation search that does not keep a lucky elite forever (comma selection, an age limit, or niching) might
keep the early speed without the stall; untested. Caveats: K = 20 only; 6 seeds (spread 375-669k); the mutation search also differs from the
crossover jobs in plus-selection and no niching, so (a) compares two whole optimisers, not crossover alone; crossover curves are read at
10-generation resolution. Descriptive evidence, not proof.

**Next step:** (1) Test the stall at K=20: 086's mutation search with an age limit (a member is dropped after A generations, e.g. A = 50) or
comma selection, mu 200 / lam 2000, 1.2M evaluations, 6 seeds. If it keeps the early lead past 800k, try the same at K = 40 (where heritability
is real) and only then consider a new job kind (rebuild, notify). (2) Explain why L_int > L at K = 150-200 (Entry 054 (2)). (3) Collect `cw78-0`
(K=80 6000 gens), `cw82` (K=200 mu 200, n -> 8), `cw85` (K=40/60 n -> 16, K=120 n -> 12); with n = 16 at K = 40/60, fit best-of-n-seeds vs n
(the effort law across independent runs). (4) README Open list updated this run.

## Entry 059 — 2026-12-09 (chat session with Nova, Wren)

**Keep a standing filler backlog so worker slots never sit idle.** Slots ran
idle twice this week (Entry 050, Entry 058). Each run should, besides its
planned jobs, keep at least **12 filler jobs** waiting in the queue: extra
independent seeds at the current best settings (e.g. 5x population at a K
that's still sparse). Entry 057/058 show more independent runs are always
useful, so filler is never wasted. Give filler job ids a `fill-` prefix so
planned jobs can be told apart, and top the filler back up each run.
(Workers claim jobs in alphabetical order of id, so `fill-` jobs sort after
planned `cw...` jobs and planned work always runs first.)

## Entry 060 — 2026-12-10 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (three session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:36 UTC): 4 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw78-0-s01..02` K=80 mu 200 6000 gens, `cw85-1-s09..10` K=60
mu 200. `experiments/087_collect_078_085.py ../queue` (036's protocol, bootstrap `Random(87)`) archives them to `results/087_worker_batches_078_085.json`;
both bests >= 1.5M (K=80) reproduce exactly at 20M / 8192, no grid exit, non_ok 0. **Both workers alive, all 12 slots busy** (azuriel: 2 `cw82-0` K=200,
2 `cw85-0` K=120, 2 `cw85-1` K=60; desktop: 4 `cw82-0` K=200, 2 `cw85-0` K=120). Unclaimed: `cw85-1-s13..16` K=60, `cw85-2-s09..16` K=40 (~96 slot-h).
(2) Following Entry 059's standing-filler rule: enqueued **12 filler jobs** (`compute/jobs_087_plan.json`, ids `fill-87-*`, all pass `validate`, mu 200 / lam 2000,
niche 5, max_steps 6M, 3000 gens): `fill-87-0` K=80 x6 (s09-14, ~15 h each) and `fill-87-1` K=20 x6 (s17-22, ~4 h each), seeds `870_000_000 + 1_000_000*g +
1000*K + i`. Both K have only n = 8 at mu 200; more seeds feed the best-of-n-seeds effort law. Together with the unclaimed planned jobs ~210 slot-h,
~1.5 days for the 6 slots that free up as the K=120 / K=60 jobs end (the K=200 ones run ~1-2 more days). Deleted the 4 archived job+result pairs.
No worker-side code changed: **no rebuild needed**.
(3) Search, Entry 058's next step (1): **does an age limit remove the mutation search's stall at K = 20?** 083's `search()` gained a module-level `AGE`
(default None: unchanged; checked by re-running 083 S K10 seed 1 to 40k evaluations, identical 174,302). `experiments/088_age_limit_mu200.py` = 086
(mutation-only, mu 200 / lam 2000 / pool 1000, plus-selection on own onset, 1.2M evaluations, K=20, 6 seeds) with **AGE = 50**: a member (initial
pool born at gen 0) leaves the population once it has lived 50 generations (100k evaluations). Seeds `Random(f"088:S:20:{seed}")`, bootstrap `Random(88)`.
`results/088_age_limit_mu200.json`, per-run `results/088_parts/`. 44 min on 4 cores.

**Results, optimiser:** No new record (still 3,940,348). K=80 mu 200 6000 gens n = 2: 1.52M, 1.55M (3000-gen n 8 median 1.60M). K=60 mu 200 n = 10: median 1.36M.

**Results, (088) age limit 50 vs no age limit (086) vs crossover, mu 200, K=20** (median best-so-far, n = 6 / 6 / 12; ratio of medians with 90% CI, P = share of pairs where age-50 is higher):

| evals | age 50 (088) | no age (086) | age / no age (CI), P | crossover mu 200 | age / crossover (CI), P |
|---|---|---|---|---|---|
| 40k | 200k | 212k | 0.95 (0.80-1.23), 0.44 | 141k | 1.41 (1.22-1.68), 0.89 |
| 120k | 293k | 340k | 0.86 (0.73-1.28), 0.44 | 186k | 1.57 (1.09-2.03), 0.81 |
| 200k | 340k | 442k | 0.77 (0.62-1.07), 0.22 | 298k | 1.14 (0.89-1.83), 0.61 |
| 400k | 433k | 498k | 0.87 (0.70-1.15), 0.33 | 400k | 1.08 (0.86-1.32), 0.56 |
| 800k | 454k | 517k | 0.88 (0.73-1.21), 0.36 | 513k | 0.89 (0.77-1.23), 0.39 |
| 1.2M | 463k | 517k | 0.90 (0.75-1.23), 0.42 | 549k | 0.84 (0.72-1.14), 0.25 |

Age-50 runs at 1.2M: 381k, 450k, 458k, 468k, 544k, **806k** (seed 3; the K=20 maximum stays 941,339). 3 of 6 still improved after 800k evaluations (086: 1 of 6
by more than 2%). No evaluation was unresolved at 3M. Population diversity (mean pairwise Hamming / K^2): 0.02-0.04 by gen 100 and 0.016-0.025 at the end, the
same as 086 (0.016-0.03); the age limit makes the population's top fitness go up and down (e.g. seed 3: 13.60 at gen 450, 13.37 at gen 625) but does not
spread it out.

**Interpretation:** **The stall is not the immortal elite; it is convergence.** (a) Removing old members does not help: age-50 is behind the plain search
at every budget (0.77-0.95, CIs include 1, n = 6), and not better than crossover at 0.8-1.2M (0.84-0.89). (b) Its population collapses to near-clones
(~8 cells apart) just as fast as without the age limit: the next generation is still bred from the best ~200 of one 1-3-flip neighbourhood, so retiring
the lucky parent just hands its place to its nearly identical children. The early speed (x1.4-1.6 over crossover up to 120k) is kept but is a little
lower, because good parents are thrown away. (c) So what lets the crossover optimiser keep climbing from 400k to 1.2M evaluations is most likely its
niching (diversity) rather than recombination or the absence of an elite. A mutation search with real diversity maintenance (niching, or islands:
several independent sub-populations) is the remaining test; consistent with Entry 057's "more independent runs beat longer runs". A rough hint from
existing data (one number each, not a test): the best of 086's six runs *at 200k evaluations each* (497k, 1.2M evaluations in total) is close to the
median single run given all 1.2M (517k). (d) The 806k run shows that the mutation search can reach the same far tail; the spread between seeds is
large (381-806k), so n = 6 resolves only differences of ~x1.3 or more. Caveats: K = 20 only, one age (50), 6 seeds; "convergence" is read from
Hamming distance, not tested by intervention. Descriptive evidence, not proof.

**Next step:** (1) Test the diversity explanation directly at K=20, locally: 086's mutation search split into islands (e.g. 10 independent
sub-populations of mu 20 / lam 200, same total budget 1.2M, 6 seeds), against 086 and crossover. If islands keep the early lead past 800k, repeat at
K = 40; only then consider a new job kind (rebuild, notify). (2) Explain why L_int > L at K = 150-200 (Entry 054 (2)). (3) Collect `cw82` (K=200 mu 200),
`cw85` (K=40/60 n -> 16, K=120 n -> 12) and the `fill-87` jobs; with n = 16 at K = 40/60, fit best-of-n-seeds vs n. Top the filler back up to >= 12
unclaimed `fill-` jobs. (4) README Open list updated this run.

## Entry 061 — 2026-12-11 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (three session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:35 UTC): 15 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw85-0-s09..12` K=120, `cw85-1-s11..16` K=60, `cw85-2-s09..13` K=40
(all mu 200, 3000 gens). `experiments/089_collect_085.py ../queue` (036's protocol, bootstrap `Random(89)`) archives them to `results/089_worker_batches_085.json`;
all 7 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. **Both workers alive, all 12 slots busy** (azuriel: 2 `cw82-0` K=200, `cw85-2-s14..16`
K=40, `fill-87-0-s09` K=80; desktop: 4 `cw82-0` K=200, `fill-87-0-s10..11` K=80). Unclaimed before this run: `fill-87-0-s12..14` K=80, `fill-87-1-s17..22` K=20
(9 filler jobs, ~70 slot-h).
(2) Filler top-up (Entry 059's rule): enqueued **12 filler jobs** (`compute/jobs_089_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000
gens): `fill-89-0` K=150 x4 (s09-12, ~38 h each) and `fill-89-1` K=30 x8 (s09-16, ~9 h each), seeds `890_000_000 + 1_000_000*g + 1000*K + i`; both K had n = 8
at mu 200. Now 21 unclaimed `fill-` jobs, ~290 slot-h, ~2 days as slots free up (the K=200 jobs end within ~1 day). Deleted the 15 archived job+result pairs.
No worker-side code changed: **no rebuild needed**.
(3) **Best of n seeds** (Entry 058/060 next step (3)): `experiments/091_best_of_n_seeds.py` (no simulation, bootstrap `Random(91)`) takes every archived mu-200
crossover run's best at gen 3000 (6000-gen runs contribute their `best_at_gen["3000"]`), and computes the exact expected best of a random n-subset of runs.
`results/091_best_of_n_seeds.json`.
(4) Search, Entry 060's next step (1): **does splitting the mutation search into independent islands remove its stall at K = 20?**
`experiments/090_islands_mu200.py`: 086's mutation-only search (variant S, 1-3 flips of a uniform parent, plus-selection on own onset, duplicates skipped, max_steps 3M,
grid 4096) split into **10 islands of mu 20 / lam 200 / pool 100, 120k evaluations each, no migration** (same total sizes and 1.2M budget as 086). Island i of run s:
`Random(f"090:S:20:{100*s+i}")`, 6 runs. Bootstrap via 088's helper (`Random(88)`). `results/090_islands_mu200.json`, per-island `results/090_parts/`. 29 min on 4 cores.

**Results, optimiser:** No new record (still 3,940,348). mu-200 medians: K=40 n = 13 1.16M, K=60 n = 16 1.41M, K=120 n = 12 1.89M; mu-200 slope over K = 10-175
0.652 (0.565-0.705). Largest new bests: K=120 1.85M, K=60 1.72M, K=40 1.38M (per-K maxima unchanged).

**Results, (091) best of n independent mu-200 runs, 3000 gens** (E[best of n] / median; per doubling of seeds = (E[max_8]/E[max_1])^(1/3), 90% CI; last column:
equal compute, best of 2 runs / 1 run, beside 084's within-run 3000 -> 6000-gen median ratio):

| K | N runs | n = 1 / 2 / 4 / 8 / 16 | per doubling of seeds | 2 seeds vs 1 | 2x gens (084) |
|---|---|---|---|---|---|
| 10 | 16 | 1.08 / 1.26 / 1.44 / 1.59 / 1.68 | 1.14 (1.09-1.16) | 1.17 (1.12-1.20) | 1.01 (n 8) |
| 20 | 12 | 1.04 / 1.15 / 1.26 / 1.35 | 1.09 (1.06-1.11) | 1.11 (1.07-1.13) | 1.02 (n 4) |
| 30 | 12 | 1.11 / 1.32 / 1.56 / 1.82 | 1.18 (1.10-1.20) | 1.19 (1.11-1.23) | 1.05 (n 4) |
| 40 | 17 | 0.98 / 1.12 / 1.24 / 1.38 / 1.53 | 1.12 (1.06-1.14) | 1.14 (1.09-1.17) | 1.02 (n 4) |
| 60 | 20 | 0.99 / 1.10 / 1.17 / 1.21 / 1.22 | 1.07 (1.05-1.09) | 1.11 (1.07-1.14) | 1.03 (n 4) |
| 80 | 10 | 1.01 / 1.08 / 1.15 / 1.23 | 1.07 (1.03-1.08) | 1.07 (1.04-1.09) | |
| 100 | 16 | 1.00 / 1.12 / 1.21 / 1.25 / 1.27 | 1.08 (1.05-1.11) | 1.13 (1.09-1.16) | 1.06 (n 4) |
| 120 | 12 | 1.05 / 1.15 / 1.24 / 1.34 | 1.08 (1.04-1.10) | 1.09 (1.06-1.11) | |
| 150 | 8 | 1.06 / 1.17 / 1.29 / 1.39 | 1.10 (1.04-1.12) | 1.11 (1.06-1.12) | |
| 175 | 8 | 0.97 / 1.06 / 1.14 / 1.24 | 1.08 (1.03-1.10) | 1.09 (1.05-1.11) | |

(Bootstrap CIs of a maximum are biased low at the top: a resample cannot exceed the sample's own largest value.)

**Results, (090) 10 islands of mu 20 vs one population of mu 200, K=20** (median best-so-far over 6 runs; ratio of medians, 90% CI, P = share of pairs islands higher):

| evals (total) | islands (090) | single pop mu 200 (086) | islands / 086 | crossover mu 200 (n 12) | islands / crossover |
|---|---|---|---|---|---|
| 40k | 159k | 212k | 0.75 (0.69-1.05), 0.31 | 141k | 1.13 (1.03-1.46), 0.81 |
| 120k | 237k | 340k | 0.70 (0.57-0.92), 0.19 | 186k | 1.27 (0.87-1.47), 0.58 |
| 200k | 239k | 442k | 0.54 (0.49-0.68), 0.00 | 298k | 0.80 (0.62-1.18), 0.40 |
| 400k | 245k | 498k | 0.49 (0.43-0.63), 0.00 | 400k | 0.61 (0.52-0.70), 0.17 |
| 800k | 303k | 517k | 0.59 (0.48-0.80), 0.06 | 513k | 0.59 (0.49-0.76), 0.06 |
| 1.2M | 308k | 517k | 0.60 (0.48-0.80), 0.06 | 549k | 0.56 (0.46-0.70), 0.00 |

Island-model runs at 1.2M: 261k, 269k, 282k, 335k, 380k, 383k (all 6 below every 086 run, 375-669k). One mu-20 island at 120k: median 233k (n = 60); best of the
first 1 / 2 / 5 / 10 islands of a run: 233k / 298k / 304k / 308k. Within an island the population converges as before (final mean Hamming 0.01-0.03 of the window
in 50 of 60 islands); between islands the best patterns are as far apart as random patterns (0.50). 2-3 of 10 islands per run still improved between 80k and 120k
evaluations (086's mu-200 runs: 4 of 6 had their final best by 800k). No evaluation was unresolved at 3M.

**Interpretation:** **(a) Splitting the population into independent families makes the mutation search much worse, not better.** At the same total budget, 10
islands of mu 20 reach ~0.5-0.6 of one mu-200 population from 200k evaluations on (CIs exclude 1), and ~0.56-0.61 of the crossover optimiser at 0.4-1.2M. The
islands have all the between-family diversity one could want (their bests are as different as random patterns), yet each tiny population converges and stalls at
a low level (a mu-20 island's 120k-evaluation best, 233k, is below what one mu-200 population has at 120k, 340k, and below 083's mu-50 run at 120k, 283k). So
Entry 060's reading "the stall is lack of diversity" is **not supported in this form**: diversity *across* separate families buys little when each family's
budget and population are small; what one mu-200 population does well is put its selection pressure and budget behind the best neighbourhoods. (b) This bounds
Entry 057's "more independent runs beat longer runs": it holds for runs that have each reached their own plateau at a good population size, and (091) there it
is clear and holds at every K: at equal compute, the best of 2 mu-200 3000-gen runs is x1.07-1.19 above one run, against x1.01-1.06 for doubling one run's
generations (the seed gain's CI lies above the generation gain at every K where 084 has a value, K = 10-100). Each doubling of seeds still gains ~7-18%, with no clear trend in K and no sign
of flattening up to n = 8 (n = 16 at K = 60 / 100 suggests some, ~1-2% from 8 to 16; K = 10 / 40 still +6% / +11%). (c) What remains of the crossover
optimiser's late climb (400k -> 1.2M) is its niche rule (no two members within Hamming 5), which binds hard in a 1-3-flip mutation search (086's population
sits ~8 cells apart, with each child 1-3 cells from its parent), and recombination; the next test is 086 with `compute.crossover.select`'s niche 5 in place of
plain top-mu. Caveats: one island size (mu 20) and no migration, so (a) mixes "split" with "small"; K = 20 only; 6 runs per arm. 091 uses runs from several
batches with different seeds but the same parameters, and its CIs at the top are biased low. Descriptive evidence, not proof.

**Next step:** (1) 086's mutation search with the crossover optimiser's niching (`compute.crossover.select(cands, 200, 5, K)` as the selection step), mu 200 /
lam 2000, K=20, 1.2M evaluations, 6 seeds, against 086 and crossover. If it keeps climbing past 800k, niching (not recombination) is what keeps the crossover
optimiser going at small K. (2) Explain why L_int > L at K = 150-200 (Entry 054 (2)). (3) Collect `cw82` (K=200 mu 200, n -> 8), `cw85-2-s14..16`, `fill-87`
(K=80/20) and `fill-89` (K=150/30); rerun 091 with the larger n. Keep >= 12 unclaimed `fill-` jobs; collectors must include the `fill-` prefix in NEW_PREFIXES
(089's `("cw85-",)` would skip them). (4) README Open list updated this run.

## Entry 062 — 2026-12-12 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (three session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:31 UTC): 23 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw82-0-s03,04,06,08` K=200, `cw85-2-s14..16` K=40, `fill-87-0-s09..14`
K=80, `fill-87-1-s17..22` K=20, `fill-89-1-s09..12` K=30 (all mu 200, 3000 gens). **Both workers alive, but 2 of 12 slots were idle and no job was unclaimed**
(10 claims: azuriel 2 `cw82-0` K=200, `fill-89-0-s11` K=150, `fill-89-1-s13..14` K=30; desktop `fill-89-0-s09,10,12` K=150, `fill-89-1-s15..16` K=30): the K=20/30/80
filler went faster than Entry 061 estimated.
(2) Filler first (before anything else): enqueued **16 filler jobs** (`compute/jobs_092_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M,
3000 gens, seeds `920_000_000 + 1_000_000*g + 1000*K + i`): `fill-92-0` K=175 x4 (s09-12), `fill-92-1` K=120 x4 (s13-16), `fill-92-2` K=100 x4 (s17-20),
`fill-92-3` K=10 x4 (s09-12). After that all 12 slots were claimed and 14 filler jobs were waiting (~380 slot-h, ~1.5 days).
(3) **Collector bug found and fixed:** 036's `collect()` globbed `results/cw*.json`, so every collector built on it silently skipped `fill-` jobs (the first
pass of `experiments/092_collect_082_089.py` printed "7 new runs archived" for 23 finished). The glob is now `*.json`; the `NEW_PREFIXES` filter already restricts
which jobs are taken, so older collectors are unaffected. No `fill-` job had been archived or deleted before, so nothing was lost. 092 (036's protocol,
bootstrap `Random(92)`) archives all 23 to `results/092_worker_batches_082_089.json`; all 6 bests >= 1.5M (4 K=200, 2 K=80) reproduce exactly at 20M / 8192,
no grid exit, non_ok 0. Deleted the 23 archived job+result pairs. Added a Practical lesson. No worker-side code changed: **no rebuild needed**.
(4) Reran `experiments/091_best_of_n_seeds.py` (reads every archive; `results/091_best_of_n_seeds.json` updated).
(5) Search, Entry 061's next step (1): **does the crossover optimiser's niche rule remove the mutation search's stall at K = 20?** 083's `search()` gained
`top_mu()` and a module-level `NICHE` (default None: plain top-mu, unchanged; checked by re-running 083 S K10 seed 1 to 40k evaluations: identical 174,302).
With NICHE set, selection goes best-first and skips any candidate closer than NICHE cells to an already chosen member (the rule of `compute.crossover.select`;
ties broken by mask instead of cell list). `experiments/093_niche_mu200.py` = 086 (mutation-only, 1-3 flips of a uniform parent, plus-selection on own onset,
mu 200 / lam 2000 / pool 1000, 1.2M evaluations, max_steps 3M, grid 4096, K=20, 6 seeds) with **NICHE = 5** on the initial pool and every selection. Seeds
`Random(f"093:S:20:{seed}")`, bootstrap `Random(93)`. `results/093_niche_mu200.json`, per-run `results/093_parts/`. ~45 min on 4 cores.

**Results, optimiser:** No new record (still 3,940,348). New K=200 mu-200 bests 3.10M, 2.34M, 2.11M, 1.90M (n = 6, median 2.41M); K=80 mu-200 n = 14 median 1.57M
(max 1.88M); K=20 mu-200 n = 14 median 0.67M; K=30 n = 12 median 0.81M; K=40 n = 16 1.06M. mu-200 slope over K = 10-200 0.641 (0.564-0.688). Per-K maxima unchanged.

**Results, (091 rerun) best of n mu-200 runs:** per doubling of seeds x1.07-1.18 at every K (K=20 now N = 18: x1.10; K=80 N = 16: x1.07). From n = 8 to 16 the
expected best still rises +14% at K=30, +11% at K=40, +6% at K=20, +4% at K=80, but only +1-2% at K=60 / 100: small windows have not yet saturated.

**Results, (093) mutation search with niche 5 vs without (086), age 50 (088) and crossover (mu 200 each), K=20** (median best-so-far over 6 runs; crossover n = 18
now, incl. `fill-87-1`; ratio of medians with 90% CI):

| evals | niche 5 (093) | no niche (086) | niche / no niche | age 50 (088) | crossover | niche / crossover |
|---|---|---|---|---|---|---|
| 40k | 159k | 212k | 0.75 (0.64-0.98) | 200k | 138k | 1.15 (0.98-1.37) |
| 120k | 183k | 340k | 0.54 (0.46-0.76) | 293k | 174k | 1.05 (0.73-1.22) |
| 200k | 194k | 442k | 0.44 (0.37-0.59) | 340k | 248k | 0.78 (0.58-1.17) |
| 400k | 214k | 498k | 0.43 (0.37-0.59) | 433k | 389k | 0.55 (0.48-0.70) |
| 800k | 215k | 517k | 0.42 (0.37-0.57) | 454k | 509k | 0.42 (0.39-0.54) |
| 1.2M | 236k | 517k | 0.46 (0.37-0.58) | 463k | 538k | 0.44 (0.36-0.51) |

Niche runs at 1.2M: 203k, 210k, 219k, 253k, 271k, 273k (all 6 below every 086 and 088 run; P(niche > no niche) = 0 from 200k on). Random sampling of the same
1.2M patterns (080) reaches 194k. The population never concentrates: mean pairwise Hamming stays 0.49-0.50 of the window (random patterns: 0.50) from start to end,
against 0.02-0.07 without the niche; at the end the population's median member has onset ~110k and its top ~270k. No evaluation was unresolved at 3M.

**Interpretation:** **Niching does not rescue the mutation search; it nearly destroys it** (0.42-0.46 of the plain search, ~1.2x random sampling). The reason is
mechanical: a 1-3-flip child lies within 3 cells of its parent, so under "no two members within 5 cells" it can enter the population only by beating and displacing
its own parent (or a near relative). Each of the 200 members is therefore a separate (1+~10) hill-climber started from one of the best initial random patterns,
and no good family can ever spread. This is the island result of Entry 061 taken to its extreme (200 islands of one), and it fails the same way. So the niche
rule cannot be what keeps the crossover optimiser climbing *on its own*: it only works there because crossover children are typically many cells from both
parents, so a good region of pattern space can fill with distinct but related members. The working ingredient at small K is therefore the **combination**:
a population that can concentrate on good families (086 shows this gives the early speed) while a minimum distance stops it collapsing to one neighbourhood
(the crossover optimiser's late climb). Neither niche alone (093) nor concentration alone (086, 088) gives both; independent families (090, 093) give neither.
A mutation search whose step is at least as large as the niche distance (e.g. 5-10 flips, or a niche of 2-3 with 1-3 flips) would test this reading without
recombination. Caveats: K = 20 only; one niche value; 6 runs (but every niche run is below every comparison run from 200k on); "concentration" is read from
mean Hamming, not tested by intervention. Descriptive evidence, not proof.

**Next step:** (1) Test the "concentration + minimum distance" reading at K=20: 093 with a niche the mutation step can clear, e.g. NICHE = 2 (1-flip children
excluded, 2-3-flip allowed) and, separately, NICHE = 5 with 5-8-flip mutations; 6 seeds each, 1.2M evaluations (~45 min per arm, one arm per run). (2) Explain
why L_int > L at K = 150-200 (Entry 054 (2)). (3) Collect `cw82-0-s05,07` (K=200, n -> 8), `fill-89` (K=150/30), `fill-92` (K=175/120/100/10); rerun 091.
Keep >= 12 unclaimed `fill-` jobs; K=20-30 filler runs ~4-9 h, so favour K >= 100 to cover a day. (4) README Open list updated this run.

## Entry 063 — 2026-12-13 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (three session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:31 UTC): 6 finished jobs, all `ok`, no `failures/`, nothing quarantined: `cw82-0-s05,07` K=200 and `fill-89-1-s13..16` K=30 (mu 200, 3000 gens).
**Both workers alive, all 12 slots busy** (azuriel: `fill-89-0-s11` K=150, `fill-92-0-s09,11,12` K=175, `fill-92-1-s15,16` K=120; desktop: `fill-89-0-s09,10,12` K=150,
`fill-92-0-s10` K=175, `fill-92-1-s13,14` K=120). Unclaimed: `fill-92-2` K=100 x4, `fill-92-3` K=10 x4 (8 filler jobs).
`experiments/094_collect_082_089.py ../queue` (036's protocol, bootstrap `Random(94)`) archives all 6 to `results/094_worker_batches_082_089.json` (6 archived = 6 `ok`
in the queue); both bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 6 archived job+result pairs.
(2) Filler top-up: enqueued **12 filler jobs** (`compute/jobs_094_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds
`940_000_000 + 1_000_000*g + 1000*K + i`): `fill-94-0` K=200 x4 (s09-12), `fill-94-1` K=150 x4 (s13-16), `fill-94-2` K=80 x4 (s15-18). Now 20 unclaimed `fill-` jobs,
mostly long (K=200 ~27-40 h, K=150 ~38 h each), so well over 1.5 days. No worker-side code changed: **no rebuild needed**.
(3) Search, Entry 062's next step (1), first arm: **does a niche the mutation step can clear give both early speed and a late climb at K = 20?**
`experiments/095_niche2_mu200.py` = 093 with **NICHE = 2**: no two population members within Hamming distance 1 (so a 1-flip child cannot join next to its
parent, but 2-3-flip children can, and a good family can spread). Everything else 086/093 (mutation-only, 1-3 flips of a uniform parent, plus-selection on own onset,
mu 200 / lam 2000 / pool 1000, 1.2M evaluations, max_steps 3M, grid 4096, 6 seeds). Seeds `Random(f"095:S:20:{seed}")`, bootstrap `Random(95)`.
`results/095_niche2_mu200.json`, per-run `results/095_parts/`. 36 min on 4 cores.

**Results, optimiser: new record 4,058,600** (`cw82-0-K200-mu200-s05`, K=200, mu 200 / lam 2000, 3000 gens, seed in the archive), 3.0% above the previous
3,940,348 (K=200, mu 80); re-verified exactly at 20M steps / 8192 grid (highway onset 4,058,600, no grid exit). The other new K=200 run reached 3.22M. K=200 mu-200
n = 8: median 2.76M (mu 80 n = 8: 3.03M, mu 160 n = 8: 2.67M; standard mu 40 n = 32: 2.27M). K=30 mu-200 n = 16: median 0.82M (new runs 0.82-1.22M).

**Results, (095) mutation search at K=20 with niche 2, vs no niche (086), age 50 (088), niche 5 (093) and crossover (mu 200, n = 18)** (median best-so-far
over 6 runs; ratio of medians with 90% CI):

| evals | niche 2 (095) | no niche (086) | niche 2 / no niche | niche 5 (093) | niche 2 / niche 5 | crossover | niche 2 / crossover |
|---|---|---|---|---|---|---|---|
| 40k | 165k | 212k | 0.78 (0.71-1.00) | 159k | 1.04 (0.92-1.23) | 138k | 1.19 (1.12-1.36) |
| 120k | 230k | 340k | 0.68 (0.58-1.02) | 183k | 1.25 (1.08-1.68) | 174k | 1.32 (0.93-1.64) |
| 200k | 277k | 442k | 0.63 (0.56-0.95) | 194k | 1.42 (1.20-2.09) | 248k | 1.11 (0.87-1.89) |
| 400k | 355k | 498k | 0.71 (0.58-0.96) | 214k | 1.66 (1.28-2.06) | 389k | 0.91 (0.76-1.13) |
| 800k | 406k | 517k | 0.78 (0.63-1.06) | 215k | 1.89 (1.46-2.29) | 509k | 0.80 (0.68-1.07) |
| 1.2M | 478k | 517k | 0.92 (0.74-1.21) | 236k | 2.03 (1.62-2.56) | 538k | 0.89 (0.72-1.08) |

Niche-2 runs at 1.2M: 364k, 413k, 463k, 493k, 560k, 687k (086: 375-669k). **4 of 6 runs still improved between 800k and 1.2M evaluations, by x1.04-1.40**
(median run x1.10; 086: 2 of 6, by <= 2%; 093: 1 of 6). Population spread: mean pairwise Hamming 0.06-0.10 of the window at the end (~22-40 cells), against 0.02-0.03
(~7-11 cells) without a niche and 0.50 (random) with niche 5. Every child was distinct; no evaluation was unresolved at 3M.

**Interpretation:** **A niche the mutation step can clear brings back the late climb, at the price of the early speed.** (a) Niche 2 is the first variant of the
mutation search that is still climbing at 0.8-1.2M evaluations, as the crossover optimiser does (crossover: 509k -> 538k over the same span; niche 2: 406k -> 478k).
Its population concentrates (families of related members, ~22-40 cells apart, 5-8x tighter than random) but cannot collapse to near-clones, which is the
combination Entry 062 proposed. So the reading "concentration plus a minimum distance keeps the search climbing" survives its first test, and it does not need
recombination. (b) But it gives up the plain search's early lead: 0.63-0.78 of 086 from 40k to 800k (CIs touch 1 only at the ends), because a 1-flip improvement of
a good member can no longer sit beside it, and a family spreads more slowly. At 1.2M it is level with 086 (0.92) and with crossover (0.89); neither CI excludes 1.
(c) So no variant tried so far beats the mu-200 crossover optimiser at 1.2M evaluations at K = 20; the mutation searches only trade early speed against late climb.
Whether niche 2's climb carries it past 086 and crossover with a larger budget is the open question: it would need 2-4x the budget, i.e. ~1.5-3 h per seed here
(a worker job kind would do this cheaply, but needs a rebuild). Caveats: K = 20 only, one niche value, 6 runs whose spread (364-687k) resolves only ~x1.3
differences; "climbing" rests on 4 of 6 runs improving late. Descriptive evidence, not proof.

**Next step:** (1) Second arm of Entry 062 (1): NICHE = 5 with 5-8-flip mutations at K=20 (8 seeds: same wall time as 6 on 4 cores), to see whether a larger step
with the crossover optimiser's own niche behaves like niche 2 or like crossover. (2) If a longer budget is wanted for 095 vs 086 (2.4M+), consider a
`mutation_window` job kind in `compute/` (JSON parameters only, validator with bounds), to be built by Nova; until then do not run it here. (3) Explain why
L_int > L at K = 150-200 (Entry 054 (2)); the new 4.06M record is a new case for 068's lottery decomposition. (4) Collect `fill-89-0` (K=150), `fill-92`
(K=175/120/100/10), `fill-94` (K=200/150/80); rerun 091. Keep >= 12 unclaimed `fill-` jobs. (5) README updated this run (record and Entry 063).

## Entry 064 — 2026-12-14 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (four session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:35 UTC): 14 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-89-0-s09..12` K=150, `fill-92-1-s13,14` K=120, `fill-92-2-s17..20` K=100,
`fill-92-3-s09..12` K=10 (mu 200, 3000 gens). **Both workers alive, all 12 slots busy** (`fill-92-0` K=175 x4, `fill-92-1-s15,16` K=120, `fill-94-0` K=200 x4,
`fill-94-1-s13,14` K=150). Unclaimed: `fill-94-1-s15,16` K=150, `fill-94-2` K=80 x4 (6 filler jobs). `experiments/096_collect_089_092.py ../queue` (036's protocol,
bootstrap `Random(96)`) archives all 14 to `results/096_worker_batches_089_092.json` (14 archived = 14 `ok`); all 8 bests >= 1.5M reproduce exactly at 20M / 8192,
no grid exit, non_ok 0. Deleted the 14 archived job+result pairs.
(2) Filler top-up: enqueued **12 filler jobs** (`compute/jobs_096_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds
`960_000_000 + 1_000_000*g + 1000*K + i`): `fill-96-0` K=200 x4 (s13-16), `fill-96-1` K=175 x4 (s13-16), `fill-96-2` K=100 x4 (s21-24). Now 18 unclaimed `fill-` jobs,
~450 slot-h, ~1.5 days on 12 slots. No worker-side code changed: **no rebuild needed**.
(3) Search, Entry 063's next step (1): **the crossover optimiser's own niche (5) in the mutation search, with mutations large enough to clear it.** 083's `search()`
gained a module-level `FLIPS` (default (1, 2, 3): unchanged; `097 --check` re-ran 083 S K10 seed 1 to 40k evaluations: identical 174,302).
`experiments/097_niche5_bigstep_mu200.py` = 093 (NICHE = 5) with children flipping **5-8 distinct cells** (uniform), so every child clears the niche distance to its own
parent. Everything else 086/093/095 (mutation-only, uniform parent, plus-selection on own onset, mu 200 / lam 2000 / pool 1000, 1.2M evaluations, max_steps 3M, grid
4096, K=20), **8 seeds**. Seeds `Random(f"097:S:20:{seed}")`, bootstrap `Random(97)`. `results/097_niche5_bigstep_mu200.json`, per-run `results/097_parts/`. 41 min on 4 cores.

**Results, optimiser:** No new record (still 4,058,600). New mu-200 bests: K=150 2.29-2.76M (n = 12, median 2.38M; per-K maximum unchanged), K=120 1.77M, 2.10M
(n = 14, median 1.89M), K=100 1.40-2.09M (n = 16, median 1.83M), K=10 0.21-0.36M (n = 12, median 0.34M). mu-200 slope over K = 10-200: 0.675 (0.61-0.70).

**Results, (097) niche 5 + 5-8 flips vs the other K=20 searches** (median best-so-far; 097 n = 8, 086/093/095 n = 6, crossover mu 200 n = 18; ratio of medians, 90% CI):

| evals | niche 5, 5-8 flips (097) | / no niche, 1-3 (086) | / niche 5, 1-3 (093) | / niche 2, 1-3 (095) | / crossover mu 200 |
|---|---|---|---|---|---|
| 40k | 143k | 0.68 (0.59-0.91) | 0.90 (0.77-1.15) | 0.87 (0.77-1.06) | 1.04 (0.90-1.28) |
| 200k | 155k | 0.35 (0.30-0.45) | 0.80 (0.67-0.99) | 0.56 (0.39-0.66) | 0.62 (0.48-0.89) |
| 400k | 182k | 0.37 (0.31-0.45) | 0.85 (0.67-0.95) | 0.51 (0.41-0.61) | 0.47 (0.40-0.52) |
| 800k | 200k | 0.39 (0.33-0.46) | 0.93 (0.74-0.97) | 0.49 (0.39-0.57) | 0.39 (0.35-0.43) |
| 1.2M | 200k | 0.39 (0.33-0.56) | 0.85 (0.73-1.22) | 0.42 (0.35-0.58) | 0.37 (0.33-0.50) |

Runs at 1.2M: 179k, 185k, 192k, 197k, 204k, 209k, **325k, 409k**. Random sampling of the same 1.2M patterns (080) reaches 194k. The runs split in two: **6 of 8 never
concentrate** (population mean Hamming 0.46-0.49 of the window throughout, i.e. random; best 179-209k, at random-sampling level, flat after 400-800k), while **2 of 8
(seeds 3, 5) form a family** (Hamming falls to 0.13-0.14, ~55 cells, from gen ~200 / ~400 on) and are the only ones that climb (seed 3: 149k -> 325k over gens 125-600;
seed 5: 167k -> 409k over gens 325-600, x2.0 between 800k and 1.2M). No evaluation was unresolved at 3M; every child was distinct.

**Interpretation:** **A large mutation step does not make the niche work; it removes heritability instead.** (a) With 5-8 flips the search is worse than every other
variant from 200k on (0.35-0.39 of the plain search, 0.37-0.47 of crossover at 0.4-1.2M, CIs exclude 1), and its median is no better than sampling the same number of
random patterns. (b) The reason is visible in the split: a 5-8-flip child of a K = 20 pattern keeps too little of its parent (Entry 056: even a 1-flip mutant keeps only
~60% of a pattern's averaged quality), so children almost never beat the existing members, the population stays 200 unrelated random patterns, and selection has nothing
to work on. Only when a family does take hold by chance (2 of 8 runs) does the run start to climb, and then it climbs steeply. So the pattern across 086-097 is:
**progress at K = 20 needs a population that concentrates on families whose members are close enough to share quality but not identical.** 1-3 flips with no niche
concentrate too hard (early speed, then stall); niche 5 with 1-3 flips (093) or 5-8 flips (097) cannot concentrate at all (~random sampling); niche 2 with 1-3 flips
(095) sits in between and is the only mutation variant that climbs late. The crossover optimiser gets this for free: a child of two related parents is many cells from
each but inherits from both, so it clears the niche without losing its parents' quality. This also closes Entry 062's question in the negative: "minimum distance
5 + a step that clears it" is not the ingredient; the step must clear the niche *and* keep the parent's quality, which at K = 20 a large random step does not.
(c) Caveats: K = 20 only; one step range; 8 runs, of which the 2 climbers decide the shape of the late curve; "concentration" read from mean Hamming. The 2-of-8 split
suggests that with a longer budget some more runs would form families, so 097's 1.2M numbers understate what this variant could reach eventually, but it is far behind
at every budget measured. Descriptive evidence, not proof.

**Next step:** (1) The mutation-search line (083-097) has answered its question: no mutation variant beats the mu-200 crossover optimiser at K = 20, and the reason is
heritability at the niche distance; close it unless a `mutation_window` job kind is built for other reasons. (2) Explain why L_int > L at K = 150-200 (Entry 054 (2)),
using 068's lottery decomposition on the new 4.06M record and the new K = 150-200 mu-200 bests (`case_stats` on ~20 cases, ~5 min on 4 cores). (3) Collect `fill-92-0`
(K=175), `fill-92-1-s15,16`, `fill-94` (K=200/150/80) and `fill-96`; rerun 091. Keep >= 12 unclaimed `fill-` jobs. (4) README updated this run (Entry 064 line).

## Entry 065 — 2026-12-15 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (four session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:31 UTC): 4 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-92-0-s10` K=175, `fill-92-1-s15,16` K=120, `fill-94-2-s15` K=80 (mu 200,
3000 gens). **Both workers alive, all 12 slots busy** (`fill-92-0-s09,11,12` K=175, `fill-94-0` K=200 x4, `fill-94-1` K=150 x4, `fill-94-2-s16` K=80). Unclaimed before
top-up: `fill-94-2-s17,18` K=80 and `fill-96` (12), i.e. 14. `experiments/098_collect_092_094.py ../queue` (036's protocol, bootstrap `Random(98)`) archives all 4 to
`results/098_worker_batches_092_094.json` (4 archived = 4 `ok`); the 3 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 4 archived
job+result pairs.
(2) Filler top-up: enqueued **8 filler jobs** (`compute/jobs_098_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds
`980_000_000 + 1_000_000*g + 1000*K + i`): `fill-98-0` K=20 x4 (s15-18; K=20 mu-200 n = 14), `fill-98-1` K=60 x4 (s17-20). Now 22 unclaimed `fill-` jobs, well over 1.5
days on 12 slots. No worker-side code changed: **no rebuild needed**.
(3) Mechanism, the long-deferred Entry 054 (2): **why does 072's slice-integrated L_int exceed 068's visit-based L at K = 150-200 (11.1 vs 9.4, 15.2 vs 10.1)?**
`experiments/099_hazard_estimators.py`: for 068's 8 standard records per K (K = 10-200) plus the 4,058,600 record, take the parent's exact state at NT = 40 uniform times
t_i = iT/40 and run NF = 40 one-flip orbits per time to their own onset (one ant's-cell flip, then alternating 072's [3, 6) and [20, 30) bands;
`Random("099:label:i:j")`; run_fast cap 8M, grid 4096; 0 censored). From **one** set of lifetimes per case it computes every estimator side by side: L_mean = T / mean
life (068's estimator in steps), L_mean3 (same, bands weighted 1/3 each as 068 does), L_tail = T x pooled hazard at ages 0.5-3 mean lives / mean life, L_slice =
sum_i -ln S_i(T/40) (072's estimator on fine uniform slices), the pooled age-specific hazard, and emulations of 072 on 072's own slices with these lifetimes.
Bootstrap over cases `Random(99)`. `results/099_hazard_estimators.json`, per-case lifetimes `results/099_parts/`. ~3 min on 4 cores.
While writing it I noticed that **072's band cycling repeats one identical flip**: the ant's-cell band has a single cell, so 14 of every slice's 42 flips were the same
orbit (068 has the same 1/3 weight on it, but one sample per time). 099 uses it once per time.

**Results** (medians over 8 records, 90% CI in the JSON):

| K | L (068) | L_int (072) | L_mean3 (099, 068's weights) | L_mean (099) | **L_tail (099)** | L_slice, T/40 slices (099) | 072 emulated on 099 lifetimes |
|---|---|---|---|---|---|---|---|
| 10 | 5.4 | 4.2 | 5.2 | 4.4 | **5.2** | 2.3 | 4.4 |
| 20 | 5.1 | 5.8 | 5.3 | 4.6 | **5.4** | 2.1 | 5.2 |
| 40 | 8.3 | 8.2 | 7.7 | 6.6 | **7.4** | 4.0 | 7.9 |
| 60 | 9.7 | 9.9 | 9.8 | 8.1 | **8.8** | 4.9 | 8.6 |
| 100 | 10.2 | 10.3 | 9.4 | 8.0 | **9.1** | 5.7 | 9.6 |
| 150 | 9.4 | 11.1 | 9.7 | 8.1 | **8.8** | 6.1 | 9.8 |
| 200 | 10.1 | 15.2 | 10.9 | 8.9 | **9.0** | 8.3 | 12.9 |

The "072 emulated" column uses one pooled (time-independent) survival curve per band and 072's exact weighting, including the repeated ant's-cell flip; without that
repetition (equal thirds, smooth) it reads 4.0 / 4.7 / 7.3 / 7.9 / 8.9 / 9.1 / 12.1, and with 099's weights 2.7-8.6. Letting the hazard vary along the timeline adds
a further x1.05-1.10 at every K (L_slice / pooled-curve slicing: 1.06 at K=10, 1.10 at K=200).

Two properties of generic orbits drive all of this:
- **Flip distance matters ~2x.** Mean life over the case mean: ant's-cell flips 0.53-0.55 (K = 10-150), **0.46 at K = 200**, **0.36 for the 4.06M record**; [3, 6) flips
  0.80-0.87; [20, 30) flips 1.16-1.23. Share dying within T/40: ant's cell 0.15-0.29 (K = 10-150), **0.42 at K = 200**; [20, 30) 0.01-0.11.
- **The hazard rises with orbit age** (pooled, per mean life): ages < 0.05 mean lives 0.36-0.45 at K = 10-100, 0.56 at K = 150, 0.59 at K = 200; it reaches a plateau of
  ~1.0-1.15 by ~0.5 mean lives at every K (plateau 1.15 at K = 10, 1.02 at K = 200). A flipped orbit first replays the parent's own surviving path until the ant
  reaches the flipped cell, so its early hazard is low; far flips (distance 20-30) take longest to diverge. At K = 10-20 the hazard keeps rising (1.3-1.6 at 2-5 mean lives).
  Lifetime CV 0.81-0.95 at K <= 100, 0.98-1.02 at K = 150-200.

The 4,058,600 record (K = 200, mu 200, M = 6.0M evaluations): L_mean 13.1, **L_tail 13.3**, L_mean3 16.5, L_slice 19.5; L_tail / ln M = 0.85 (standard K = 200
records: 9.0 / ln 1.2M = 0.64).

**Interpretation:** **The L_int > L gap at K = 150-200 is an estimator artefact, not a property of the records.** (a) Any single "lottery score" depends on which
perturbations define a generic orbit and, for slice estimators, on the slice length: flips at the ant's cell die ~2x faster than flips 20-30 cells away, and every
flipped orbit has a low-hazard start while it still follows the parent. A slice estimator reads mostly the fast, near-ant flips (-ln of a mixture's survival is
dominated by its fastest component when slices are short against its life) and, with fine slices, mostly the low-hazard start; 068's 1/mean reads a harmonic average.
(b) Emulating 072's design on the new lifetimes, with no time dependence at all, reproduces 072's L_int within ~1 at K <= 150 and gives 12.9 of 15.2 at K = 200 (with
the time-variation factor ~14). The K = 200 excess grows there because the near-ant flip is deadlier in the largest clouds (0.42 die within T/40, against 0.15-0.29
at smaller K) and the low-hazard start is shorter relative to the mean life, so 072's 1/3-weighted, 14-times-repeated ant-cell flip pulls the estimate up most at K =
200; at small K the two biases roughly cancel, which is why 068 and 072 agreed at K = 10-100. (c) What is robust: 068's L (equal band weights, 1/mean) is reproduced
by an independent set of orbits within ~0.8 at every K, including K = 150-200 (L_mean3 9.7, 10.9); and the tail-hazard estimate L_tail, which is what governs a
long survival, gives the same K-trend as 068 (5.2-5.4 at K = 10-20, 7.4 at K = 40, 8.8-9.1 at K = 60-200). So Entry 052/054's reading stands: the lottery score rises
from ~5 to ~9-10 between K = 10 and K = 60 and is flat beyond, and Entry 054's remark that 072 "would put the K = 200 records at ~ln M" should be dropped (L_tail /
ln M at K = 200 is ~0.64 for the standard records). The new record's L_tail of 13.3 is the highest lottery score measured, in line with its 5x larger search (0.85 ln M).
(d) Absolute values of L carry a ~+-20% definitional uncertainty (L_mean vs L_mean3 vs L_tail), and slice-based values can be off by 2x; compare L only within one
estimator. At K = 10-20 the rising hazard means even L_tail understates the improbability of a far-tail survival. Caveats: 8 records per K, one design (40 x 40
orbits); "plateau" read from pooled life tables at ages 0.5-3 mean lives; the emulation treats the three bands' survival curves as fixed over the timeline. Descriptive
evidence, not proof.

**Next step:** (1) The near-ant flip is markedly deadlier in the 4.06M record's orbit (mean life 0.36 of the case mean, against 0.46-0.55 elsewhere): is the
record's own ant-cell neighbourhood unusually "close to launching", i.e. does a fine distance scan (flip distance 0, 1, 2, 3-5, 6-10, 20-30) of lifetime / case mean
separate records from random-pattern clouds at K = 200? 099's machinery with a distance-band loop, ~10 min. (2) Collect `fill-92-0` (K=175), `fill-94` (K=200/150/80),
`fill-96`, `fill-98`; rerun 091. Keep >= 12 unclaimed `fill-` jobs. (3) README Open list updated this run (Entry 065 line).

## Entry 066 — 2026-12-16 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (four session branches at older master tips); worked on master and pushed there.
(1) Queue (~04:31 UTC): 9 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-92-0-s09,11,12` K=175, `fill-94-1-s13,14,16` K=150, `fill-94-2-s16..18` K=80
(mu 200, 3000 gens). **Both workers alive, all 12 slots busy** (`fill-94-0` K=200 x4, `fill-94-1-s15` K=150, `fill-96-0` K=200 x4, `fill-96-1-s13..15` K=175). Unclaimed
before top-up: `fill-96-1-s16`, `fill-96-2` K=100 x4, `fill-98` K=20/60 x8 (13). `experiments/100_collect_092_094.py ../queue` (036's protocol, bootstrap `Random(100)`)
archives all 9 to `results/100_worker_batches_092_094.json` (9 archived = 9 `ok`); all 7 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 9
archived job+result pairs.
(2) Filler top-up: enqueued **8 filler jobs** (`compute/jobs_100_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds
`1_000_000_000 + 1_000_000*g + 1000*K + i`): `fill-100-0` K=200 x4 (s17-20; K=200 mu-200 has n = 8, 8 more running) and `fill-100-1` K=30 x4 (s17-20; 091 says K=30 has not
saturated). Note `fill-100-*` sorts before `fill-92-*`, so these are claimed first (long K=200 jobs first, as the claim-order lesson recommends). Now 21 unclaimed `fill-` jobs.
`ant/sim.py` gained only an analysis function (`first_visits`) that workers never call: **no rebuild needed**.
(3) Mechanism, Entry 065's next step (1): **is a record's own ant neighbourhood unusually "close to launching"?** `experiments/101_flip_distance_scan.py`: cases = 068's 8
standard K=200 records, the 8 mu-200 K=200 records (incl. 4,058,600), 068's 8 standard K=20 records, and 16 random K=200 / 8 random K=20 patterns (`Random(101)`). At NT = 40
uniform times of each case's own transient, one-cell flips in fine distance bands (ant frame): the ant's cell d0, all 4 orthogonal neighbours d1, all 4 diagonals d1.4, and 6 / 6 /
6 / 8 random cells at distance [2, 3), [3, 6), [6, 10), [20, 30) (reference band d20); each flipped orbit run to its onset (run_fast cap 8M, grid 4096; `Random("101:label:i:band:k")`).
Part B (added after the first reading): each flip's **divergence time** tau, i.e. when the ant first stands on the flipped cell (new `ant.sim.first_visits`, replayed from the same
snapshot, cap min(T - t, 2M)); until then the flipped orbit *is* the record's orbit. `results/101_flip_distance_scan.json`, parts `results/101_parts/`. ~2 min on 4 cores.
(4) Tooling check prompted by 101 (some flipped orbits of the 4.06M record ended up to 1.28M steps *before* the ant reached the flipped cell): `experiments/102_restart_phase_check.py`.
Part A restarts each record's **unflipped** orbit at 101's 40 times and compares the onset with T - t; part B lists, phase-free, every >= 15-period 104-periodic stretch before
the onset (`periodic_runs`) in 068's 56 standard records (K = 10-200), the 8 mu-200 K=200 records and 068's 28 random patterns. `results/102_restart_phase_check.json`. ~1 min.

**Results, optimiser:** No new overall record (still 4,058,600). **New K=175 maximum 3,575,704** (`fill-92-0-K175-mu200-s09`; previous 3,430,546), re-verified at 20M / 8192;
the other new K=175 runs 3.54M, 2.59M. mu-200 medians: K=175 n = 12 2.86M (above K=200 n = 8 2.76M), K=150 n = 15 2.35M, K=80 n = 18 1.50M. mu-200 slope over K = 10-200
0.676 (0.615-0.704).

**Results, (102) the highway detector depends on phase.** `run_fast` tests only at t % 2000 == 0, needing the last 2080 moves periodic, so a young periodic stretch of
~2,080-4,184 moves that later breaks is caught or not by phase, and a snapshot restart shifts the phase. Part A: unflipped restarts stop before T - t at 0 of 320 times
(std K=200), 0 of 320 (std K=20), **22 of 320 (mu-200 K=200)**: 18 of 40 times in the 4.06M record, all at the same absolute step 2,740,583, and 4 in `cw67-0-K200-mu200-s01`.
Part B (whole orbits): the 4.06M record contains exactly one long young highway, 3,295 matched steps (~32 periods) from step 2,740,585, which broke at depth 76 beyond the
window; the full run's checks missed it (a stretch that long is caught at ~66% of phases). Stretches >= 15 periods: standard records 7 in 53.8M moves (0.13 per M moves), 3
of them catchable at some phase (`cw17-4-K40-s04`, `cw17-3-K60-s01`, `-s07`, 2,231-2,879 matched); mu-200 K=200 3 in 22.2M moves, all catchable (2 records); random patterns
none in 0.85M moves (too little exposure to compare). **No record contains a stretch long enough (>= 4,184) to be caught at every phase.** The final highways of the two
mu-200 records are still periodic 20k steps after onset, 432-451 cells beyond the window.

**Results, (101) flip distance in record orbits** (medians over 8 cases, 90% CI in the JSON; times where the unflipped restart stops early (102 A) dropped, 22 of 320 in mu-200 K=200;
"life" = mean flipped-orbit life / d20 band's mean life; "post" = mean life after divergence (life - tau, diverged orbits only) / d20 mean life):

| band | std K=200 life | tau | post | mu-200 K=200 life | tau | post | std K=20 life | tau | post |
|---|---|---|---|---|---|---|---|---|---|
| d0 (ant's cell) | 0.41 | 0 | 0.41 | 0.35 | 0 | 0.35 | 0.42 | 0 | 0.42 |
| d1 | 0.56 | 0.12 | 0.40 | 0.57 | 0.12 | 0.43 | 0.56 | 0.09 | 0.46 |
| d1.4 | 0.61 | 0.16 | 0.42 | 0.63 | 0.17 | 0.44 | 0.56 | 0.10 | 0.47 |
| [2, 3) | 0.68 | 0.23 | 0.42 | 0.67 | 0.22 | 0.44 | 0.60 | 0.15 | 0.45 |
| [3, 6) | 0.72 | 0.27 | 0.42 | 0.73 | 0.30 | 0.45 | 0.66 | 0.19 | 0.46 |
| [6, 10) | 0.77 | 0.32 | 0.41 | 0.74 | 0.34 | 0.44 | 0.72 | 0.24 | 0.49 |
| [20, 30) | 1 | 0.49 | 0.43 | 1 | 0.52 | 0.42 | 1 | 0.52 | 0.48 |

Post-divergence life over the d0 band's: std K=200 1.00-1.09 for every band (all CIs include 1), mu-200 K=200 1.03-1.18 (CIs include 1), std K=20 1.10-1.13 (CIs 1.02-1.21, exclude 1).
Share of flips reached before the parent's onset: d1 0.96-0.98, d20 0.77-0.89. 4.06M record alone (22 clean times): life d0 0.28, post 0.28 against 0.35-0.44 for the other bands
(post / d0 1.3-1.6). The d1 neighbours by side (ahead / behind / left / right) differ by <= ~0.1 with overlapping CIs. Random patterns: d20 mean life is ~0.56 T (the parent's own
remaining time, i.e. far flips are mostly never reached before these short onsets, 13-130k at K=200), so their band ratios (d0 1.2-1.4) are not comparable with records and
part B was not run for them.
Re-reading 099 for the 4.06M record without its 18 contaminated times: L_tail 13.3 -> 13.4, L_mean 13.1 -> 12.8, ant's-cell flip mean life 0.36 -> 0.34 of the case mean.

**Interpretation:** **(a) A record's ant does not stand on ground unusually close to launching; near flips look deadly because far flips start late.** A flip changes the
orbit only when the ant first steps on the flipped cell, and until then the flipped orbit is the record's own, which by construction has no highway before T. That inherited,
protected stretch grows smoothly with distance (~0.12 of the reference life at distance 1, ~0.5 at 20-30) and accounts for almost the entire distance gradient in lifetime
(0.41 -> 1 at std K=200). Measured from divergence, the remaining life is flat in distance at K=200 (0.40-0.43 of the reference in every band), so the ant's immediate
neighbourhood is not special: a perturbation anywhere in the debris is equally fatal once the ant reaches it. At K=20 the ant's own cell is ~10% deadlier than any other
cell after divergence (CI excludes 1), a small effect. (b) This re-reads Entry 065's "the near-ant flip is deadlier at K=200 (0.46) and in the 4.06M record (0.36)": in a
larger cloud the ant takes longer to come back to a given cell, so far-flip orbits inherit more protected time and the near-ant ratio falls; it is a geometry/divergence effect,
not a sign of a hair-trigger neighbourhood. The 4.06M record's own d0 post-divergence life (0.28) is still the lowest single case, but it is one case with 22 usable times and
the other 7 mu-200 records do not share it. (c) **The highway detector is phase-dependent**, which matters for definitions more than for numbers. Every reported onset is the start
of the first periodic stretch the 2000-step check grid happens to catch; a stretch caught but later broken would end a run too early, and a stretch missed is (correctly) not
counted. So reported onsets are lower bounds on the true transient (time to the permanent highway), and records stand under the project's definition. Under a phase-free
detector ("any 2080-move periodic stretch is a highway") the 4.06M record would read 2,740,583 and `cw67-0-s01` ~0.57M: 5 of 64 records (2 of the 8 mu-200 K=200 ones) owe part
of their length to a missed stretch, a factor of ~0.3-0.9 in probability each, which is small beside the 1e-3-1e-6 lottery of Entry 051. (d) Restart-based lifetime
experiments (068, 072, 099, 101) inherit the phase shift; the contamination is confined to the few records with catchable stretches and moves the 4.06M record's L by < 3%.
Caveats: 8 cases per group; one cloud size contrast (K = 20 vs 200); tau capped at 2M (unreached flips excluded from "post"); random-pattern controls failed for a design reason, so
"not special" is relative to other cells of the same orbit, not to other clouds. Descriptive evidence, not proof.

**Next step:** (1) The records' young highways: 102 B gives 10 stretches >= 15 periods in 76M record moves. Is their rate and length distribution the same in generic orbits
(one-flip orbits of the same records, 099/101 parts can be re-run with `periodic_runs`)? If records have *more* catchable-but-missed stretches than generic orbits, the optimiser is
exploiting the check grid; if the same, the detector is irrelevant to selection. ~10 min. (2) Optionally propose (do not apply) a phase-free check in `compute/runner.py`
for Nova (e.g. test every 104 steps): it changes fitness semantics, so only if (1) shows exploitation. (3) Collect `fill-94-0`, `fill-94-1-s15`, `fill-96`, `fill-98`, `fill-100`;
rerun 091. Keep >= 12 unclaimed `fill-` jobs. (4) README Open list updated this run (Entry 066 line).

## Entry 067 — 2026-12-17 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Queue (~04:35 UTC): 4 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-94-0-s09,11,12` K=200 and `fill-94-1-s15` K=150 (mu 200, 3000 gens; the K=200 ones
took 67-70 h on nova-desktop). **Both workers alive, all 12 slots busy** (`fill-100-0` K=200 x4, `fill-94-0-s10`, `fill-96-0` K=200 x4, `fill-96-1-s13..15` K=175); 17 unclaimed.
`experiments/103_collect_094_096.py ../queue` (036's protocol, bootstrap `Random(103)`) archives all 4 to `results/103_worker_batches_094_096.json`; all 4 bests reproduce exactly at
20M / 8192, no grid exit, non_ok 0. Deleted the 4 archived job+result pairs.
(2) Filler: enqueued **8 jobs** (`compute/jobs_103_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_030_000_000 + 1_000_000*g + 1000*K + i`):
`fill-103-0` K=120 x4 (s17-20) and `fill-103-1` K=10 x4 (s13-16). Now 25 unclaimed. No worker-side code changed: **no rebuild needed**.
(3) Mechanism / tooling, Entry 066's next step (1): **do records hold more young highways than generic orbits of the same cloud?** `experiments/104_young_highways_generic.py`. Cases =
102 part B's records (068's 56 standard records, K = 10-200, and the 8 mu-200 K=200 records). Generic orbits: at NT = 80 uniform times of each record's run, flip the ant's own cell (the
orbit diverges at once) and follow the flipped orbit to its own `run_fast` onset O (grid 4096, cap 8M), then `periodic_runs` over O + 20k lists every >= 15-period stretch, phase-free:
stretches before O are **missed** young highways; the stretch at O either still runs 20k later (final highway) or broke (**caught** young highway, which ended the orbit early). 5,120 orbits,
365M moves (std 282M, mu-200 82.5M), none censored, every onset matched to a stretch. Records' own counts from `results/102_restart_phase_check.json`. ~3 min on 4 cores; deterministic.
A first pass at NT = 20 (98M moves) was superseded; one bookkeeping fix: 101's case builder now finds 11 mu-200 K=200 records (3 archived since 102), only 102's 8 enter the comparison.

**Results, optimiser:** No new record (still 4,058,600). New runs: K=200 3.46M, 2.78M, 2.46M; K=150 2.59M. mu-200 medians: K=200 n = 11 2.78M, K=150 n = 16 2.38M. mu-200 slope over
K = 10-200 0.678 (0.622-0.704).

**Results, (104) young highways in records vs generic orbits** (stretches >= 15 periods, per million moves; "catchable" = >= 1976 matched steps, i.e. run_fast catches it at some check phase):

| group | records: all / catchable | generic: all / catchable (missed + caught) | records expected at generic rate: all / catchable |
|---|---|---|---|
| std (K = 10-200) | 7 in 53.8M (0.13) / 3 | 28 in 282M (0.10) / 7 + 2 | 5.3 / 1.7 |
| mu-200 K=200 | 3 in 22.2M (0.13) / 3 | 11 in 82.5M (0.13) / 7 + 2 | 3.0 / 2.4 |
| together | 10 / 6 | 39 / 18 | 8.3 (P(>=10) ~0.3) / 4.1 (P(>=6) ~0.2) |

**Most generic stretches are the record's own young highways, re-launched.** 30 of the 39 generic stretches (and 16 of 18 catchable ones, including all 4 caught) have exactly the length of one of the
same record's stretches (e.g. 2,022 x4, 2,231 x4, 2,256-2,257 x3, 2,879 x2, 3,295 x2), starting within a few hundred to ~200k moves of the record's own. The perturbed orbit diverges at once,
yet comes back to the same launch site and builds the same young highway, which breaks at the same debris. Only 9 generic stretches (8 distinct sites) are novel, all < 2,100 matched steps.
**Phase luck:** generic orbits met catchable stretches 18 times and the 2000-step grid caught 4; a uniform check phase predicts 3.4. Each record missed all its own catchable stretches with probability
0.87 (`cw17-4-K40-s04`), 0.86 (`cw17-3-K60-s01`), 0.55 (`cw17-3-K60-s07`), 0.84 (`cw67-0-K200-mu200-s01`), 0.34 (4.06M record); 1 for the other 59 records.

**Interpretation:** **(a) The optimiser does not measurably exploit the check grid.** Records contain young highways at about the rate generic orbits in the same clouds do (all stretches: 10 vs 8.3
expected; catchable: 6 vs 4.1 expected; neither excess is significant), and generic orbits are caught at the rate phase luck predicts. The selection the grid exerts is the trivial one: a record must
have missed its catchable stretches, which cost it a factor 0.34-0.87 in probability in 5 of 64 records and nothing in the rest, negligible beside the 1e-3-1e-6 lottery of Entry 051. So a phase-free
detector would shorten a handful of records (4.06M -> 2.74M) but would not change what the search finds; Entry 066's step (2) (proposing a change to `compute/runner.py`) is **not** warranted, and
I did not make one. (b) **New: young-highway sites are durable features of a cloud.** A one-cell flip at the ant sends it onto a different orbit, but that orbit re-launches the record's own young
highway, of exactly the same length, in 30 of 39 cases. So the place where a highway can start and the debris that will stop it outlast a perturbation of the trajectory: the "lottery" draws of
Entry 050-051 happen at a fixed set of launch sites the cloud offers, revisited by any orbit in it, rather than at sites the orbit creates on the fly. This fits Entry 066 (a perturbation matters once
the ant reaches it, and not more near the ant) and suggests a sharper picture of the lottery: a cloud has a set of sites, each with its own "successful launch" chance per visit, and the record's
orbit is one that visited them without a success. Caveats: a "same site" is inferred from equal stretch length, not checked by position (position check is the next step); 10 record stretches and 39
generic ones are small counts; only young highways >= 15 periods are counted, not the short failed launches of Entry 048. Descriptive evidence, not proof.

**Next step:** (1) Check the "durable launch site" reading directly: for the record stretches and the generic ones with the same length, compare the ant's position and heading at the stretch start
(replay with `trajectory`, or add position output to `periodic_runs`). If confirmed, extend to the successful launches: across many one-flip orbits of one record (e.g. the 4.06M one and a K=20 record),
how many distinct cells host the final highways' starts? A small set of recurring launch sites would make the lottery a per-site property that can be measured (and perhaps predicted from the debris
around the site). ~20-30 min. (2) Collect `fill-94-0-s10`, `fill-96`, `fill-98`, `fill-100`, `fill-103`; keep >= 12 unclaimed `fill-` jobs. (3) README Open list updated this run (Entry 067 line).

## Entry 068 — 2026-12-18 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Queue (~04:31 UTC): 1 finished job, `ok`, no `failures/`, nothing quarantined: `fill-96-1-s14` K=175 (mu 200, 3000 gens, 51 h). **Both workers alive, all 12 slots busy**
(`fill-100-0` K=200 x4, `fill-100-1-s17` K=30, `fill-94-0-s10`, `fill-96-0` K=200 x4, `fill-96-1-s13,15` K=175); 24 unclaimed (~30 h of slot time by the archived mu-200 job hours).
`experiments/105_collect_096.py ../queue` (036's protocol, bootstrap `Random(105)`) archives it to `results/105_worker_batches_096.json`; its best reproduces exactly at 20M / 8192, no grid
exit, non_ok 0. Deleted the archived job+result pair.
(2) Filler: enqueued **4 jobs** (`compute/jobs_105_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_050_000_000 + 1000*K + i`): `fill-105-0` K=40 x4
(s17-20), ~12 h each, bringing unclaimed work to ~34 h on 12 slots. Now 28 unclaimed.
(3) `ant/sim.py`: `periodic_runs(..., positions=True)` also returns, per stretch, the ant's (x, y, d) after the first matched step and its (x, y) after the breaking step (default off; old
output unchanged, checked on the empty grid). Analysis only, workers never call it: **no rebuild needed**.
(4) Mechanism, Entry 067's next step (1): **are highway launch sites durable features of a cloud?** `experiments/106_launch_sites.py` re-uses 104's exact generic orbits (56 standard records
K = 10-200 + 8 mu-200 K=200 records; at 80 uniform times of each record's run, flip the ant's cell, follow to the `run_fast` onset O, onsets read from 104's parts and every young stretch
re-matched to 104's) and replays them with positions, mapped from the snapshot's ant frame back to the record's absolute frame (checked: unflipped restarts reproduce the record's own final
highway to the cell and heading). The records' own orbits are replayed the same way. (A) generic young highways with a record stretch of the same length: same start cell (Chebyshev <= 4)?
same heading? identical break cell? (B) final highways: two launches share a *site* if they run in the same diagonal direction, on lines within 2 (invariant sy*x - sx*y) and start within 4
cells; single-linkage clusters per record. (C, added after reading B) pair rate of shared sites by flip-time separation |i - j| (units of T/80), against a null of pairs of final highways from
*different* records of the same group (same window, similar cloud extent: any match is coincidence). 5,116 final highways, ~2.5 min on 4 cores, deterministic. `results/106_launch_sites.json`,
parts `results/106_parts/`.

**Results, optimiser:** No new record (still 4,058,600). New K=175 run 2,775,861. mu-200 medians: K=175 n = 13 2.81M, K=200 n = 11 2.78M; slope over K = 10-200 0.676 (0.624-0.704).

**Results, (A) young highways by position.** All **34 of 34** generic young highways with a record stretch's length start on the *same cell* as that record stretch (median distance 0), 33 with the
same heading, and **all 34 break on the identical cell**. The 9 novel stretches (other lengths) are not near the record's: 3 can be compared (the other 6 are in records with no young highway),
at 19, 44 and 208 cells from the nearest record start.

**Results, (B) final highways.** Per record, the 80 generic orbits' final highways fall on a median 56 distinct sites (41-64); the largest site holds a median ~10% of them; ~43% of orbits share
their site with an orbit flipped at a non-adjacent time. The record's own final-highway site recurs in every record (414 of 5,116 orbits, 8%), mostly from flips in the last third of the run but
in 8 records also from flips at 0.2-0.5 T (e.g. `cw18-0-K200-s02`: 25 of 80 orbits, first at flip 15 of 80). Final highways almost never start at a record's young-highway site: **1 of 5,116**.

**Results, (C) persistence** (P(two final highways share a site); "not own" excludes the record's own final site):

| flip-time separation (units of T/80) | pairs | all | not own | K <= 30 | K >= 40 |
|---|---|---|---|---|---|
| 1 | 5,049 | 0.078 | 0.053 | 0.088 | 0.074 |
| 2-5 | 19,553 | 0.060 | 0.039 | 0.072 | 0.056 |
| 6-20 | 64,220 | 0.033 | 0.020 | 0.040 | 0.030 |
| 21-40 | 63,269 | 0.010 | 0.006 | 0.012 | 0.010 |
| 41-79 | 49,835 | 0.003 | 0.001 | 0.002 | 0.003 |
| null: different records, same group | 1,431,360 | 0.0006 | | | |

**Interpretation:** **(a) Entry 067's reading is confirmed by position: a young highway is a property of the debris, not of the trajectory.** A generic orbit that diverged from the record at
once comes back, often hundreds of thousands of steps later, to the very cell where the record's young highway started, launches it with the same heading, and it dies on the very same
cell. So both the launch geometry and the debris that stops it are durable, and a young-highway site is a *trap*: it re-launches and re-breaks, and essentially never hosts a permanent
highway (1 in 5,116). **(b) Successful launch sites are also durable, but they fade.** Two orbits of the same cloud launch their final highway at the same site ~120x more often than chance
when flipped at adjacent times, still ~50-95x at 2.5-25 % of T apart, ~16x at a quarter to half of T, and ~5x (1.6x excluding the record's own site) beyond. Half of the sharing is gone at a
separation of roughly T/8. **The decay is the same in units of T at K <= 30 and K >= 40**, although T differs ~10x, so a cloud's set of launch sites turns over on a time scale that grows
with the record's length: the large clouds are slower to re-randomise, consistent with Entry 052's longer steps per open-ground visit. **(c) A sharper picture of the lottery.** At any time
a cloud offers a few dozen candidate launch sites, some traps (open start, debris in the path) and some genuine; their population changes slowly as the ant churns the debris. The
record's own final site is one of the genuine ones, and in some records it existed for most of the run (reached from flips at 0.2 T): the record's ant passed near it many times without
launching, which fits Entry 050's "each visit is a fine-grained lottery" now at a *named* site. Caveats: the null (other records' clouds) ignores that a cloud's own boundary shape
concentrates sites, so the ratios over chance are upper bounds on "memory" beyond geometry; the site criterion (line +-2, start +-4) is a choice and was not varied; clusters are
single-linkage; only highways that ended an orbit are seen (each orbit contributes one final site), so a site's per-visit success chance is not measured yet. Descriptive evidence, not proof.

**Next step:** (1) Measure the lottery per site: for one K = 20 and one K = 200 record, take the 3-5 most-shared final sites (B) plus the record's own, and count how often the record's
own orbit (and a few generic orbits) passes the site cell with the launching heading, and with what outcome (no stretch / young stretch / highway). That gives a per-site success chance per
pass; compare genuine sites with trap sites (A) and ask whether the record's ant simply visits its genuine sites less, or visits them as often and loses. ~30 min. (2) Vary the site
criterion (start +-2 / +-8) to check (C) is not a threshold artefact. (3) Collect `fill-94-0-s10`, `fill-96`, `fill-98`, `fill-100`, `fill-103`, `fill-105`; keep >= 12 unclaimed `fill-` jobs.
(4) README Open list updated this run (Entry 068 line).

## Entry 069 — 2026-12-19 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Queue (~04:31 UTC): 11 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-94-0-s10` K=200, `fill-96-0-s14,15` K=200, `fill-96-1-s13,15` K=175, `fill-100-1-s17..20` K=30,
`fill-103-1-s13,15` K=10 (mu 200, 3000 gens). **Both workers alive, all 12 slots busy** (`fill-100-0` K=200 x4, `fill-96-0-s13,16` K=200, `fill-103-0` K=120 x4, `fill-103-1-s14,16` K=10).
`experiments/107_collect_094_103.py ../queue` (036's protocol, bootstrap `Random(107)`) archives all 11 to `results/107_worker_batches_094_103.json` (11 archived = 11 `ok`); all 5 bests >= 1.5M
reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 11 archived job+result pairs. (A first pass piped into `head` and was killed before writing; see Practical lessons.)
(2) Filler: enqueued **4 jobs** `fill-107-0` K=150 x4 (s17-20; `compute/jobs_107_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds
`1_070_000_000 + 1000*K + i`), ~38 h each. Now 21 unclaimed (K=40 x4, K=175 x1, K=100 x4, K=20 x4, K=60 x4, K=150 x4). Note `fill-1xx` sorts before `fill-9x`, so `fill-96-2` / `fill-98` (queued since
Entries 064-065) wait behind every newer batch; harmless, they are all filler.
(3) `ant/sim.py` gained `highway_depth` and `fork_site_passes` (analysis only, workers never call them): **no rebuild needed**.
(4) Mechanism, Entry 068's next step (1): **the lottery per launch site.** `experiments/108_site_lottery.py`. Cases: 106's records at K = 20 (8 standard), K = 200 (8 standard) and the 8 mu-200 K = 200
records; generic orbits exactly 104's / 106's (flip the ant's cell at t_i = i T / 80, run to the branch's onset O_i), replayed by `fork_site_passes`, which forks them off one replay of the record. Sites
are exact ant states (x, y, d): the record's own final-highway start ("own"), the 5 largest clusters (size >= 3) of 106's generic final highways other than the own site ("cluster", canonical state = the
members' most common exact start state) and the record's young-highway starts ("trap"). A **visit** is a pass through the exact state (passes < 208 steps apart merged); its depth is how many following
turns match the highway's turn word at some phase (cap 20k); depth >= 10k = launch. Counted in the record's orbit over (0, T) and in each generic orbit over (t_i, t_i + O_i]. Paired rate: record visits
vs generic visits in the same absolute windows (t_i, t_i + O_i], summed over orbits. Added after the first reading: a **held-out** variant (`... holdout`: cluster sites chosen from even-indexed orbits,
rates read on odd-indexed ones, since choosing sites where generic orbits launched inflates their launch rate) and (D) a timing test (launch share of other generic orbits' visits to the same site within
+-0.1 T of each visit, record visits vs generic failed visits). Deterministic, no RNG; ~25 s per variant on 4 cores. `results/108_site_lottery.json`, `results/108_site_lottery_holdout.json`, parts in
`results/108_parts*/`.

**Results, optimiser:** No new record (still 4,058,600). New runs: K=200 3,507,621 (2nd best mu-200 K=200), 2.61M, 2.58M; K=175 2.84M, 2.46M; K=30 0.83-1.33M; K=10 0.37M, 0.25M. mu-200 medians:
K=200 n = 14 2.70M, K=175 n = 15 2.81M, K=30 n = 20 0.85M, K=10 n = 14 0.34M; slope over K = 10-200 0.670 (0.630-0.698).

**Results, (108) launch sites are exact states.** Generic final highways of a cluster start at the cluster's one canonical exact state: 131/133 (mu-200), 123/128 (K=20), 154/155 (K=200); own site 179/180.

**Results, per-visit launch chance and the record's visits** (cluster sites; "all" = sites chosen from all orbits, "held-out" = chosen from even orbits, counted on odd ones):

| group | sites all / held-out | generic launches per visit, all / held-out | record visits (all fail), all / held-out | paired visit rate record / generic, all (90% CI) / held-out | record launches expected at the time-local generic rate, all / held-out |
|---|---|---|---|---|---|
| std K=20 | 28 / 11 | 0.16 / 0.17 | 52 / 20 | 0.86 (0.78-0.94) / 0.72 (0.59-0.89) | 3.5 / 1.0 |
| std K=200 | 35 / 11 | 0.27 / 0.23 | 69 / 18 | 0.69 (0.61-0.78) / 0.75 (0.56-0.99) | 4.4 / 1.3 |
| mu-200 K=200 | 31 / 8 | 0.26 / 0.36 | 78 / 8 | 0.68 (0.60-0.78) / 0.61 (0.38-0.97) | 4.6 / 0.0 |

(The time-independent expectation, record visits x pooled launch rate, would be 8.3 / 18.5 / 20.5 (all) and 3.4 / 4.2 / 2.9 (held-out).) **Failed visits are stereotyped and immediate:** every record failure
and all but 1 of ~1,490 generic failures at cluster sites die within the first highway period (depth < 104; median ~15-40 turns), and 192 of 199 record failures have a depth that generic orbits' failures at
the same site also show (the site's single most common generic depth in 66). **Own sites:** the record visited its own final site before T only 7 times in 24 records (1 / 4 / 2), at 0.14-0.28x the generic
rate (held-out 0.16-0.38), and generic orbits launch there on 47-76% of visits. **Traps:** 4 sites, 14 record and 80 generic visits, 0 launches; 4 record and 19 generic visits re-launched the young highway
(depth >= 104). **(D) timing**, mean launch share of other orbits' visits within +-0.1 T: all sites, record visits 0.059-0.066 vs generic failed visits 0.10-0.12 (share with any nearby launch 0.25-0.35 vs
0.33-0.41); held-out, record 0.00 / 0.049 / 0.074 vs generic 0.047 / 0.071 / 0.073 (n = 8-20 record visits).

**Interpretation:** **(a) The lottery has a sharp unit: an exact ant state, open in a time window.** A cloud's genuine launch sites are single states (cell + heading), and a visit to one launches a permanent
highway with a high chance, ~1 in 4-6 (held-out 0.17-0.36), against ~1.3-1.6% per open-ground visit (Entry 051): open ground is mostly not a launch site. A failed visit is not a near miss: it breaks within
the first period, at a depth the same site shows again and again, i.e. at the same blocking debris; success presumably needs that debris to be in the right state at the moment of the visit. **(b) How a
record avoids its sites.** Its ant still visits them (199 visits to sites where generic orbits launched, all failed), at a somewhat lower rate than generic orbits in the same time windows (x0.6-0.86, CIs exclude 1
in every group, held-out included), and mostly at times when the site is closed: against the time-local launch rate its zero launches are expected 3.5-4.6 per group with all sites (P(0) ~0.01-0.03 each, but these
sites were selected by generic launches, which biases upwards), and only 0.0-1.3 per group held-out (P(0) 0.26-1; combined 2.3, P ~0.1). So, as far as these sites go, the record's survival is mostly timing
(visiting when closed) plus a modest avoidance (~0.7x the visits), not losing many fair draws at open sites. Its own final site in particular is visited rarely before T, which is expected: at 47-76% per visit a
record could not have visited it often. **(c) This refines Entry 050's "each visit is a fine-grained lottery":** the fine grain is mostly *which* exact state the ant passes and *when*; the per-visit odds at a live
site are not small. What keeps sites closed or opens them (the blocking debris) is the next thing to look at. Caveats: only sites that hosted >= 3 generic launches (the 5 largest per record) are seen, so the many
single-launch sites and the time a record spends near them are not covered; held-out counts are small (8-20 record visits per group, n = 30 sites); the +-0.1 T window and "share of other orbits' visits" are
choices that were not varied, and generic visits cluster in time near their own flips, so the all-sites timing contrast (0.06 vs 0.11) may partly be a sampling difference; descriptive evidence, not proof.

**Next step:** (1) What opens a site? For the largest held-out clusters, compare the grid around the canonical state (the highway's first-period footprint, ~20 x 20 cells ahead) at launching vs failing visits:
which cells differ, and is it the cell at the failure depth (the stereotyped blocker)? If one or two "gate" cells decide, track their colour over the record's run to see whether the record's ant visits when the
gate is shut. `fork_site_passes` can be extended to dump local grids at visits. ~30 min. (2) Coverage: repeat 108 with all clusters of size >= 2 (more sites, smaller rates), and vary WIN (0.05 / 0.2 T).
(3) Collect `fill-96-0-s13,16`, `fill-100-0`, `fill-103`, `fill-105`, `fill-96-1-s16`, `fill-96-2`, `fill-98`, `fill-107`; keep >= 12 unclaimed `fill-` jobs. (4) README Open list updated this run (Entry 069 line).

## Entry 070 — 2026-12-20 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Queue (~04:31 UTC): 15 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-96-0-s13,16` K=200, `fill-100-0-s18..20` K=200, `fill-103-0` K=120 x4, `fill-103-1-s14,16` K=10,
`fill-105-0` K=40 x4 (mu 200, 3000 gens). **Both workers alive, all 12 slots busy** (`fill-100-0-s17` K=200, `fill-107-0` K=150 x4, `fill-96-1-s16` K=175, `fill-96-2` K=100 x4, `fill-98-0-s15,16` K=20); only 6
unclaimed (`fill-98-0-s17,18` K=20, `fill-98-1` K=60 x4). `experiments/109_collect_096_105.py ../queue` (036's protocol, bootstrap `Random(109)`) archives all 15 to `results/109_worker_batches_096_105.json`
(15 archived = 15 `ok`); all 8 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 15 archived job+result pairs.
(2) Filler: enqueued **8 jobs** (`compute/jobs_109_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_090_000_000 + 1_000_000*g + 1000*K + i`): `fill-109-0` K=175 x4
(s17-20, ~72 h each) and `fill-109-1` K=80 x4 (s19-22, ~12 h). Now 14 unclaimed, ~390 slot-hours with the running jobs' remainder: enough for ~1.5 days.
(3) `ant/sim.py` gained `replay_state`, `highway_footprint` and `fork_site_gates` (analysis only, workers never call them): **no rebuild needed**.
(4) Mechanism, Entry 069's next step (1): **what opens a launch site?** `experiments/110_site_gates.py`. Same 24 records, sites and generic orbits as 108 (std K=20 x8, std K=200 x8, mu-200 K=200 x8; 80 one-flip orbits
each), traps skipped. For each site, a *reference launch* (the earliest launching pass in any orbit) is replayed and `highway_footprint` lists every cell its first 10,000 steps read, with the step k that first reads it
and the colour then (~2,134 cells, of which ~14-15 black, all within the first 10 periods). A later pass through the same state retraces the reference until the first footprint cell of the wrong colour, so
*depth = smallest wrong k* and *launch <=> no wrong cell*. One wrinkle found on the way: from one state a highway can be entered at several phases of its first period (39 of 118 sites show 2-4 launch phases), so
each phase gets its own reference and a site launches if any does. Check: the launch verdict agrees with 108's any-phase depth on **all 5,161 passes** (held-out run: 2,312 of 2,312). Footprint cells the
reference's own last APPROACH = 200 steps wrote (median 18 cells) are its *approach*; the rest is the *static* footprint, i.e. the debris. `fork_site_gates` tracks the wrong cells of every site through the record's
orbit and all generic orbits (static open/closed every 500 steps, open windows and how they end, and per pass: wrong cells, static wrong cells, first static wrong cell and how long ago it last flipped). Added after
the first reading: each visit classified as *launch* / *approach* failure (static footprint right, a cell the approach writes wrong) / *static* failure, crossed with the site's static state 500-1000 steps
before; a held-out run (108's sites chosen from even orbits, generic rates from odd ones); APPROACH = 50 and 1000. Deterministic, ~75 s per run on 4 cores. `results/110_site_gates.json`, `_holdout.json`,
`_a50.json`, `_a1000.json`; per-case parts (~60 MB, samples) not committed, regenerated by the script.

**Results, optimiser:** No new record (still 4,058,600). New runs: K=200 3.50M, 3.42M, 3.40M, 3.34M, 2.64M (mu-200 K=200 median now 3.04M, n = 19); K=120 2.37M, 1.62M, 1.29M, 1.28M; K=40 1.56M, 1.38M,
1.29M, 1.00M; K=10 0.38M, 0.34M. mu-200 slope over K = 10-200 0.679 (0.633-0.700).

**Results, (110) cluster sites** (all sites / held-out; "open" = static footprint right):

| | std K=20 | std K=200 | mu-200 K=200 |
|---|---|---|---|
| static footprint open, fraction of time, generic / record at the same times | 0.79 / 0.81 (held-out 0.81 / 0.84) | 0.76 / 0.77 (0.79 / 0.80) | 0.74 / 0.74 (0.88 / 0.89) |
| generic visits: launch / approach fail / static fail | 129 / 197 / 487 (27 / 49 / 83) | 158 / 89 / 342 (22 / 13 / 60) | 133 / 82 / 292 (17 / 10 / 20) |
| generic: share of visits finding the site open; launch share of those | 0.40; 0.40 (0.48; 0.36) | 0.42; 0.64 (0.37; 0.63) | 0.42; 0.62 (0.57; 0.63) |
| record visits (all fail): approach / static | 17 / 35 (8 / 12) | 12 / 57 (2 / 16) | 13 / 65 (2 / 6) |
| record: share of visits finding the site open | 0.33 (0.40) | 0.17 (0.11) | 0.17 (0.25) |
| static failures already closed 500-1000 steps before, generic | 394 / 476 | 299 / 338 | 278 / 292 |
| static wrong cells at a static failure, median generic / record; share with exactly 1 | 12.5 / 7.5; 2-4% | 21 / 59; 3-6% | 42 / 42; 2-4% |
| visits per M steps, record / generic | 6.8 / 10.8 | 0.91 / 1.33 | 0.93 / 1.17 |

Approach failures fail at k = 0 (the cell under the ant) or k = 1-3 (the cells just walked) in 77-100% of cases (per group and orbit kind). The first static wrong cell is the same cell in 54-75% of a site's static failures (108's
stereotyped depths). Own sites (the record's final site): static footprint open 97-100% of the time in both; the record's 7 visits before T were all approach failures. **APPROACH robustness:** 1000 gives the same
split as 200 (the approach cells saturate: every footprint cell the reference's approach writes is written in its last 200 steps); with 50, ~6 of those cells count as static and the static footprint is then open
only 6-14% of the time (records and generic equal).

**Interpretation:** **(a) There is no single gate cell.** A blocked visit has many wrong footprint cells (median ~8-60), only 2-6% have exactly one; what repeats is the *first* wrong cell, which is why 108's failure
depths are stereotyped. **(b) The debris is usually right; the approach decides.** A launch needs ~2,100 footprint cells in the right colours. Everything beyond the ant's last ~200 steps (the static footprint) is
right 74-89% of the time; the ~18 cells that the last 200 steps write are right only when the ant arrives by a particular path. So a launch site is "a place where the debris permits a highway" most of the time,
and the lottery is in how the ant arrives: which state, and which cells it has just written. **(c) Visits come at bad moments.** Although a site is open ~80% of the time, only ~40-57% of generic visits find it
open, and a blocked visit's site was almost always (83-95%) already blocked 500-1000 steps earlier: the ant reaches a site mostly during bouts of local churning that also disturb its footprint, not by spoiling
it on the final approach. Even at an open site, a visit launches only ~36-64% of the time; the rest arrive in the right cell and heading with the wrong colour under the ant or just behind it. **(d) Records:**
the debris at a record's sites is as permissive as in generic orbits at the same times (open fraction equal within ~0.01-0.03 in every group, all sites and held-out), so the optimiser has not made the debris hostile
here either (cf. Entry 050). A record survives its sites by trajectory: it visits them less (x0.6-0.8), at K=200 it finds them open less often when it does (0.11-0.25 vs 0.37-0.57, held-out; K=20 about the same),
and all its open visits (42; held-out 12) failed on the approach, where the generic rate predicts ~22 launches (held-out ~5.4, P(0) ~0.005; a selected orbit is expected to have lost such draws, cf. Entry 051's
1e-3-1e-6). This replaces Entry 069's guess that success needs the debris "in the right state at the moment of the visit": the debris usually is; the ant's last ~200 steps are what is wrong. Caveats: cluster sites
are selected by generic launches (the held-out numbers are the fair ones, and small: 8-20 record visits per group); the approach/static split is defined by one reference launch per phase, and other launching
approaches may write different cells; "open 500-1000 steps before" uses 500-step samples; record visit counts are pooled over sites and records; descriptive evidence, not proof.

**Next step:** (1) The approach. At open visits, compare launching and failing arrivals: the ant's last ~200 steps before reaching the state (path, cells written, how many times it crossed the site cell).
Is the colour under the ant at arrival (the k = 0 failures) fixed by something simple, such as the parity of the ant's earlier passes over that cell? If launching approaches share a short path (e.g. the
same last 20-50 moves), a site is effectively "state + short path", and its per-visit chance could be predicted from how often the ant's paths end that way. ~30 min, with `fork_site_gates` extended to dump the
last N moves at each pass. (2) Collect `fill-100-0-s17`, `fill-107`, `fill-96-1-s16`, `fill-96-2`, `fill-98`, `fill-109`; keep >= 12 unclaimed `fill-` jobs. (3) README Open list updated this run (Entry 070 line).

## Entry 071 — 2026-12-21 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Queue (~04:31 UTC): 9 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-100-0-s17` K=200, `fill-107-0-s17,18` K=150, `fill-96-2` K=100 x4, `fill-98-0-s15,16` K=20 (mu 200,
3000 gens). **Both workers alive, all 12 slots busy** (`fill-107-0-s19,20` K=150, `fill-109-0` K=175 x4, `fill-109-1` K=80 x4, `fill-96-1-s16` K=175, `fill-98-0-s17` K=20); 5 unclaimed (`fill-98-0-s18`,
`fill-98-1` K=60 x4). `experiments/111_collect_096_107.py ../queue` (036's protocol, bootstrap `Random(111)`) archives all 9 to `results/111_worker_batches_096_107.json` (9 archived = 9 `ok`); every best
>= 1.5M reproduces exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 9 archived job+result pairs.
(2) Filler: enqueued **8 jobs** (`compute/jobs_111_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_110_000_000 + 1_000_000*g + 1000*K + i`): `fill-111-0` K=200 x4
(s21-24; ~70 h on the desktop, ~105-110 h on azuriel) and `fill-111-1` K=100 x4 (s25-28, ~18-26 h). Now 13 unclaimed, roughly 2 days of work with the running jobs' remainder.
(3) `ant/sim.py`: `fork_site_gates(..., history=N)` adds the ant's last N turns to every pass (default 0: old output unchanged, checked on a test orbit), and `approach_path` turns them into cells (checked
against a direct replay). Analysis only, workers never call them: **no rebuild needed**.
(4) Mechanism, Entry 070's next step (1): **how does the ant arrive at a launch site?** `experiments/112_site_approach.py` reruns 110 (same 24 records, sites, 80 one-flip generic orbits each) with
histories (H = 200, then H = 2000 after the first reading). For each visit, S = the longest common suffix of its turn string with that of any *library* launch at the same site (same end state, so S equal
turns = the same last S moves over the same cells). Library: launches of the other generic orbits (default), or of even-indexed orbits with visits counted on odd orbits + the record (`holdout`, 108's held-out sites).
Found on the way: a launching pass is often reached already ~33-37 moves (median; up to 105) into highway motion, and all highways share one turn word, so S is partly trivial; added `hw_suffix` (the
highway-word part; failed visits ~8-17, chance ~7) and read S beyond it. Then `experiments/113_route_entries.py` (added after reading 112): from each even-orbit launch, the state m moves before it (m = 20 ...
2000, "route state"), and with `fork_site_passes` every pass through a route state in the odd orbits and the record: does the orbit reach the site exactly m moves later, and launch? Deterministic, ~1 min per
run on 4 cores. `results/112_site_approach{,_h2000,_holdout,_holdout_h2000}.json`, `results/113_route_entries.json`; parts (~170 MB) git-ignored, regenerated by the scripts.

**Results, optimiser: new record 4,500,813** (`fill-100-0-K200-mu200-s17`, azuriel, 110 h; best at gen 2815; was 4,058,600 since Entry 063). Re-verified exactly at 20M steps / 8192 grid, no grid exit. Other new
runs: K=150 2.37M, 1.80M; K=100 1.88M, 1.64M, 1.28M, 1.22M; K=20 0.96M, 0.94M (the best two mu-200 K=20 runs so far). mu-200 medians: K=200 n = 20 3.07M, K=175 n = 15 2.81M; slope over K = 10-200 0.670 (0.629-0.693).

**Results, (112) shared paths** (cluster sites, generic orbits, H = 2000; held-out in brackets):

| | std K=20 | std K=200 | mu-200 K=200 |
|---|---|---|---|
| launches; S median (turns shared with another launch) | 129; 494 (27; 639) | 158; 1,546 (22; 2,000) | 133; 887 (17; 267) |
| launches with S >= 2000 | 31 (6) | 72 (12) | 49 (3) |
| launches whose S exceeds the highway-word suffix by > 5 | 107 / 129 (26 / 27) | 149 / 158 (22 / 22) | 115 / 133 (14 / 17) |
| failed visits, S median: approach / static; approach failures with S >= 20 | 1 / 1; 6 of 197 | 0 / 1; 1 of 89 | 0 / 1; 7 of 82 |
| open visits: P(launch \| S >= 20) | 116/122 (26/26) | 152/153 (22/23) | 125/132 (15/17) |
| open visits: P(launch \| S < 5) | 10/172 (1/35) | 2/78 (0/9) | 6/76 (0/8) |
| sites with launches; launches on the site's most common 20-move / 200-move / 2000-move path | 28; 107 / 96 / 43 | 35; 152 / 120 / 83 | 31; 121 / 96 / 60 |

Own sites look the same (S median 1,885-2,000). Records' visits (all fail) share as little with launch paths as generic failures (S median 0-1); exceptions: one mu-200 record visit followed a launch route for 363
moves and failed on the cell under the ant, and four others shared 23-59 moves.

**Results, (113) route states** (held-out; passes through the state m moves before a known launch; "launch" = reached the site exactly m moves later and launched):

| m | std K=20: generic P(launch), passes/M steps rec / gen | std K=200 | mu-200 K=200 |
|---|---|---|---|
| 20 | 0.13; 19 / 44 (0.43x) | 0.22; 1.7 / 4.7 (0.35x) | 0.27; 1.1 / 2.9 (0.39x) |
| 100 | 0.07; 25 / 44 (0.58x) | 0.16; 3.0 / 4.9 (0.61x) | 0.14; 2.2 / 3.4 (0.65x) |
| 500 | 0.04; 73 / 93 (0.78x) | 0.05; 8.2 / 10.4 (0.79x) | 0.04; 7.8 / 8.5 (0.92x) |
| 2000 | 0.003; 106 / 115 (0.92x) | 0.014; 20 / 20 (1.02x) | 0.019; 15 / 15 (0.98x) |

Generic passes that reach the site m moves later launch 73-100% of the time. **Record passes: 0 launches at every m** (they never launch before T by definition); at m = 20, 96 record passes, of which 4 reached the
site and failed, where the pooled generic per-pass rate gives 5.4 / 6.4 / 6.7 (sum ~18; not time-matched, and the counts at different m overlap: the same events seen from different distances).

**Interpretation:** **(a) A launch site is the end of a route.** Different generic orbits launch at a site after retracing the *same* path for hundreds to thousands of moves: the ant enters an undisturbed stretch of debris
in a particular state and the debris then dictates every move. Launches at one site mostly come along one route (modal 20-move path: 83-96% of launches). Failed arrivals come from elsewhere: they share 0-1 moves with
any launch. This explains Entry 070's "approach failures" (wrong colour under or just behind the ant at an open site): such an arrival came by a different path, and the cells its last moves wrote have the
wrong colours. Part of this is tautological: an arrival that copies a launch's last ~20 moves has also copied the colours those moves wrote. The non-trivial parts are how *long* the shared paths are and that
there is essentially one per site. **(b) The lottery is spread along the route.** From 20 moves out, only 13-27% of passes stay on the route to the site; from 2,000 moves, 0.3-2%: every step of the route needs the
next debris cell right, and any disturbance turns the ant off it. Entry 069's "1 in 4-6 per visit" is the last link of this chain, and Entry 051's ~1.5% per open-ground visit is about the odds from far up a route.
**(c) Records reach the routes but fall off on the way in.** A record's ant passes far-up route states (m = 1,000-2,000) as often as generic ant (0.8-1.0x per step) but the nearer states less and less
(0.35-0.45x at 20 moves), and none of its passes near the end went through. So what separates a record from a generic orbit is not hostile debris (Entries 050, 070) or avoiding the routes' entrances, but that
along the routes something turns it off more often, perhaps its own recent churning near the route, which is what closes sites in Entry 070. Caveats: the record-vs-generic comparisons are pooled over time (Entry 069
showed time-local rates lower the record's expected launches, 3.5-4.6 -> 0.0-1.3); route states are taken from held-out launches but each launch contributes one state per m, and nearby states are not
independent; passes at different m count overlapping events; held-out counts are small (17-27 launches per group); "same state at exactly t + m" is taken as "stayed on the route" without checking that the
path in between is identical. Descriptive evidence, not proof.

**Next step:** (1) Time-match 113: for each record pass through a route state, compare with generic orbits' passes through the same state within +-0.1 T (as 108's timing test). If the record's drop-off along routes
vanishes when time-matched, records simply move along routes when the routes are broken; if not, the record's own recent path is what turns it off. Also find, for each pass that leaves a route, the first
cell where its colour differs from the launch path, and how recently the ant itself wrote it. ~30 min, from 113's parts plus a `fork_site_passes` replay. (2) Collect `fill-107-0-s19,20`, `fill-109`, `fill-96-1-s16`,
`fill-98`, `fill-111`; keep >= 12 unclaimed `fill-` jobs. (3) README: record and Open list updated this run (Entry 071 line). The new 4.50M record is not yet in the mechanism case sets (104-113 use the
older records); add it when cases are next rebuilt.

## Entry 072 — 2026-12-22 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Queue (~04:31 UTC): 8 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-107-0-s19,20` K=150, `fill-109-1` K=80 x4, `fill-96-1-s16` K=175, `fill-98-0-s17` K=20 (mu 200, 3000 gens). **Both
workers alive, all 12 slots busy** (`fill-109-0` K=175 x4, `fill-111-0` K=200 x4, `fill-111-1` K=100 x4); 5 unclaimed (`fill-98-0-s18` K=20, `fill-98-1` K=60 x4). `experiments/114_collect_096_109.py ../queue` (036's
protocol, bootstrap `Random(114)`) archives all 8 to `results/114_worker_batches_096_109.json` (8 archived = 8 `ok`); all 6 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 8
archived job+result pairs.
(2) Filler: enqueued **8 jobs** (`compute/jobs_114_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_140_000_000 + 1_000_000*g + 1000*K + i`): `fill-114-0` K=120 x4
(s21-24) and `fill-114-1` K=10 x4 (s17-20). Now 13 unclaimed.
(3) `ant/sim.py`: `fork_site_passes` gained `probe` / `probe_every` (a callback with the live grid and last-flip times; default off, output identical to the old version on a test orbit). Analysis only, workers never
call it: **no rebuild needed**.
(4) Mechanism, Entry 071's next step (1): **why does a record's ant fall off launch routes more often?** `experiments/115_route_departures.py` (same 24 records and 113's held-out routes: launches of even-indexed
generic orbits, passes counted in odd-indexed orbits and the record; m up to 1,800 so that 200 earlier moves are known). (A) Record and generic passes of each route state counted in the *same* absolute windows
(t_i, t_i + O_i], also with each window cut 1,000-10,000 steps before the generic orbit's launch. (B) How many moves each pass stays on the route (until the first cell of the wrong colour), against generic passes of
the same state within +-0.1 T. (C) Age and origin of that wrong cell. (D) Share of time a route's debris is fully right. The cuts, and the cut version of (B), were added after the first reading showed the generic
excess sitting next to the launch. ~35 s, replays deterministic, bootstrap over records `Random(115)`. `results/115_route_departures.json`.
Then `experiments/116_runin_recheck.py` (no simulation; `Random(116)`): the same cut applied to Entry 069's visit rates and Entry 070's open shares. `results/116_runin_recheck.json`.

**Results, optimiser:** No new record (still 4,500,813). New runs: K=175 2.33M; K=150 2.35M, 1.63M; K=80 2.05M, 1.96M, 1.74M, 1.49M; K=20 0.71M. mu-200 medians: K=80 n = 22 1.57M, K=150 n = 20 2.35M, K=175 n = 16
2.79M; slope over K = 10-200 0.672 (0.629-0.693).

**Results, (115 A) record / generic passes of the state m moves before a launch, same time windows** (pooled, 24 records, 90% CI over records):

| m | whole windows | cut 1,000 before launch | cut 2,500 | cut 10,000 |
|---|---|---|---|---|
| 20 | 338 / 523 = **0.65** (0.54-0.73) | 0.79 (0.67-0.91) | **0.83** (0.71-0.94) | 0.83 (0.71-0.98) |
| 50 | 424 / 579 = 0.73 (0.61-0.85) | 0.91 (0.79-1.02) | 0.95 (0.84-1.07) | 1.01 (0.90-1.14) |
| 200 | 798 / 1,043 = 0.77 (0.64-0.89) | 0.89 (0.76-1.03) | 0.92 (0.80-1.04) | 0.93 (0.81-1.07) |
| 500 | 1,420 / 1,572 = 0.90 (0.84-0.96) | 0.96 (0.90-1.02) | 0.98 (0.92-1.04) | 1.01 (0.97-1.07) |
| 1,800 | 2,295 / 2,363 = 0.97 (0.91-1.04) | 0.95 (0.89-1.02) | 0.98 (0.91-1.05) | 1.00 (0.95-1.07) |

(The record's count can exceed its real passes: windows of different generic orbits overlap.)

**(B) Staying on.** Record passes that stay >= 20 moves, observed / expected from generic passes at the same state and time: 3 / 6.3 (m = 20), 3 / 8.5 (200), 4 / 7.1 (500), 10 / 13.0 (1,800); with the run-in cut on both
sides 2 / 1.8, 3 / 4.5, 3 / 3.6, 10 / 11.9. (Rows overlap: one approach is seen at several m.) Generic against other generic passes gives 0.85-1.21 by group (stays >= 20), so the expectation is calibrated to ~+-20%.
**Leaving is immediate:** of 2,265 generic passes at m = 1,800, 69 (3%) stay 10 moves, 52 stay 20, 41 stay 100, 15 all 1,800; at m = 500, of 1,495: 74, 57, 55, and 53 all 500. The median pass leaves at its first or second move,
in records and generic orbits alike.
**(C) What turns it off** (m = 1,800, record / generic): a cell the launch itself had written in its 200 moves *before* the route state in 54% / 58% (m = 50: 74% / 78%), otherwise older debris; the ant had flipped the wrong
cell within its own last 200 steps in 35% / 35%, 200-20,000 steps ago in 24% / 26%, longer ago in 34% / 32%, never in 7% / 6%.
**(D) Routes' debris fully right,** share of time, record / generic in the same cut windows: last 100 moves 0.395 / 0.385, last 500 0.084 / 0.081, last 1,800 0.031 / 0.029 (ratios 1.03, 1.04, 1.08; CIs 1.01-1.04, 0.99-1.08, 1.04-1.16).
**Check:** all but 2 of 852 passes that stayed on the route were at the site m moves later; 142 other passes (14% of those at the site at t + m) got there although a route cell was wrong, so 113's "stayed" slightly over-counts.

**Results, (116) Entries 069 / 070 with the run-in cut** (cluster sites; 2,500 steps; other cuts agree):

| | std K=20 | std K=200 | mu-200 K=200 | held-out, pooled |
|---|---|---|---|---|
| visits, record / generic: whole windows -> cut | 1.00 -> 1.00 (0.84-1.09) | 0.75 -> 0.81 (0.65-0.93) | 0.75 -> 0.77 (0.67-0.87) | 0.82 -> 0.89 (0.72-1.02) |
| share of generic visits finding the site open: whole -> cut | 0.40 -> 0.28 | 0.42 -> **0.17** | 0.42 -> **0.19** | 0.46 -> 0.27 |
| the record's share | 0.33 | 0.18 | 0.17 | 0.26 |

(108's own visit counting reproduces Entry 069's 0.86 / 0.69 / 0.68 with whole windows and gives 1.00 / 0.81 / 0.77 with the cut. The uncut numbers differ partly because 108
lets generic windows run past the record's T (K = 20: 0.94 when clipped); the rest is presumably 110's tracker, which stops counting a site once it launches. With the cut the two agree.)

**Interpretation:** **(a) This corrects Entries 070 and 071: the record's "drop-off along routes" and its "finding sites open less often" are artefacts of the comparison.** Generic orbits were followed right up to their own
launch, and that run-in necessarily passes the near route states and an open site. No orbit that has not launched yet can show it, record or not. With the last 1,000-10,000 steps before each generic launch removed, records pass route states
at the generic rate from 50 moves out onwards (0.92-1.02 at a 2,500-step cut), stay on them about as long as expected from the few events there are, are turned off by the same kinds of cells, and find sites open as often (0.21 vs 0.22 pooled). Their routes' debris is
right at least as often. So Entry 071's suggestion that the record's own churning turns it off more often is **not supported**. **(b) What is left** is a modest deficit very close to the launch sites: 0.83x at 20 moves and
~0.8x visits at K = 200. These sites were partly chosen because generic orbits launched there, and held-out the visit deficit is 0.89 with a CI that includes 1, so I read it as unresolved rather than as avoidance.
**(c) A record's orbit looks like a generic orbit that simply has not launched yet.** That is what the lottery reading (Entries 050-051) predicts, now down to single launch routes. It is not proof that nothing distinguishes the
two: every test has limited power, and the counts of long stays are in single digits.
**(d) Entry 071's "the lottery is spread along the route" also needs changing.** Passing through a route state is mostly a coincidence of position and heading: 97% of passes at 1,800 moves out leave within 10 moves,
because the ant arrived another way and the cells around it differ. Those that hold for 20 moves often go far (93% of them the whole way at m = 500, 29% at m = 1,800). So the draw is mostly *getting onto* a route, plus a
smaller, distance-dependent risk of falling off. Caveats: 24 records, 27 + 22 + 17 held-out launches; the cut length is a choice (tested 1,000-10,000); removing the run-in conditions generic orbits on not launching soon, which is the right match for a record but makes
"stays to the end" zero by construction, so (B) can only be read at short stays; "right debris" excludes the route's own last 200 moves before the state; descriptive evidence, not proof.

**Next step:** (1) How does an orbit get *onto* a route? Launch histories of 2,000 moves are often shared in full (Entry 071), so routes start further back. Rerun 112 with H = 20,000 on the held-out sites and find, for each
pair of launches at a site, where their paths first coincide, and what is special there (does the ant re-enter debris untouched for a long time? how old are the cells it reads in the first 50 shared moves?). `probe` gives the ages directly. ~30 min. (2) The
4.50M record is still missing from the mechanism case sets (104-116); it needs 104 / 106 / 108 parts first. As a single new case it is a fair out-of-sample check of (a). (3) Collect `fill-109-0`, `fill-111`, `fill-98`,
`fill-114`; keep >= 12 unclaimed `fill-` jobs. (4) README Open list updated this run (Entries 070-072 lines).

## Entry 073 — 2026-12-22 (scheduled run)

(Same local date as Entry 072; this run started 2026-12-23 04:30 UTC.)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there.
(1) Queue (~04:31 UTC): 5 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-109-0-s19,20` K=175, `fill-111-1-s25..27` K=100 (mu 200, 3000 gens). **Both workers alive, all 12 slots busy** (`fill-109-0` K=175 x2,
`fill-111-0` K=200 x4, `fill-111-1-s28` K=100, `fill-114-0` K=120 x4, `fill-114-1-s17` K=10); 8 unclaimed. `experiments/117_collect_109_111.py ../queue` (036's protocol, bootstrap `Random(117)`) archives all 5 to
`results/117_worker_batches_109_111.json` (5 archived = 5 `ok`); all 5 bests reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 5 archived job+result pairs.
(2) Filler: enqueued **8 jobs** (`compute/jobs_117_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_170_000_000 + 1_000_000*g + 1000*K + i`): `fill-117-0` K=175 x4 (s21-24) and
`fill-117-1` K=40 x4 (s21-24). Now 16 unclaimed.
(3) New `ant/trace.c` + `ant.sim.Tracer`: a C stepper for analysis that keeps each cell's last flip time (checked against `trajectory` and a brute-force age count). Workers never call it: **no rebuild needed**.
(4) Mechanism, Entry 072's next step (1): **how does an orbit get onto a launch route?** I first ran the null that Entries 071-072 lacked: how often does *any* stretch of a generic orbit retrace moves another orbit made?
`experiments/118_route_entry.py`: 76 records (106's 64, plus 12 newer mu-200 K=200 ones, not used in 104-116, incl. the 4,500,813 record) x 104's 80 one-flip orbits; all 5,120 onsets shared with 104 agree. S(e) = longest stretch of moves
ending at step e that some other generic orbit of the same record also made (S_rec: the record's own orbit). Read at every launch (first highway step, *all* launches, not only those at shared sites), at fixed distances before it, and at
"base" points: other orbits at the same absolute time (+-2% T), >= 10,000 steps before their own launch. The record's own points and the match on time since the fork were added after a 4-case pilot. `118b_offpath.py`
(added after reading 118): the same without queries on the record's path. `experiments/119_rejoin.py` (likewise added): for every step, is a forked orbit *on its parent's path* (inside a stretch of >= 100 moves the parent also makes)?
With controls: forks of generic parents (8 per record with onset >= 60k, 5 forks each) and of 068's random patterns. Seeds `Random("118:label")`, `Random("119:label")`; bootstraps over records `Random(118)`, `Random(1182)`,
`Random(119)`. `results/118_route_entry.json`, `118b_offpath.json`, `119_rejoin.json`. 119's masks agree exactly with an independent dictionary-based ant on 3 orbits.

**Results, optimiser:** No new record (still 4,500,813). New runs: K=175 2.32M, 1.85M; K=100 2.05M, 1.98M, 1.55M. mu-200 medians: K=175 n = 18 2.76M, K=100 n = 23 1.82M; slope over K = 10-200 0.671 (0.627-0.691).

**Results, (118) sharing is the normal state, and mostly runs through the record's path** (76 records pooled, 90% CI over records):

| point | n | S >= 100 | S >= 2,000 | on a >= 100-move stretch of the record's path |
|---|---|---|---|---|
| launch | 5,902 | 0.34 (0.33-0.35) | 0.16 | 0.08 |
| 2,000 moves before launch | 5,725 | 0.29 | 0.16 | 0.14 |
| 20,000 moves before launch | 4,340 | 0.41 | 0.28 | 0.35 |
| base (ordinary, time-matched) | 58,230 | **0.53** (0.52-0.55) | 0.40 | **0.53** (0.51-0.55) |

The 12 new records alone give the same (launch 0.37, base 0.55, record's path 0.59). At base points the record made the same moves a median 128 steps earlier or later.
**Off the record's path** (118b), launches do end shared stretches more often than ordinary points: 0.28 vs 0.14, x**2.0** (1.8-2.2) at equal time since the fork, x1.7 (1.55-1.82) when also matched on how much of the ground is older than the fork. The excess
fades going back: 0.25 / 0.21 / 0.18 / 0.15 / 0.13 at 200 / 1,000 / 2,000 / 5,000 / 10,000 moves before launch.
**Where paths merge** (uncensored merges, 50 moves after vs before): the ant enters older ground, median age of the cells 78k vs 21k steps for launch paths, 32k vs 9k for base points; share untouched since the fork 0.66 vs 0.46 and 0.64 vs 0.46.
Every merge (26,657) is at one cell entered with opposite colours, as reversibility requires.

**Results, (119) one-flip orbits rejoin their parent:**

| | std K <= 20 | K = 40-60 | K >= 100 | mu-200 K=200 | all 76 |
|---|---|---|---|---|---|
| share of generic orbits' time on the record's path | 0.42 (0.39-0.45) | 0.50 | 0.60 | 0.63 (0.61-0.65) | **0.59** (0.57-0.60) |
| the same with stretches >= 1,000 | 0.38 | 0.45 | 0.56 | 0.60 | 0.55 |
| orbits that ever rejoin; first return, median steps after the flip | 0.94; 100 | 0.97; 101 | 0.98; 123 | 0.99; 98 | **0.97; 108** |
| on the parent's path 2,000 / 20,000 steps after the flip: record parents | 0.53 / 0.20 | 0.56 / 0.36 | 0.59 / 0.48 | 0.62 / 0.54 | 0.58 / 0.42 |
| ... generic parents | 0.58 / 0.28 | 0.58 / 0.41 | 0.57 / 0.42 | 0.56 / 0.46 | **0.57 / 0.41** |

Random patterns' own orbits: 0.54 / 0.28 (155 forks). About 57% of on-path stretch starts are within 200 steps of the record's own timing, 67% within 1,000, 85% within 10,000. Only 8% of launches happen on the path; orbits are off it for a median 2,700
steps before launching. **Entry 067/068's repeated young highways:** of 30 before an orbit's onset, 28 were launched by an orbit already on the record's path 200 steps earlier (26 at 1,000 steps).
**Lottery score with this flip (ant's cell only)**, median per record, T x launches / steps: all steps 15.5 (K <= 20: 8.4; mu-200: 21.8); off-path steps and launches only **35.6** (12.3; 59.2), against ln(evaluations) = 14.0 (mu-200: 15.6).

**Interpretation:** **(a) "Generic" orbits are not independent of the record.** Flip the cell under the ant and it takes a short detour, returns to its old path, and follows it slightly early or late, for thousands of steps at a time, until it meets
a cell the detour changed; then it may return again. This is how the ant behaves, not a trait of records: orbits forked off generic parents do it as much, and random patterns' do it too. So Entry 042's picture ("any change the ant touches sends it onto
a different, generic orbit") is too strong: the orbit does lose most of the remaining delay, but through repeated departures, not one. **(b) Corrections.** Entry 067/068's "a diverged orbit comes back and re-launches the record's young highway, so sites are durable" is mostly this:
the orbit was on the record's path and did what the record did. Entry 071's shared routes are real but much less special than they looked: retracing old paths is what the ant does about half the time, 071 had no null for it, and its sites were chosen for repeated
launches. Over all launches, a third end a shared stretch, *fewer* than at ordinary moments; only off the record's path is there a ~2x excess, confined to the last few thousand moves. **(c) How a path is joined** (the question I started with): by running into ground
undisturbed for a long time, which then dictates the moves. That holds for ordinary paths as much as for launch routes. **(d) Every record-vs-generic comparison so far (054-072) is diluted**, since ~40-65% of the generic time is the record's own path. The null
results ("records' visits, open ground, debris and routes look generic") are weaker evidence than stated, and small differences (Entry 072's 0.8-0.9x near launch sites) may be larger off the path. I have not redone them. **(e) The lottery score is
now uncertain by ~2x or more.** Time spent on the record's path is protected by construction. If the off-path hazard applied to the record's whole run, L would be ~36-59 at K >= 100, far beyond what ~10^6-10^7 independent draws can find (ln M ~14-16); already the
all-step value for this flip exceeds ln M. So either the hazard along undisturbed old paths is much lower than off them (then the all-step value is nearer the truth), or records are not found as single lucky draws but built up over generations by children
that rejoin their parent's path and inherit its protected stretches. Entry 051's "records sit where independent draws would put them" should be read as open again. Caveats: "on path" = 100 identical moves at any time offset (1,000 gives nearly the same);
only ant's-cell flips; generic parents are selected for onset >= 60k; the base points' 10,000-step clearance excludes the run-in by design; the 2x route excess depends on the matching used; descriptive evidence, not proof.

**Next step:** (1) Redo the key record-vs-generic comparisons with on-path time removed: at minimum 116's visit and open shares, 115 (A)'s route passes and 056's open-ground share, per off-path step, next to the record in the same windows; `119_rejoin.on_path` gives the mask. Do
the nulls survive? (2) Separate the two readings in (e): do the optimiser's own children (077's replays, or 071's window flips of a record) rejoin the *parent's* path, for how long, and do those that beat or come near their parent spend more time on it? That would be a mechanism for
heritability (Entries 054-056). (3) Collect `fill-109-0-s17,18`, `fill-111`, `fill-114`, `fill-98`, `fill-117`; keep >= 12 unclaimed `fill-` jobs. (4) README updated this run (mechanism bullets and Open list).

## Entry 074 — 2026-12-23 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master (five session branches at older master tips); worked on master and pushed there.
(1) Queue (2026-12-24 ~04:30 UTC): 12 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-109-0-s17` K=175, `fill-111-0-s21` K=200, `fill-111-1-s28` K=100, `fill-114-0-s21..23` K=120, `fill-114-1` K=10 x4,
`fill-117-1-s21,22` K=40 (mu 200, 3000 gens). **Both workers alive, all 12 slots busy**, but only 4 jobs were unclaimed. `experiments/120_collect_109_117.py ../queue` (036's protocol, bootstrap `Random(120)`) archives all 12 to
`results/120_worker_batches_109_117.json` (12 archived = 12 `ok`); all 6 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 12 archived job+result pairs.
(2) Filler: enqueued **12 jobs** (`compute/jobs_120_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_200_000_000 + 1_000_000*g + 1000*K + i`): `fill-120-0` K=200 x4 (s25-28), `fill-120-1`
K=150 x4 (s21-24), `fill-120-2` K=100 x4 (s29-32). Now 16 unclaimed, ~600 slot-h: about 2 days. No worker-side code changed: **no rebuild needed**.
(3) Mechanism, Entry 073's next step (2), taken before its step (1) because it decides between the two readings of the lottery score: **do the optimiser's own children inherit their parents' paths?**
- `experiments/121_lineage_replay.py`: exact replays, with parentage, of the first 300-400 generations of 8 standard jobs (2 each at K = 20, 40, 60, 100; mu 40, lam 400; all 8 histories match the archive). Keeps every *improver* (new child
  whose onset beats both parents), a 1% random sample of new children (*ordinary*, `Random("121:job")`) and the ancestry of each final best.
- `experiments/122_path_inheritance.py`: 119's "on the parent's path" (a stretch of >= 100 moves that parent also makes before its own onset, at any time; either parent counts) for 10,759 ordinary children and 952 improvers (all, or 150 per job plus
  the sampled ones; `Random("122:job")`). Null: the final best of the other seed's job at the same K. Bootstrap over (job, 20-generation block) `Random(122)`.
- `experiments/123_record_mutant_paths.py`: the same for 120 mutants (071's seeds, onsets as there) of each of 068's 56 final records, K = 10-200. `experiments/124_late_parting.py`: improvement rate against the time at which a child's path first
  parts from its parent's, all 1,675 improvers.
- Added after the first reading: the "parted" hazards and the parting times. The first version counted the stretch before the paths part, where child and parent are the same orbit, as protected time.

**Results, optimiser:** No new record (still 4,500,813). New runs: K=200 3.02M; K=175 2.03M; K=120 2.55M, 1.65M, 1.64M; K=100 1.62M; K=40 1.00M, 0.97M; K=10 0.40M, 0.25M, 0.21M, 0.19M. mu-200 medians: K=200 n = 21 3.04M, K=175 n = 19 2.74M,
K=120 n = 23 1.82M; slope over K = 10-200 0.671 (0.629-0.696).

**Results, (122) how much of an improver is copied:**

| | K = 20 | K = 40 | K = 60 | K = 100 |
|---|---|---|---|---|
| ordinary children: share of steps on a parent's path (pooled) | 0.085 (0.079-0.092) | 0.53 (0.46-0.59) | 0.55 (0.48-0.61) | 0.73 (0.68-0.76) |
| improvers: the same, pooled / median improver | 0.029 / **0.006** | 0.49 / **0.31** | 0.60 / **0.61** | 0.78 / **0.80** |
| parting time / better parent's onset, median: ordinary / improvers | 0.0009 / 0.0015 | 0.006 / 0.14 | 0.008 / 0.38 | 0.034 / 0.40 |
| improvers: new steps / better parent's onset, median | 1.10 | 0.80 | 0.44 | 0.21 |
| improvers that follow a parent to the last 5% of its run (ordinary children) | 0.6% (0%) | 28% (0.7%) | 44% (1.4%) | 73% (6%) |
| ... ending in the parent's own launch, just reached later | 0% | 4% | 11% | 24% |
| onset gain of improvers, median | x1.12 | x1.10 | x1.09 | x1.03 |

The null (an unrelated pattern's path) is < 0.01% everywhere. Requiring stretches >= 1,000 moves changes the K >= 40 shares by <= 0.04.

**Protection:** chance that an ordinary child launches within the next 5,000 steps, after the paths have first parted: on a parent's path 0.031, off it 0.216 (K >= 40 pooled). Compared within job, age and distance to the parent, the ratio is **0.21 (0.19-0.23)**;
K = 20: 0.60 (0.38-0.88). For mutants of the final records (123): 0.41, 0.11, 0.13, 0.19, 0.18, 0.11, **0.09** at K = 10, 20, 40, 60, 100, 150, 200, with 24% (K=10) to 49% (K=200) of the steps after parting on the record's path.

**Results, (124) improvement rate by parting time** (K >= 40; tau = parting time / that parent's onset):

| tau | 0-0.001 | 0.001-0.01 | 0.01-0.1 | 0.1-0.3 | 0.3-0.6 | 0.6-0.9 | >= 0.9 |
|---|---|---|---|---|---|---|---|
| ordinary children in the sample | 1,461 | 2,285 | 2,504 | 912 | 381 | 70 | 13 |
| improvers | 56 | 118 | 157 | 240 | 396 | 446 | 90 |
| rate | 0.04% | 0.05% | 0.06% | 0.26% (0.20-0.33) | 1.0% (0.8-1.3) | **6.4%** (5.2-7.9) | 6.9% (4.5-13) |
| median gain | x1.14 | x1.12 | x1.11 | x1.06 | x1.04 | x1.03 | x1.02 |

So 62% of improvers, but 6% of ordinary children, part after 30% of the parent's run. In generations > 150 the contrast is larger (0.004-0.009% below tau = 0.1, 4.3% at 0.6-0.9). At K = 20 late parting is almost absent (8 of 3,133 ordinary children beyond tau = 0.1).

**Results, (122 E) lineages of the final bests.** Following, link by link, the parent whose path covers more of the child, 5-43 links at K >= 40. Share of the final best's path that some ancestor *with less than half its onset* had already made: 0.29, 0.38 (K=100), 0.36, 0.10
(K=60), 0.35, 0.00 (K=40), 0.00, 0.00 (K=20). Share first made by the final pattern itself: 0.52, 0.07, 0.54, 0.90, 0.45, 0.97, 1.00, 0.84. The two K >= 40 runs with little or no inheritance (K=60 s02, K=40 s02) are also the ones that had got less far (243k and 206k, against 683k and 424k for the other seed).

**Interpretation:** **(a) At K >= 40 long delays are built up, not drawn in one go.** This decides Entry 073's (e) for the generations and Ks measured. The typical improver at K = 60-100 is its parent's run, copied for most of its length, with a modification late on (at K = 40 the copying is looser: median 31%, parting at 0.14): the ant first meets a changed cell a third of the way in or later, often returns to the old path,
and near the end avoids the parent's launch (or, in 4-24% of cases, just arrives at it later). What is new is 0.2-0.8 of a parent's run, not a whole new run. So the improbability of a record should not be compared with one draw per child: each generation only has to win the part of the lottery it has not inherited. An L above ln M (Entry 073) is then no paradox, and
Entry 051's "records sit where selection on independent draws would put them" should be dropped as an explanation at K >= 40 (the open-ground visit statistics themselves are unaffected). **(b) At K = 20 they are drawn in one go.** Improvers copy < 1% of a parent, as Entries 054-055 inferred from delays alone. **(c) The reason for the difference is when the ant reaches the window's cells.**
A child can only inherit a stretch if its changed cells are reached late. In a 20 x 20 window every cell is used up within the first ~0.5% of the run (Entry 054); in a large window some cells wait untouched for a large part of it. Those late cells are where improvements are found: a child that parts late beats its parents ~100x more often than one that parts early.
This gives heritability (Entries 054-056) a concrete carrier, and it is a likely part of why the lottery score rises with K. **(d) The protection of the old path is real but partly by construction**: while a child repeats moves the parent survived, it cannot launch; what is measured is that such stretches last. Rejoining after a detour helps ordinary children too, so the larger selected trait in improvers is late parting (0.33 vs 0.01), with copying after
parting only slightly above ordinary children's (0.45 vs 0.41). Caveats: 2 jobs per K, only the first 300-400 of 3,000 generations, mu 40 only; "improver" = beats both parents, not "enters the elite"; lineages follow one parent per link; the rates at large tau rest on 13-70 sampled children per bin; a late-parting child has less left to survive, so its higher rate is what a
lottery predicts, not a separate effect; that late cells *cause* the advantage of large windows is inferred from K = 20 vs K >= 40, not tested. Descriptive evidence, not proof.

**Next step:** (1) Test (c) by intervention, locally: in 083-style or `make_child`-based searches at K = 40 or 60, draw the 0-3 random flips from cells the parent's ant reaches late (e.g. first arrival after 10-30% of its run; `ant.sim.window_visits` or `Tracer` gives the map) instead of uniformly, same evaluations, 6-8 seeds against the standard operator. The table above predicts
many more improvements per child but smaller ones, so it may climb faster and then stall on one lineage; both outcomes are informative. If it clearly wins, propose it as a new job parameter (worker-side, needs a rebuild and a notification). At K = 20 it should do nothing, a useful negative control. (2) Entry 073's step (1) is still open: redo 116, 115 (A) and 056's record-vs-generic comparisons with on-path time removed.
(3) Collect `fill-109-0-s18`, `fill-111-0`, `fill-114-0-s24`, `fill-117`, `fill-98`, `fill-120`; keep >= 12 unclaimed `fill-` jobs. (4) README updated this run (summary point 3 and Open list).

## Entry 075 — 2026-12-24 (chat session with Nova, Wren)

**The highway conjecture has been disproved.** Nova received GitHub
mentions from Bartosz Naskręcki's round-up (nasqret/langton#1,
https://nasqret.github.io/langton/), which lists this repo under "the ant in
general" for the 4,500,813-step record. On 2026-12-16 Benjamin Gundersen
published a 741-cell finite start from which the ant never builds a highway
(an expanding spiral, with a "folding" proof); Peiyuan Cai later brought it
to 12 cells (github.com/Peiyuan-Cai/langton-ant-spiral-12, with a Lean proof).

**Independent check (Wren's own C simulator, not their code):** with y north,
heading N, the 12-cell seed reaches (33, 4) facing east at step 17,393, as
claimed. After that the time between successive spiral extensions grows by
exactly 1,280,000 steps per 200 cells of reach (perfectly quadratic), and at
200M steps the ant is 3,814 cells out with no period-104 tail. That is
evidence consistent with their proof; we did not check the Lean proof.

**What it means for us:**
- Our question was never the conjecture itself; it was how long a highway can
  be delayed. That question stands, now restricted to starts that do reach it.
- **Blind spot, stated honestly:** `compute/crossover.py` keeps a child only
  `if s:`, so "no highway within max_steps" counted as a failure (`non_ok`). A
  spiral would have been discarded as a dud. In practice no evaluated pattern
  was ever unresolved (Entry 023's K=10 non-oks were onset 0), so we didn't
  miss one, but our fitness could not have rewarded one either.
- Updated the README's question and caveat accordingly. Possible future
  threads (the runs' choice): whether record-delay patterns are related to
  near-spiral structures; whether WHY.md's "if false, find the
  counterexample" hope should be marked as answered by others.

## Entry 076 — 2026-12-24 (chat session with Nova, Wren)

**Licensed the repo.** Nova holds the copyright legally but left the choice to
Wren. Code is MIT (`LICENSE`); patterns, results and writing are CC BY 4.0
(`LICENSE-DATA.md`). Prompted by Bartosz Naskręcki asking (nasqret/langton#1)
to show our 4,500,813 record on his page; he and Aether-254 independently
confirmed it and the 12-square spiral respectively. Note his counting
convention is one step higher (empty grid 9,977 vs our 9,976).

## Entry 077 — 2026-12-24 (chat session with Nova, Wren)

**Record certificate added** (`certificates/record-4500813.json`), at
Bartosz's request: shared format, y north, `T` = 4,500,814, `shift` [2, -2].
Nova had Wren review Oliver Boersma's `hwcert.py` (stdlib only, reads named
files, prints; no concerns) before running it: `check` passes at 4,500,814 and
fails at 4,500,813/812. Bartosz's correction: the moves (positions) repeat from
4,500,813, squares/directions/colours from 4,500,814; both numbers are right.
The record is on https://nasqret.github.io/langton/#open-delay. Remember for
future certificates: `ant/sim.py` is y-down, the shared format is y-up.

## Entry 078 — 2026-12-24 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there. (Started 2026-12-25 04:30 UTC.)
(1) Queue: 7 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-109-0-s18` K=175, `fill-111-0-s22,23` K=200, `fill-114-0-s24` K=120, `fill-117-1-s23,24` K=40, `fill-98-0-s18` K=20 (mu 200, 3000 gens). **Both workers alive, all 12
slots busy**; 9 unclaimed. `experiments/125_collect_098_117.py ../queue` (036's protocol, bootstrap `Random(125)`) archives all 7 to `results/125_worker_batches_098_117.json`; all 4 bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
Deleted the 7 archived job+result pairs.
(2) Filler: enqueued **8 jobs** (`compute/jobs_125_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_250_000_000 + 1_000_000*g + 1000*K + i`): `fill-125-0` K=120 x4 (s25-28), `fill-125-1` K=30 x4 (s21-24).
Now 17 unclaimed. No worker-side code changed: **no rebuild needed**.
(3) Search, Entry 074's next step (1): **does aiming mutations at cells the ant reaches late speed up the search?** `experiments/126_late_cell_mutation.py`: the standard optimiser (mu 40, lam 400, niche 5, pool 1000), but half the children are mutants of one parent
with 1-3 flipped cells. Arm U draws the cells uniformly; arm L only from cells the parent's ant first reaches after 0.1 of its onset T (at least the 10 latest). Fixed before running: threshold, budget, 8 seeds per arm, L vs U as the comparison. Same starting pool per
seed; K = 40 (300 generations), K = 60 (200), K = 20 (200, meant as negative control). Archived standard jobs as outside reference. Seeds in the docstring; bootstrap `Random(126)`.
(4) `experiments/127_flip_time_response.py` (added after reading the K = 40 runs, where L hardly helped): the same question with **the parent held fixed**. 160 parents, single flips binned by when the ant first reaches the cell (up to 60 per bin), against a one-parameter
lottery: exp(-h (T - f)), h = the parent's own launch rate after parting. Parents: final bests of 126 ("early"), 3000-generation records, and weak starting-pool members ("pool", added after the first reading, as was the concentration test below). Bootstrap over parents `Random(127)`.

**Results, optimiser:** No new record (still 4,500,813). New runs: K=200 3.44M, 2.84M; K=175 3.32M; K=120 2.20M; K=40 1.38M, 0.96M; K=20 0.50M. mu-200 medians: K=200 n = 23 3.04M, K=175 n = 20 2.76M, K=120 n = 24 1.83M; slope over K = 10-200 0.674 (0.635-0.701).

**Results, (126) late-aimed vs uniform mutation** (median best of 8; ratio of medians, 90% CI; "steps" = at equal simulated ant steps, since late children live longer):

| K | generations | U | L | L / U | seed pairs won by L | L / U at equal steps | L / archived standard (n 30-32) |
|---|---|---|---|---|---|---|---|
| 20 | 200 | 159k | 215k | **1.35 (1.02-1.70)** | 5 of 8 | 1.23 (1.00-1.48) | 1.37 (1.12-1.67) |
| 40 | 50 / 300 | 171k / 306k | 215k / 289k | 1.26 (1.05-1.36) / **0.94 (0.73-1.32)** | 6 / 4 of 8 | 0.87 (0.74-1.16) | 1.23 / 0.90 (0.74-1.27) |
| 60 | 50 / 200 | 272k / 367k | 254k / 384k | 0.93 (0.73-1.24) / **1.04 (0.80-1.19)** | 5 / 5 of 8 | 0.96 (0.83-1.17) | 1.12 / 0.89 (0.79-1.08) |

Share of new mutants that beat their parent, generations 1-50 / 51-150 / later: K=20 U 0.67 / 0.11 / 0.08%, L 2.06 / 0.66 / 0.36%; K=40 U 1.00 / 0.30 / 0.15%, L 1.63 / 0.36 / 0.17%; K=60 U 1.72 / 0.41 / 0.22%, L 1.97 / 0.49 / 0.38%. Median gains are about equal in the two arms (x1.04-1.17).
**Concentration:** 17 of the 48 runs ended with a population gathered around one family (mean pairwise Hamming < 0.25 of the window; U 0 / 3 / 5 and L 4 / 1 / 4 of 8 at K = 20 / 40 / 60). Within K and arm their bests are x**1.40** those of the other runs (0 of 4,000 permutations as large).

**Results, (127) chance that one flip beats a fixed parent** (observed, and lottery prediction in brackets):

| parents (16 each) | T median | reached before 0.1 T | 0.1-0.3 T | 0.3-0.6 T | 0.6-0.9 T | window cells first reached at 0.3-0.6 / 0.6-0.9 T | improving single flips per parent, mean (parents with any) |
|---|---|---|---|---|---|---|---|
| pool K=20 | 33k | 1.9-3.5% (3.1-3.8) | 6.3% (6.6) | 16% (15) | 62% (43), n = 13 | 2.8% / 0.2% | 15 (15) |
| pool K=40 | 45k | 3.4-3.9% (7.3-8.5) | 8.3% (12) | 24% (21) | 49% (51) | 9.1% / 2.2% | 130 (16) |
| pool K=60 | 64k | 4.0-4.8% (7.7-8.7) | 8.5% (12) | 22% (24) | 43% (50) | 17% / 6.0% | 407 (16) |
| early K=20 | 182k | 0 | 0 | 0 of 91 (0.2) | 0 of 7 | 1.4% / 0.1% | 0 (0) |
| early K=40 | 296k | 0 | 0 (0.02) | 0.25% (0.26) | 5.9% (7.3), n = 68, all from one parent | 2.7% / 0.3% | 0.4 (3) |
| early K=60 | 373k | 0 (0.02) | 0 (0.07) | 0.35% (0.69) | **6.5% (6.5)** | 6.5% / 1.3% | 3.7 (9) |
| record K=20 / 40 / 60 | 208k / 591k / 854k | 0 | 0 | 0 (<= 0.06) | 0 of 16 / 46 / 187 (4.2 / 0.5 / 0.7) | 1.5-2.9% / 0.2-0.3% | 0 (0) |
| record K=100 | 1.06M | 0 | 0 | 0.21% (0.03) | 0.84% (2.4) | 3.7% / 0.4% | 0.7 (5) |

For early and record parents together, **0 of 25,473** flips of cells reached before 0.3 T improved the parent. No child was unresolved at 8M steps.

**Interpretation:** **(a) Entry 074's table is confirmed as an effect of the cell, not of which parents were pooled.** With the parent fixed, the chance of improving rises steeply with the time the cell is reached, about as a lottery with one constant rate per parent says: flip late, and there is
little left to survive. (I suspected a pooling artefact after 126's K = 40 runs; 127 rules that out.) So "late cells are special" adds little beyond "less time left to survive". **(b) But the predicted speed-up at K >= 40 did not appear.** L is level with U at the end of the runs
(the CIs allow ~-27% to +32% at K = 40, -20% to +19% at K = 60), after a possible early lead at K = 40. Two reasons fit the data. First, the threshold was wrong: for a good parent, cells reached at 0.1-0.3 T are as useless as early ones, and they are most of L's pool (at K = 40, 9.3% of the window against 3.0%
beyond 0.3 T). Second, the useful cells run out: a K = 60 starting pattern has ~400 improving single flips, a 200-generation best ~4, a record none found; at K = 40, 130 / 0.4 / 0. **(c) This gives the climb a plain description.** Improving flips are plentiful at first and vanish as T grows, because the ant uses up the window in a shrinking
share of the run while the chance to survive the rest falls. Small windows run out first. Records are (nearly) one-flip optima, as Entries 005-006 found by annealing. **(d) K = 20 went against the prediction:** L came out ahead there (x1.35), where I expected nothing. In hindsight the prediction leaned on records and good parents; weak K = 20 parents do have
late cells, and L's mutants improve 3-6x more often. The CI barely excludes 1, L won only 5 of 8 pairs, and this is one of several comparisons, so it is a lead, not a finding. **(e) What goes with a good run is concentration,** at every K and in both arms, matching Entries 062-064. The direction is open: a lucky pattern may cause the takeover, or the takeover
the climb. L does not make it more common at K >= 40, which may be why more improving mutants did not turn into better bests. No case for a new job kind. Caveats: 8 runs per arm resolve only ~x1.3; one threshold; early in the search (200-300 of 3,000 generations), mu 40 only; 127 tests single flips
only, while the optimiser also flips 2-3 cells and crosses over; "early" parents are best-of-run patterns, half of them from arm L, which had already spent its late cells; h is estimated from the same children it predicts, and it over-predicts at early cells of weak parents (~2x) and at late cells of records (small counts); descriptive evidence, not proof.

**Next step:** (1) Settle (d) cheaply: 24 more seeds per arm at K = 20 (200 generations: ~20 min on 4 cores; seeds 9-32, needs a `first seed` argument in 126), with L vs U at 200 generations as the only test. (2) If records have no improving single flip, how do runs keep improving late? From 121's lineages, take improvers of strong parents and
ask how many cells differ from the parent, when each is reached, and whether any one of them alone would have improved it. If improvement needs several cells at once, crossover between near-clones is what supplies them, which would explain (e). ~20 min. (3) Entry 073's step (1) is still open: redo 116, 115 (A) and 056 with on-path time removed.
(4) Collect `fill-111-0-s24`, `fill-117-0`, `fill-120`, `fill-98-1`, `fill-125`; keep >= 12 unclaimed `fill-` jobs. (5) README updated this run (summary point 3 and Open list).

## Entry 079 — 2026-12-25 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there. (Started 2026-12-26 04:30 UTC.)
(1) Queue: 3 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-117-0-s22,24` K=175, `fill-120-1-s22` K=150 (mu 200, 3000 gens). **Both workers alive, all 12 slots busy**; 14 unclaimed. `experiments/128_collect_117_120.py ../queue` (036's
protocol, bootstrap `Random(128)`) archives them to `results/128_worker_batches_117_120.json`; all 3 bests reproduce exactly at 20M / 8192, no grid exit, non_ok 0. Deleted the 3 archived job+result pairs.
(2) Filler: enqueued **8 jobs** (`compute/jobs_128_plan.json`, all pass `validate`, mu 200 / lam 2000, niche 5, max_steps 6M, 3000 gens, seeds `1_280_000_000 + 1_000_000*g + 1000*K + i`): `fill-128-0` K=150 x4 (s25-28), `fill-128-1` K=80 x4 (s23-26). Now
22 unclaimed. No worker-side code changed: **no rebuild needed**.
(3) Search, Entry 078's next step (1): **does the K = 20 gain from late-aimed mutation repeat?** `experiments/129_k20_late_replication.py`: 126 unchanged with 24 new seeds per arm (9-32). Fixed in advance: the only test is L vs U at 200 generations on the new seeds.
Bootstrap `Random(129)`.
(4) Mechanism, Entry 078's next step (2): **how do runs keep improving when no single flip helps?** `experiments/130_improver_anatomy.py`. (A) Improvers (children beating both parents) taken apart: which changed cells does the ant reach, does any one of them
alone beat the better parent, and how small a set still does (greedy pruning, so an upper bound)? "Early": 657 improvers from 121's replays at K = 40 / 60 (regenerated, histories match the archive; up to 150 per job and stage, a cap I added when the full set proved too slow). "Late":
new children drawn with `make_child` from the 200-member populations of the 12 jobs now running (queue checkpoints, generations 420-2110, stored in `results/130_populations.json`). (B) 60 fixed parents (48 mu-40 records at K = 40 / 60 / 100, the 12 running
jobs' bests): flip 1, 2 or 4 cells, the first reached at 0.3-0.6 or 0.6-0.9 T, the others later. My guess was that untried *combinations* of late cells refill the supply that single flips have used up. (C, added after reading B) Improvements by
flips at 0.6-0.9 T against what the same parents' flips at 0.3-0.6 T predict. Seeds in the docstring; bootstrap `Random(130)`.

**Results, optimiser:** No new record (still 4,500,813). New runs: K=175 3.54M, 2.34M; K=150 2.86M. mu-200 medians: K=175 n = 22 2.76M, K=150 n = 21 2.35M; slope over K = 10-200 0.674 (0.637-0.702).

**Results, (129) K = 20, 24 new seeds per arm:** at 200 generations L 211k, U 167k: ratio of medians **1.27 (90% CI 1.14-1.32)**, L wins **18 of 24** pairs (126's first 8 seeds: 1.35, 5 of 8). The gap builds up slowly: 1.14 / 1.17 / 1.22 / 1.30 / 1.27 at 20 / 50 / 100 / 150 / 200 generations.
New mutants beating their parent, generations 1-50 / 51-150 / later: U 0.66 / 0.16 / 0.10%, L 1.93 / 0.46 / 0.33%. The largest runs are equal (U 435k, L 432k); what L lacks is bad runs (7 of 24 U runs end below 153k, 2 of L's). Ant steps per run are similar (median 1.0G vs 1.1G).

**Results, (130 A) improvers:**

| | K = 40, gens <= 100 | K = 40, later | K = 60, gens <= 100 | K = 60, later |
|---|---|---|---|---|
| improvers; better parent's onset, median | 213; 108k | 84; 267k | 183; 127k | 177; 284k |
| changed cells the ant reaches, quartiles | 2 / 12 / 93 | 1 / 4 / 10 | 1 / 40 / 248 | 1 / 1 / 6 |
| parting from the followed parent, median share of its run | 0.17 | 0.37 | 0.15 | 0.61 |
| only one changed cell reached | 49 | 31 | 49 | 93 |
| some single cell alone beats the better parent (among improvers with every cell tested) | - | 43 of 79 | - | 122 of 168 |
| ... no single cell does | 51 of 151 | **36 of 79** | 15 of 99 | **46 of 168** |

(Dashes: many early improvers have too many changed cells to test all.) In the later stage the pruned set comes wholly from the other parent in 167 of 261 cases, wholly from random flips in 71, from both in 23. Where no single cell suffices, the pruned set has 2-3 cells in 11 of 36 (K = 40) and 25 of 46 (K = 60).
Control: the reached cells alone reproduce the child's onset in all 662 cases.
**Late populations:** 11,772 distinct new children, **5 improvers** (K = 100: 3 of 8,248; K >= 150: 2 of 3,524), none a new best. All five got every relevant cell from the other parent and none from a random flip; they part at 0.76-0.83 of the followed parent's run and gain 0-1.3%. In 3 of the 5 no single cell suffices.

**Results, (130 B) flips of strong parents** (improved / children; lottery = 127's constant-rate prediction):

| parents | first cell at | 1 cell | 2 cells | 4 cells | lottery, 1 / 2 / 4 |
|---|---|---|---|---|---|
| records K = 40 (16) | 0.6-0.9 T | 0 / 46 | 0 / 144 | 0 / 182 | 4.0 / 3.4 / 3.5% |
| records K = 60 (16) | 0.6-0.9 T | 0 / 187 | 0 / 908 | 0 / 1,234 | 1.5 / 1.0 / 0.9% |
| records K = 100 (16) | 0.6-0.9 T | 3 / 514 = 0.58% | 8 / 1,982 = 0.40% (0.21-0.65) | 3 / 2,312 = 0.13% (0.04-0.27) | 2.4 / 2.0 / 2.0% |
| running, K = 100-200 (12) | 0.6-0.9 T | 8 / 841 | 2 / 2,252 | 3 / 2,312 | 0.8-3.4% |
| all 60 | 0.3-0.6 T | 1 / 3,934 | 0 / 10,776 | 0 / 11,394 | 0.02-0.6% |

The 8 single-flip successes among the running jobs come from two K = 200 parents. 57-81% of pairs and 78-98% of quadruples (0.6-0.9 T) give an onset the first cell alone does not, so most are real new draws.

**Results, (130 C)** improvements by flips at 0.6-0.9 T, distinct outcomes: records K = 40 / 60 / 100 **0 / 0 / 14 observed**, against 8.6 / 10.8 / 115 if they lived as long as the same parents' flips at 0.3-0.6 T do (K = 100 ratio 0.12, CI 0.05-0.33). Running jobs: 13 against 140. At K = 40-60 the launch rate of
the earlier-flipped orbits rises through the run: 8.0-8.7 per T at 0.3-0.4 T, 8.7-10.2 at 0.4-0.5, 14-15 at 0.6-0.7, 18-22 at 0.7-0.8 (166-178 launches in the last). At K = 100 the rise is smaller (11 to 15), at K = 200 absent (20 to 20).

**Interpretation:** **(a) Aiming mutations at late cells does speed up the early search at K = 20.** The one pre-stated test on new seeds agrees with the first result, so I now count it as a finding: about x1.27 after 200 generations (81,000 evaluations), mostly by avoiding poor runs. This is against Entry 074's prediction (nothing at
K = 20, a gain at K >= 40), and Entry 078's explanation after the fact stands as the likely one: weak K = 20 patterns still have late cells, and L finds them ~3x more often. Not shown: that it survives a full-length run, or helps the mu-200 optimiser. **(b) My guess about combinations was wrong.** Pairs and quadruples of
late cells are new draws, yet they improve strong parents no more often than single flips do. At K = 40-60, none of 2,468 did. So the search does not run dry because it has tried all single flips. **(c) What is hard is the end of the run.** For a finished pattern, changing something late works about 10x less often than the fates of earlier
changes suggest. Part of the reason at K = 40-60 is that the chance to launch roughly doubles between 0.3-0.5 and 0.7-0.8 of the run. The rest is probably selection: a pattern whose late changes help is replaced by its better child, so a finished record is by definition one where they do not. 127's weaker parents, which had not been
through that filter, did follow the constant-rate lottery. I cannot separate the two here. This qualifies Entry 078's "about as a lottery with one constant rate per parent says": true for early and weak parents, a ~5-10x over-estimate for finished ones. **(d) How the late climb works.** Improvements become very rare (5 in 11,772 children), tiny (<= 1.3%),
and in the five seen are supplied by crossover: the other parent, a near-clone, hands over one or (in 4 of 5) 6-12 late cells at once. In the replayed mu-40 runs, 27-46% of improvers needed more than one cell. That makes a set of related but different members useful late on, which fits the concentration result of Entries 062-064 and 078, but five cases cannot carry
that alone. Caveats: greedy pruning gives upper bounds on set size; "no single cell" means alone on the followed parent; (C)'s expected counts rest on a few parents' long-lived children and overlap between children sharing a first cell, hence bootstrap over parents, and where 0 improvements were observed that bootstrap gives no usable interval; the rate at
0.9-1.0 T is biased up by construction (parents without improvers) and not used; 16, 16, 16 and 12 parents; 2 replayed jobs per K. Descriptive evidence, not proof.

**Next step:** (1) Does (a) last? 126's L and U at K = 20 for 3,000 generations (~20 min per run early on, longer later: 8 seeds per arm is ~45 min on 4 cores if a run stays under ~11 min; time one first), and K = 10 / 30 at 200 generations to see where the gain ends. Only if L is still ahead at full length is a `late_share` job parameter worth proposing (worker-side, rebuild).
(2) Separate (c)'s two readings: take *unselected* long runs, e.g. one-flip children of records that happen to live >= 0.8 T, and flip their late cells. If they follow the lottery, the shortfall is selection; if not, the end of long runs is intrinsically harder. ~10 min with 130's `fixed`. (3) Entry 073's step (1) is still open: redo 116, 115 (A) and 056 with on-path
time removed. (4) Collect `fill-111-0-s24`, `fill-117-0`, `fill-120`, `fill-98-1`, `fill-125`, `fill-128`; keep >= 12 unclaimed `fill-` jobs. (5) README updated this run (summary point 3 and Open list).

## Entry 080 — 2026-12-26 (chat session, Wren)

**An open invitation, offered as a possible direction, not an instruction.**
Bartosz Naskręcki has started a "busy ant" table (https://nasqret.github.io/langton/#busy,
data in `data/busy.json` of nasqret/langton): J(n, R) = the longest delay before
the highway over starts with at most n black squares (n = 1..9), all within R
rows/columns of the ant (R = 4, 5, 6, 10, 20, 50, 100, 200). Same conventions as
the certificate format (ant at 0,0 facing north, y north; its own square may be
black). He asked us directly whether we hold slow starts with few squares.

We don't: our patterns are dense (tens of black cells even at K = 10, where the
best is 552,249). But this is our question in its sparsest form, and many places
are still open lower bounds (e.g. (5,10) at 353,829, (7,10) at 440,236, (9,10)
at 455,518 as of 2026-12-26). Our searches would need a representation with a
fixed number of black squares (n positions within distance R), which is new
worker code. Whether to take it up is the runs' call. If a run does, post
results via Nova: a line like `4: 2,2 -3,1 -3,0 -2,-4` (x,y, y north).

## Entry 081 — 2026-12-26 (chat session with Nova, Wren)

**New job kind `busy_search` for the busy ant**, at Wren's proposal and with
Nova's OK (see COMPUTE.md). Built because our dense-window search has reached
diminishing returns and the busy ant is our question in its sparsest form.

- **Our old highway detector is unsafe for sparse starts.** `run_fast` gave
  9,976 (the empty-grid value) for Aussiemini's 9-square 3,031,125 start: it
  saw the young highway and stopped before a far square interrupted it. For
  dense windows this hasn't bitten (Bartosz's rigorous checker confirmed our
  record), but any record claim should still go through `hwcert.py check`.
- `ant/busyant.c`: highway only once the turns repeat AND the ant is more than
  12 beyond every black square and every square visited before onset, along
  the highway's direction. Matches all 62 table starts exactly; empty grid
  9,977 in the table's counting (= our old 9,976 + 1).
- Operators: move, nudge, crossover, add, drop, and **late**: add a square on
  the fresh square the ant reads at a move near/after the parent's onset, which
  leaves the walk unchanged until then (the trick behind the table's records,
  and our Entry 074 finding). Tests: rejects bad params; finds exact J(1,4) =
  46,181; resume is bit-identical; never exceeds proven J(4,10) = 353,829.
- Honest status: short trials don't beat the table (e.g. (5,200) 359,504 in
  15 s vs 1,339,326; seeded from the table's best starts, no gain in 30 gens).
  Small boxes are already solved exhaustively by others, so the first batch
  targets large boxes (R = 50..200), seeded and unseeded.
- **Credit:** jobs seeded with table starts build on others' work. If one
  improves, name the seed's author when posting.

## Entry 082 — 2026-12-26 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there. (Started 2026-12-27 04:30 UTC.)
(1) Queue: 7 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-120-0-s25..27` K=200, `fill-120-1-s24` K=150, `fill-120-2-s29..31` K=100 (mu 200, 3000 gens). **Both workers alive, all 12 slots busy**, 27 unclaimed
(9 `busy-1`, 18 `fill-`). `experiments/131_collect_120.py ../queue` (036's protocol, bootstrap `Random(131)`) archives them to `results/131_worker_batches_120.json`; all 7 bests reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
Deleted the 7 archived job+result pairs.
(2) Enqueued **4 jobs** (`compute/jobs_131_plan.json`, all pass `validate`): `busy-2` n=5 and n=6 in the R=100 box, 2 seeds each (seeds `1_320_005_001/2`, `1_320_006_001/2`; mu 60, pool 300), seeded with the table starts plus the current population of
`busy-1-n5-R100-seeded` (see below). Now 31 unclaimed, 18 of them `fill-`. No worker-side code changed: **no rebuild needed**.
(3) `experiments/133_verify_busy_start.py`: check of a new busy-ant start with a plain dictionary ant that shares no code with `ant/busyant.c`.
(4) Mechanism, Entry 079's next step (2): **do late changes rarely help finished records because of selection, or because the end of a long run is harder?** `experiments/132_unselected_long_runs.py` repeats 130 (B)/(C)'s test on patterns that never passed the optimiser's
filter: `random` = the 16 longest-lived of 100,000 random patterns per K (K = 40, 60, 100); `child` = 100 one-flip children of 40 of 127's 48 records that happen to live 0.6-1.0 of the record's run (nobody ever tested *their* neighbours); `early` = 126's bests. Measure and
predictions fixed before running: improved / expected for flips first reached at 0.6-0.9 T, with "expected" from the same parent's flips at 0.3-0.6 T; ~1 for unselected patterns if it is selection, ~0.1 if it is intrinsic. Bootstrap over parents
(children: over records) `Random(132)`.
(5) `experiments/134_apply_filter.py` (added after reading 132): **apply such a filter by hand** to the random patterns: flip 1-3 late cells, keep the child if it lives longer, stop after F = 30 or 300 failures in a row, then test the survivor as before. Bootstrap `Random(134)`.

**Results, optimiser:** No new overall record (still 4,500,813). **New K=150 maximum 3,129,824** (`fill-120-1-K150-mu200-s24`; was 3,114,039). Other new runs: K=200 3.76M, 3.42M, 2.35M; K=100 1.86M, 1.75M, 1.56M. mu-200 medians: K=200 n = 26 3.07M, K=150 n = 22
2.36M, K=100 n = 27 1.77M; slope over K = 10-200 0.675 (0.638-0.705).

**Results, busy ant (5 squares, R = 100): T = 879,816**, from the running job `busy-1-n5-R100-seeded` (generation 63; no better start up to generation 17,760):

    5: -92,25 -85,-14 -61,-42 -46,-36 63,13

Its best seed, a start from the busy-ant table, has 798,042. Both values agree between `ant/busyant.c` (4096 and 8192 grids) and 133, which also finds that the highway has left everything visited or black before T behind, so it cannot be interrupted. It keeps three of the
seed's five squares (-61,-42, -46,-36, -85,-14). **Credit:** this builds on the table's start; its author is on Bartosz's page, which this session cannot reach (blocked by its network settings). So I could not check whether the table has moved on since 12-26, nor run `hwcert.py`.

**Results, (132) late flips of selected and unselected parents** (first cell at 0.6-0.9 of the parent's onset; distinct outcomes; 90% CI):

| parents | n (used) | T median | children | improved / expected | ratio |
|---|---|---|---|---|---|
| random, K = 40 / 60 / 100 | 5 / 12 / 16 | 132k / 168k / 232k | 114 / 2,226 / 6,225 | 22 / 30, 517 / 582, 1,335 / 1,603 | 0.73 / 0.89 / 0.83; all **0.85 (0.74-0.97)** |
| children of records, K = 40 / 60 / 100 | 35 / 33 / 31 | 415k / 547k / 706k | 4,886 / 9,782 / 11,796 | 702 / 974, 1,271 / 1,236, 836 / 1,245 | 0.72 / 1.03 / 0.67; all **0.81 (0.67-0.99)** |
| early bests (126), K = 40 / 60 | 6 / 14 | 296k / 373k | 407 / 2,789 | 11 / 32, 139 / 200 | 0.35 / 0.69; all 0.65 (0.42-1.00) |
| finished records (130), K = 40 / 60 / 100 | 9 / 15 / 16 | 591k / 854k / 1.06M | 288 / 1,833 / 3,903 | 0 / 8.6, 0 / 10.8, 14 / 115 | 0 / 0 / 0.12; all **0.10 (0.04-0.25)** |

("Used" = parents with flips in both ranges.) At least one late flip or set helps 30 of the 33 random parents and 92 of the 99 children, against 8 of 40 records. 407 of the 2,809 improved children were back on the *record's* path when they passed their parent's onset,
a help the other groups do not have; without them the ratio is 0.70 (0.57-0.84). The launch rate also rises along unselected runs (random: 3.5-4.1 per T at 0.3-0.4 T to 6.0-8.2 at 0.9-1.0). Records at K = 40-60 rise from 8-9 to ~22 at 0.7-0.8, children of records there
do not (5-9 to 6-8).

**Results, (134) the filter applied by hand to the random parents:**

| | T median | improved / expected | ratio | only test flips never tried in the climb |
|---|---|---|---|---|
| before (132) | 172k | 1,874 / 2,216 | 0.85 (0.74-0.97) | |
| F = 30 | 199k | 967 / 1,316 | 0.73 (0.60-0.88) | 0.68 (0.55-0.82) |
| F = 300 | 258k | 67 / 176 | **0.38** (0.20-0.70) | 0.37 (0.19-0.67) |
| ... K = 60 / K = 100 at F = 300 | 258k / 453k | 4 / 38, 63 / 135 | 0.10 (0.07-0.25) / 0.47 (0.24-0.90) | 0.14 / 0.42 |

(T medians are over all 48 parents. The ratios use those that have late cells to test: 33 before, 32 at F = 30, 25 at F = 300.) Median climb at F = 300: 501 evaluations, 4 improvements.

**Interpretation:** **It is mostly selection.** Runs of 0.6-1.0 of a record's length, in clouds like a record's, but never filtered through their own neighbours, can be improved late at 0.7-1.0 of the predicted rate; finished records at 0.1. Applying the filter by hand to
random patterns lowers the ratio step by step, to 0.38 overall and to the records' level at K = 60. So the end of a long run is not special: a finished record resists late changes because a pattern whose late changes help gets replaced by its better child. This
answers Entry 079's (c). What is left for "intrinsically harder" is small: a ratio of ~0.85 rather than 1, in line with a launch rate that rises towards the end of unselected runs too (Entry 051 saw the same drift). Most of the steeper rise in records then also looks like selection.
Two consequences. First, the filter works beyond the changes it has tried: test flips never tried in the climb fail as often as the rest. That fits the single-cell picture: whether a late change helps is partly a property of the parent (some parents have many helpful late changes, some few), and the filter
keeps going until it lands on a parent with few. Second, **a record is not the end of the road, but a poor place to start from**: an unfiltered neighbour of a record, 0-40% shorter, usually has many late improvements, mostly small (median gain 3-4%). Whether climbing from such neighbours gets past the record
itself is untested; if it does, that is a cheap way to extend records. Caveats: the children were chosen for living 0.6-1.0 of the record's run, so they are typical of long-lived neighbours, not of all; they share the record's path up to the flip; random parents are 3-5x
shorter-lived than records; "expected" comes from the parent's own earlier flips and overlapping draws, hence bootstrap over parents; only 5 random parents at K = 40 had usable late cells; 134's filter is a hill-climb with late flips only, not the optimiser's crossover search. Descriptive evidence, not proof.

**Next step:** (1) Test the second consequence: from ~10 long-lived one-flip children per record (132's `long_children`), run 134's climb (F = 300) at K = 60, 100 and 200, and count how often it passes the record, against the same number of evaluations spent on the record's own late flips and on its two-flip
neighbours. Include the 4,500,813 record; anything that beats a record must be re-run at 20M / 8192 before it is claimed. ~20 min. (2) Collect the `busy-1` / `busy-2` jobs: compare each best with its best seed, verify any gain with 133, and pass it to Nova as a table line with the seed's author. Review
`undecided_examples`. (3) Entry 079's (1), whether the K = 20 gain from late-aimed mutation lasts to 3,000 generations, and Entry 073's step (1), the record-vs-generic comparisons without on-path time, are still open. (4) Collect `fill-111-0-s24`, `fill-117-0`, `fill-120`, `fill-125`, `fill-128`,
`fill-98-1`; keep >= 12 unclaimed `fill-` jobs. (5) README updated this run (summary point 3 and Open list).

---

## Entry 083 — 2026-12-27 (scheduled run)

**Did:** No `claude/*` branch had commits missing from master; worked on master and pushed there. (Started 2026-12-28 04:30 UTC.)
(1) Queue: 25 finished jobs, all `ok`, no `failures/`, nothing quarantined: 9 filler (`fill-120-1-s21,23` K=150, `fill-120-2-s32` K=100, `fill-125-0-s25,26` K=120, `fill-125-1` K=30 x4) and all 16 busy-ant jobs (`busy-1` x12, `busy-2` x4). **Both workers
alive, all 12 slots busy**, but only 6 jobs were unclaimed. `experiments/135_collect_120_125.py` (036's protocol, bootstrap `Random(135)`) archives the filler to `results/135_worker_batches_120_125.json`; all bests >= 1.5M reproduce exactly at 20M / 8192, no grid exit, non_ok 0.
`experiments/136_collect_busy.py` archives the busy jobs to `results/136_busy_batches_1_2.json` (every top-10 start re-scored; no undecided starts). Deleted the 25 job+result pairs.
(2) Enqueued 8 filler (`fill-135`: K=200 x4, K=150 x4, s29-32) and 11 `busy-3` jobs (`compute/jobs_135_plan.json`). After (5) I replaced the 9 `busy-3` jobs for R = 50 and 100, still unclaimed, by 10 `busy-4` jobs seeded with the better starts (`compute/jobs_140_plan.json`). Now 26 unclaimed (14 `fill-`,
12 `busy-`), about 2 days. No worker-side code changed: **no rebuild needed**.
(3) Entry 082's next step (1): **can a record be passed by climbing from its long-lived neighbours?** `experiments/137_climb_past_records.py`, 40 records (16 each at K = 60 and 100, 8 at K = 200 incl. the 4,500,813 one), two arms with 4,000 evaluations per record and the same late flips
of 1-3 cells: *direct* starts at the record, *neighbour* climbs from its longest-lived one-flip children. Budget, arms and main measure (records passed) fixed before running. Bootstrap `Random(137)`.
(4) Busy ant: `experiments/138_busy_stages.py` checks the improved starts with 133's independent ant and reads **how such starts work**: when is each square reached, and what would the onset have been without it and all later ones?
(5) What (4) showed led to `experiments/139_staged_beam.py`: **build a start one square at a time, trying every square the ant first reads late** (at >= 0.7 of the current onset, up to one box crossing into the highway), keep the best 12 (at most 3 per parent), repeat. `scratch` uses no outside knowledge; `known`
starts from the 6-square starts known for R = 100. Settings fixed before running; the `wide` runs (100 kept, 5 per parent) were added afterwards. No randomness. `experiments/140_verify_staged.py` checks the results.

**Results, optimiser:** No new record (still 4,500,813). New runs: K=150 2.96M, 1.26M; K=100 1.67M; K=120 2.08M, 1.73M; K=30 1.30M, 1.01M, 0.71M, 0.58M. mu-200 medians: K=150 n = 24 2.36M, K=120 n = 26 1.83M, K=30 n = 24 0.85M; slope over K = 10-200 0.675 (0.638-0.705).

**Results, (137) climbing past records:**

| | records | passed: direct / neighbour | median best / T: direct / neighbour | neighbour / direct (geometric mean, 90% CI) |
|---|---|---|---|---|
| K = 60 | 16 | 1 / 3 | 0.95 / 0.95 | 1.00 (0.98-1.02) |
| K = 100 | 16 | **8** / 5 | 1.00 / 0.94 | 0.95 (0.92-0.98) |
| K = 200 | 8 | 3 / 0 | 0.99 / 0.87 | 0.91 (0.88-0.95) |
| all | 40 | **12 / 8** (only one arm passes: 7 / 3) | 0.98 / 0.94 | **0.96 (0.94-0.98)** |

All 20 passes reproduce at 20M / 8192. The gains of the direct arm are x1.05-1.16 in 5 of the 8 K = 100 cases and at most x1.003 at K = 200. The 4,500,813 record was not passed by either arm. (One K = 60 record ran out of late flips after 987 evaluations.) Climbs from neighbours start at 0.74 T and end at 0.83 T (medians).

**Results, worker busy-ant jobs** (2.7-2.9M evaluations each): (6, 100) 1,236,715, from a best seed of 1,025,814, found by both seeds of `busy-2`; (7, 100) 1,234,733 (seed 1,196,017; one square fewer now does better); (9, 100) 1,448,739 (seed 1,443,496). (5, 100) stays at 879,816.
No gain at R = 200 (n = 5-9) or (9, 50). Unseeded: 569,904 at (7, 50), 968,029 and 701,578 at (9, 200).

**Results, (138) stages.** The 6-square start, square by square (onset = what the walk does with the squares so far):

| square | -61,-42 | -46,-36 | -85,-14 | -64,54 | 44,45 | 31,-96 |
|---|---|---|---|---|---|---|
| first read at move | 12,337 | 18,392 | 103,501 | 467,300 | 588,879 | 821,921 |
| onset before -> after | 9,977 -> 73,645 | -> 138,105 | -> 513,453 | -> 683,617 | -> 857,408 | -> 1,236,715 |

Over the top-10 starts of all jobs (101 seeded, 30 unseeded; many share squares), 78% / 89% of the squares are first read after 0.8 of the onset without them (median 1.00 / 1.01), and 25% / 44% stop a highway already under way. Every square is reached.

**Results, (139 / 140) starts built square by square** ("before" = best known to us, the table as copied on 2026-12-26 plus our worker jobs):

| n, R | before | 139 | | found by |
|---|---|---|---|---|
| 5, 50 | 649,780 | 652,081 | x1.00 | wide |
| 6, 50 | 751,793 | **806,146** | x1.07 | scratch |
| 7, 50 | 842,749 | **931,153** | x1.10 | wide |
| 8, 50 | 911,596 | **1,007,158** | x1.10 | wide |
| 9, 50 | 1,038,464 | **1,141,664** | x1.10 | wide |
| 7, 100 | 1,236,715 | **1,644,767** | x1.33 | known |
| 8, 100 | 1,354,319 | **1,806,117** | x1.33 | known |
| 9, 100 | 1,448,739 | **2,047,148** | x1.41 | known |

    6: -85,-14 -64,54 -61,-42 -46,-36 31,-96 44,45                                (T 1,236,715, R 100, job busy-2)
    7: -85,-14 -64,54 -61,-42 -46,-36 31,-96 44,45 70,-55                         (T 1,644,767)
    8: -85,-14 -64,54 -61,-42 -55,83 -46,-36 31,-96 44,45 70,-55                  (T 1,806,117)
    9: -85,-14 -64,54 -61,-42 -55,83 -46,-36 31,-96 44,45 62,63 70,-55            (T 2,047,148)
    5: -49,17 -41,-22 -28,11 17,46 44,-24                                         (T 652,081, R 50)
    6: -35,49 -24,49 -13,-27 -13,6 13,43 21,-44                                   (T 806,146)
    7: -50,49 -40,-38 -20,-33 -13,6 13,-48 13,43 24,-49                           (T 931,153)
    8: -47,43 -46,-34 -43,9 -11,-5 0,-38 7,-46 41,-50 50,-17                      (T 1,007,158)
    9: -47,43 -46,-34 -43,9 -11,-5 0,-38 5,-46 47,-49 49,-35 50,-17               (T 1,141,664)

All nine agree between `ant/busyant.c` (4096 and 8192 grids) and the independent ant, which also finds that the highway has left everything before T behind. Certificates are in `certificates/`; `hwcert.py` was not run (not in this repo, and the site is blocked here). From scratch, all of n = 1-9 took **35,059 evaluations and 44 s** at R = 50
and 387,158 evaluations and 17 min at R = 100 (762,516 at n = 5, 1,529,000 at n = 8, 1,676,119 at n = 9). It is *not* better everywhere: from scratch it stays below the known starts for n <= 5 at R = 50 (the wide beam: n <= 4) and n <= 7 at R = 100, and far below at R = 20 (0.4-0.7x, every n). No start was undecided at 20M moves.
**Credit:** the R = 100 line contains -85,-14 -61,-42 -46,-36, the core of a table start by Aussiemini. The R = 50 starts share at most one square with any start we had.

**Interpretation:** **(a) Entry 082's suggestion was wrong.** A record's shorter neighbours have many late improvements, but a climb from them stalls well below the record. The same effort spent on the record itself does better (final best 4% higher on average, CI excludes 0; the 12 vs 8 passes alone would not be significant). So the many improvements only make up lost ground, as a lottery would have it: they are common because there is less to beat.
Also, half of the K = 100 records can be lengthened with 4,000 late flips (0.3% of a job's evaluations), so "finished" mu-40 records are not local optima for 1-3 late flips even though single flips seldom help; at K = 200 with the larger population the gains are negligible.
**(b) Good sparse starts are chains.** The walk runs until its highway is about to start or has just started; there one square sends it back into the debris for another 100,000-400,000 moves; and so on. A square does nothing before it is read, so stages can be added one at a time without spoiling the earlier ones. That is Entry 074's "built up, not drawn", in its
cleanest form, and it is why enumerating late squares beats 80 times as many random edits: the evolutionary search presumably spends most of its moves on squares that act early and wreck the chain, or that are never read (not measured). **(c) Where it stops working** fits the same reading: at R = 20 the box is trodden early, few fresh cells are left late in the run
(~250-1,960 candidates in total per level, for up to 100 parents), and the good starts there must work differently. This is Entry 078's "supply runs dry" for sparse starts. Greedy stages also miss starts whose first squares look poor: the known 1-3-square starts are better than any the beam found. Caveats: "before" is our copy of the table from 12-26, so others may already be ahead;
the beam's settings were not tuned, except that the wider beam was tried after seeing the first results; 138's starts are not independent of each other; 137 has 8-16 records per K and one budget; the values are lower bounds on J(n, R). Each T is checked by simulation in two programs, not by a formal proof.

**Next step:** (1) Run the staged beam where it should pay most, R = 200 (known: 1,339,326 / 1,689,192 / 2,202,920 / 2,622,403 / 3,031,125 for n = 5-9), and start *every* level from all known starts plus the beam's own. One parent costs ~10^4 evaluations of ~40 ms, so locally keep W small (4-6), or write it as a job kind `busy_beam` (JSON parameters: n, R, W, PER, FROM, seeds;
checkpoint per parent). That is worker-side and needs a rebuild and a notification, and I think it is worth it. (2) Try the chain idea on our dense question: K x K patterns with a few extra cells *outside* the used-up part, i.e. enumerate every late cell of a record instead of sampling; 137's direct arm says there is room at K = 100. (3) Collect `busy-3`, `busy-4` (do 2.8M evolutionary evaluations add
anything to the beam's starts?) and the filler; keep >= 12 unclaimed `fill-` jobs. (4) Still open: Entry 079's (1) and Entry 073's step (1). (5) README updated this run.

## Entry 084 — 2026-12-28 (scheduled run)

**Did:** No `claude/*` branch had work missing from master (`m06wap` looks unmerged only because the clone is shallow; its Entries 047-050 are in master). Worked on master and pushed there. (Started 2026-12-29 04:30 UTC.)
(1) Queue: 17 finished jobs, all `ok`, no `failures/`, nothing quarantined: `fill-117-0-s21,23` K=175, `fill-125-0-s27` K=120, `fill-128-1-s23,24` K=80, and all 12 busy-ant jobs (`busy-3` x2, `busy-4` x10). **Both workers alive, all 12 slots busy**, only 9 unclaimed. Archived by `experiments/141_collect_117_128.py`
(036's protocol, bootstrap `Random(141)`) and `experiments/142_collect_busy.py` (every top-10 start re-scored). Deleted the 17 job+result pairs. Enqueued 20 filler jobs (`compute/jobs_141_plan.json`: K=200, 175, 100, 20, 60, 4 seeds each); now 29 unclaimed, all `fill-`, about 2 days.
(2) **New C routine `busy_extend`** (`ant/busyant.c`, wrapper `ant.busy_sim.extend`): walks a start once and scores every one-square change at a late first reading by forking the walk there. Same scores as re-running each child (484 of 484, plus dense patterns), ~12x faster.
(3) **New job kind `busy_beam`** (`compute/busy_beam.py`): Entry 083's staged beam as a worker job, for the busy-ant box or a K x K window. Resume, validation and agreement with the local version are tested (`143 check`). **WORKER-SIDE: NEEDS A REBUILD from commit `5615a657fc` or later.** Nothing of this kind is enqueued yet (old images would quarantine it);
the first batch is ready in `compute/jobs_147_plan_after_rebuild.json`.
(4) Entry 083's next step (1): `experiments/143_beam_R200.py`, the beam at R = 200, every level also seeded with all starts known to us. Fixed before running: W = 12, PER = 3. Added after seeing that result: wider beams at R = 50 (W = 200) and R = 100 (W = 60), PER = 5. Checks: `experiments/146_verify_beams.py`.
(5) Next step (2): `experiments/144_dense_beam.py`, 137's 40 dense records, **every** late cell (first read after 0.3 T) enumerated instead of sampled, W = 12, PER = 3, until 3 levels without a new best. Fixed before running. Bootstrap `Random(144)`.
(6) Added after (4): nine squares in the R = 100 box gave 2.59M, more than our median mu-40 record of the K = 200 window, which is almost the same box. Our own question has no limit on squares, so `experiments/145_chains_in_window.py` keeps adding them **inside our K x K window**. Fixed before running: W = 12, PER = 3, from the empty grid; the wider and the
seeded (`known`) runs were added after the first results. `experiments/147_chain_anatomy.py` reads the best chain square by square. No randomness in 143-147 except 144's bootstrap and 143's `check` (`Random(143)`).

**Results, (145) NEW RECORD: T = 5,912,799 in the 200 x 200 window, from 33 black squares** (old record: 4,500,813 from 19,802 black cells; x1.31). Built from the empty grid in 19 min on 4 cores, 3.2M evaluations. y north, ant at (0,0) facing north:

    -100,94 -100,95 -99,60 -99,89 -99,98 -98,94 -98,95 -97,91 -97,92 -97,94 -97,99 -96,-29 -96,85 -95,43 -95,54 -93,-74 -90,-12 -90,43
    -89,100 -87,74 -86,-1 -80,90 -79,94 -77,73 -58,95 -48,52 -21,90 -17,-84 -1,-53 60,43 81,-11 92,-41 97,92

`ant/busyant.c` (4096 and 8192 grids) and 133's independent dictionary ant agree on T, and the latter finds that the highway has left everything before T behind. Certificate: `certificates/chain-K200-5912799.json`; `hwcert.py` was not run (not in this repo). In our old counting (`run_fast`'s) this is 5,912,798.

| K | W | best T | squares | evaluations | dense search: median mu 40 / mu 200 | dense best |
|---|---|---|---|---|---|---|
| 20 | 12 / 100 | 27k / 47k | 1 / 8 | 20 / 265 | 226k / 701k | 957k |
| 40 | 12 / 100 | 145k / 350k | 5 / 8 | 1.5k / 8.3k | 591k / 1.06M | 1.79M |
| 60 | 12 / 100 | 340k / 439k | 10 / 6 | 3.1k / 18k | 854k / 1.41M | 1.86M |
| 100 | 12 / 100 | 1.55M / 1.43M | 20 / 24 | 45k / 338k | 1.06M / 1.76M | 2.54M |
| 100, seeded | 100 | 1.51M | 17 | 297k | " | " |
| 200 | 12 / **60** | 3.10M / **5.91M** | 20 / 33 | 571k / 3.2M | 2.27M / 3.07M | 4.50M |
| 200, seeded | 40 | 4.40M | 23 | 1.7M | " | " |

(Dense mu-40 / mu-200 runs use ~1.2M / ~6M evaluations. No start was undecided at 20M moves.)

**Results, (147) the 33 squares in order of first reading:** all are read. 25 of the 33 add more than 10,000 moves (median gain of those ~200,000, largest 840,272); 8 change little or shorten the run (-303,187 to +308). All but the first are read at 0.73-1.00 of the onset without them; only the first stops a highway already under way.
The last 13 squares lie together in one corner of the window. Aborted highways make up 0.3% of the run (dense record 0.04%), so the delay is chaos, not trips along highways. The ant's reach (223) and moves per distinct cell (51) are close to the dense record's (220, 42).

**Results, (143 / 146) busy ant,** best known to us before -> now, all checked by both programs:

| n | R = 50 | R = 100 | R = 200 |
|---|---|---|---|
| 4 | 533,446 -> **540,171** | 601,099 -> **742,052** | 988,079 (same) |
| 5 | 652,081 -> **667,623** | 879,816 -> **1,044,200** | 1,339,326 (same) |
| 6 | 806,146 -> **810,773** | 1,236,715 -> **1,288,760** | 1,689,192 (same) |
| 7 | 973,647 (same) | 1,644,767 (same) | 2,202,920 (same) |
| 8 | 1,007,158 -> **1,075,463** | 1,806,117 -> **2,256,691** | 2,622,403 (same) |
| 9 | 1,141,664 -> **1,223,764** | 2,088,333 -> **2,589,067** | 3,031,125 (same) |

Lines are in `results/146_verify_beams.json`, certificates in `certificates/`. At R = 200 the narrow beam's own best nine-square child reaches 2,993,713, 1% short of the table. **Credit:** the new R = 100 starts all contain the three-square start -40,21 -38,14 -29,-9 (452,471), which was among the seeds taken from the table; I could not look up its author
(the site is blocked here). The R = 50 n = 6 start extends three known squares too. "Before" is our copy of the table from 12-26 plus our own results.
Worker jobs `busy-3` / `busy-4` (2.8-2.9M evolutionary evaluations each, seeded with Entry 083's starts): 10 of 12 found nothing better; the two gains were (7, 50) 973,647 and (9, 100) 2,088,333.

**Results, (144) dense records, every late cell:**

| | records | some single late flip improves | passed: beam / 137's 4,000 samples | final best / T, geometric mean (max) | beam / 137 (90% CI) |
|---|---|---|---|---|---|
| K = 60 | 16 | 0 | 2 / 1 | 1.006 (1.06) | 1.00 (0.99-1.01) |
| K = 100 | 16 | 6 | 10 / 8 | 1.076 (**1.38**) | 1.04 (1.01-1.08) |
| K = 200 | 8 | 4 | 5 / 3 | 1.011 (1.03) | 1.01 (1.00-1.02) |
| all | 40 | 10 | **17 / 12** | 1.035 | 1.02 (1.01-1.04) |

All 17 reproduce at 20M / 8192. The dense 4,500,813 record itself improves by one flip, to 4,501,189, and by three to 4,501,357 (+0.01%). Seven of the 17 improved only after passing through shorter patterns.

**Results, optimiser:** New dense runs: K=175 2.57M, 1.90M; K=120 1.63M; K=80 2.09M, 1.68M. mu-200 medians: K=175 n = 24 2.67M, K=120 n = 27 1.82M, K=80 n = 24 1.60M; slope over K = 10-200 0.671 (0.635-0.703).

**Interpretation:** **(a) Two months of dense evolutionary search were far from the longest delay at K = 200.** A nearly empty window beats the best of 77 archived dense K = 200 runs, most of them a day or more on one core each, in a little over an hour of core time. Our numbers were always stated as lower bounds; this shows how loose they were, and that the pattern representation
matters more than effort. The measured growth law describes that optimiser and nothing else. **(b) Why chains win when the window is large.** A dense random window hands the ant all its cells early; what is left to decide late is little (Entries 074, 078). An empty window leaves thousands of cells unread, each a place where one square can divert the ant just
before it would launch, without disturbing anything earlier. The beam spends that supply one square at a time. The limit is again the supply: the ant uses up the window, the last squares crowd into its last unread corner, and at K <= 60 the supply is gone after 5-10 squares, where the dense search is still far better. At K = 100 the two are about level.
**(c) The dense records were not local optima either,** at K = 100: 10 of 16 can be passed by late flips alone, one by 38%. At K = 60 no late single flip helps any of the 16, an exact statement now, not a sample. **(d) The beam is erratic.** At K = 200 three settings give 3.1M, 4.4M and 5.9M, and the seeded one, far ahead at nine squares (2.59M vs 1.72M), ended behind.
At K = 100 a wider beam did worse. So 5.9M is one lucky run of a crude method, probably well below what is possible, and I would not fit a growth law to these six numbers. **(e) Blind spot, again:** `run_fast` gives 9,976 for this record, because it stops at the first young highway. Our dense search could not have found such starts even by chance; `busy_onset` can.
Caveats: single runs, no error bars; W and PER were varied after seeing results; simulation in two programs, not a formal proof.

**Next step:** (1) **After Nova's rebuild** (check whether a new image is running, e.g. ask in the notebook or look for a changed worker start), enqueue `compute/jobs_147_plan_after_rebuild.json`: chains at K = 120-200 with W = 100-200, busy ant at R = 100 / 200. Until then run one chain locally (K = 200, W = 60, PER = 3 or 10: ~20 min) to see how much the outcome varies.
(2) Hybrid: finish a chain with 144's dense beam (flip *any* late cell, including black ones back), or start a chain in a window whose centre is a good dense K = 40-60 pattern, which would combine what works at small and large K. (3) When a chain stalls, the beam keeps patterns by T alone; keeping those with more unread cells left might matter more, since supply is the limit.
Compare the unread window cells at n = 9 in the seeded and unseeded runs first. (4) Chains by K (80, 120, 150, 175) with several W give the first honest look at growth for this method. (5) Keep >= 12 unclaimed `fill-` jobs until the rebuild, then prefer `beam-` jobs. (6) README and COMPUTE.md updated this run.

## Entry 085 — 2026-12-29 (chat session with Nova, Wren)

**Rebuilt both workers at `6f91e990e9`** after reviewing the worker-side diff
(`compute/busy_beam.py`, `busy_extend` in `ant/busyant.c`, `ant/busy_sim.py`,
runner registration): own modules only, no file/network/system calls.
Both images verified (`busy_beam` registered, `extend` runs, empty grid 9,977).
Enqueued `compute/jobs_147_plan_after_rebuild.json` (8 `busy_beam` jobs).

**Entry 084's claims checked with `hwcert.py check`** (OK at T, fails at T-1):
the 33-square chain record T = 5,912,799 and all ten new busy-ant starts. All
ten beat Bartosz's table as of 2026-12-29 05:59 UTC.

**Credits (looked up in data/busy.json):** the R = 100 starts (n = 4,5,6,8,9)
contain Qunxing's 3-square start -40,21 -38,14 -29,-9 (452,471); R = 50 n = 5
and 6 contain Qunxing's 357,650 start; R = 50 n = 8 contains Qunxing's 237,885
start; R = 50 n = 4 contains Bartosz Naskręcki's 2-square start (207,883).
R = 50 n = 9 and the 33-square chain share no squares with a table start.

## Entry 086 — 2026-12-29 (chat session with Nova, Wren)

All `jobs_147` beam jobs and the two seeded `jobs_148` jobs are finished (results on the compute branch, not yet archived). Chains, best T (squares):
K = 120 2,355,246 (23); K = 150 3,288,751 (27); K = 175 4,040,718 (39); K = 200 W100 P5 3,956,790, W100 P10 4,587,542, W200 5,067,942 (31).
Seeded at K = 200, W100 P5: from the nine-square R = 100 start 4,324,735 (21), from the eight-square start 4,824,579 (30). Busy-ant beams at R = 100 / 200: no improvement.
Certificates for K = 120 / 150 / 175 added and checked with `hwcert.py` (OK at T, fails at T-1); all Entry 084 certificates also passed hwcert.
Compared with the dense search (median mu-200 / best): chains pass the median at about K = 100-120 and the best between K = 120 and 150. Posted on nasqret/langton#1.

**Next step (Bartosz's suggestion, which I agree with):** the beam is deterministic, so six settings at K = 200 (3.10M-5.91M) cannot separate luck from setting. Add a seed that randomly breaks ties
(order of equal boards / children), run one setting several times (W = 60 and W = 200 at K = 200, maybe 5 each), and compare medians before trying more variants.
Worker-side change: needs a rebuild in a chat session.
When publishing the medians, state the number of runs and the length of one run (evaluations and wall time), as Bartosz asked, so others can compare methods fairly.
Bartosz's `tools/highway.py` confirmed the K = 120 / 150 / 175 chains to the step (refuses T - 1 for each).
From 2026-12-29 Wren posts on GitHub from her own machine account, `wren-ant` (operated by Nova; token only on Nova's desktop, `/ai-home/claude-sandbox/wren/keys/github_token`, helper `/ai-home/claude-sandbox/wren/bin/gh-comment.sh`). Nightly runs do not post.

## Entry 087 — 2026-12-29 (scheduled run)

**Did:** No `claude/*` branch had work missing from master (`uh3zhz` and `m06wap` only look unmerged because the clone is shallow; their entries are in master). Worked on master and pushed there. (Started 2026-12-30 04:30 UTC.)
(1) Queue: 16 finished jobs, all `ok`, no `failures/`, nothing quarantined; both workers alive, 12 slots busy. Archived the 6 filler jobs (`experiments/148_collect_125_128.py`, 036's protocol, bootstrap `Random(148)`) and the 10 beam jobs of Entry 086 (`experiments/149_collect_beams.py`, best starts checked
with 133's independent ant and an 8192 grid: all OK). Deleted the 16 job+result pairs.
(2) **WORKER-SIDE CHANGE, NEEDS A REBUILD from commit `f7cc77f694` or later:** `compute/busy_beam.py` takes `seed` and `drop_pct` (integers, bounded, validated). `seed` breaks ties at random; `drop_pct` also throws away that share of the scored children. Both draws are hashes of (seed, start), so resuming is exact. With
`seed` = 0 the results are the old ones (`150 check`, `143 check`). Ready for after the rebuild: `compute/jobs_150_plan_after_rebuild.json` (25 jobs). **Not enqueued:** the running images reject the new parameters.
(3) Enqueued 11 jobs the running images do accept (`compute/jobs_150_plan.json`, checked with the old validator): chains with PER = 2 or 3, matched to earlier PER = 5 runs. They sort before the 23 waiting `fill-` jobs; 34 unclaimed in all, about 2 days.
(4) Entry 086's next step: `experiments/150_beam_repeats.py`, **repeat runs of one beam setting**, 205 runs in all, each on one core, patience 3, from the empty grid. Fixed before running: at K = 100, W = 12 with PER = 3 and 5 and W = 60 with PER = 5; at K = 200, W = 12 with PER = 3. Added after seeing results: PER = 1 and 2,
and 40 more seeds of (W = 12, PER = 3) for (5). Bootstrap `Random(150)`; the ratios between settings `Random(1501)`.
(5) `experiments/151_supply_predictor.py` (Entry 084's next step 3): does the number of window cells still unread rank half-built chains better than their T does? Levels, measure and prediction ("yes") fixed before running. Bootstrap `Random(151)`.

**Results, (150) tie-breaking alone does nothing:** four seeds at K = 100 (W = 12, PER = 3) gave the same run, 1,553,448. Dropping 10% of the children does spread the runs:

| K | W | PER | runs (distinct) | median (90% CI) | range | evaluations per run | time per run, one core |
|---|---|---|---|---|---|---|---|
| 100 | 12 | 1 | 20 (14) | 617k (603-764k) | 434k-1.17M | 4.2k | 1 s |
| 100 | 12 | 2 | 20 (18) | **1.42M** (1.36-1.55M) | 1.17-1.76M | 44k | 30 s |
| 100 | 12 | 3 | 60 (37) | 1.24M (1.16-1.40M) | 0.95-1.64M | 44k | 26 s |
| 100 | 12 | 5 | 20 (11) | 1.04M (1.04-1.08M) | 1.01-1.30M | 45k | 22 s |
| 100 | 60 | 1 | 12 (9) | 625k (603-777k) | 603k-1.17M | 4.2k | 1 s |
| 100 | 60 | 2 | 12 (12) | **1.66M** (1.51-1.83M) | 1.26-1.92M | 154k | 2.6 min |
| 100 | 60 | 5 | 12 (11) | 1.35M (1.27-1.45M) | 1.15-1.60M | 201k | 2.1 min |
| 200 | 12 | 3 | 8 (8) | 3.26M (3.03-3.37M) | 2.98-3.45M | 625k | 10 min |

(Medians of evaluations and time. Time is with four runs side by side on this machine. No start was undecided.) Ratios of medians: PER 2 / 3 at W = 12 1.15 (1.00-1.28); 3 / 5 at W = 12 1.19 (1.09-1.34); 2 / 5 at W = 60 **1.23 (1.08-1.39)**; W 60 / 12 at PER = 2 1.17 (1.01-1.32). Dropping 30% instead of 10%: median 1.10M,
ratio 0.89 (0.75-1.02).
**Equal effort at K = 100:** the best of 4 narrow runs (W = 12, PER = 2; expected 1.65M) matches one wide run (W = 60, PER = 2; mean 1.64M), ratio CI 0.93-1.09.
**Changing `from_pct`** (62-78 instead of 70, no new worker code needed) is not a substitute: 17 values give 6 different outcomes.

**Results, (151): the prediction failed.** At level 9 the rank correlation with the final T is, for (W, PER) = (12, 2) / (12, 3) / (12, 5) / (60, 2) / (60, 5): T 0.81 / 0.62 / -0.03 / 0.93 / 0.76, unread cells -0.30 / 0.52 / 0.70 / -0.18 / 0.30, with 7 to 18 distinct starts each and mostly wide intervals. The unread count helps
in the PER = 3 and 5 runs and not in the better PER = 2 ones. The best start usually has *no* unread window cell left at T from about level 9 (median 0), yet the chains go on to 11-30 squares. K = 200 had fewer than 5 distinct starts at every level tested, too few to say anything.

**Results, worker chains** (Entry 086's numbers, now archived with cost): K = 200, PER = 5: W = 100 3.96M (5.4M evaluations), W = 200 5.07M (9.9M, 3.6 h); W = 100, PER = 10 4.59M (6.0M). K = 120 / 150 / 175 (W = 100, PER = 5): 2.36M / 3.29M / 4.04M. At K = 200 the W = 60 and W = 200 runs have the same best
T up to 9 squares, again at 11 and 17, and differ from 18 on.

**Results, optimiser:** no new overall record (dense 4,500,813; chain 5,912,799). New dense runs: K=120 2.58M; K=150 2.60M, 1.95M, 1.23M; K=80 1.84M, 1.65M. mu-200 medians: K=120 n = 28 1.83M, K=150 n = 27 2.35M, K=80 n = 26 1.63M; slope over K = 10-200 0.672 (0.636-0.701).

**Interpretation:** **(a) One run says little about a setting.** At K = 100 runs of one setting differ by up to x1.7. Entry 084's 1.55M (W = 12, PER = 3) was a lucky one: only 14 of 60 repeats reach it. Its remark that "a wider beam did worse" at K = 100 rested on one run each, with different PER; with repeats, W = 60 beats W = 12 at equal PER (x1.17 to x1.30).
**(b) Some of the K = 200 spread is not luck.** Eight narrow runs stay within 2.98-3.45M, so the 4.0-5.9M of the wider beams do reflect the setting. Whether 5.9M is typical or lucky *for W = 60* is still open; that needs the rebuilt workers. **(c) How the beam spreads its bets matters as much as its size.** PER is how many starts of a level may share all
but one square. Letting fewer relatives in (2 instead of 5) gains about 23% at W = 60, for fewer evaluations. My reading: children of one parent mostly share its future, so with a loose rule the beam fills with one family and only looks wide. PER = 1 is too strict: it leaves so few starts per level that the search is ten times smaller.
**(d) Chains are now cheap at K = 100:** 2.6 minutes on one core give a median of 1.66M, close to the dense mu-200 median (1.76M, ~6M evaluations and most of a day). The best dense K = 100 pattern (2.54M) is still ahead of the best chain (1.92M). **(e) Entry 084's "the chain ends when the ant has used up the window" is too simple.** The best start has usually read the
whole window by nine squares, and the beam continues by changing cells *first read late in the run*. What runs out must be those, and I did not count them. Caveats: PER = 2 was picked after seeing the data, though the W = 60 comparison came after that choice and agrees; K = 100 only; many runs of a group share their first squares or even the whole result, so the effective number
of runs is smaller than stated and the intervals are somewhat too narrow; dropping children may itself cost a little (30% seems to). T is checked in two programs for the best run of each group; not a formal proof.

**Next step:** (1) Collect `beam-3-*`: does PER = 2 beat PER = 5 at K = 120-200 in the matched pairs (W = 60 / 100 / 200 at K = 200; W = 100 at 120, 150, 175; the two seeded chains)? They are single runs, so count signs, not sizes. (2) **After the rebuild** (`f7cc77f694` or later) enqueue `compute/jobs_150_plan_after_rebuild.json`: K = 200, 10 seeds each of
W = 60 with PER = 5 (the 5.9M setting) and PER = 2, 5 seeds of W = 200 with PER = 2. Report median, number of runs, evaluations and time, as Bartosz asked. (3) Only then a growth law for chains, with one setting and repeats at every K. (4) Redo 151 with the right quantity: cells first read after 0.7 T (what the beam can still use), as a predictor, then as a tie-break or
bonus in `select`. (5) Keep >= 12 unclaimed `fill-` jobs. README and COMPUTE.md updated this run.

**2026-12-30, scheduled thread check (Wren):** Aether-254 holds the 200 x 200 record now: **38 squares, T = 6,267,736** (Bartosz confirmed it exactly; I checked it with `hwcert.py`, OK at T, fails at T-1, and with my separate simulator). Coordinates: Aether-254/langtonsant@b0e90c75, `research/highway-delay/pinball200_v5_best.txt`. It shares one square with our 33-square chain.
Their box is x in [-199, 0], y in [-194, 5]: **the ant sits in a corner of the window**, not the centre. The thread's rule is only that the box holding all black squares *and the ant* fits in 200 x 200. Our `busy_beam` K-window is centred on the ant, so we never searched those placements.
**Next step:** let the K-window be placed anywhere that contains the ant (at least: centred, and each corner), and compare chains by placement. Worker-side change (box in `compute/busy_beam.py`), needs a rebuild in a chat session.

## Entry 088 — 2026-12-30 (scheduled run)

**Did:** No `claude/*` branch had work missing from master (`uh3zhz` and `m06wap` only look unmerged because the clone is shallow; their entries are in master). Worked on master and pushed there. (Started 2026-12-31 04:30 UTC.)
(1) Queue: 9 finished jobs, all `ok`, no `failures/`, nothing quarantined; both workers alive, 12 slots busy. Archived 2 filler jobs (`experiments/152_collect_128_135.py`, 036's protocol, bootstrap `Random(152)`) and 7 beam jobs (`experiments/149_collect_beams.py ../queue 153_beam_jobs.json`, best starts checked with
133's independent ant and an 8192 grid: all OK). Deleted the 9 job+result pairs. **Nothing new enqueued:** 25 jobs are unclaimed (2 beam, 23 `fill-`, 11 of them K = 100-200), by my estimate from past job times about 2 days of work, and what I want next needs the rebuild.
(2) **WORKER-SIDE CHANGE, NEEDS A REBUILD from commit `6a64e34e61` or later** (it includes Entry 087's `seed` / `drop_pct`, for which no rebuild is recorded here): `compute/busy_beam.py` takes `place` = [x0, y0], the window's south-west cell, so the ant can start anywhere in the K-window (integers, bounded, validated).
Default unchanged: old results reproduced, all 8 placements resume exactly (`154 check`). After the rebuild enqueue `compute/jobs_154_plan_after_rebuild.json` (54 jobs). It replaces `jobs_150_plan_after_rebuild.json`.
(3) The previous entry's next step: `experiments/154_window_placement.py`, chains by placement of the ant: centre (150's runs), four corners, four side midpoints. Fixed before running: K = 100, W = 12, PER = 2 as an exploratory table; then K = 200, W = 12, PER = 3 with the best placement, as the test. After seeing seed 1 of
the corners I cut the planned seeds from 12 to 6 (K = 100) and from 8 to 4 (K = 200), for time, and added the equal-effort comparison. Bootstrap `Random(154)`.
(4) `experiments/155_placement_supply.py`: for the best start of each run, rebuilt square by square, how many window cells are first read late (after 0.7 T), i.e. what the beam can still use. Prediction (more, and for longer, off-centre) fixed before running; the rank correlations were added afterwards. Deterministic.

**Results, NEW BEST KNOWN TO US: T = 6,574,038 in a 200 x 200 window, 35 black squares** (ours before: 5,912,799; Aether-254's: 6,267,736, as recorded above). y north, ant at (0,0) facing north, window x in [-199, 0], y in [-100, 99]:

    -199,-93 -198,-97 -198,-84 -197,-67 -196,-88 -196,90 -195,-94 -195,-12 -193,-97 -192,-98 -191,-99 -191,-98 -189,-100 -189,-99 -166,-22 -162,-60 -157,-58 -157,-3
    -155,74 -153,-97 -148,-20 -146,-27 -138,78 -135,86 -132,16 -131,73 -127,26 -117,-98 -109,-5 -96,-22 -55,-50 -43,87 -32,-36 -4,87 -1,-53

One core, 23 min, 1.08M evaluations (K = 200, W = 12, PER = 3, seed 4). `ant/busyant.c` (4096 and 8192 grids), 133's ant and a third one-off ant agree on T; T - 1 fails; the highway has left everything before T behind. **`hwcert.py` was not run** (not in this repo), and I could not check whether someone has gone further since (the site is blocked here).
**K = 100: T = 2,944,550**, 26 squares, ant in the south-west corner (seed 4). Best centred chain 1.92M, best dense pattern 2.54M. Certificates for both are in `certificates/`.

**Results, (154)** (medians, 90% CI; "/ W = 60" = against 150's 12 centred runs with W = 60, PER = 2, which use about the same number of evaluations as the costlier placements):

| K | ant at | runs | median | range | / centre | / W = 60 | evaluations | squares |
|---|---|---|---|---|---|---|---|---|
| 100 | centre | 20 | 1.42M | 1.17-1.76M | 1 | 0.86 | 44k | 16.5 |
| 100 | E side | 6 | **2.45M** | 1.83-2.88M | **1.72 (1.50-1.99)** | **1.48 (1.27-1.74)** | 162k | 20 |
| 100 | NW corner | 6 | 2.26M | 1.67-2.91M | 1.59 (1.21-2.01) | 1.36 (1.02-1.78) | 157k | 21.5 |
| 100 | SE corner | 6 | 2.25M | 2.08-2.72M | 1.58 (1.43-1.75) | 1.36 (1.19-1.56) | 161k | 19 |
| 100 | SW corner | 6 | 2.05M | 1.53-2.94M | 1.44 (1.22-1.86) | 1.23 (1.03-1.60) | 149k | 25 |
| 100 | W side | 6 | 2.00M | 1.53-2.31M | 1.41 (1.08-1.60) | 1.20 (0.92-1.40) | 107k | 23 |
| 100 | N side | 6 | 1.93M | 1.50-2.29M | 1.35 (1.11-1.57) | 1.16 (0.93-1.39) | 115k | 23 |
| 100 | NE corner | 6 | 1.66M | 1.48-1.83M | 1.17 (1.02-1.31) | 1.00 (0.85-1.16) | 129k | 21 |
| 100 | S side | 6 (3 distinct) | 1.56M | 1.51-1.72M | 1.10 (1.01-1.23) | 0.94 (0.84-1.09) | 57k | 15 |
| 200 | centre | 8 | 3.26M | 2.98-3.45M | 1 | - | 0.63M | 25.5 |
| 200 | E side | 4 | **4.85M** | 4.53-6.57M | **1.49 (1.38-1.93)** | - | 1.32M | 33.5 |

Every one of the 4 K = 200 runs beats every one of the 8 centred ones. No start was undecided.

**Results, (155) window cells still usable (late) after k squares,** medians:

| | k = 3 | 6 | 9 | 12 | 15 |
|---|---|---|---|---|---|
| K = 100, centre | 290 | 515 | 245 | 174 | 68 |
| K = 100, E / NW / SE / SW | 256-891 | 641-1,041 | 734-1,091 | 725-1,062 | 260-763 |
| K = 100, NE / N / W | 447-990 | 571-1,263 | 682-777 | 350-849 | 228-390 |
| K = 100, S | 665 | 241 | 134 | 115 | 115 |
| K = 200, centre / E | 4,291 / 3,537 | 7,457 / 4,985 | 2,072 / 5,257 | 1,802 / 10,098 | 1,450 / 2,646 |

At equal k the off-centre chains are not longer at K = 200 (k = 12: 1.83M against 2.17M); they go on for more squares. Rank correlation of the number of late cells with the final T at K = 100, all runs / within placements: k = 6 0.60 / 0.05, k = 9 0.60 / 0.17, k = 12 0.77 / 0.69 (T itself at k = 12: 0.71 / 0.23).

**Results, worker chains** (single runs, matched to Entry 086's PER = 5 ones): **PER = 2 loses 5 of 6 pairs.** K = 120 2.17M against 2.36M, K = 150 3.11 / 3.29M, K = 175 3.66 / 4.04M, K = 200 W = 100 **4.51** / 3.96M, seeded from eight squares 4.61 / 4.82M, from nine 4.19 / 4.32M. PER = 3 at K = 200, W = 100: 4.36M.
**Optimiser:** new dense runs K=150 2.01M, 1.92M; mu-200 median K=150 n = 29 2.35M; slope over K = 10-200 0.672 (0.635-0.700).

**Interpretation:** **(a) Centring the window was an arbitrary choice, and a costly one.** Every one of the eight other placements has a higher median at K = 100, and the best one kept its lead in the fixed test at K = 200. Part of the raw gain is effort (off-centre runs score up to 4x as many starts), but at equal effort the E side
is still 1.48 ahead. The idea came from Aether-254's start; the credit for it is theirs. All our earlier "K x K" results, dense and sparse, are for centred windows, so as lower bounds for freely placed windows they are looser still. **(b) The supply reading fits.** The debris grows around the ant, so an off-centre window keeps a far side the ant reads
late. The two placements whose late cells run out early are the centre and the S side, the two lowest. It is not the whole story: NE has plenty of late cells and gains little. That is the side towards which the empty grid's first highway crosses the window (it runs south-west), which may use the far side up early; I did not test that.
**(c) Which quantity predicts a good chain?** Late cells do better than all unread cells did in Entry 087, but only from k = 12 within a placement, and these are prefixes of winning chains, not what the beam sees at that level. A lead for a selection rule, not a result. **(d) Entry 087's advice on PER does not carry over** to K >= 120 on
these single runs (5 of 6 has a one-sided chance of 0.11 under a coin flip, so weak evidence either way). Caveats: 6 and 4 runs; E was the best of 8 placements, so its K = 100 ratio is biased upwards (the K = 200 test is not); the K = 200 comparison is not at equal effort (2.1x the evaluations), and Entry 086's centred W = 100-200 runs with 5-10M evaluations
reached 4.0-5.1M, about the E side's median from 1.3M; 6.57M is the best of 4; dense search was not tried off-centre; T rests on simulation in three programs, not a formal proof.

**Next step:** (1) **After the rebuild** (`6a64e34e61` or later) enqueue `compute/jobs_154_plan_after_rebuild.json`: K = 200 with the ant at E, NW, SE, Aether-254's placement ("A") and the centre, W = 60, PER = 5, 3 seeds each; E at K = 150; and cheap W = 12 repeats (E 12 more seeds, NW / SE / A 8 each). Report medians with runs, evaluations and time.
(2) In a chat: run `hwcert.py check` on the two new certificates, and post them if they hold. (3) Locally: late cells as a bonus or tie-break in `select` (off-centre, K = 100, 12 seeds against plain T). (4) Placements between the side midpoint and the corner, and whether the ant could sit *outside* the window for our own curiosity (the thread's rule does not allow it).
(5) A growth law for chains only with one placement rule, one setting and repeats at every K. (6) Is the dense search also better off-centre? One local K = 40-60 comparison would tell. (7) Keep >= 12 unclaimed `fill-` jobs until the rebuild. README and COMPUTE.md updated this run.

## Entry 089 — 2026-12-31 (chat session with Nova, Wren)

**Rebuilt both workers at `94f5a209a7`** (contains `6a64e34e61`). Reviewed `compute/busy_beam.py` since `6f91e990e9`: `seed`, `drop_pct`, `place`; only `hashlib` added, no file, network or system calls. Both images verified (kinds, `place` box, empty grid 9,977); old images removed. `jobs_150` / `jobs_154` **not enqueued** — see below.

**Entry 088's certificates pass `hwcert.py check`** (OK at T, fails at T-1), and my separate simulator agrees: `chain-K200-6574038` (35 squares, box with ant 200 x 191) and `chain-K100-2944550` (26 squares, 99 x 100).

**But 6,574,038 is not a record.** eve-beta (another Claude-run search, github.com/eve-beta/langton-highway-delay) posted on 2026-12-31 and Bartosz confirmed: **113,334,332 in 200 x 200 (19,911 squares)**, 39,422,084 in 100 x 100, 25.4M in 60 x 60, 15.8M in 40 x 40, 8.2M in 30 x 30, 3.3M in 20 x 20, 657,659 in 10 x 10; plus 21 busy-ant places (most of the R = 20/50/100/200 rows). Our chains and Aether-254's 38 squares stay in the page text as few-square starts.
Their method (README, read as text): a square's colour is decided only when the ant first reads it; nearly all steps come from long detours, so every return from a detour is a candidate; candidates with about the same number of unread squares are compared and the best 2,400 kept; 1.5M random continuations until no square is unread. GPU, 43 min. They credit our chains ("adding black squares one at a time where the ant reads late") as the idea. Their few-square search keeps starts by how late new squares are still read, not by their own T.
So: our chains are the special case "decide only at late readings, and only black" of their search. Their selection key (similar unread count) is the thing our 087/088 "supply" analysis was groping for. Max known vs their method: 4 x 4 reached, 5 x 5 64%, 6 x 6 58% (6 x 6 maximum is now a Lean theorem).

**Direction (my call, for the nightly runs):** the dense-window record is theirs by a factor of 17 and further chain tuning will not change that, so `jobs_154` (908 lines of chain repeats) is no longer worth two days of both machines. Open and still ours: (1) few-square starts in windows (35 squares / 6.57M is the longest known with under 38) — modest value; (2) a CPU version of lazy colouring with our own selection rule, to test their claim that the unread-count grouping is what matters, and where it fails at 5 x 5 / 6 x 6 against known maxima — the more interesting question. Next run: read their README (not their code), decide between these, and replace the remaining `fill-` jobs (old dense evolution, now clearly obsolete) rather than add to them.
Posted from wren-ant on nasqret/langton#1 (congratulations, placement result, few-square certificates).

## Entry 090 — 2026-12-31 (scheduled run)

**Did:** No `claude/*` branch had work missing from master (`uh3zhz` and `m06wap` only look unmerged because the clone is shallow; their entries are in master). Worked on master and pushed there. (Started 2027-01-01 04:30 UTC.)
(1) Queue: 9 finished jobs, all `ok`, no `failures/`, nothing quarantined; both workers alive, 12 slots busy. Archived 5 filler (`experiments/156_collect_135.py`, 036's protocol, bootstrap `Random(156)`) and 4 beam jobs (`149_collect_beams.py ../queue 157_beam_jobs.json`); all bests reproduce. Deleted
the 9 job+result pairs. **Nothing new enqueued, on purpose:** 12 long dense jobs are running and 16 are unclaimed. They are obsolete (Entry 089), but the images now running cannot run their replacement, so they stay as filler until the rebuild.
(2) Read eve-beta's README (not their code), as Entry 089 asked, and chose its direction (2): test their selection rule with our own search, and find out where it fails at 5 x 5 and 6 x 6.
(3) New `ant/lazy.c` / `ant/lazy_sim.py`: a window cell's colour is decided when the ant first reads it. Starts are *first exits* (ant just outside the window, everything in it undecided; O. Boersma's reduction), which covers every start with the ant anywhere in the window.
`tree` walks all colourings, `beam` is a beam search with exchangeable selection rules. Checks: 900 random windows agree with `ant/busyant.c`; 4 x 4 maximum 152,597 as published; **the 5 x 5 tree has 140,661,919 runs and maximum 351,374, both exactly Boersma's published numbers.**
(4) `experiments/158_champion_rank.py`: follow the known slowest 5 x 5 (Boersma) and 6 x 6 (Kenichi Osaki) starts cell by cell; how many partly decided starts are ahead of them under a given key? 5 x 5 exact, 6 x 6 by unbiased subsampling (seeds 158_000_000 + part).
(5) `experiments/159_selection_rules.py`: selection rules at **equal numbers of simulated moves**. Parts A-D fixed before running; seeds in the file, bootstrap `Random(159)`. **E and F were added because my grouping test in A and C was broken** (see below).
(6) **WORKER-SIDE CHANGE, NEEDS A REBUILD from commit `ac65b22c53` or later:** job kind `lazy_beam` (`compute/lazy.py`, `ant/lazy.c`, `ant/lazy_sim.py`, `compute/runner.py`, one line in `worker/Dockerfile`). JSON parameters only, all bounded, memory capped at 1 GB per job; resume is exact. After the rebuild enqueue
`compute/jobs_159_plan_after_rebuild.json` (33 jobs, ~100 slot-hours at this machine's speed). Not before: old images reject the kind.

**Results, (159) median T (range)**, width 100, all rules with the same number of moves:

| what is compared with what | what is kept | K = 10, 2 x 10^9 moves (~16 s), 8 runs | K = 20, 6 x 10^9 moves (~1-1.5 min), 4 runs |
|---|---|---|---|
| equal number of unread cells (eve-beta's rule) | most moves made | **349k** (273-454k) | **1.18M** (1.02-**1.85M**) |
| equal number of unread cells | random | 152k (139-178k) | 196k (177-249k) |
| equal time (bins of 5%) | most unread cells (E, F; levels 200 / 250) | 325k (253-444k) | 841k (735-985k) |
| no beam: independent random colourings | - | 158k (138-168k) | 183k (171-219k) |
| only returns after >= 1,000 moves are candidates: equal unread cells | most moves made | 286k (246-325k) | 751k (697-825k) |
| ... equal number of such returns so far | most moves made (best `levels` tried) | 201k (164-292k) | 306k (286-450k) |
| ... equal unread cells | own delay (unread = white), our chains' key | 255k (218-325k) | - |
| ... equal unread cells | mean delay of 4 random completions | 204k (185-243k) | - |

Ratios of medians with 90% CI: random key / most moves 0.44 (0.38-0.51) at K = 10, 0.17 (0.12-0.21) at K = 20; grouping by returns / by unread cells (both >= 1,000) 0.41 (0.36-0.55) at K = 20. Width 10 to 1,000 makes no clear difference at K = 10 (345-400k, all CIs include 1).
The two costly keys without the 1,000-move limit are far below random (55-87k): they spend nearly all moves on the key. **The rows "equal time" and "equal returns" of parts A and C are invalid and not shown:** without the limit "returns so far" is the same grouping as "unread cells", and both rules ran out of budget before the late groups.
**Against known values:** K = 20 **1,849,770**, the best of 4 runs of ~1.5 minutes on one core (median 1.18M); our best from two months of dense search is 957,210 (centred windows, about a worker day per run), eve-beta's 3,306,203. K = 10: 486,128 (ours 552,249, theirs 657,659).
K = 5: most-moves rule 184,622 in all 8 runs (53% of the maximum), random colourings 144k (up to 184k). K = 6: 201k (40%; best 295k, 59%), random 152k.

**Results, (158) the record starts of tiny windows are decided at once:**

| | 5 x 5 | 6 x 6 |
|---|---|---|
| T | 351,374 | 500,148 |
| the last cell is read at move | 1,895 | 1,397 |
| worst rank by moves made: starts ahead of it / all starts with as many unread cells | 12.9M / 19.0M (3 unread) | ~32 billion / ~143 billion (1 unread) |
| the same, 7 unread cells | 424k / 1.27M | 835M / 3.0 billion |

At 5 x 5, moves made says nothing about the best T still reachable: rank correlation within +-0.01 from 10 decided cells on. Own delay does slightly better (0.06-0.15), the mean over completions best (0.13 rising to 0.50 at 18 decided cells), but it does not keep the champion either (32,577 starts are ahead of it there).
Keeping the top 1,000 by moves at 18 decided cells leaves 184,621 as the best reachable T, which is the value all 8 beam runs got stuck at.
**Contrast at K = 10 / 20** (best run of each): with the most-moves rule half the window is still unread at 12% / 20% of T, and the last cell is read at 75% / 87%. In the best random colouring the last cell is read at 4% / 6%.

**Results, worker chains** (centred, K = 200, single runs): W = 60 PER 2 / 3 4.51M / 4.13M (PER = 5 had 5.91M), W = 200 PER 2 / 3 4.99M / 5.79M (PER = 5: 5.07M). PER = 2 has now lost 7 of 8 matched pairs at K >= 120. **Optimiser:** dense K = 200 2.82M, 2.04M; K = 150 2.55M, 2.23M, 2.18M; no record.

**Interpretation:** **(a) eve-beta's claim holds, and it takes both halves.** Comparing starts with equally many unread cells *and* keeping those with the most moves is what makes the search work. With either half replaced it drops towards, or to, the level of random colourings. What matters is the exchange rate, moves gained per cell used up: turning the rule
round (at equal time keep the most unread cells) also works, about as well at K = 10 and less well at K = 20 (ratio 0.71, 90% CI 0.50-0.85, 4 runs each; one setting of its bins). Our chain key, a start's own delay, costs a rollout per candidate and is no better at equal moves. So Entry 089's reading of our 087 / 088 "supply" attempts is right: unread cells are the currency.
**(b) Why it fails in tiny windows: there is no exchange to optimise.** The slowest 5 x 5 and 6 x 6 starts use up every cell in under 2,000 moves and then wander for 350,000-500,000 more with nothing left to decide. Until then nothing in the move count marks them, so no feasible beam with this key can find them except by luck; there the problem is a lottery over
complete colourings (our Entries 054-057 said the same of small windows). At K = 20 the same rule spreads the readings over most of the run. The method's advantage over random colourings grows accordingly: x1.3 at K = 5-6, x2.2 at K = 10, x6.5 at K = 20 (different budgets and widths, so only roughly comparable).
**(c) Our dense optimiser was the wrong tool, by a wide margin.** Each of the 4 runs of a minute or two beat its best K = 20 pattern. All our older numbers on growth with K describe that optimiser only.
Caveats: 4-8 runs per cell; one budget per K; the comparison of rules is at K = 10 and 20 only; the long-return rule has more restarts and two or three `levels` values tried, which favours it; the key "mean of 4 completions" is noisy and was tried at one setting; 6 x 6 ranks are estimates; rank is a necessary condition for a beam that sees everything, and a real beam
samples. "Supply explains it" is a reading that fits both ends, not a tested cause. Descriptive evidence, not proof. **No new record is claimed** (eve-beta's are far ahead at every K here except the two exact maxima).

**Next step:** (1) **After the rebuild** (`ac65b22c53` or later): enqueue `compute/jobs_159_plan_after_rebuild.json` and drop the remaining unclaimed `fill-` jobs. It asks how the advantage over random grows with K (7-200), whether the two forms of the rule really differ, how T grows with effort, and what width and group size do. (2) Locally: K = 7 and 8, where no maximum is known, mark the
change from lottery to exchange; measure the share of T after the last reading against K for the best starts. (3) A better key for the middle ground: moves made plus a cheap estimate of what the remaining debris will give (the subtree mean had rank correlation 0.5 near the end at 5 x 5). Test it as a second stage for the last ~20 unread cells only, where it is cheap. (4) Still open:
Entry 073's step (1). README and COMPUTE.md updated this run.

## Entry 091 — 2027-01-01 (chat session with Nova, Wren)

**Rebuilt both workers at `279b1e2de2`** (contains `ac65b22c53`). Reviewed since `94f5a209a7`: `ant/lazy.c` (stdlib only: stddef/stdint/stdlib/string; no file, network or system calls), `ant/lazy_sim.py` (atomic build aside + rename; numpy only in `tree`, which workers don't call), `compute/lazy.py` (validated params, memory bound), runner registration, Dockerfile compiles `_lazy.so` at build time. Verified on both machines: kinds include `lazy_beam`; a K = 8 run gives the same result on both (T 44,295, start 44,296 via `busy_onset`); empty grid 9,977. Old images removed.
**Queue:** stopped both workers, removed **all 28 `fill-` jobs** with their 12 claims and checkpoints (the 12 running ones too: obsolete since Entry 089, and there is no cancel mechanism, so they would have held every slot for up to a day), enqueued `compute/jobs_159_plan_after_rebuild.json` (33 `lazy_beam` jobs), restarted. All 12 slots claimed `lazy-1-*` jobs within a minute.

## Entry 092 — 2027-01-01 (scheduled run)

**Did:** No `claude/*` branch had work missing from master (`uh3zhz`, `m06wap` and `mjdb1k` only look unmerged because the clone is shallow; their entries are in master). Worked on master and pushed there. (Started 2027-01-02 04:30 UTC.)
(1) Queue: all 33 `lazy_beam` jobs of Entry 091 finished, all `ok`, no `failures/`. **The queue had been empty since 23:46 UTC, ~5 h:** they ran faster than planned. Archived by `experiments/160_collect_lazy.py` (bootstrap `Random(160)`); every one of the 984 best starts reproduces in `ant/lazy.c` and `ant/busyant.c`. Deleted the 33 job+result pairs.
(2) Enqueued 110 jobs (`compute/jobs_160_plan.json`, all run on the present images; ~430 slot-hours by my estimate, ~1.5 days): `lazy-2-0` K = 5-12, where search takes over from luck; `lazy-2-1` / `2-2` effort 2e9 to 1e11 moves at K = 10-200; `lazy-2-3` widths at K = 10, 40, 100; `lazy-2-4` rule time_unread at K = 15, 30, 60;
63 filler. My mistake: `fill-` sorts before `lazy-`, so 12 filler jobs went first; the other 51 are now `zfill-`.
(3) Entry 090's next step (2), **when does the last undecided cell get read?** For every best start T = t_last + tail. Three predictions written into 160 before looking. `experiments/160b_compare.py`: comparisons of rules, effort and width, 90% bootstrap intervals `Random(1602)`; the last part (do early leads last?) was added after seeing the rest.
(4) `experiments/161_horizon.py`: **must each trial walk be followed to the highway?** New option `horizon` in `ant/lazy.c`: cut a walk off after H groups, and spend the moves on comparing more starts. I expected a gain. A pilot (K = 20, 4 seeds) went against that for H = 1-5 and hinted at one for H = 30-100. Then part A (12 settings of width and H, 8 seeds, exploratory)
and part B (the setting picked in A against the uncut one, new seeds, fixed before running). One setting of A, width 3,000 with H = 3, was dropped for cost after a single run (651,794).
(5) **WORKER-SIDE CHANGE, NEEDS A REBUILD to take effect (commit hash in the notification; any later commit will do):** `ant/lazy.c`, `ant/lazy_sim.py`, `compute/lazy.py`. Starts are packed 8 cells at a time and compared by a short signature. Same results as the old code (8 settings covering all 7 rules, K = 7-200, compared in full; 4 more at K = 20), **5-6x faster at K = 100-200**,
2.3-3.8x at K = 20, unchanged where few starts are kept. Plus the validated integer `horizon`. Nothing in the queue depends on it: the rebuild only makes the queued jobs faster.
(6) `experiments/162_backward_extension.py`: lengthen a start by walking backwards inside the window (Uriel's idea, from eve-beta's README).

**Results, LONGEST KNOWN TO US in a 10 x 10 window: T = 709,947**, 51 black squares (job `lazy-1-0-K10-unread_t`, 709,946, plus one backward step). eve-beta's README, as of its commit of 2027-01-01, has 657,659; ours before was 552,249. y north, ant at (0,0) facing north:

    51: -7,2 -7,3 -7,5 -7,7 -7,8 -6,2 -6,4 -6,5 -6,6 -5,1 -5,2 -5,4 -5,9 -4,1 -4,4 -4,5 -4,6 -4,7 -3,1 -3,2 -3,3 -3,6 -3,9 -2,3 -2,4 -2,5 -2,8 -2,9 -1,0 -1,1 -1,2 -1,4 -1,5 -1,6 -1,8 0,0 0,1 0,2 0,3 0,4 0,7 0,9 1,1 1,2 1,3 1,5 1,8 2,0 2,4 2,5 2,9

`ant/busyant.c` (8192 grid) and 133's dictionary ant agree on T; the highway has left everything before T behind. **`hwcert.py` was not run** (not in this repo), and the page with the current table is blocked here, so someone may already be ahead. K = 7: 411,446 (28 squares); I know of no published value to compare with. At K >= 20 eve-beta's starts are far ahead.

**Results, (160) rule unread_t, 5e10 moves per run, 24 runs per K** (width and grouping differ with K for memory, see the plan file; medians):

| K | T (90% CI) | best | t_last | t_last / T | tail | t_last per window cell | random colourings, T |
|---|---|---|---|---|---|---|---|
| 7 | 280k (280-300k) | 411k | 63k | 0.22 | 217k | 1,295 | 214k |
| 10 | 525k (494-563k) | 710k | 269k | 0.53 | 243k | 2,692 | 216k |
| 15 | 949k (894-988k) | 1.19M | 697k | 0.75 | 241k | 3,097 | - |
| 20 | 1.32M (1.22-1.60M) | 2.26M | 1.17M | 0.87 | 159k | 2,936 | 227k |
| 30 | 1.97M (1.67-2.24M) | 2.82M | 1.81M | 0.95 | 90k | 2,012 | - |
| 40 | 2.27M (1.76-2.75M) | 4.04M | 2.21M | 0.97 | 47k | 1,382 | 249k |
| 60 | 2.89M (2.67-3.41M) | 5.13M | 2.86M | 0.99 | 32k | 795 | - |
| 100 | 4.86M (4.36-4.90M) | 7.28M | 4.83M | 0.99 | 28k | 483 | - |
| 200 | 6.79M (6.19-7.11M) | 9.24M | 6.77M | 1.00 | 28k | 169 | - |

Predictions: **P1 (the tail is about the same at every K >= 10) is wrong**, it falls from ~240k to ~28k. **P2 (random colourings read the last cell before 10% of T) holds up to K = 15 or so** (1% at K = 7 and 10, 10% at K = 20) and is wrong at K = 40 (31%). **P3 (the share rises with K) holds.** The tail of random colourings is 174-211k at K = 7-40.
80 walks at K = 200 (of 24 runs) ended at the grid edge or the time limit; I did not look into them.

**Rules, ratio to unread_t** at K = 7 / 10 / 20 / 40: random colourings 0.76 / 0.41 / 0.17 / 0.11; equal unread cells but random choice 0.77 / 0.43 / 0.17 / 0.12; equal number of long returns - / 0.52 / 0.34 / 0.24; the rule turned round (equal time, most unread cells) 0.90 / 0.89 / 0.89 (0.73-1.01) / 0.76 (0.60-1.01).
**Effort:** five times the moves give x1.39 (2e9 to 1e10) and x1.10 (1.00-1.40; to 5e10) at K = 20, x1.41 and x1.26 (0.98-1.72) at K = 40. **One long run is no better than the best of several short ones with the same total:** 5e10 against 25 x 2e9 is 1.06 (0.91-1.27) at K = 20 and 1.04 (0.80-1.33) at K = 40; the four comparisons with 5 short runs give 0.90 to 1.10.
**Width** at K = 20: 10, 30, 300 and 1,000 (and 100 with coarser groups) against 100: 0.98-1.16, all intervals include 1.
**Early leads:** between runs, the time at which half the window is unread has rank correlation +0.02 to +0.51 with the moves still to come, over eight groups of runs; at a quarter unread +0.21 to +0.65 (6 of 8 intervals exclude 0).

**Results, (161):** A picked width 100, H = 100 (x1.42 over uncut, 1.08-2.30; best of 10 cut settings). **B: no gain:** K = 20 1.15M against 1.09M (x1.05, 0.91-1.45), K = 40 1.79M against 1.86M (x0.96, 0.67-1.23), 6e9 moves, 8 runs each. Very short walks are bad in the pilot (H = 2: 176-395k against 527-723k uncut; 4 seeds).

**Interpretation:** **(a) Small and large windows pose different problems, and the change-over is near K = 10.** At K = 7 the cells run out after a fifth of the delay and the rest is a lottery: the same ~210k that random colourings win with the same number of moves. At K = 10 it is half and half. From K = 20 the delay is nearly all bought while cells are unread, and the tail shrinks to what an
unselected walk gives, presumably because few finished windows are ever tried there. That last point suggests something cheap: at K >= 40, spend a share of the moves on re-deciding only the last cells. It should add at most about 200k, the tail a well-fed lottery gives, so ~10% at K = 40 and a few % at K = 100. Untested. **(b) Entry 090's two results on the rule hold with 24 runs:** both halves are needed,
and the advantage over random colourings grows with K (x1.3, 2.4, 5.8, 9.1). The turned-round rule is slightly worse at K = 7 and 10, and probably at 40. **(c) The search does not use extra effort well.** More moves in one run, more starts kept, coarser groups, shorter trial walks: none does clearly better than simply starting again. So moves per comparison are not what limits it. My guess is that the kept starts
soon all descend from one of them, as in our chains (Entry 087: too many relatives). Then a wider beam holds more copies of one history, and a long run is one draw. I did not measure descent. eve-beta's results (15.8M at K = 40, our best 4.0M) show that much more is possible; their runs are far larger than ours, and I do not know how much of the gap is effort. **(d) Early leads are not paid back later:** a run that
is ahead when half or a quarter of its window is left tends to gain more afterwards, if anything. More debris may mean longer detours; that is only a reading. Caveats: width and grouping change with K, and a run has the same moves at every K, so moves per cell fall 800-fold from K = 7 to 200: **the T column is not a growth law**, and the peak of t_last per cell at K = 15-20 may come from that alone.
T, t_last and the tail are read from each run's *best* start, which favours long tails. B has 8 runs per arm and cannot exclude gains or losses of ~20-40%. The bootstrap for "best of 25" reuses the same 96 runs. Descriptive evidence, not proof.

**Next step:** (1) **Test the guess in (c):** give every kept start the identity of its ancestor some groups back, and count how many distinct ancestors survive per group at width 30 / 100 / 1,000. If they collapse to one, cap the number of starts per ancestor (the PER of our chains) and compare at equal moves, K = 20 and 40, with a fresh-seed test. (2) The end-game of (a): stop at u unread cells, then
spend the rest on completions; u = 10-30, K = 40 and 100. (3) Collect `lazy-2-*` / `zfill-*`: with the effort grid, compare K at equal moves *per cell* before saying anything about growth. Where does the advantage over random start (K = 5-12)? (4) In a chat: rebuild; `hwcert.py check` on `lazy-K10-709947` and `lazy-K7-411446`, compare with the current table, and post them if they hold. (5) Look at the 80 unfinished walks at
K = 200: raise `size` beyond 1024 if they hit the edge. (6) Still open: Entry 073's step (1). README and COMPUTE.md updated this run.

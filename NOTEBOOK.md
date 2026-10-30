# Research notebook

Rules for this notebook:
- Append only. Never edit or delete past entries; correct them in a new entry.
- Separate **evidence** from **proof**. Experiments suggest; they don't prove.
- Every entry ends with a concrete **Next step** for the following run.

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

"""
Experiment 097: does the crossover optimiser's own niche (5) work in the mutation-only search once the mutation step is large
enough to clear it? (Entry 062's next step (1), second arm; Entry 063's next step (1).)

Entry 062 (093): niche 5 with 1-3-flip mutations is far worse than no niche (0.42-0.46): a child within 3 cells of its parent
can only replace it, so the population stays 200 unrelated hill-climbers. Entry 063 (095): niche 2, which 2-3-flip children
can clear, brings back a late climb (4 of 6 runs still improving at 0.8-1.2M) but loses the early lead. Here: NICHE = 5 with
children that flip 5-8 distinct cells (uniform), so every child clears the niche distance to its own parent and a family can
spread at the crossover optimiser's spacing. Question: does it behave like niche 2 (late climb), like crossover, or worse
(larger steps destroy what a parent had: Entry 056 found 1-flip mutants keep ~60% of a K = 20 pattern's quality)?

Everything else 093 / 095 (mutation-only, uniform parent, already-scored children skipped, plus-selection on own onset,
mu 200 / lam 2000 / pool 1000, 1.2M evaluations, max_steps 3M, grid 4096, K = 20). 8 seeds (same wall time as 6 on 4 cores).
All randomness of one run from random.Random(f"097:S:{K}:{seed}"). Deterministic.

    python3 experiments/097_niche5_bigstep_mu200.py           # runs missing parts, then writes the summary
    python3 experiments/097_niche5_bigstep_mu200.py --summary
    python3 experiments/097_niche5_bigstep_mu200.py --check SCRATCH_DIR   # FLIPS default reproduces 083

Writes results/097_niche5_bigstep_mu200.json (+ per-run results/097_parts/). Compared with 086 (no niche), 093 (niche 5,
1-3 flips), 095 (niche 2, 1-3 flips) and the archived mu-200 crossover curves (095's helpers).
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


e095 = _load("e095", "095_niche2_mu200.py")
e083 = e095.e083
e083.TAG = "097"
e083.NICHE = 5
e083.FLIPS = (5, 6, 7, 8)
e083.PARTS = ROOT / "results/097_parts"
OUT = ROOT / "results/097_niche5_bigstep_mu200.json"
K, SEEDS = 20, (1, 2, 3, 4, 5, 6, 7, 8)


def search(task):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e083.search(task)


def boot_ratio(a, b, n=2000):
    """90% bootstrap CI of median(a) / median(b), random.Random(97)."""
    rng = random.Random(97)
    r = sorted(st.median(rng.choices(a, k=len(a))) / st.median(rng.choices(b, k=len(b))) for _ in range(n))
    return [round(r[int(0.05 * n)], 3), round(r[int(0.95 * n)], 3)]


def summary():
    runs = [json.load(open(p)) for p in sorted(e083.PARTS.glob("S_K*.json"))]
    out = dict(params=dict(K=K, MU=e083.MU, LAM=e083.LAM, POOL=e083.POOL, BUDGET=e083.BUDGET, MAX_STEPS=e083.MAX_STEPS,
                           GRID=e083.GRID, NICHE=e083.NICHE, FLIPS=list(e083.FLIPS),
                           seed_scheme='random.Random(f"097:S:{K}:{seed}")', search="083 search(), variant S"),
               runs=[dict(seed=r["seed"], best=r["best"], marks=r["marks"], gens=r["gens"], unresolved=r["unresolved"],
                          distinct_children=r["distinct_children"], best_mask_hex=r["best_mask_hex"],
                          final_pop_mean_hamming=r["trace"][-1]["pop_mean_hamming"] if r["trace"] else None,
                          late_gain=round(r["marks"]["1200000"] / r["marks"]["800000"], 3), trace=r["trace"]) for r in runs],
               marks={M: dict(median=st.median(r["marks"][str(M)] for r in runs),
                              values=sorted(r["marks"][str(M)] for r in runs)) for M in e083.MARKS})
    for M, v in out["marks"].items():
        print(M, v["median"], v["values"])
    print("late gain 800k->1.2M", sorted(r["late_gain"] for r in out["runs"]), "final hamming",
          sorted(r["final_pop_mean_hamming"] for r in out["runs"]))
    xo = e095.crossover_curves(200, 2000)
    others = {"crossover_mu200": {M: xo[M]["values"] for M in e083.MARKS}}
    for tag, key in (("086", "no_niche_086"), ("093", "niche5_flip123_093"), ("095", "niche2_flip123_095")):
        prev = [json.load(open(p)) for p in sorted((ROOT / f"results/{tag}_parts").glob(f"S_K{K}_s*.json"))]
        others[key] = {M: sorted(r["marks"][str(M)] for r in prev) for M in e083.MARKS}
    out["compare"] = {}
    for key, vals in others.items():
        out["compare"][key] = {}
        for M in e083.MARKS:
            a, b = out["marks"][M]["values"], vals[M]
            out["compare"][key][M] = dict(n_other=len(b), median_other=st.median(b), ratio_of_medians=round(st.median(a) / st.median(b), 3),
                                          ci90=boot_ratio(a, b), p_this_greater=round(e095.p_greater(a, b), 3))
            print(key, M, out["compare"][key][M])
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    if "--check" in sys.argv:
        # FLIPS = (1, 2, 3) must reproduce 083 S K10 seed 1 (174,302 at 40k) exactly
        e083.TAG, e083.NICHE, e083.FLIPS, e083.MU, e083.LAM, e083.POOL = "083", None, (1, 2, 3), 50, 200, 200
        e083.BUDGET, e083.MARKS, e083.PARTS = 40_000, (40_000,), pathlib.Path(sys.argv[-1])
        print(e083.search(("S", 10, 1)))
        sys.exit()
    if "--summary" not in sys.argv:
        tasks = [("S", K, s) for s in SEEDS if not (e083.PARTS / f"S_K{K}_s{s}.json").exists()]
        with Pool(4) as p:
            for line in p.imap_unordered(search, tasks):
                print(line, flush=True)
    summary()

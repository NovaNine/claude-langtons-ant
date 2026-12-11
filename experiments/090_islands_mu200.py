"""
Experiment 090: does splitting the mutation-only search into independent islands remove its stall at K = 20?
(Entry 060's next step (1): test the "diversity, not the elite" reading directly.)

086 ran 083's mutation-only (mu + lam) search, variant S, at mu 200 / lam 2000 / pool 1000, K = 20, 1.2M evaluations:
ahead of the archived mu-200 crossover optimiser by x1.5-1.8 up to 200k evaluations, level by 800k, 0.94 at 1.2M,
because its population collapses onto near-clones of one lucky pattern. 088 showed that an age limit does not help
(the population still collapses). If the stall is lack of diversity, keeping independent families apart should help.

Here: the same total sizes split into ISLANDS = 10 independent sub-populations, each a full 083 search with
mu 20 / lam 200 / pool 100 and a budget of 120k evaluations (~600 generations, as 086's runs). No migration, so the
islands are independent runs and can be simulated separately; a "run" of the island model is a set of 10 islands
advanced in lockstep, and its best-so-far after E total evaluations is the max over islands of each island's
best-so-far after E / 10 evaluations (exact for lockstep advance up to the order within one generation).
Everything else is 086's: children = a uniform parent with 1-3 cells flipped, already-scored children skipped (per
island), fitness = own onset, best = largest onset ever evaluated, max_steps 3M, grid 4096.
Island i (0-9) of run seed s (1-6) uses 083's seed slot 100*s + i, i.e. random.Random(f"090:S:20:{100*s+i}").
Deterministic.

Also reported: best of the first n islands (n = 1, 2, 5, 10) at the full 1.2M total budget, i.e. "n islands of
mu 200/n-sized budget share" is not tested here (all islands have mu 20); this shows how the best grows with the
number of independent mu-20 families at 120k evaluations each.

    python3 experiments/090_islands_mu200.py           # runs missing islands, then writes the summary
    python3 experiments/090_islands_mu200.py --summary

Writes results/090_islands_mu200.json (+ per-island results/090_parts/).
"""
import importlib.util, json, pathlib, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


e083 = _load("e083", "083_q_selection.py")
e088 = _load("e088", "088_age_limit_mu200.py")  # comparison helpers (crossover_curves, boot_ratio, p_greater)

ISLANDS = 10
TOTAL_MARKS = (40_000, 120_000, 200_000, 400_000, 800_000, 1_200_000)
e083.TAG = "090"
e083.AGE = None
e083.MU, e083.LAM, e083.POOL = 20, 200, 100
e083.BUDGET = 1_200_000 // ISLANDS
e083.MARKS = tuple(M // ISLANDS for M in TOTAL_MARKS)
e083.PARTS = ROOT / "results/090_parts"
OUT = ROOT / "results/090_islands_mu200.json"
K, SEEDS = 20, (1, 2, 3, 4, 5, 6)
e088.e083.MARKS = TOTAL_MARKS  # 088's crossover_curves reads its own e083's MARKS


def search(task):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e083.search(task)


def island(seed, i):
    return json.load(open(e083.PARTS / f"S_K{K}_s{100 * seed + i}.json"))


def summary():
    runs = []
    for s in SEEDS:
        isl = [island(s, i) for i in range(ISLANDS)]
        marks = {M: max(r["marks"][str(M // ISLANDS)] for r in isl) for M in TOTAL_MARKS}
        top = max(isl, key=lambda r: r["best"])
        runs.append(dict(seed=s, best=marks[TOTAL_MARKS[-1]], marks=marks, best_island=top["seed"] % 100,
                         best_mask_hex=top["best_mask_hex"], island_bests=[r["best"] for r in isl],
                         island_final_hamming=[r["trace"][-1]["pop_mean_hamming"] for r in isl],
                         unresolved=sum(r["unresolved"] for r in isl),
                         improved_after_80k_per_island=sum(r["marks"]["120000"] > r["marks"]["80000"] for r in isl),
                         # between-island diversity: mean pairwise Hamming / K^2 of the islands' best patterns
                         between_island_hamming=round(st.mean(
                             (int(a["best_mask_hex"], 16) ^ int(b["best_mask_hex"], 16)).bit_count()
                             for j, a in enumerate(isl) for b in isl[j + 1:]) / K ** 2, 3)))
    out = dict(params=dict(K=K, ISLANDS=ISLANDS, MU=e083.MU, LAM=e083.LAM, POOL=e083.POOL, BUDGET_PER_ISLAND=e083.BUDGET,
                           MAX_STEPS=e083.MAX_STEPS, GRID=e083.GRID, search="083 search(), variant S, no migration",
                           seed_scheme='random.Random(f"090:S:20:{100*seed+island}")'),
               runs=runs,
               marks={M: dict(median=st.median(r["marks"][M] for r in runs), values=sorted(r["marks"][M] for r in runs))
                      for M in TOTAL_MARKS})
    # best of the first n islands at 120k each
    out["best_of_n_islands"] = {n: dict(median=st.median(max(r["island_bests"][:n]) for r in runs),
                                        values=sorted(max(r["island_bests"][:n]) for r in runs)) for n in (1, 2, 5, 10)}
    out["single_island_120k"] = dict(median=st.median(b for r in runs for b in r["island_bests"]),
                                     n=len(runs) * ISLANDS)
    p086 = {M: sorted(json.load(open(p))["marks"][str(M)] for p in sorted((ROOT / "results/086_parts").glob(f"S_K{K}_s*.json")))
            for M in TOTAL_MARKS}
    xo = e088.crossover_curves(200, 2000)
    out["crossover_mu200"] = xo
    out["compare"] = {}
    for M in TOTAL_MARKS:
        a = out["marks"][M]["values"]
        c = {}
        for name, b in (("vs_086_single_pop", p086[M]), ("vs_crossover_mu200", xo[M]["values"])):
            c[name] = dict(median_other=st.median(b), ratio_of_medians=round(st.median(a) / st.median(b), 3),
                           ci90=e088.boot_ratio(a, b), p_islands_greater=round(e088.p_greater(a, b), 3))
        out["compare"][M] = c
        print(M, "islands", out["marks"][M]["median"], out["marks"][M]["values"], "|",
              {k: (v["median_other"], v["ratio_of_medians"], v["ci90"], v["p_islands_greater"]) for k, v in c.items()})
    print("best of n islands", {n: v["median"] for n, v in out["best_of_n_islands"].items()},
          "single island median", out["single_island_120k"])
    for r in runs:
        print("seed", r["seed"], "best", r["best"], "between-island hamming", r["between_island_hamming"],
              "within-island final hamming", r["island_final_hamming"], "islands improving 80k->120k", r["improved_after_80k_per_island"])
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    if "--summary" not in sys.argv:
        tasks = [("S", K, 100 * s + i) for s in SEEDS for i in range(ISLANDS)]
        tasks = [t for t in tasks if not (e083.PARTS / f"S_K{K}_s{t[2]}.json").exists()]
        with Pool(4) as p:
            for line in p.imap_unordered(search, tasks):
                print(line, flush=True)
    summary()

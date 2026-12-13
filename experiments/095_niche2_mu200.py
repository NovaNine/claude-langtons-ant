"""
Experiment 095: can a population that concentrates on good families but cannot collapse onto one neighbourhood remove the
mutation-only search's stall at K = 20? (Entry 062's next step (1), first arm.)

Entry 062 (093): 086's mutation search with the crossover optimiser's niche 5 is far worse (0.42-0.46 of no niche): a 1-3-flip
child lies within 3 cells of its parent, so it can only replace its own parent and the population stays 200 unrelated
hill-climbers. Entry 062's reading: what works is a population that concentrates on good families while a minimum distance
stops it collapsing. Test: NICHE = 2, a distance the mutation step can clear. Only 1-flip children of a chosen member (and
duplicates) are excluded; 2- and 3-flip children may join their parent's family, so a good family can spread, but no two
members are single-flip neighbours.

Everything else is 093 / 086 (mutation-only, 1-3 flips of a uniform parent, already-scored children skipped, plus-selection on
own onset, mu 200 / lam 2000 / pool 1000, 1.2M evaluations, max_steps 3M, grid 4096, K = 20, 6 seeds).
All randomness of one run from random.Random(f"095:S:{K}:{seed}"). Deterministic.

    python3 experiments/095_niche2_mu200.py           # runs missing parts, then writes the summary
    python3 experiments/095_niche2_mu200.py --summary

Writes results/095_niche2_mu200.json (+ per-run results/095_parts/). Compared with 086 (no niche), 088 (age 50), 093 (niche 5)
and the archived mu-200 crossover curves.
"""
import glob, importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("e083", ROOT / "experiments/083_q_selection.py")
e083 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e083)

e083.TAG = "095"
e083.NICHE = 2
e083.MU, e083.LAM, e083.POOL = 200, 2000, 1000
e083.BUDGET = 1_200_000
e083.MARKS = (40_000, 120_000, 200_000, 400_000, 800_000, 1_200_000)
e083.PARTS = ROOT / "results/095_parts"
OUT = ROOT / "results/095_niche2_mu200.json"
K, SEEDS = 20, (1, 2, 3, 4, 5, 6)


def search(task):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e083.search(task)


def crossover_curves(mu=200, lam=2000):
    """Archived crossover jobs at K (niche 5, any gens; deduplicated by job id): best-so-far at evals = 1000 + lam * g,
    read from history_every10 (entry i = best after generation 10 (i + 1))."""
    out = {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            p = e["params"]
            if p["K"] == K and p.get("mu", 40) == mu and p.get("lam", 400) == lam and p.get("niche", 5) == 5 \
                    and e.get("history_every10"):
                out[e["job_id"]] = e["history_every10"]
    res = {}
    for M in e083.MARKS:
        idx = round((M - 1000) / lam / 10) - 1
        v = sorted(h[idx] for h in out.values() if len(h) > idx)
        res[M] = dict(gen=10 * (idx + 1), n=len(v), median=st.median(v), values=v)
    return res


def p_greater(a, b):
    """Share of (x in a, y in b) pairs with x > y (ties count 1/2)."""
    return sum((x > y) + 0.5 * (x == y) for x in a for y in b) / (len(a) * len(b))


def boot_ratio(a, b, n=2000):
    """90% bootstrap CI of median(a) / median(b), random.Random(95)."""
    rng = random.Random(95)
    r = sorted(st.median(rng.choices(a, k=len(a))) / st.median(rng.choices(b, k=len(b))) for _ in range(n))
    return [round(r[int(0.05 * n)], 3), round(r[int(0.95 * n)], 3)]


def summary():
    runs = [json.load(open(p)) for p in sorted(e083.PARTS.glob("S_K*.json"))]
    b080 = json.load(open(ROOT / "results/080_random_sampling_baseline.json"))
    p083 = [json.load(open(p)) for p in sorted((ROOT / "results/083_parts").glob(f"S_K{K}_s*.json"))]
    out = dict(params=dict(K=K, MU=e083.MU, LAM=e083.LAM, POOL=e083.POOL, BUDGET=e083.BUDGET, MAX_STEPS=e083.MAX_STEPS,
                           GRID=e083.GRID, seed_scheme='random.Random(f"095:S:{K}:{seed}")', search="083 search(), variant S", NICHE=e083.NICHE),
               runs=[dict(seed=r["seed"], best=r["best"], marks=r["marks"], gens=r["gens"], unresolved=r["unresolved"],
                          distinct_children=r["distinct_children"], best_mask_hex=r["best_mask_hex"],
                          final_pop_mean_hamming=r["trace"][-1]["pop_mean_hamming"] if r["trace"] else None,
                          trace=r["trace"]) for r in runs],
               marks={M: dict(median=st.median(r["marks"][str(M)] for r in runs),
                              values=sorted(r["marks"][str(M)] for r in runs)) for M in e083.MARKS},
               s_mu50_083={M: st.median(r["marks"][str(M)] for r in p083) for M in (40_000, 120_000, 200_000, 400_000)},
               baseline_080_K20=b080["results"].get(f"K{K}", b080["results"].get(str(K))))
    out["crossover_mu200"] = crossover_curves(200, 2000)
    out["crossover_mu40"] = crossover_curves(40, 400)
    out["compare"] = {}
    for M in e083.MARKS:
        a, b = out["marks"][M]["values"], out["crossover_mu200"][M]["values"]
        out["compare"][M] = dict(ratio_of_medians=round(st.median(a) / st.median(b), 3), ci90=boot_ratio(a, b),
                                 p_mutation_greater=round(p_greater(a, b), 3))
    for M, v in out["marks"].items():
        print(M, v["median"], v["values"], "| xo200", out["crossover_mu200"][M]["median"], "n", out["crossover_mu200"][M]["n"],
              "| xo40", out["crossover_mu40"][M]["median"], "|", out["compare"][M])
    print("083 S mu50", out["s_mu50_083"])
    # same search without niching (086), with an age limit (088) and with niche 5 (093)
    for tag, key in (("086", "vs_086_no_niche"), ("088", "vs_088_age50"), ("093", "vs_093_niche5")):
        prev = [json.load(open(p)) for p in sorted((ROOT / f"results/{tag}_parts").glob(f"S_K{K}_s*.json"))]
        out[key] = {}
        for M in e083.MARKS:
            a, b = out["marks"][M]["values"], sorted(r["marks"][str(M)] for r in prev)
            out[key][M] = dict(median_other=st.median(b), values_other=b, ratio_of_medians=round(st.median(a) / st.median(b), 3),
                               ci90=boot_ratio(a, b), p_niche_greater=round(p_greater(a, b), 3))
            print(key, M, out[key][M])
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    if "--summary" not in sys.argv:
        tasks = [("S", K, s) for s in SEEDS if not (e083.PARTS / f"S_K{K}_s{s}.json").exists()]
        with Pool(4) as p:
            for line in p.imap_unordered(search, tasks):
                print(line, flush=True)
    summary()

"""
Experiment 083: does selecting on a pattern's averaged neighbourhood quality Q beat selecting on its single onset,
at small K, at an equal evaluation budget? (Entry 056's next step (1).)

Entry 056 found that at K = 10-20 a single onset is a noisy readout of a repeatable quality Q (mean log onset of
single-flip mutants; r(Q, onset) 0.55 / 0.75), that one flip keeps ~0.6 of Q while the optimiser's wide crossover
keeps 0.2-0.4, and that the standard mu-40 crossover search is no better than random sampling at K = 10.

Here: a plain (mu + lam) mutation-only search on the K x K window (no crossover, no niching).
- Children: a uniformly chosen parent with k in {1, 2, 3} distinct cells flipped (k uniform). Children already
  scored in this run are skipped (not re-scored, no evals spent).
- Variant "S": fitness = the child's own onset (1 evaluation).
- Variant "Q<R>": fitness = mean log onset over the child itself plus R-1 single-flip mutants of it (R evaluations).
- Initial population: `pool` random 50% patterns (the crossover optimiser's initial distribution), scored the same way.
- Every evaluation (including Q's mutants) is a candidate for "best onset found": the reported best-so-far is the
  largest single onset of any pattern evaluated, at the same evaluation counts as experiment 080 (random sampling)
  and the archived crossover jobs (evals = 1000 + lam * gen there).
- max_steps 3M, grid 4096 (as 080). None (no highway by max_steps) counts as max_steps and is flagged.
- Seeds: all randomness of one run from random.Random(f"083:{variant}:{K}:{seed}"). Deterministic.

    python3 experiments/083_q_selection.py            # full run (writes results/083_parts/*.json, then the summary)
    python3 experiments/083_q_selection.py --summary  # summary only, from existing parts
    python3 experiments/083_q_selection.py --qbest    # Q24 of each run's best pattern (24 single-flip mutants,
                                                      # random.Random(f"083q:{variant}:{K}:{seed}")), added to the summary

Writes results/083_q_selection.json (+ per-run results/083_parts/).
"""
import json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import unpack

MAX_STEPS, GRID = 3_000_000, 4096
BUDGET = 400_000
MARKS = (40_000, 120_000, 200_000, 300_000, 400_000)
MU, LAM, POOL = 50, 200, 200
VARIANTS = {"S": 1, "Q4": 4, "Q8": 8}
KS = (10, 20)
SEEDS = (1, 2, 3, 4, 5, 6)
PARTS = ROOT / "results/083_parts"
OUT = ROOT / "results/083_q_selection.json"
TAG = "083"  # seed-string prefix; experiment 086 reuses search() with its own TAG and sizes
AGE = None  # if set (experiment 088): a member is dropped once it has survived AGE generations since its birth
NICHE = None  # if set (experiment 093): top-MU selection skips any candidate within Hamming < NICHE of an already chosen member
FLIPS = (1, 2, 3)  # number of cells a child flips, drawn uniformly from this tuple (experiment 097: 5-8 flips)


def onset(mask, K):
    o = run_fast(unpack(format(mask, "x"), K), max_steps=MAX_STEPS, size=GRID).highway_onset
    return MAX_STEPS if o is None else o


def top_mu(cand):
    """Plain top-MU by (-fitness, mask), or with NICHE: the same order, greedily skipping candidates closer than NICHE
    cells to an already chosen member (the rule of compute.crossover.select; ties there are broken by cell list, here by
    mask, which only matters for exactly equal fitness)."""
    cand = sorted(cand, key=lambda t: (-t[0], t[2]))
    if not NICHE:
        return cand[:MU]
    chosen = []
    for t in cand:
        if all((t[2] ^ q[2]).bit_count() >= NICHE for q in chosen):
            chosen.append(t)
            if len(chosen) == MU:
                break
    return chosen


def search(task):
    """One (mu + lam) mutation-only run. Returns best-so-far at MARKS and a short trace."""
    variant, K, seed = task
    R = VARIANTS[variant]
    N = K * K
    rng = random.Random(f"{TAG}:{variant}:{K}:{seed}")
    st_ = dict(evals=0, best=0, best_mask=None, unresolved=0, marks={}, top=[])

    def ev(m):
        o = onset(m, K)
        st_["evals"] += 1
        if o >= MAX_STEPS:
            st_["unresolved"] += 1
        if o > st_["best"]:
            st_["best"], st_["best_mask"] = o, m
        for M in MARKS:
            if st_["evals"] == M:
                st_["marks"][M] = st_["best"]
        return o

    def fitness(m):
        """Own onset (S) or mean log onset of itself + R-1 single-flip mutants (Q)."""
        o = ev(m)
        if R == 1:
            return math.log(max(o, 1)), o
        logs = [math.log(max(o, 1))]
        for _ in range(R - 1):
            logs.append(math.log(max(ev(m ^ (1 << rng.randrange(N))), 1)))
        return sum(logs) / R, o

    seen = set()
    birth = {}  # mask -> generation of birth (used only when AGE is set)
    pop = []  # (fitness, own onset, mask)
    for _ in range(POOL):
        m = 0
        for i in range(N):
            if rng.random() < 0.5:
                m |= 1 << i
        seen.add(m)
        birth[m] = 0
        f, o = fitness(m)
        pop.append((f, o, m))
    pop = top_mu(pop)
    gen, trace = 0, []
    while st_["evals"] < BUDGET:
        gen += 1
        kids = []
        for _ in range(LAM):
            if st_["evals"] >= BUDGET:
                break
            m = rng.choice(pop)[2]
            for c in rng.sample(range(N), rng.choice(FLIPS)):
                m ^= 1 << c
            if m in seen:
                continue
            seen.add(m)
            birth[m] = gen
            f, o = fitness(m)
            kids.append((f, o, m))
        cand = pop + kids
        if AGE is not None:
            cand = [t for t in cand if gen - birth[t[2]] < AGE]
        pop = top_mu(cand)
        if gen % 25 == 0:
            trace.append(dict(gen=gen, evals=st_["evals"], best=st_["best"], pop_top_fitness=round(pop[0][0], 3),
                              pop_median_fitness=round(pop[len(pop) // 2][0], 3),
                              pop_mean_hamming=round(st.mean((pop[i][2] ^ pop[j][2]).bit_count()
                                                             for i in range(0, len(pop), 5) for j in range(i + 1, len(pop), 5)) / N, 3)))
    for M in MARKS:
        st_["marks"].setdefault(M, st_["best"])
    out = dict(variant=variant, K=K, seed=seed, R=R, mu=MU, lam=LAM, pool=POOL, age=AGE, niche=NICHE, flips=list(FLIPS), gens=gen, evals=st_["evals"],
               best=st_["best"], best_mask_hex=format(st_["best_mask"], "x"), unresolved=st_["unresolved"],
               marks={str(k): v for k, v in sorted(st_["marks"].items())}, distinct_children=len(seen),
               final_pop_own_onsets=sorted((o for _, o, _ in pop), reverse=True), trace=trace)
    PARTS.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(PARTS / f"{variant}_K{K}_s{seed}.json", "w"), indent=1)
    return f"{variant} K{K} s{seed}: best {st_['best']} marks {out['marks']} gens {gen}"


def qbest(path):
    """Q24 (mean log onset of 24 single-flip mutants, 079's definition) of one run's best pattern."""
    r = json.load(open(path))
    m, K = int(r["best_mask_hex"], 16), r["K"]
    rng = random.Random(f"083q:{r['variant']}:{K}:{r['seed']}")
    logs = [math.log(max(onset(m ^ (1 << rng.randrange(K * K)), K), 1)) for _ in range(24)]
    return path.name, sum(logs) / 24, sorted(round(x, 3) for x in logs)


def baselines():
    """080's random best-of-n and the archived crossover jobs at the same eval counts."""
    d = json.load(open(ROOT / "results/080_random_sampling_baseline.json"))
    return d["results"]


def summary():
    runs = [json.load(open(p)) for p in sorted(PARTS.glob("*.json"))]
    tab = {}
    for r in runs:
        tab.setdefault(f"K{r['K']}", {}).setdefault(r["variant"], []).append(r)
    out = dict(params=dict(MAX_STEPS=MAX_STEPS, GRID=GRID, BUDGET=BUDGET, MU=MU, LAM=LAM, POOL=POOL, VARIANTS=VARIANTS,
                           seed_scheme='random.Random(f"083:{variant}:{K}:{seed}")'), table={})
    for Kk, vs in sorted(tab.items()):
        out["table"][Kk] = {}
        for v, rs in sorted(vs.items()):
            row = {str(M): dict(median=st.median(r["marks"][str(M)] for r in rs),
                                values=sorted(r["marks"][str(M)] for r in rs)) for M in MARKS}
            row["n"] = len(rs)
            row["unresolved"] = sum(r["unresolved"] for r in rs)
            out["table"][Kk][v] = row
            print(Kk, v, "n", len(rs), {M: row[str(M)]["median"] for M in MARKS}, "max", max(r["best"] for r in rs))
    qp = ROOT / "results/083_qbest.json"
    if qp.exists():
        qb = json.load(open(qp))
        out["qbest"] = {}
        for r in runs:
            q = qb.get(f"{r['variant']}_K{r['K']}_s{r['seed']}.json")
            if q is not None:
                out["qbest"].setdefault(f"K{r['K']}", {}).setdefault(r["variant"], []).append(
                    dict(seed=r["seed"], best=r["best"], Q24=round(q[0], 3)))
        for Kk, vs in sorted(out["qbest"].items()):
            for v, rows in sorted(vs.items()):
                print("Q24 of best", Kk, v, "median", round(st.median(x["Q24"] for x in rows), 3),
                      "exp", round(math.exp(st.median(x["Q24"] for x in rows))), [x["Q24"] for x in rows])
    out["baseline_080"] = baselines()
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    if "--qbest" in sys.argv:
        with Pool(4) as p:
            res = p.map(qbest, sorted(PARTS.glob("*.json")))
        json.dump({n: [q, logs] for n, q, logs in res}, open(ROOT / "results/083_qbest.json", "w"), indent=1)
    elif "--summary" not in sys.argv:
        tasks = [(v, K, s) for K in KS for s in SEEDS for v in VARIANTS]
        tasks = [t for t in tasks if not (PARTS / f"{t[0]}_K{t[1]}_s{t[2]}.json").exists()]
        with Pool(4) as p:
            for line in p.imap_unordered(search, tasks):
                print(line, flush=True)
    summary()

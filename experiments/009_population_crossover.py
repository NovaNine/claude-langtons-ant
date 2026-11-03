"""
Experiment 009: (mu+lambda) population search with crossover on K=25 patterns,
seeded from distinct chain-best patterns of 003/005/007/008 (all fit in 25x25
box lo=-12..12). Crossover: take parent A inside a random rectangle/half-plane
and parent B outside; plus 0-3 random flips. Selection: top MU by onset (distinct).
Seeds: random.Random(9_000_000). max_steps 3M, grid 4096.
  python3 experiments/009_population_crossover.py [GENS] [LAMBDA]
Writes results/009_population_crossover.json
"""
import json, random, sys, pathlib
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast

MAX_STEPS = 3_000_000
GENS = int(sys.argv[1]) if len(sys.argv) > 1 else 40
LAM = int(sys.argv[2]) if len(sys.argv) > 2 else 400
MU = 40
K = 25
LO = -(K // 2)
CELLS = [(x, y) for x in range(LO, LO + K) for y in range(LO, LO + K)]


def score(pat):
    r = run_fast(pat, max_steps=MAX_STEPS)
    return r.highway_onset if r.highway_onset is not None else None


def collect_seeds():
    seen = {}
    for f in ["003_anneal_vs_climb", "005_sa_long_budget", "007_scale_K_warmstart",
              "008_hot_restart_anatomy"]:
        d = json.load(open(ROOT / "results" / f"{f}.json"))
        for r in d["results"]:
            p = r.get("pattern")
            if p:
                seen[frozenset(map(tuple, p))] = f
    return list(seen)


def crossover(a, b, rng):
    u = rng.random()
    if u < 0.4:
        x0, x1 = sorted(rng.sample(range(LO, LO + K + 1), 2)); y0, y1 = sorted(rng.sample(range(LO, LO + K + 1), 2))
        inside = lambda c: x0 <= c[0] < x1 and y0 <= c[1] < y1
    elif u < 0.7:
        t = rng.randint(LO + 1, LO + K - 1); inside = lambda c: c[0] < t
    else:
        t = rng.randint(LO + 1, LO + K - 1); inside = lambda c: c[1] < t
    child = {c for c in a if inside(c)} | {c for c in b if not inside(c)}
    for _ in range(rng.choice([0, 0, 1, 1, 2, 3])):
        child ^= {rng.choice(CELLS)}
    return frozenset(child)


if __name__ == "__main__":
    rng = random.Random(9_000_000)
    seeds = collect_seeds()
    with Pool(4) as pool:
        sc = pool.map(score, seeds, chunksize=8)
        pop = sorted([(s, p) for s, p in zip(sc, seeds) if s], key=lambda t: -t[0])[:MU]
        print("seeds", len(seeds), "top", [s for s, _ in pop[:5]], flush=True)
        hist, bad, evals = [], 0, len(seeds)
        for g in range(GENS):
            kids = []
            for _ in range(LAM):
                a, b = rng.sample(pop, 2)
                kids.append(crossover(a[1], b[1], rng))
            ks = pool.map(score, kids, chunksize=8)
            evals += LAM
            bad += sum(s is None for s in ks)
            known = {p for _, p in pop}
            allp = pop + [(s, p) for s, p in zip(ks, kids) if s and p not in known]
            pop = sorted({p: s for s, p in allp}.items(), key=lambda t: -t[1])[:MU]
            pop = [(s, p) for p, s in pop]
            ks_ok = sorted(s for s in ks if s)
            hist.append(dict(gen=g, best=pop[0][0], mu_median=pop[len(pop)//2][0],
                             kid_median=ks_ok[len(ks_ok)//2] if ks_ok else None))
            print(hist[-1], flush=True)
    json.dump(dict(max_steps=MAX_STEPS, mu=MU, lam=LAM, gens=GENS, evals=evals, non_ok=bad,
                   seeds=len(seeds), history=hist,
                   top=[dict(onset=s, pattern=sorted(p)) for s, p in pop[:10]]),
              open(ROOT / "results" / "009_population_crossover.json", "w"))

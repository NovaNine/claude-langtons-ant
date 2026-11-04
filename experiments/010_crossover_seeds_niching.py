"""
Experiment 010: is 009's 520k typical? Repeat the (mu+lambda) crossover search
with different seeds, and a niched variant (mu=100, greedy selection in score order
skipping candidates within Hamming distance < NICHE of an already-chosen member).
Logs mean pairwise Hamming distance of the population per generation.
Same seed pool, crossover and K=25 box as 009 (imported). max_steps 3M, grid 4096.
Configs: (name, rng seed, mu, niche): A,B,C = (10_000_001..3, 40, 0); N = (10_000_100, 100, 15)
  python3 experiments/010_crossover_seeds_niching.py [GENS] [LAMBDA]
Writes results/010_crossover_seeds_niching.json
"""
import json, random, sys, pathlib, importlib.util
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location("e009", ROOT / "experiments" / "009_population_crossover.py")
e9 = importlib.util.module_from_spec(spec); spec.loader.exec_module(e9)

from ant.sim import run_fast


def score(pat):
    r = run_fast(pat, max_steps=e9.MAX_STEPS)
    return r.highway_onset


GENS = int(sys.argv[1]) if len(sys.argv) > 1 else 600
LAM = int(sys.argv[2]) if len(sys.argv) > 2 else 500
CONFIGS = [("A", 10_000_001, 40, 0), ("B", 10_000_002, 40, 0),
           ("C", 10_000_003, 40, 0), ("N", 10_000_100, 100, 15)]


def select(cands, mu, niche):
    """cands: {pattern: score}. Greedy top-mu, with optional Hamming niching."""
    order = sorted(cands.items(), key=lambda t: -t[1])
    if not niche:
        return order[:mu]
    chosen = []
    for p, s in order:
        if all(len(p ^ q) >= niche for q, _ in chosen):
            chosen.append((p, s))
            if len(chosen) == mu:
                break
    return chosen


def diversity(pop):
    ps = [p for p, _ in pop]
    d = [len(ps[i] ^ ps[j]) for i in range(len(ps)) for j in range(i + 1, len(ps))]
    return sum(d) / len(d) if d else 0.0


def run_config(pool, name, seed, mu, niche, seeds, sc):
    rng = random.Random(seed)
    cands = {p: s for p, s in zip(seeds, sc) if s}
    pop = select(cands, mu, niche)
    hist, bad, evals = [], 0, len(seeds)
    for g in range(GENS):
        kids = [e9.crossover(*[x[0] for x in rng.sample(pop, 2)], rng) for _ in range(LAM)]
        ks = pool.map(score, kids, chunksize=8)
        evals += LAM
        bad += sum(s is None for s in ks)
        cands = dict(pop)
        for p, s in zip(kids, ks):
            if s:
                cands[p] = s
        pop = select(cands, mu, niche)
        ok = sorted(s for s in ks if s)
        hist.append(dict(gen=g, best=pop[0][1], mu_median=pop[len(pop) // 2][1],
                         kid_median=ok[len(ok) // 2] if ok else None,
                         hamming=round(diversity(pop), 1) if g % 20 == 0 or g == GENS - 1 else None))
        if g % 50 == 0 or g == GENS - 1:
            print(name, hist[-1], flush=True)
    return dict(name=name, seed=seed, mu=mu, niche=niche, evals=evals, non_ok=bad, history=hist,
                top=[dict(onset=s, pattern=sorted(p)) for p, s in pop[:10]])


if __name__ == "__main__":
    seeds = e9.collect_seeds()
    out = []
    with Pool(4) as pool:
        sc = pool.map(score, seeds, chunksize=8)
        for cfg in CONFIGS:
            out.append(run_config(pool, *cfg, seeds, sc))
            json.dump(dict(max_steps=e9.MAX_STEPS, gens=GENS, lam=LAM, runs=out),
                      open(ROOT / "results" / "010_crossover_seeds_niching.json", "w"))

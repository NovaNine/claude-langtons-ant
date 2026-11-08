"""
Experiment 014: fair delay-vs-size test. Hard K x K window (lo=-K//2), K in
{10,20,30,40,50,60}; every config starts from a FRESH pool of ~1000 random patterns
(density 0.5, no inherited seeds), then runs 013's crossover search (mu 40, niche 5,
lambda 400, GENS gens, patterns clipped to the window). 3 seeds per K:
  seed = 14_000_000 + 100*K + i  (pool via Random(seed); search rng Random(seed)).
Max_steps 3M, grid 4096.
  python3 experiments/014_fresh_pool_scaling.py [GENS]
Writes results/014_fresh_pool_scaling.json
"""
import json, sys, random, pathlib, importlib.util
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
def load(name, f):
    s = importlib.util.spec_from_file_location(name, ROOT / "experiments" / f)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
e12 = load("e12", "012_disentangle_box_niche.py")
e10, e9 = e12.e10, e12.e9
from ant.sim import run_fast
GENS = int(sys.argv[1]) if len(sys.argv) > 1 else 300
e10.GENS = GENS; e10.LAM = 400

def score(pat):
    return run_fast(pat, max_steps=e9.MAX_STEPS).highway_onset
e10.score = score

_orig = e9.crossover
def inwin(x): return e9.LO <= x[0] < e9.LO + e9.K and e9.LO <= x[1] < e9.LO + e9.K
def clipped(a, b, rng):
    return frozenset(x for x in _orig(a, b, rng) if inwin(x))
e9.crossover = clipped

def fresh_pool(rng, n=1000):
    return list({frozenset(c for c in e9.CELLS if rng.random() < 0.5) for _ in range(n)})

if __name__ == "__main__":
    path = ROOT / "results" / "014_fresh_pool_scaling.json"; runs = []
    with Pool(4) as pool:
        for K in (10, 20, 30, 40, 50, 60):
            e12.set_box(K)
            for i in (1, 2, 3):
                seed = 14_000_000 + 100 * K + i
                seeds = fresh_pool(random.Random(seed))
                sc = pool.map(score, seeds, chunksize=8)
                oks = sorted(s for s in sc if s)
                r = e10.run_config(pool, f"K{K}-{i}", seed, 40, 5, seeds, sc)
                xs = [c[0] for c in r["top"][0]["pattern"]]; ys = [c[1] for c in r["top"][0]["pattern"]]
                r.update(K=K, pool_best=oks[-1], pool_median=oks[len(oks)//2],
                         best_bbox=[min(xs), max(xs), min(ys), max(ys)])
                runs.append(r)
                json.dump(dict(max_steps=e9.MAX_STEPS, gens=GENS, lam=400, runs=runs), open(path, "w"))
                print("DONE", K, i, r["top"][0]["onset"], flush=True)
    open("/tmp/done014", "w").write("done")

"""
Experiment 015: extend 014's fresh-pool scaling test.
 (a) K in {80,100}, seeds i=1..3, 400 gens (014 protocol otherwise).
 (b) K in {10,30,60}, extra seeds i=4..6, 300 gens (identical protocol to 014).
Seed = 14_000_000 + 100*K + i (pool and search rng), mu 40, niche 5, lambda 400,
max_steps 3M, grid 4096, hard KxK window lo=-K//2.
  python3 experiments/015_scaling_extend.py [SMOKE_GENS]
Writes results/015_scaling_extend.json; touches /tmp/done015 when finished.
"""
import json, sys, random, pathlib
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "experiments"))
import importlib.util
def load(name, f):
    s = importlib.util.spec_from_file_location(name, ROOT / "experiments" / f)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
e14 = load("e14", "014_fresh_pool_scaling.py")
e12, e10, e9 = e14.e12, e14.e10, e14.e9
score = e14.score   # defined in a file-loaded module; Pool pickles by reference, so
                    # redefine locally below to be safe
from ant.sim import run_fast
def score(pat):
    return run_fast(pat, max_steps=e9.MAX_STEPS).highway_onset
e10.score = score
SMOKE = int(sys.argv[1]) if len(sys.argv) > 1 else None
PLAN = [(80, i, 400) for i in (1, 2, 3)] + [(100, i, 400) for i in (1, 2, 3)] + \
       [(K, i, 300) for K in (10, 30, 60) for i in (4, 5, 6)]

if __name__ == "__main__":
    path = ROOT / "results" / "015_scaling_extend.json"; runs = []
    with Pool(4) as pool:
        for K, i, gens in PLAN:
            e12.set_box(K); e10.GENS = SMOKE or gens; e10.LAM = 400
            seed = 14_000_000 + 100 * K + i
            seeds = e14.fresh_pool(random.Random(seed))
            sc = pool.map(score, seeds, chunksize=8)
            oks = sorted(s for s in sc if s)
            r = e10.run_config(pool, f"K{K}-{i}", seed, 40, 5, seeds, sc)
            xs = [c[0] for c in r["top"][0]["pattern"]]; ys = [c[1] for c in r["top"][0]["pattern"]]
            r.update(K=K, gens=e10.GENS, pool_best=oks[-1], nblack=len(r["top"][0]["pattern"]),
                     best_bbox=[min(xs), max(xs), min(ys), max(ys)])
            runs.append(r)
            json.dump(dict(max_steps=e9.MAX_STEPS, lam=400, runs=runs), open(path, "w"))
            print("DONE", K, i, r["top"][0]["onset"], flush=True)
    open("/tmp/done015", "w").write("done")

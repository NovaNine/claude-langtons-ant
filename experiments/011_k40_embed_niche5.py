"""
Experiment 011: K=40 box, seeded with the best patterns of 009/010 (embedded, they
fit inside -12..12 so coordinates are unchanged), (mu+lambda) crossover as in 009/010
but the crossover box/cells widened to 40x40 (lo=-20) and niche threshold 5 (mu 40).
Configs: seeds Random(11_000_001..3). lambda 500, 600 gens. max_steps 3M, grid 4096.
Seed pool = all 009/010 top-10 patterns + 003/005/007/008 chain bests.
  python3 experiments/011_k40_embed_niche5.py [GENS] [LAMBDA]
Writes results/011_k40_embed_niche5.json
"""
import json, sys, pathlib, importlib.util
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
def load(name, f):
    s = importlib.util.spec_from_file_location(name, ROOT / "experiments" / f)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
e10 = load("e10", "010_crossover_seeds_niching.py")
e9 = e10.e9
e9.K = 40; e9.LO = -20
e9.CELLS = [(x, y) for x in range(-20, 20) for y in range(-20, 20)]
from ant.sim import run_fast

def score(pat):
    return run_fast(pat, max_steps=e9.MAX_STEPS).highway_onset

e10.score = score
e10.GENS = int(sys.argv[1]) if len(sys.argv) > 1 else 600
e10.LAM = int(sys.argv[2]) if len(sys.argv) > 2 else 500

def pool_seeds():
    seeds = {p for p in e9.collect_seeds()}
    for f in ["009_population_crossover", "010_crossover_seeds_niching"]:
        d = json.load(open(ROOT / "results" / f"{f}.json"))
        tops = d["top"] if "top" in d else [t for r in d["runs"] for t in r["top"]]
        for t in tops:
            seeds.add(frozenset(map(tuple, t["pattern"])))
    return list(seeds)

if __name__ == "__main__":
    seeds = pool_seeds(); out = []
    with Pool(4) as pool:
        sc = pool.map(score, seeds, chunksize=8)
        print("seeds", len(seeds), "best", max(s for s in sc if s), flush=True)
        for i in (1, 2, 3):
            out.append(e10.run_config(pool, f"K40-{i}", 11_000_000 + i, 40, 5, seeds, sc))
            json.dump(dict(max_steps=e9.MAX_STEPS, gens=e10.GENS, lam=e10.LAM, runs=out),
                      open(ROOT / "results" / "011_k40_embed_niche5.json", "w"))

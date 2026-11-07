"""
Experiment 013: (b) re-verify the top-3 patterns of 011/012 at 20M steps / grid 8192;
(c) delay vs TRUE pattern size: crossover search (012 machinery, niche 5, mu 40,
lambda 500) where every pattern is hard-clipped to a K x K window (lo=-K//2), K in
{10,20,30,40}; seed pool = 012's pool clipped to the window (clipped seeds rescored).
Seeds Random(13_000_000 + 100*K + i), i in 1,2. Max_steps 3M, grid 4096.
  python3 experiments/013_hard_window_and_verify.py [GENS]
Writes results/013_hard_window_and_verify.json
"""
import json, sys, pathlib, importlib.util
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
def load(name, f):
    s = importlib.util.spec_from_file_location(name, ROOT / "experiments" / f)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
e12 = load("e12", "012_disentangle_box_niche.py")
e10, e9 = e12.e10, e12.e9
from ant.sim import run_fast
GENS = int(sys.argv[1]) if len(sys.argv) > 1 else 400
e10.GENS = GENS; e10.LAM = 500

def score(pat):
    return run_fast(pat, max_steps=e9.MAX_STEPS).highway_onset
e10.score = score

def verify(pat):
    r = run_fast(pat, max_steps=20_000_000, size=8192)
    return dict(onset=r.highway_onset, steps=r.steps_run, left_grid=r.left_grid)

_orig = e9.crossover
def clipped(a, b, rng):
    c = _orig(a, b, rng)
    return frozenset(x for x in c if e9.LO <= x[0] < e9.LO + e9.K and e9.LO <= x[1] < e9.LO + e9.K)
e9.crossover = clipped

def clip(p):
    return frozenset(x for x in p if e9.LO <= x[0] < e9.LO + e9.K and e9.LO <= x[1] < e9.LO + e9.K)

if __name__ == "__main__":
    out = dict(verify=[], runs=[]); path = ROOT / "results" / "013_hard_window_and_verify.json"
    seeds_all = e12.pool_seeds()
    with Pool(4) as pool:
        tops = []
        for f in ["011_k40_embed_niche5", "012_disentangle_box_niche"]:
            for r in json.load(open(ROOT / "results" / f"{f}.json"))["runs"]:
                tops.append((r["top"][0]["onset"], r["top"][0]["pattern"]))
        tops = sorted(set((o, tuple(map(tuple, p))) for o, p in tops), reverse=True)[:3]
        vs = pool.map(verify, [p for _, p in tops])
        for (o, p), v in zip(tops, vs):
            out["verify"].append(dict(claimed=o, **v)); print("verify", o, v, flush=True)
        json.dump(out, open(path, "w"))
        for K in (10, 20, 30, 40):
            e12.set_box(K)
            seeds = list({clip(s) for s in seeds_all if clip(s)})
            sc = pool.map(score, seeds, chunksize=8)
            print("K", K, "seeds", len(seeds), "best", max(s for s in sc if s), flush=True)
            for i in (1, 2):
                r = e10.run_config(pool, f"K{K}-{i}", 13_000_000 + 100 * K + i, 40, 5, seeds, sc)
                xs = [c[0] for c in r["top"][0]["pattern"]]; ys = [c[1] for c in r["top"][0]["pattern"]]
                r.update(K=K, seed_best=max(s for s in sc if s), best_bbox=[min(xs), max(xs), min(ys), max(ys)])
                out["runs"].append(r)
                json.dump(out, open(path, "w"))
    open("/tmp/done013", "w").write("done")

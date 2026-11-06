"""
Experiment 012: disentangle the two changes made together in 011.
Same seed pool (011's: 003/005/007/008 chain bests + 009/010 tops), mu 40, lambda 500,
600 gens, max_steps 3M, grid 4096. Factors: crossover/mutation box (25 -> lo=-12, or 40 ->
lo=-20) x niche threshold (0 or 5). 011 = (40, 5). New cells: (25,5) and (40,0),
3 seeds each: Random(12_000_000 + 100*cfg + i). Note: pool patterns extend beyond the
nominal box (see Entry 009 correction); box only limits where cuts/mutations happen.
Also reports the true bounding box and # cells outside central 25x25 of each top pattern.
  python3 experiments/012_disentangle_box_niche.py [GENS] [LAMBDA]
Writes results/012_disentangle_box_niche.json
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
from ant.sim import run_fast

def score(pat):
    return run_fast(pat, max_steps=e9.MAX_STEPS).highway_onset

e10.score = score
e10.GENS = int(sys.argv[1]) if len(sys.argv) > 1 else 600
e10.LAM = int(sys.argv[2]) if len(sys.argv) > 2 else 500

def pool_seeds():
    seeds = set(e9.collect_seeds())
    for f in ["009_population_crossover", "010_crossover_seeds_niching"]:
        d = json.load(open(ROOT / "results" / f"{f}.json"))
        tops = d["top"] if "top" in d else [t for r in d["runs"] for t in r["top"]]
        for t in tops:
            seeds.add(frozenset(map(tuple, t["pattern"])))
    return list(seeds)

def set_box(k):
    e9.K = k; e9.LO = -(k // 2)
    e9.CELLS = [(x, y) for x in range(e9.LO, e9.LO + k) for y in range(e9.LO, e9.LO + k)]

def bbox(top):
    out = []
    for t in top:
        p = t["pattern"]; xs = [c[0] for c in p]; ys = [c[1] for c in p]
        out.append(dict(onset=t["onset"], x=(min(xs), max(xs)), y=(min(ys), max(ys)),
                        n=len(p), outside25=sum(not (-12 <= x <= 12 and -12 <= y <= 12) for x, y in p)))
    return out

if __name__ == "__main__":
    seeds = pool_seeds(); out = []
    with Pool(4) as pool:
        sc = pool.map(score, seeds, chunksize=8)
        print("seeds", len(seeds), "best", max(s for s in sc if s), flush=True)
        for ci, (box, niche) in enumerate([(25, 5), (40, 0)]):
            for i in (1, 2, 3):
                set_box(box)
                r = e10.run_config(pool, f"box{box}-niche{niche}-{i}", 12_000_000 + 100 * ci + i, 40, niche, seeds, sc)
                r.update(box=box, bbox_top=bbox(r["top"]))
                out.append(r)
                json.dump(dict(max_steps=e9.MAX_STEPS, gens=e10.GENS, lam=e10.LAM, runs=out),
                          open(ROOT / "results" / "012_disentangle_box_niche.json", "w"))
    open("/tmp/done012", "w").write("done")

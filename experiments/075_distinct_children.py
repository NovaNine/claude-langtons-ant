"""
Experiment 075: how many *distinct* children does the optimiser actually evaluate, by K?
(Phase 2, mechanism; Entry 052's hypothesis "small windows give fewer independent tickets".)

071-074 (same run) found that a record's children are fresh, mutually distinct orbits at
every K once identical children are removed. The remaining concrete form of "fewer
tickets" is in the optimiser itself: `crossover_window` evaluates lam children per
generation, made by crossing two parents of a top-mu population (niche = minimum Hamming
distance 5 between kept parents) and flipping 0-3 cells. If the population is a cloud of
near-clones, many children are exact copies of a parent or of earlier children, and the
number of distinct patterns ever scored is far below pool + lam * gens.

Replays the first G generations of four archived standard jobs (mu 40, lam 400, niche 5,
first seeds cw17-7-K10-s01, cw17-6-K20-s01, cw17-4-K40-s01, cw17-3-K60-s01) with
`compute.crossover`'s own select / make_child / to_mask and the job's seed, but scoring
through a cache keyed by bitmask (the cache does not touch the RNG, so the run is the
archived run; checked against the archived history_every10). Per generation: children
drawn, children identical to a current parent, children never scored before (new
distinct patterns), and the number of distinct onset values among the new ones; plus the
population's mean pairwise Hamming distance every 50 generations. Deterministic.

    python3 experiments/075_distinct_children.py
Writes results/075_distinct_children.json.
"""
import glob, json, pathlib, random, statistics as st, sys
from itertools import combinations
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import make_child, select, to_mask, unpack, validate

JOBS = ("cw17-7-K10-s01", "cw17-6-K20-s01", "cw17-4-K40-s01", "cw17-3-K60-s01")
G = 500
OUT = ROOT / "results/075_distinct_children.json"


def archived():
    arch = {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            if e.get("job_id") in JOBS:
                arch[e["job_id"]] = e
    return arch


def replay(args):
    job_id, params, hist10 = args
    P = validate(params)
    K = P["K"]
    lo = -(K // 2)
    cache = {}

    def score(pat, m):
        if m not in cache:
            cache[m] = run_fast(pat, max_steps=P["max_steps"], size=P["grid"]).highway_onset
        return cache[m]

    rng = random.Random(P["seed"])
    cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
    cands, seen = {}, set()
    for _ in range(P["pool"]):
        pat = [c for c in cells if rng.random() < 0.5]
        m = to_mask(pat, K)
        if m in seen:
            continue
        seen.add(m)
        v = score(pat, m)
        if v:
            cands[m] = v
    pop = select(cands, P["mu"], P["niche"], K)
    sets = {}
    per_gen, ham, hist = [], {}, []
    for gen in range(1, G + 1):
        cands = dict(pop)
        parents = {m for m, _ in pop}
        same_parent = new = 0
        new_onsets = set()
        for _ in range(P["lam"]):
            a, b = rng.sample(pop, 2)
            for m in (a[0], b[0]):
                if m not in sets:
                    sets[m] = unpack(format(m, "x"), K)
            k = make_child(sets[a[0]], sets[b[0]], rng, K)
            m = to_mask(k, K)
            same_parent += m in parents
            fresh = m not in cache
            s = score(k, m)
            if fresh:
                new += 1
                new_onsets.add(s)
            if s:
                cands[m] = s
        pop = select(cands, P["mu"], P["niche"], K)
        keep = {m for m, _ in pop}
        sets = {m: v for m, v in sets.items() if m in keep}
        hist.append(pop[0][1])
        per_gen.append((same_parent, new, len(new_onsets)))
        if gen % 50 == 0 or gen == 1:
            ms = [m for m, _ in pop]
            ham[gen] = st.mean((x ^ y).bit_count() for x, y in combinations(ms, 2))
    check = hist[9::10] == hist10[:len(hist[9::10])]   # archives store best_history[9::10]
    return dict(job_id=job_id, K=K, G=G, lam=P["lam"], per_gen=per_gen, ham=ham, best=hist[-1],
                history_matches_archive=check, distinct_scored=len(cache))


def summarise(r):
    pg = r["per_gen"]
    lam = r["lam"]
    out = dict(job_id=r["job_id"], K=r["K"], best_at_G=r["best"], history_matches_archive=r["history_matches_archive"],
               distinct_scored_total=r["distinct_scored"], children_total=lam * len(pg))
    for a, b in ((1, 50), (51, 200), (201, 500)):
        seg = pg[a - 1:b]
        if seg:
            out[f"g{a}-{b}"] = dict(new_share=round(sum(x[1] for x in seg) / (lam * len(seg)), 4),
                                    parent_copy_share=round(sum(x[0] for x in seg) / (lam * len(seg)), 4),
                                    distinct_onsets_per_new=round(sum(x[2] for x in seg) / max(1, sum(x[1] for x in seg)), 4))
    out["mean_hamming"] = r["ham"]
    out["mean_hamming_over_K2"] = {g: round(h / r["K"] ** 2, 4) for g, h in r["ham"].items()}
    return out


def main():
    arch = archived()
    args = [(j, arch[j]["params"], arch[j]["history_every10"]) for j in JOBS]
    with Pool(4) as pool:
        res = pool.map(replay, args, chunksize=1)
    summ = [summarise(r) for r in res]
    for s in summ:
        print(json.dumps(s))
    json.dump(dict(params=dict(JOBS=JOBS, G=G), summary=summ, raw=res), open(OUT, "w"))


if __name__ == "__main__":
    main()

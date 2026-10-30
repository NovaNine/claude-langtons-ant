"""
Experiment 003: equal-budget comparison of search methods over K x K patterns.

Methods (each chain gets BUDGET evaluations, no early stop):
  hc : hill-climb, single-cell flip, accept if onset >= current (as in 002)
  sa : simulated annealing on log(onset); move = 1 flip (p=.6), 2 flips (p=.3)
       or shift of the whole pattern by one cell (p=.1); temperature decays
       geometrically 0.5 -> 0.02 over the budget.
Patterns that leave the grid / are unresolved at MAX_STEPS are logged
(status != ok) and rejected as moves, NOT treated as proven non-highway.

Seeds: chain c of method m at size K uses random.Random(hash-free int:
  3_000_000 + 1000*K + 100*(m=='sa') + c). Run:
  python3 experiments/003_anneal_vs_climb.py [CHAINS] [BUDGET]
Writes results/003_anneal_vs_climb.json
"""
import json, math, random, sys, pathlib
from multiprocessing import Pool
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from ant.sim import run_fast

MAX_STEPS = 3_000_000
KS = (5, 7, 10, 15)
CHAINS = int(sys.argv[1]) if len(sys.argv) > 1 else 40
BUDGET = int(sys.argv[2]) if len(sys.argv) > 2 else 6000


def score(pat):
    r = run_fast(pat, max_steps=MAX_STEPS)
    if r.highway_onset is not None:
        return r.highway_onset, "ok"
    return None, ("left_grid" if r.left_grid else "unresolved")


def chain(args):
    method, K, c = args
    rng = random.Random(3_000_000 + 1000 * K + 100 * (method == "sa") + c)
    lo = -(K // 2)
    cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
    while True:
        pat = frozenset(p for p in cells if rng.random() < 0.5)
        cur, st = score(pat)
        if st == "ok":
            break
    best, bestpat = cur, pat
    bad = []
    for i in range(BUDGET):
        if method == "hc":
            cand = pat ^ {rng.choice(cells)}
        else:
            u = rng.random()
            if u < .6:
                cand = pat ^ {rng.choice(cells)}
            elif u < .9:
                cand = pat ^ {rng.choice(cells)} ^ {rng.choice(cells)}
            else:
                dx, dy = rng.choice([(1, 0), (-1, 0), (0, 1), (0, -1)])
                cand = frozenset((x + dx, y + dy) for x, y in pat)
        cand = frozenset(cand)
        s, st = score(cand)
        if st != "ok":
            bad.append((sorted(cand), st))
            continue
        if method == "hc":
            acc = s >= cur
        else:
            T = 0.5 * (0.02 / 0.5) ** (i / BUDGET)
            acc = s >= cur or rng.random() < math.exp((math.log(s + 1) - math.log(cur + 1)) / T)
        if acc:
            pat, cur = cand, s
            if cur > best:
                best, bestpat = cur, pat
    return dict(method=method, K=K, chain=c, best=best, pattern=sorted(bestpat), bad=bad)


if __name__ == "__main__":
    jobs = [(m, K, c) for K in KS for m in ("hc", "sa") for c in range(CHAINS)]
    with Pool(4) as p:
        res = p.map(chain, jobs, chunksize=1)
    pathlib.Path(__file__).resolve().parents[1].joinpath("results/003_anneal_vs_climb.json").write_text(
        json.dumps(dict(max_steps=MAX_STEPS, chains=CHAINS, budget=BUDGET, results=res)))
    for K in KS:
        for m in ("hc", "sa"):
            b = sorted(r["best"] for r in res if r["K"] == K and r["method"] == m)
            nb = sum(len(r["bad"]) for r in res if r["K"] == K and r["method"] == m)
            print(f"K={K:2d} {m}: median {b[len(b)//2]:>8} top3 {b[-3:]} nonok_moves {nb}")

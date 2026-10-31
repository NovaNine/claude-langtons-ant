"""
Experiment 005: is the ~170k plateau of 003 an optimiser-budget artifact?

Same SA as 003 (moves, log-onset acceptance, T 0.5 -> 0.02 geometric) but
with a much larger per-chain budget. Records best-so-far at checkpoints
(every BUDGET/10 evals) so we can see whether bests keep rising with budget.

Seeds: chain c at size K uses random.Random(5_000_000 + 1000*K + c).
  python3 experiments/005_sa_long_budget.py [CHAINS] [BUDGET] [K ...]
Writes results/005_sa_long_budget.json
"""
import json, math, random, sys, pathlib
from multiprocessing import Pool
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from ant.sim import run_fast

MAX_STEPS = 3_000_000
CHAINS = int(sys.argv[1]) if len(sys.argv) > 1 else 8
BUDGET = int(sys.argv[2]) if len(sys.argv) > 2 else 200_000
KS = tuple(int(a) for a in sys.argv[3:]) or (7, 15)


def score(pat):
    r = run_fast(pat, max_steps=MAX_STEPS)
    return (r.highway_onset, "ok") if r.highway_onset is not None else (
        None, "left_grid" if r.left_grid else "unresolved")


def chain(args):
    K, c = args
    rng = random.Random(5_000_000 + 1000 * K + c)
    lo = -(K // 2)
    cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
    while True:
        pat = frozenset(p for p in cells if rng.random() < 0.5)
        cur, st = score(pat)
        if st == "ok":
            break
    best, bestpat = cur, pat
    bad, ckpt = [], []
    for i in range(BUDGET):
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
        else:
            T = 0.5 * (0.02 / 0.5) ** (i / BUDGET)
            if s >= cur or rng.random() < math.exp((math.log(s + 1) - math.log(cur + 1)) / T):
                pat, cur = cand, s
                if cur > best:
                    best, bestpat = cur, pat
        if (i + 1) % (BUDGET // 10) == 0:
            ckpt.append(best)
    return dict(K=K, chain=c, best=best, ckpt=ckpt, pattern=sorted(bestpat), bad=bad)


if __name__ == "__main__":
    jobs = [(K, c) for K in KS for c in range(CHAINS)]
    with Pool(4) as p:
        res = p.map(chain, jobs, chunksize=1)
    pathlib.Path(__file__).resolve().parents[1].joinpath("results/005_sa_long_budget.json").write_text(
        json.dumps(dict(max_steps=MAX_STEPS, chains=CHAINS, budget=BUDGET, results=res)))
    for K in KS:
        rs = [r for r in res if r["K"] == K]
        b = sorted(r["best"] for r in rs)
        print(f"K={K}: median {b[len(b)//2]} top3 {b[-3:]} nonok {sum(len(r['bad']) for r in rs)}")

"""
Experiment 008: (a) hot warm-restarts (T 0.2 -> 0.02) of SA from the 358,078-step
K=25 record of 007, 8 chains x 200k evals, to test whether it is an isolated spike;
(b) end-state anatomy: highway drift vector per 104 steps, drift direction, black
count at onset, for the empty grid, the 5x5 002 records, the 291k K=15 and 358k K=25.

Seeds: random.Random(8_000_000 + c). max_steps 3M, grid 4096.
  python3 experiments/008_hot_restart_anatomy.py [CHAINS] [BUDGET]
Writes results/008_hot_restart_anatomy.json
"""
import json, math, random, sys, pathlib
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, DX, DY

MAX_STEPS = 3_000_000
CHAINS = int(sys.argv[1]) if len(sys.argv) > 1 else 8
BUDGET = int(sys.argv[2]) if len(sys.argv) > 2 else 200_000
K = 25


def score(pat):
    r = run_fast(pat, max_steps=MAX_STEPS)
    return (r.highway_onset, "ok") if r.highway_onset is not None else (
        None, "left_grid" if r.left_grid else "unresolved")


def chain(args):
    c, warm = args
    rng = random.Random(8_000_000 + c)
    T0, T1 = 0.2, 0.02
    pat = frozenset(map(tuple, warm))
    cur, _ = score(pat)
    start = cur
    lo = -(K // 2)
    cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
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
            T = T0 * (T1 / T0) ** (i / BUDGET)
            if s >= cur or rng.random() < math.exp((math.log(s + 1) - math.log(cur + 1)) / T):
                pat, cur = cand, s
                if cur > best:
                    best, bestpat = cur, pat
        if (i + 1) % (BUDGET // 10) == 0:
            ckpt.append(best)
    return dict(chain=c, start=start, best=best, ckpt=ckpt, pattern=sorted(bestpat), bad=bad)


def anatomy(pattern, onset, size=2048):
    """Replay to onset; return black count there and the drift over the next 104 steps."""
    half = size // 2
    g = bytearray(size * size)
    for x, y in pattern:
        g[(y + half) * size + x + half] = 1
    x = y = half
    d = 0
    black = 0
    pos = {}
    for t in range(onset + 209):
        if t == onset:
            black = sum(g)
        if t in (onset + 104, onset + 208):
            pos[t] = (x, y)
        if t == onset:
            pos[t] = (x, y)
        i = y * size + x
        d = (d - 1) & 3 if g[i] else (d + 1) & 3
        g[i] ^= 1
        x += DX[d]; y += DY[d]
    d1 = (pos[onset + 104][0] - pos[onset][0], pos[onset + 104][1] - pos[onset][1])
    d2 = (pos[onset + 208][0] - pos[onset + 104][0], pos[onset + 208][1] - pos[onset + 104][1])
    return dict(onset=onset, black_at_onset=black, drift104=d1, drift104_next=d2)


if __name__ == "__main__":
    r7 = json.load(open(ROOT / "results/007_scale_K_warmstart.json"))["results"]
    rec25 = max((r for r in r7 if r["K"] == 25), key=lambda r: r["best"])
    assert rec25["best"] == 358078
    r5 = json.load(open(ROOT / "results/005_sa_long_budget.json"))["results"]
    rec15 = max((r for r in r5 if r["K"] == 15), key=lambda r: r["best"])
    r2 = json.load(open(ROOT / "results/002_hillclimb_5x5.json"))["results"]
    top5 = sorted(r2, key=lambda r: -r["onset"])[:5]
    subjects = [("empty", [], 9976), ("K15_291k", rec15["pattern"], rec15["best"]),
                ("K25_358k", rec25["pattern"], rec25["best"])]
    subjects += [(f"5x5_top{i+1}", r["pattern"], r["onset"]) for i, r in enumerate(top5)]
    anat = {n: anatomy([tuple(p) for p in pat], on) for n, pat, on in subjects}
    for n, a in anat.items():
        print(n, a)
    with Pool(4) as p:
        res = p.map(chain, [(c, rec25["pattern"]) for c in range(CHAINS)], chunksize=1)
    out = dict(max_steps=MAX_STEPS, chains=CHAINS, budget=BUDGET, results=res, anatomy=anat)
    (ROOT / "results/008_hot_restart_anatomy.json").write_text(json.dumps(out))
    b = sorted(r["best"] for r in res)
    print("hot warm bests:", b, "nonok", sum(len(r["bad"]) for r in res))
    print("ckpt of best chain:", max(res, key=lambda r: r["best"])["ckpt"])

"""
Experiment 007: (a) scale K (20,25,30) with SA; (b) warm-start SA from the
291,396-step K=15 record of 005 at low temperature; (c) stall anatomy of that
record (distinct cells visited per 5000-step window, via ant.sim.trajectory).

SA identical to 005 except budget/T0 parameters. Seeds:
  scale chains: random.Random(7_000_000 + 1000*K + c)
  warm chains : random.Random(7_500_000 + c), T 0.05 -> 0.005
  python3 experiments/007_scale_K_warmstart.py [CHAINS] [BUDGET]
Writes results/007_scale_K_warmstart.json
"""
import json, math, random, sys, pathlib
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, trajectory

MAX_STEPS = 3_000_000
CHAINS = int(sys.argv[1]) if len(sys.argv) > 1 else 8
BUDGET = int(sys.argv[2]) if len(sys.argv) > 2 else 60_000


def score(pat):
    r = run_fast(pat, max_steps=MAX_STEPS)
    return (r.highway_onset, "ok") if r.highway_onset is not None else (
        None, "left_grid" if r.left_grid else "unresolved")


def chain(args):
    K, c, warm = args
    if warm:
        rng = random.Random(7_500_000 + c)
        T0, T1 = 0.05, 0.005
        pat = frozenset(map(tuple, warm))
        cur, _ = score(pat)
    else:
        rng = random.Random(7_000_000 + 1000 * K + c)
        T0, T1 = 0.5, 0.02
    lo = -(K // 2)
    cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
    if not warm:
        while True:
            pat = frozenset(p for p in cells if rng.random() < 0.5)
            cur, st = score(pat)
            if st == "ok":
                break
    start = cur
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
    return dict(K=K, warm=bool(warm), chain=c, start=start, best=best, ckpt=ckpt,
                pattern=sorted(bestpat), bad=bad)


def stall_profile(pattern, onset, win=5000):
    xs, ys = trajectory([tuple(p) for p in pattern], onset)
    out = []
    for a in range(0, onset - win + 1, win):
        out.append(len(set(zip(xs[a:a + win], ys[a:a + win]))))
    return out


if __name__ == "__main__":
    r5 = json.load(open(ROOT / "results/005_sa_long_budget.json"))["results"]
    rec = max((r for r in r5 if r["K"] == 15), key=lambda r: r["best"])
    assert rec["best"] == 291396, rec["best"]
    jobs = [(K, c, None) for K in (20, 25, 30) for c in range(CHAINS)]
    jobs += [(15, c, rec["pattern"]) for c in range(CHAINS)]
    with Pool(4) as p:
        res = p.map(chain, jobs, chunksize=1)
    prof = stall_profile(rec["pattern"], rec["best"])
    out = dict(max_steps=MAX_STEPS, chains=CHAINS, budget=BUDGET, results=res,
               stall_record=dict(onset=rec["best"], win=5000, distinct_per_window=prof))
    (ROOT / "results/007_scale_K_warmstart.json").write_text(json.dumps(out))
    for K, w in ((20, 0), (25, 0), (30, 0), (15, 1)):
        rs = [r for r in res if r["K"] == K and r["warm"] == bool(w)]
        b = sorted(r["best"] for r in rs)
        print(f"K={K} warm={w}: median {b[len(b)//2]} top3 {b[-3:]} nonok {sum(len(r['bad']) for r in rs)}")
    print("stall distinct/5000:", prof)

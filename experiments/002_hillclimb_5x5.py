"""
Experiment 002: hill-climbing search for 5x5 patterns with late highway onset.

Each restart: random 5x5 pattern (density 0.5), then repeatedly try a random
single-cell flip; accept if onset >= current (ties accepted, to drift across
plateaus). Stop a restart after STALL consecutive rejected flips. Patterns
whose run is unresolved at MAX_STEPS or leaves the grid are recorded
separately and NOT treated as proven non-highway.

Seeds: restart r uses random.Random(1000 + r). Run: python3 experiments/002_hillclimb_5x5.py [K] [RESTARTS]
Writes results/002_hillclimb_{K}x{K}.json (K=5 default; file keeps the 5x5 name).
"""
import json, random, sys, pathlib
from multiprocessing import Pool
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from ant.sim import run_fast

K = int(sys.argv[1]) if len(sys.argv) > 1 else 5
MAX_STEPS = 2_000_000
STALL = 30 * K * K // 5
RESTARTS = int(sys.argv[2]) if len(sys.argv) > 2 else 120
LO = -(K // 2)
CELLS = [(x, y) for x in range(LO, LO + K) for y in range(LO, LO + K)]


def score(pat):
    r = run_fast(pat, max_steps=MAX_STEPS)
    if r.highway_onset is not None:
        return r.highway_onset, "ok"
    return -1, ("left_grid" if r.left_grid else "unresolved")


def climb(r):
    rng = random.Random(1000 + r)
    pat = {c for c in CELLS if rng.random() < 0.5}
    cur, status = score(pat)
    evals, stall = 1, 0
    while stall < STALL and status == "ok":
        c = rng.choice(CELLS)
        cand = pat ^ {c}
        s, st = score(cand)
        evals += 1
        if st != "ok":
            return dict(restart=r, pattern=sorted(cand), onset=None, status=st, evals=evals)
        if s >= cur:
            stall = 0 if s > cur else stall + 1
            pat, cur = cand, s
        else:
            stall += 1
    return dict(restart=r, pattern=sorted(pat), onset=cur, status=status, evals=evals)


if __name__ == "__main__":
    with Pool(4) as p:
        res = p.map(climb, range(RESTARTS))
    res.sort(key=lambda d: -(d["onset"] or 10**9))
    out = dict(k=K, max_steps=MAX_STEPS, stall=STALL, restarts=RESTARTS, results=res)
    (pathlib.Path(__file__).resolve().parents[1] / f"results/002_hillclimb_{K}x{K}.json").write_text(json.dumps(out))
    ons = sorted(d["onset"] for d in res if d["onset"])
    print("non-ok:", [(d["restart"], d["status"]) for d in res if d["status"] != "ok"])
    print("top onsets:", ons[-10:], "median:", ons[len(ons)//2], "evals:", sum(d["evals"] for d in res))
    print("best pattern:\n" + "\n".join("".join("#" if (x, y) in set(map(tuple, res[0]["pattern"])) else "." for x in range(LO, LO + K)) for y in range(LO, LO + K)))

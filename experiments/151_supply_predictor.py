"""
Experiment 151: what early on tells a chain beam that will go far? (Entry 087; Entry 084's next step 3)

The beam keeps starts by T alone. Entry 084's reading is that a chain ends when the ant has used up the window, so among starts of equal size those that leave more
window cells unread should have more future. For the repeat runs of experiment 150 (those that stored the best start of every level): at level k take the run's best
start, its T and U = window cells its ant has not read before T, and ask how well each ranks the runs by their final best.

Fixed before running: k = 3, 6, 9; Spearman rank correlation with the final best, runs that share the same level-k start averaged into one point (they are not
independent there); partial correlation of U given T; bootstrap over the distinct starts, Random(151), 90% intervals. Prediction: U ranks better than T.

    python3 experiments/151_supply_predictor.py       writes results/151_supply_predictor.json
"""
import collections, json, pathlib, random, sys
from multiprocessing import Pool

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import Tracer
from compute.busy_beam import box
LEVELS, B = (3, 6, 9), 2000


def unread(task):
    """Window cells not read before move T. Starts are y north, Tracer is y south."""
    K, T, s = task
    tr = Tracer([(x, -y) for x, y in s])
    tr.step(T)
    x0, x1, y0, y1 = box(dict(K=K))
    c = tr.size // 2
    return int((tr.last.reshape(tr.size, tr.size)[c - y1:c - y0 + 1, c + x0:c + x1 + 1] == 0).sum())


def ranks(v):
    v = np.asarray(v, float)
    return np.array([(v < a).sum() + ((v == a).sum() - 1) / 2 for a in v])


def rho(a, b):
    a, b = ranks(a), ranks(b)
    return float(np.corrcoef(a, b)[0, 1]) if a.std() and b.std() else float("nan")


def stats(p):
    T, U, F = zip(*p)
    tf, uf, tu = rho(T, F), rho(U, F), rho(T, U)
    d = ((1 - tf**2) * (1 - tu**2)) ** .5
    return dict(T_final=tf, U_final=uf, T_U=tu, U_final_given_T=(uf - tf * tu) / d if d > 1e-9 else float("nan"))


if __name__ == "__main__":
    Tracer([]).step(10)
    runs = collections.defaultdict(list)
    for f in sorted((ROOT / "results/150_parts").glob("K*drop10*.json")):
        r = json.load(open(f))
        if "tops" in r:
            runs[r["K"], r["W"], r["per"]].append(r)
    rng, out = random.Random(151), []
    with Pool(4) as pool:
        for (K, W, per), g in sorted(runs.items()):
            for k in LEVELS:
                by = collections.defaultdict(list)
                for r in g:
                    if len(r["tops"]) >= k:
                        by[r["curve"][k - 1], tuple(map(tuple, r["tops"][k - 1]))].append(r["best"])
                U = pool.map(unread, [(K, T, s) for T, s in by])
                pts = [(T, u, sum(v) / len(v)) for ((T, _), v), u in zip(by.items(), U)]
                if len(pts) < 5:
                    continue
                S = stats(pts)
                bs = [stats(rng.choices(pts, k=len(pts))) for _ in range(B)]
                ci = {q: [float(x) for x in np.nanquantile([b[q] for b in bs], (.05, .95))] for q in S}
                out.append(dict(K=K, W=W, per=per, level=k, runs=len(g), distinct=len(pts), stats=S, ci90=ci, points=pts))
                print(K, W, per, "level", k, "runs", len(g), "distinct starts", len(pts), {q: (round(S[q], 2), [round(x, 2) for x in ci[q]]) for q in S}, "U share median", round(float(np.median(U)) / K**2, 3))
    json.dump(out, open(ROOT / "results/151_supply_predictor.json", "w"), indent=1)

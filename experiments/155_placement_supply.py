"""
Experiment 155: why do chains last longer when the ant starts off-centre in the window? (Entry 088; also the quantity Entry 087's next step 4 asked for)

For the best start of every run of experiment 154 at one setting, and of the matching centred runs of 150: put its squares in the order the ant first reads them and rebuild
the chain. For the start made of the first k squares, with T_k its onset:
  late     window cells first read in [0.7 T_k, T_k + 52 K): what the beam can still use at this level (compute.busy_beam.read_range)
  unread   window cells never read before T_k
  inside   share of the moves before T_k that read a cell of the window
A square that shortens the run keeps its place in the order; nothing is re-optimised. Prediction, fixed before running: at equal k, off-centre chains have more late cells
than centred ones, and late cells run out later.

    python3 experiments/155_placement_supply.py K W PER      -> results/155_placement_supply_K<K>.json. Deterministic, seconds.
"""
import collections, json, pathlib, statistics as st, sys
from multiprocessing import Pool

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
from ant.sim import Tracer
from compute.busy_beam import box

def ranks(v):
    return np.array([sum(a < b for a in v) + (sum(a == b for a in v) - 1) / 2 for b in v])


def rank_corr(rows, k, q):
    """Spearman correlation of a level-k quantity with the final T: over all runs, and with ranks taken inside each placement (scaled by group size). Added after the
    first reading. The levels are prefixes of the winning start, not the beam's own best at level k, so this is not yet a test of a usable predictor."""
    R = [(r["place"], r["levels"][k][q], r["best"]) for r in rows if len(r["levels"]) > k]
    A, B = [], []
    for p in {r[0] for r in R}:
        g = [r for r in R if r[0] == p]
        if len(g) > 2:
            A += list((ranks([r[1] for r in g]) - (len(g) - 1) / 2) / len(g))
            B += list((ranks([r[2] for r in g]) - (len(g) - 1) / 2) / len(g))
    f = lambda a, b: round(float(np.corrcoef(a, b)[0, 1]), 2)
    return dict(n=len(R), all=f(ranks([r[1] for r in R]), ranks([r[2] for r in R])), within=f(A, B))


P = lambda K, place: dict(K=K, place=place)


def reads(start, B, n):
    """(first-reading times of window cells before move n, sorted by cell; packed cells; inside mask per move). Tracer is y south."""
    tr = Tracer([(x, -y) for x, y in start])
    s0 = tr.st.copy()
    turns, prev = tr.step(n)
    pos = tr.states(s0, turns)[:n] >> 2
    x, y = pos % tr.size - tr.size // 2, tr.size // 2 - pos // tr.size
    inside = (x >= B[0]) & (x <= B[1]) & (y >= B[2]) & (y <= B[3])
    new = np.flatnonzero((prev == 0) & inside)
    _, i = np.unique(pos[new], return_index=True)       # the cell read at move 0 keeps last flip time 0, so it can appear twice
    return new[i], x, y, inside


def anatomy(task):
    name, seed, best, black, K, place = task
    B, start = box(P(K, place)), [tuple(c) for c in black]
    _, x, y, _ = reads(start, B, best)
    todo = {}
    for c in start:
        hit = np.flatnonzero((x == c[0]) & (y == c[1]))
        if len(hit):
            todo[c] = int(hit[0])
    order, rows = sorted(todo, key=todo.get), []
    for k in range(len(order) + 1):
        T = busy_onset(order[:k], 20_000_000)[0]
        first, _, _, inside = reads(order[:k], B, T + 52 * K)
        rows.append(dict(k=k, T=T, late=int((first >= T * 70 // 100).sum()), unread=K * K - int((first < T).sum()), inside=float(inside[:T].mean())))
    assert rows[-1]["T"] == best, (name, seed, rows[-1]["T"], best)      # squares never read before T are left out
    return dict(place=name, seed=seed, best=best, squares_never_read=len(start) - len(order), levels=rows)


if __name__ == "__main__":
    K, W, per = map(int, sys.argv[1:4])
    sys.argv = sys.argv[:1]
    import importlib.util
    s = importlib.util.spec_from_file_location("e154", ROOT / "experiments/154_window_placement.py")
    e154 = importlib.util.module_from_spec(s)
    s.loader.exec_module(e154)
    busy_onset([]), Tracer([]).step(10)
    tasks = []
    for f in sorted((ROOT / "results/154_parts").glob(f"K{K}_W{W}_P{per}_*.json")) + sorted((ROOT / "results/150_parts").glob(f"K{K}_W{W}_P{per}_drop10_s*.json")):
        r = json.load(open(f))
        name = r.get("place", "C")
        tasks.append((name, r["seed"], r["best"], r["black"], K, [] if name == "C" else e154.place(name, K)))
    with Pool(4) as pool:
        out = pool.map(anatomy, tasks, chunksize=1)
    g = collections.defaultdict(list)
    for r in out:
        g[r["place"]].append(r)
    med = lambda v: round(st.median(v), 2) if v else None
    table = {p: {q: {k: med([r["levels"][k][q] for r in v if len(r["levels"]) > k]) for k in (0, 3, 6, 9, 12, 15)} for q in ("T", "late", "unread", "inside")}
             | dict(n=len(v), final_late=med([r["levels"][-1]["late"] for r in v]), final_unread=med([r["levels"][-1]["unread"] for r in v]), final_inside=med([r["levels"][-1]["inside"] for r in v])) for p, v in g.items()}
    for p, t in table.items():
        print(p, json.dumps(t))
    corr = {f"{q}_{k}": rank_corr(out, k, q) for k in (3, 6, 9, 12) for q in ("late", "T")} if len(out) > 20 else {}
    print(corr)
    json.dump(dict(K=K, W=W, per=per, medians=table, rank_correlation_with_final=corr, runs=out), open(ROOT / f"results/155_placement_supply_K{K}.json", "w"))

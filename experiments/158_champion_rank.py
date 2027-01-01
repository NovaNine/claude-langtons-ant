"""
Experiment 158: why does lazy colouring with "most moves at equal unread count" miss the slowest 5 x 5 and 6 x 6 starts?

eve-beta's window search (README of github.com/eve-beta/langton-highway-delay, read 2026-12-31; not their code) decides a cell's colour when the ant first reads
it and keeps, among partly decided starts with about the same number of unread cells, those with the most moves made, t. They report 64% of the known maximum
at 5 x 5 and 58% at 6 x 6. The maxima are exact (5 x 5: 351,374, O. Boersma, Lean theorem; 6 x 6: 500,148, Kenichi Osaki, GPU search). Here the slowest
start ("champion") is followed cell by cell: at each number n of decided cells, how many partly decided starts have a larger key than the champion's own prefix?
A beam must be at least that wide to keep it, even if it saw every candidate.

  full5   ALL 5 x 5 colourings (ant.lazy_sim.tree, first-exit reduction): exact ranks for the keys t, own delay (unread cells white: our chains' rule) and
          subtree mean (mean T over random completions), and the best T reachable from the top W of each depth ("regret").
  rank6   6 x 6: every prefix down to n = 19 decided cells, below that each child is kept with probability 1/2 and counted double (unbiased); key t only.

    python3 experiments/158_champion_rank.py full5 | rank6
Fixed before running: both champions, the three keys, n <= 18 for the exact values. Seeds: 158_000_000 + part (rank6 only). Writes results/158_champion_rank_{full5,rank6}.json.
"""
import json, pathlib, sys, time
from multiprocessing import Pool
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.lazy_sim import path, tree

CHAMPIONS = {   # black cells (x, y), y north, ant facing north; from the sources above
    5: ((0, 0), [[0, 0], [0, 1], [0, 2], [1, 0], [1, 4], [2, 1], [2, 2], [2, 3], [3, 1], [3, 2], [3, 3], [3, 4], [4, 0], [4, 1], [4, 2], [4, 3]], 351_374),
    6: ((2, 0), [(0, 0), (0, 2), (1, 1), (2, 2), (2, 5), (3, 4), (4, 3), (4, 4), (4, 5), (5, 0), (5, 1), (5, 3), (5, 4), (5, 5)], 500_148)}


def first_exit(K):
    """The champion at its first exit, turned so that the exit is north. Returns (column, colours[y][x], moves before the exit)."""
    (x, y), black, _ = CHAMPIONS[K]
    b, d, n = {tuple(c) for c in black}, 0, 0
    while 0 <= x < K and 0 <= y < K:
        d = (d + (3 if (x, y) in b else 1)) % 4
        b ^= {(x, y)}
        x, y, n = x + (0, 1, 0, -1)[d], y + (1, 0, -1, 0)[d], n + 1
    for _ in range(d):                                   # quarter turn counter-clockwise: east -> north
        b, (x, y) = {(K - 1 - v, u) for u, v in b}, (K - 1 - y, x)
    assert y == K
    return x, [[int((u, v) in b) for u in range(K)] for v in range(K)], n


def champion(K):
    c, col, n0 = first_exit(K)
    T, tr, cells = path(K, c, col)
    assert T + n0 == CHAMPIONS[K][2], (T, n0)
    own = []
    for n in range(len(cells)):                          # own delay of the prefix with n decided cells
        part = [[0] * K for _ in range(K)]
        for i in cells[:n]:
            part[i // K][i % K] = col[i // K][i % K]
        own.append(path(K, c, part)[0])
    return dict(K=K, column=c, colours=col, moves_before_exit=n0, T=T, t=tr, own=own, bits=[col[i // K][i % K] for i in cells])


def part5(a):
    c, pre, ct, own = a
    return tree(5, c, pre, nrec=18, ct=ct, cown=own, caprows=400_000)


def part6(a):
    i, c, pre, ct = a
    return tree(6, c, pre, nfull=19, nmax=35, seed=158_000_000 + i, ct=ct)


def prefixes(K, m):
    return [(c, [(v >> j) & 1 for j in range(m)]) for c in range(K) for v in range(2**m)]


def main(mode):
    t0, K = time.time(), 5 if mode == "full5" else 6
    ch = champion(K)
    print("champion", ch["T"], "moves before exit", ch["moves_before_exit"], "readings", len(ch["t"]), flush=True)
    path(3, 0, [[0] * 3] * 3)
    npre = 4 if K == 5 else 5
    with Pool(4) as pool:
        if K == 5:
            it = pool.imap_unordered(part5, [(c, p, ch["t"], ch["own"]) for c, p in prefixes(5, npre)])
        else:
            it = pool.imap_unordered(part6, [(i, c, p, ch["t"]) for i, (c, p) in enumerate(prefixes(6, npre))])
        res = []
        for r in it:
            res.append(r)
            if len(res) % 16 == 0:
                print(len(res), "parts", round(time.time() - t0), "s", flush=True)
    S = sum(r["stats"] for r in res)
    out = dict(champion=ch, mode=mode, parts=len(res), best=max(r["best"] for r in res), bad=sum(r["bad"] for r in res), leaves=sum(r["leaves"] for r in res), steps=sum(r["steps"] for r in res), depths=[])
    rows = np.concatenate([r["rows"] for r in res]) if K == 5 else None
    for n in range(npre, len(ch["t"])):
        d = dict(n=n, unread=K * K - n, states=S[0, n], champion_t=ch["t"][n], champion_own=ch["own"][n], above_t=S[1, n], tied_t=S[2, n])
        if K == 5:
            d.update(above_own=S[3, n], tied_own=S[4, n])
            a = rows[rows[:, 0] == n]
            if n <= 18:
                V = a[:, 4]
                i = int(np.argmax(V))
                d.update(above_mean=int((a[:, 3] > a[i, 3]).sum()), champion_mean=float(a[i, 3]), rows=len(a))
                d["spearman"], d["reach"] = {}, {}
                rk = lambda v: np.argsort(np.argsort(v, kind="stable"), kind="stable").astype(float)
                for name, j in (("t", 1), ("own", 2), ("mean", 3)):
                    d["spearman"][name] = float(np.corrcoef(rk(a[:, j]), rk(V))[0, 1])
                    o = np.argsort(-a[:, j], kind="stable")
                    d["reach"][name] = {W: float(V[o[:W]].max()) for W in (1, 10, 100, 1000, 10_000, 100_000) if W <= len(a)}
                sub = np.random.default_rng(158).permutation(len(a))        # the same number of states picked at random: median best of 200 draws
                g = np.random.default_rng(1580)
                d["reach"]["random"] = {W: float(np.median([V[g.integers(0, len(a), W)].max() for _ in range(200)])) for W in (1, 10, 100, 1000, 10_000) if W <= len(a)}
        out["depths"].append(d)
    out["seconds"] = round(time.time() - t0)
    json.dump(out, open(ROOT / f"results/158_champion_rank_{mode}.json", "w"), indent=1)
    for d in out["depths"]:
        print({k: v for k, v in d.items()})
    print({k: out[k] for k in ("best", "bad", "leaves", "steps", "seconds")})


if __name__ == "__main__":
    main(sys.argv[1])

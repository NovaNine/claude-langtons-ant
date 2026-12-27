"""
Job kind "busy_search": a (mu+lambda) search for the busy ant
(https://nasqret.github.io/langton/#busy): starts with at most n black
squares, all in the box [-R, R]^2 around the ant, that delay the highway as
long as possible.

Conventions are the table's: x east, y NORTH, ant at (0,0) facing north, the
ant's own square may be black, T = least move from which the turns repeat
every 104 moves (scored by ant/busyant.c, which is safe for far-out squares).

Operators on a start (a sorted tuple of squares):
  move    one square to a uniformly random free cell of the box
  nudge   one square by up to 4 cells in x and y (clipped to the box)
  cross   union of two parents' squares, then a random subset of the parent's size
  add     one random square (if fewer than n)
  drop    one random square (if more than 1)
  late    add a square on the fresh square the ant reads at a random move t
          near or after the parent's onset T (if fewer than n). Moves before
          t are unchanged, so a t past T guarantees a longer delay.

Starts that are undecided within max_steps are never scored. Some might be
spirals (possible from nine squares on), so up to 20 are kept in the result
for a human to look at. Starts whose ant reaches the grid edge are counted.

Params (all validated; JSON only):
  n (1..9), R (1..200), seed (int), gens (1..100000), lam (1..2000),
  mu (2..200), pool (10..5000), max_steps (1e5..5e7), grid (4096|8192),
  ckpt_every (1..1000), seeds (optional list of up to 64 starts, each a list
  of [x, y] in the box with at most n squares).
Checkpoint: population, counters and rng state at generation boundaries, so a
resumed job gives exactly the same result.
"""
import random

from ant.busy_sim import busy_onset, cell_at
from compute.crossover import rng_from_json, rng_state_to_json

LIMITS = dict(n=(1, 9), R=(1, 200), seed=(0, 2**62), gens=(1, 100000),
              lam=(1, 2000), mu=(2, 200), pool=(10, 5000),
              max_steps=(100_000, 50_000_000), ckpt_every=(1, 1000))
KEEP_UNDECIDED = 20


def validate(params):
    p = dict(n=5, R=10, seed=0, gens=200, lam=200, mu=40, pool=500,
             max_steps=6_000_000, grid=4096, ckpt_every=10, seeds=[])
    unknown = set(params) - set(p)
    if unknown:
        raise ValueError(f"unknown params: {sorted(unknown)}")
    p.update(params)
    for k, (lo, hi) in LIMITS.items():
        if type(p[k]) is not int or not lo <= p[k] <= hi:
            raise ValueError(f"{k} must be an int in [{lo},{hi}]")
    if p["grid"] not in (4096, 8192):
        raise ValueError("grid must be 4096 or 8192")
    if p["mu"] > p["pool"]:
        raise ValueError("mu must be <= pool")
    seeds = p["seeds"]
    if not isinstance(seeds, list) or len(seeds) > 64:
        raise ValueError("seeds must be a list of at most 64 starts")
    clean = []
    for s in seeds:
        if (not isinstance(s, list) or not 1 <= len(s) <= p["n"] or not all(
                isinstance(c, list) and len(c) == 2 and
                all(type(v) is int and -p["R"] <= v <= p["R"] for v in c) for c in s)):
            raise ValueError("each seed must be 1..n squares [x, y] inside the box")
        if len({tuple(c) for c in s}) != len(s):
            raise ValueError("a seed lists a square twice")
        clean.append(s)
    p["seeds"] = clean
    return p


def norm(squares):
    return tuple(sorted(set(squares)))


def late_child(a, Ta, rng, n, R, size):
    """Add a black square where the ant first arrives late in parent a's walk."""
    if len(a) >= n:
        return None
    for _ in range(4):
        if rng.random() < 0.5:
            t = Ta + rng.randint(0, 104 * R)       # on the young highway
        else:
            t = rng.randint(Ta // 2, Ta)          # late in the chaos
        got = cell_at(a, t, size)
        if got is None:
            return None
        (x, y), fresh = got
        if fresh and -R <= x <= R and -R <= y <= R and (x, y) not in a:
            return norm(list(a) + [(x, y)])
    return None


def mutate(a, b, rng, n, R):
    """One child from parent a (and b for crossover)."""
    sq = list(a)
    r = rng.random()
    if r < 0.30:                                   # move
        i = rng.randrange(len(sq))
        sq[i] = (rng.randint(-R, R), rng.randint(-R, R))
    elif r < 0.65:                                 # nudge
        i = rng.randrange(len(sq))
        x, y = sq[i]
        sq[i] = (max(-R, min(R, x + rng.randint(-4, 4))),
                 max(-R, min(R, y + rng.randint(-4, 4))))
    elif r < 0.85:                                 # cross
        both = sorted(set(a) | set(b))
        sq = rng.sample(both, min(len(a), len(both)))
    elif r < 0.95 and len(sq) < n:                 # add
        sq.append((rng.randint(-R, R), rng.randint(-R, R)))
    elif len(sq) > 1:                              # drop
        sq.pop(rng.randrange(len(sq)))
    else:
        i = rng.randrange(len(sq))
        sq[i] = (rng.randint(-R, R), rng.randint(-R, R))
    return norm(sq)


def run_busy_search(params, checkpoint, ckpt_path, write_json_atomic):
    P = validate(params)
    n, R = P["n"], P["R"]
    counts = dict(evals=0, undecided=0, edge=0)
    undecided = []

    def score(start):
        counts["evals"] += 1
        T, steps, edge = busy_onset(start, max_steps=P["max_steps"], size=P["grid"])
        if T is not None:
            return T
        if edge:
            counts["edge"] += 1
        else:
            counts["undecided"] += 1
            if len(undecided) < KEEP_UNDECIDED:
                undecided.append(dict(black=[list(c) for c in start], steps_run=steps))
        return None

    if checkpoint:
        rng = rng_from_json(checkpoint["rng"])
        pop = [(norm(tuple(c) for c in s), T) for s, T in checkpoint["pop"]]
        gen, hist = checkpoint["gen"], checkpoint["hist"]
        counts.update(checkpoint["counts"])
        undecided = checkpoint["undecided"]
    else:
        rng = random.Random(P["seed"])
        cands = {}
        starts = [norm(tuple(c) for c in s) for s in P["seeds"]]
        while len(starts) < P["pool"]:      # sizes 1..n, so "late" has room to add
            k = rng.randint(1, n)
            starts.append(norm((rng.randint(-R, R), rng.randint(-R, R)) for _ in range(k)))
        for s in starts:
            if s in cands:
                continue
            T = score(s)
            if T is not None:
                cands[s] = T
        pop = sorted(cands.items(), key=lambda kv: (-kv[1], kv[0]))[:P["mu"]]
        gen, hist = 0, []
        if len(pop) < 2:
            raise RuntimeError("initial pool produced fewer than 2 scored starts")

    def save():
        write_json_atomic(ckpt_path, dict(
            gen=gen, hist=hist, counts=counts, undecided=undecided,
            rng=rng_state_to_json(rng),
            pop=[[[list(c) for c in s], T] for s, T in pop]))

    while gen < P["gens"]:
        cands = dict(pop)
        for _ in range(P["lam"]):
            a, b = rng.sample(pop, 2)
            child = None
            if rng.random() < 0.3:
                child = late_child(a[0], a[1], rng, n, R, P["grid"])
            if child is None:
                child = mutate(a[0], b[0], rng, n, R)
            if child in cands:
                continue
            T = score(child)
            if T is not None:
                cands[child] = T
        pop = sorted(cands.items(), key=lambda kv: (-kv[1], kv[0]))[:P["mu"]]
        hist.append(pop[0][1])
        gen += 1
        if gen % P["ckpt_every"] == 0 and gen < P["gens"]:
            save()

    def line(s):
        return f"{len(s)}: " + " ".join(f"{x},{y}" for x, y in s)

    return dict(params=P, **counts, best=pop[0][1], best_history=hist,
                undecided_examples=undecided,
                top=[dict(T=T, black=[list(c) for c in s], line=line(s)) for s, T in pop[:10]])

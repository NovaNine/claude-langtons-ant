"""
Job kind "crossover_window": single-threaded, checkpointed, deterministic
(mu+lambda) crossover search for long-delay patterns in a hard K x K window.

This is the 014/015 protocol (experiments/014_fresh_pool_scaling.py) made into
a worker job. Not bit-identical to the experiment scripts (own RNG use), but
the same operators: rectangle/vertical/horizontal-cut crossover of two
parents, 0-3 random flips, clipping to the window, top-mu selection with
Hamming niching.

Params (all validated; JSON only):
  K (4..200), seed (int), gens (1..20000), lam (1..2000), mu (2..200),
  niche (0..200), pool (10..5000), max_steps (1e5..2e7), grid (4096|8192),
  ckpt_every (gens between checkpoints, 1..1000).
Checkpoint: population as bit-packed hex strings + rng state, written at
generation boundaries, so a resumed job gives exactly the same result.
"""
import random
from ant.sim import run_fast

LIMITS = dict(K=(4, 200), seed=(0, 2**62), gens=(1, 20000), lam=(1, 2000),
              mu=(2, 200), niche=(0, 200), pool=(10, 5000),
              max_steps=(100_000, 20_000_000), ckpt_every=(1, 1000))


def validate(params):
    p = dict(K=30, seed=0, gens=300, lam=400, mu=40, niche=5, pool=1000,
             max_steps=3_000_000, grid=4096, ckpt_every=10)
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
    return p


def pack(pat, K):
    lo = -(K // 2)
    n = 0
    for (x, y) in pat:
        n |= 1 << ((y - lo) * K + (x - lo))
    return format(n, "x")


def unpack(h, K):
    lo, n = -(K // 2), int(h, 16)
    return frozenset((i % K + lo, i // K + lo) for i in range(K * K) if n >> i & 1)


def rng_state_to_json(r):
    v, internal, g = r.getstate()
    return [v, list(internal), g]


def rng_from_json(s):
    r = random.Random()
    r.setstate((s[0], tuple(s[1]), s[2]))
    return r


def select(cands, mu, niche):
    order = sorted(cands.items(), key=lambda t: (-t[1], sorted(t[0])))
    if not niche:
        return order[:mu]
    chosen = []
    for p, s in order:
        if all(len(p ^ q) >= niche for q, _ in chosen):
            chosen.append((p, s))
            if len(chosen) == mu:
                break
    return chosen


def make_child(a, b, rng, K):
    lo = -(K // 2)
    u = rng.random()
    if u < 0.4:
        x0, x1 = sorted(rng.sample(range(lo, lo + K + 1), 2))
        y0, y1 = sorted(rng.sample(range(lo, lo + K + 1), 2))
        inside = lambda c: x0 <= c[0] < x1 and y0 <= c[1] < y1
    elif u < 0.7:
        t = rng.randint(lo + 1, lo + K - 1)
        inside = lambda c: c[0] < t
    else:
        t = rng.randint(lo + 1, lo + K - 1)
        inside = lambda c: c[1] < t
    child = {c for c in a if inside(c)} | {c for c in b if not inside(c)}
    for _ in range(rng.choice([0, 0, 1, 1, 2, 3])):
        child ^= {(rng.randrange(lo, lo + K), rng.randrange(lo, lo + K))}
    return frozenset(child)


def run_crossover_window(params, checkpoint, ckpt_path, write_json_atomic):
    P = validate(params)
    K = P["K"]
    lo = -(K // 2)

    def score(pat):
        return run_fast(pat, max_steps=P["max_steps"], size=P["grid"]).highway_onset

    if checkpoint:
        rng = rng_from_json(checkpoint["rng"])
        pop = [(unpack(h, K), s) for h, s in checkpoint["pop"]]
        gen, hist, bad = checkpoint["gen"], checkpoint["hist"], checkpoint["bad"]
        evals = checkpoint["evals"]
    else:
        rng = random.Random(P["seed"])
        cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
        seeds = list({frozenset(c for c in cells if rng.random() < 0.5)
                      for _ in range(P["pool"])})
        cands, bad = {}, 0
        for s in seeds:
            v = score(s)
            if v:
                cands[s] = v
            else:
                bad += 1
        pop = select(cands, P["mu"], P["niche"])
        gen, hist, evals = 0, [], len(seeds)
        if len(pop) < 2:
            raise RuntimeError("initial pool produced fewer than 2 valid patterns")

    def save():
        write_json_atomic(ckpt_path, dict(
            gen=gen, hist=hist, bad=bad, evals=evals,
            rng=rng_state_to_json(rng), pop=[[pack(p, K), s] for p, s in pop]))

    while gen < P["gens"]:
        kids = [make_child(*[x[0] for x in rng.sample(pop, 2)], rng, K)
                for _ in range(P["lam"])]
        cands = dict(pop)
        for k in kids:
            s = score(k)
            if s:
                cands[k] = s
            else:
                bad += 1
        evals += len(kids)
        pop = select(cands, P["mu"], P["niche"])
        hist.append(pop[0][1])
        gen += 1
        if gen % P["ckpt_every"] == 0 and gen < P["gens"]:
            save()
    return dict(params=P, evals=evals, non_ok=bad, best=pop[0][1], best_history=hist,
                top=[dict(onset=s, pattern=sorted(p)) for p, s in pop[:10]])

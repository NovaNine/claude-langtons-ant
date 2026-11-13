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
Result: params, evals, non_ok, best, best_history, and top (10 best) as
{onset, pattern_hex}; decode with unpack(pattern_hex, K). (Before entry 023
the top entries carried "pattern" as a coordinate list instead.)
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


def to_mask(pat, K):
    """Pattern (iterable of (x, y)) -> int bitmask; same bits as pack()."""
    lo = -(K // 2)
    n = 0
    for (x, y) in pat:
        n |= 1 << ((y - lo) * K + (x - lo))
    return n


def select(cands, mu, niche, K):
    """Top-mu selection with Hamming niching over {bitmask: onset}.

    Order is (-onset, sorted cell list), exactly as in the original
    frozenset-based version; cell lists are only materialised for ties.
    """
    by_score = {}
    for m, s in cands.items():
        by_score.setdefault(s, []).append(m)
    chosen = []
    for s in sorted(by_score, reverse=True):
        group = by_score[s]
        if len(group) > 1:
            group = sorted(group, key=lambda m: sorted(unpack(format(m, "x"), K)))
        for m in group:
            if not niche or all((m ^ q).bit_count() >= niche for q, _ in chosen):
                chosen.append((m, s))
                if len(chosen) == mu:
                    return chosen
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

    # Patterns are held as int bitmasks (K*K bits) so that memory stays small
    # at large K (the frozenset version peaked at ~2 GB per job at K=200 while
    # building the 1000-pattern pool). Only the mu parents are kept as
    # frozensets for make_child. RNG use is unchanged, so results (and
    # checkpoints) are identical to the frozenset version.
    if checkpoint:
        rng = rng_from_json(checkpoint["rng"])
        pop = [(int(h, 16), s) for h, s in checkpoint["pop"]]
        gen, hist, bad = checkpoint["gen"], checkpoint["hist"], checkpoint["bad"]
        evals = checkpoint["evals"]
    else:
        rng = random.Random(P["seed"])
        cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
        cands, seen, bad = {}, set(), 0
        for _ in range(P["pool"]):
            pat = [c for c in cells if rng.random() < 0.5]
            m = to_mask(pat, K)
            if m in seen:
                continue
            seen.add(m)
            v = score(pat)
            if v:
                cands[m] = v
            else:
                bad += 1
        evals = len(seen)
        del seen
        pop = select(cands, P["mu"], P["niche"], K)
        gen, hist = 0, []
        if len(pop) < 2:
            raise RuntimeError("initial pool produced fewer than 2 valid patterns")

    sets = {}                     # bitmask -> frozenset, for current parents only

    def as_set(m):
        if m not in sets:
            sets[m] = unpack(format(m, "x"), K)
        return sets[m]

    def save():
        write_json_atomic(ckpt_path, dict(
            gen=gen, hist=hist, bad=bad, evals=evals,
            rng=rng_state_to_json(rng), pop=[[format(m, "x"), s] for m, s in pop]))

    while gen < P["gens"]:
        cands = dict(pop)
        for _ in range(P["lam"]):
            a, b = rng.sample(pop, 2)
            k = make_child(as_set(a[0]), as_set(b[0]), rng, K)
            s = score(k)
            if s:
                cands[to_mask(k, K)] = s
            else:
                bad += 1
        evals += P["lam"]
        pop = select(cands, P["mu"], P["niche"], K)
        keep = {m for m, _ in pop}
        sets = {m: v for m, v in sets.items() if m in keep}
        hist.append(pop[0][1])
        gen += 1
        if gen % P["ckpt_every"] == 0 and gen < P["gens"]:
            save()
    return dict(params=P, evals=evals, non_ok=bad, best=pop[0][1], best_history=hist,
                top=[dict(onset=s, pattern_hex=format(m, "x")) for m, s in pop[:10]])

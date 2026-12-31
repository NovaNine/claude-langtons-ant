"""
Job kind "busy_beam": build busy-ant starts one square at a time (Entry 083's staged beam, experiments/139 and 143).

A black square changes nothing until the ant reads it. So a start with k squares is extended by *every* square of the box [-R, R]^2 its ant
first reads at a move t >= from_pct/100 * T, up to T + 104 R (by then the highway has crossed the box). The best `width` starts with k + 1
squares form the next level, together with the given `seeds` of that size. Diversity rule: at most `per` starts of a level may share the same
k squares (for the children of one parent this is "at most `per` children per parent").

Conventions are the busy-ant table's (see compute/busy.py). Scoring: ant.busy_sim.extend, which forks each child off its parent's walk.

With K > 0 the box is instead the K x K window of compute/crossover.py (turned to y north; R is ignored) and n may go up to 80: chains for
our own question, longest delay from any pattern in the window (Entry 084, experiments/145). `patience` levels in a row without a new best end the job.

`place` = [x0, y0] (Entry 088) puts the window's south-west cell there instead of centring the window on the ant; the ant's own cell must stay inside
(-(K-1) <= x0, y0 <= 0). [] (default) is the centred window. Example, K = 200: [-199, -194] is the window of Aether-254's 38-square start.

Params (all validated; JSON only): n (1..9, or 1..80 with K), R (1..200), K (0 = off, else 2..200), patience (1..80), width (1..500), per (1..500), from_pct (0..100), max_steps (1e5..5e7),
grid (4096|8192), seeds (list of up to 500 starts in the box, each with 1..n squares), seed (0..2^31-1), drop_pct (0..90),
place ([] or two ints, needs K).

Repeat runs (Entry 087): with seed = 0 (default) there is no randomness and ties go to the smallest start. With seed > 0 ties are broken at random, and
each scored child is thrown away with probability drop_pct/100 (a fresh draw per start, so a start reached from two parents has one fate). Both
draws are hashes of (seed, start), not a generator's state. Checkpoint after every parent, so a resumed job gives exactly the same result.
"""
import hashlib

from ant.busy_sim import busy_onset, extend

LIMITS = dict(n=(1, 80), R=(1, 200), K=(0, 200), patience=(1, 80), width=(1, 500), per=(1, 500), from_pct=(0, 100), max_steps=(100_000, 50_000_000),
              seed=(0, 2**31 - 1), drop_pct=(0, 90))
KEEP_UNDECIDED = 20


def box(P):
    """(x0, x1, y0, y1), y north."""
    if P.get("place"):
        x0, y0 = P["place"]
        return x0, x0 + P["K"] - 1, y0, y0 + P["K"] - 1
    if P["K"]:
        lo, hi = -(P["K"] // 2), P["K"] - P["K"] // 2 - 1
        return lo, hi, -hi, -lo
    return -P["R"], P["R"], -P["R"], P["R"]


def validate(params):
    p = dict(n=9, R=50, K=0, patience=80, width=12, per=3, from_pct=70, max_steps=20_000_000, grid=4096, seeds=[], seed=0, drop_pct=0, place=[])
    unknown = set(params) - set(p)
    if unknown:
        raise ValueError(f"unknown params: {sorted(unknown)}")
    p.update(params)
    for k, (lo, hi) in LIMITS.items():
        if type(p[k]) is not int or not lo <= p[k] <= hi:
            raise ValueError(f"{k} must be an int in [{lo},{hi}]")
    if p["K"] == 1 or (p["K"] == 0 and p["n"] > 9):
        raise ValueError("K must be 0 or 2..200, and n > 9 needs K")
    if p["drop_pct"] and not p["seed"]:
        raise ValueError("drop_pct needs seed > 0")
    q = p["place"]
    if not isinstance(q, list) or (q and not (p["K"] and len(q) == 2 and all(type(v) is int and 1 - p["K"] <= v <= 0 for v in q))):
        raise ValueError("place must be [] or [x0, y0] with K > 0 and the ant's cell inside the window")
    x0, x1, y0, y1 = box(p)
    if type(p["grid"]) is not int or p["grid"] not in (4096, 8192):
        raise ValueError("grid must be 4096 or 8192")
    if not isinstance(p["seeds"], list) or len(p["seeds"]) > 500:
        raise ValueError("seeds must be a list of at most 500 starts")
    for s in p["seeds"]:
        if (not isinstance(s, list) or not 1 <= len(s) <= p["n"] or not all(
                isinstance(c, list) and len(c) == 2 and
                type(c[0]) is type(c[1]) is int and x0 <= c[0] <= x1 and y0 <= c[1] <= y1 for c in s)):
            raise ValueError("each seed must be 1..n squares [x, y] inside the box")
        if len({tuple(c) for c in s}) != len(s):
            raise ValueError("a seed lists a square twice")
    return p


def norm(squares):
    return tuple(sorted(tuple(c) for c in squares))


def draw(seed, start, what):
    """Uniform number in [0, 1), fixed by (seed, start, what)."""
    return int.from_bytes(hashlib.blake2b(f"{seed}:{what}:{start}".encode(), digest_size=8).digest(), "big") / 2**64


def tie_key(seed):
    """Order among starts with equal T: smallest first, or random with a seed."""
    return (lambda s: (draw(seed, s, "tie"), s)) if seed else (lambda s: s)


def dropped(s, seed, drop_pct):
    return bool(drop_pct) and draw(seed, s, "drop") * 100 < drop_pct


def read_range(T, P):
    return T * P["from_pct"] // 100, T + (52 * P["K"] or 104 * P["R"])


def children(start, t_from, t_to, P):
    """[(T, child)] for every square first read in [t_from, t_to). T as in ant.busy_sim.extend. Squares already in the start are skipped."""
    have = set(start)
    return [(T, norm(start + (c,))) for c, _, T in extend(start, t_from, t_to, box(P), P["max_steps"], P["grid"]) if c not in have]


def select(pool, width, per, seed=0):
    """Best `width` of {start: T}; at most `per` accepted starts share the same all-but-one squares. Ties: see tie_key."""
    tie = tie_key(seed)
    out, used = [], {}
    for s, T in sorted(pool.items(), key=lambda kv: (-kv[1], tie(kv[0]))):
        subs = [s[:i] + s[i + 1:] for i in range(len(s))]
        if all(used.get(u, 0) < per for u in subs):
            out.append((T, s))
            for u in subs:
                used[u] = used.get(u, 0) + 1
            if len(out) == width:
                break
    return out


def run_busy_beam(params, checkpoint, ckpt_path, write_json_atomic):
    P = validate(params)
    known, counts, undecided = {}, dict(evals=0, undecided=0, edge=0), []
    for s in P["seeds"]:
        T, _, _ = busy_onset(norm(s), P["max_steps"], P["grid"])
        if T is not None:
            known[norm(s)] = T
    level, done, pool = 0, 0, {}
    tie = tie_key(P["seed"])
    beam = [(busy_onset((), P["max_steps"], P["grid"])[0], ())]
    levels = []
    if checkpoint:
        level, done, levels = checkpoint["level"], checkpoint["done"], checkpoint["levels"]
        beam = [(T, norm(s)) for T, s in checkpoint["beam"]]
        pool = {norm(s): T for T, s in checkpoint["pool"]}
        counts.update(checkpoint["counts"])
        undecided = checkpoint["undecided"]

    def stale():
        """Levels since the last new best."""
        b = [l["best"] for l in levels]
        return len(b) - 1 - b.index(max(b)) if b else 0

    while level < P["n"] and stale() < P["patience"]:
        while done < len(beam):
            T0, s0 = beam[done]
            kids = children(s0, *read_range(T0, P), P)
            counts["evals"] += len(kids)
            for T, s in kids:
                if T == -1:
                    counts["edge"] += 1
                elif T is None:
                    counts["undecided"] += 1
                    if len(undecided) < KEEP_UNDECIDED:
                        undecided.append([list(c) for c in s])
            good = sorted((k for k in kids if k[0] is not None and k[0] >= 0 and not dropped(k[1], P["seed"], P["drop_pct"])), key=lambda k: (-k[0], tie(k[1])))
            pool.update((s, T) for T, s in good[:3 * P["per"]])   # more than `per`: some may be duplicates of other parents' children
            done += 1
            write_json_atomic(ckpt_path, dict(level=level, done=done, levels=levels, beam=beam, pool=[(T, s) for s, T in pool.items()],
                                              counts=counts, undecided=undecided))
        level += 1
        pool.update((s, T) for s, T in known.items() if len(s) == level)
        if not pool:
            break
        beam, done, pool = select(pool, P["width"], P["per"], P["seed"]), 0, {}
        levels.append(dict(n=level, best=beam[0][0], worst=beam[-1][0], width=len(beam), evals_total=counts["evals"],
                           top=[dict(T=T, black=[list(c) for c in s], line=f"{level}: " + " ".join(f"{x},{y}" for x, y in s)) for T, s in beam[:10]]))
    return dict(params=P, **counts, best=max((l["best"] for l in levels), default=None), levels=levels, undecided_examples=undecided)

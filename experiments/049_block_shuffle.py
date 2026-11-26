"""
Experiment 049: the correlation length of records' barren debris colours
(Phase 2, mechanism; Entry 041's next step, part 1).

Entry 041 (experiment 047): with the visited mask of the r = 64 disc kept exactly
and the colours of visited cells redrawn iid, a record's disc nucleates 3-12x more
often (0.07-0.13 vs 0.01-0.02 within 2000 steps, clean-open samples), while its
short-range texture (black share, nearest-neighbour correlation, 2x2 histogram) is
almost iid. So the barren structure is a colour arrangement on some scale between
a few and ~32 cells. This experiment measures that scale.

At 047's clean-open samples (039's sample times, same 97 cases; clean & open per 039),
the r = 64 disc around the ant (rotated so the ant faces up, ant at the origin) is
tiled in b x b blocks aligned to the ant (block index floor(x / b), floor(y / b)),
b = 2, 4, 8, 16. Blocks are grouped into classes by their *mask shape* (the set of
visited offsets inside the block; blocks fully inside the visited mask form one
class). Within each class of >= 2 blocks the colour contents of the visited cells
are permuted at random (each block's internal arrangement kept, its placement
destroyed; the visited mask is unchanged). Visited cells in singleton classes are
recoloured iid at their own black share (as in 047's `recol`); never-visited cells
(untouched initial pattern) keep their colour. The share of visited cells in moved
classes ("cover") is reported: records' masks are compact enough that it is ~1.0 /
0.9 / 0.65 / 0.35 at b = 2 / 4 / 8 / 16 for mid-run samples (less early on, and less
for random patterns, whose visited ground is smaller and lacier).

  b -> 1 would be 047's `recol` (iid).

A control at each b, `blkrot`: the same, but each moved *full* block is also turned
by a random multiple of 90 degrees (keeps its composition and internal arrangement up
to rotation, destroys its orientation relative to the ant's frame); partial-shape
classes are permuted unrotated, since rotating them would change the mask.

Random draws: random.Random(f"049:{label}:{t}:{cond}"). Outcome as in 039/047: does a
>= 3-period 104-periodic run start within H = 500 / 1000 / 2000 steps (030's detector),
plus the eventual highway onset (cap 2M). `exact` and `recol` are read from 047.

Also a direct statistic, per sample: colour covariance inside the visited mask at lags
l = 1, 2, 3, 4, 6, 8, 12, 16, 24, 32 along the ant's heading (y) and across it (x),
normalised: (P(both black) - p^2) / (p (1 - p)), over pairs of visited cells.

The b at which records' fertility returns to the exact (barren) rate is the scale of
the structure; if no b does, it is longer than 16 or not block-local.

    python3 experiments/049_block_shuffle.py
Writes results/049_block_shuffle.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import local_mask_snapshots, run_fast


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


e032 = _load("e032", "032_nucleation_environment.py")
e047 = _load("e047", "047_recolour_transplant.py")

KS = e032.KS
R = 64
BS = (2, 4, 8, 16)
CONDS = tuple(f"blk{b}" for b in BS) + tuple(f"blkrot{b}" for b in BS)
LAGS = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32)
HS = e047.HS
ONSET_CAP = 2_000_000
OUT = ROOT / "results/049_block_shuffle.json"


def _rot(dx, dy, k, b):
    """Rotate offset (dx, dy) inside a b x b block by k quarter turns (block maps to itself)."""
    for _ in range(k):
        dx, dy = b - 1 - dy, dx
    return dx, dy


def block_shuffle(black, mask, b, rng, rotate=False):
    """Permute the colour contents of b x b blocks among blocks with the same visited
    shape (see module docstring); recolour visited cells of singleton shapes iid at
    their black share; keep never-visited black cells. Returns (new black cells,
    share of visited cells in moved classes)."""
    M = set(mask)
    B = set(black)
    blocks = {}
    for (x, y) in M:
        blocks.setdefault((x // b, y // b), []).append((x, y))
    classes = {}
    for k in sorted(blocks):
        shape = frozenset((x - k[0] * b, y - k[1] * b) for (x, y) in blocks[k])
        classes.setdefault(shape, []).append(k)
    out = [c for c in black if c not in M]
    rest = []
    moved = 0
    for shape in sorted(classes, key=lambda f: sorted(f)):
        ks = classes[shape]
        if len(ks) < 2:
            rest += blocks[ks[0]]
            continue
        moved += len(shape) * len(ks)
        contents = [[(x - kx * b, y - ky * b) for (x, y) in blocks[(kx, ky)] if (x, y) in B] for (kx, ky) in ks]
        order = list(range(len(ks)))
        rng.shuffle(order)
        full = len(shape) == b * b
        for (kx, ky), j in zip(ks, order):
            k = rng.randrange(4) if rotate and full else 0
            for (dx, dy) in contents[j]:
                dx, dy = _rot(dx, dy, k, b)
                out.append((kx * b + dx, ky * b + dy))
    nb_rest = sum(c in B for c in rest)
    p = nb_rest / len(rest) if rest else 0.0
    out += [c for c in sorted(rest) if rng.random() < p]
    return out, moved / len(M)


def lag_cov(black, mask):
    M = set(mask)
    B = set(c for c in black if c in M)
    p = len(B) / len(M)
    if p in (0.0, 1.0):
        return None
    res = {}
    for axis, (ux, uy) in (("along", (0, 1)), ("across", (1, 0))):
        row = {}
        for l in LAGS:
            n = bb = 0
            for (x, y) in M:
                nb = (x + ux * l, y + uy * l)
                if nb in M:
                    n += 1
                    bb += (x, y) in B and nb in B
            row[l] = round((bb / n - p * p) / (p * (1 - p)), 4) if n else None
        res[axis] = row
    return res


def analyse(args):
    label, K, pat, samples047 = args
    times = sorted(samples047)
    snaps = local_mask_snapshots(pat, times, R)
    out = []
    for t in times:
        _, _, d, black, mask = snaps[t]
        s47 = samples047[t]
        rec = dict(t=t, exact_first=s47["tr"]["exact"]["first"], recol_first=s47["tr"]["recol"]["first"],
                   lagcov=lag_cov(black, mask), tr={})
        for cond in CONDS:
            rot = cond.startswith("blkrot")
            b = int(cond[6:] if rot else cond[3:])
            cells, cover = block_shuffle(black, mask, b, random.Random(f"049:{label}:{t}:{cond}"), rotate=rot)
            res = run_fast(cells, ONSET_CAP)
            rec["tr"][cond] = dict(first=e047.first_nuc(cells, K), onset=res.highway_onset, left=res.left_grid,
                                   cover=round(cover, 4), n_black=len(cells))
        out.append(rec)
    return dict(label=label, K=K, samples=out)


def rate(v, H):
    return round(sum(x is not None and x <= H for x in v) / len(v), 4) if v else None


def pool(g):
    S = [s for c in g for s in c["samples"]]
    d = dict(n=len(S), exact={H: rate([s["exact_first"] for s in S], H) for H in HS},
             recol={H: rate([s["recol_first"] for s in S], H) for H in HS})
    for cond in CONDS:
        T_ = [s["tr"][cond] for s in S]
        ons = sorted(x["onset"] if x["onset"] is not None else 10 ** 9 for x in T_)
        d[cond] = dict(nuc={H: rate([x["first"] for x in T_], H) for H in HS},
                       cover_median=st.median(x["cover"] for x in T_),
                       onset_median=ons[len(ons) // 2],
                       unresolved_or_left=sum(x["onset"] is None or x["left"] for x in T_))
    lc = [s["lagcov"] for s in S if s["lagcov"]]
    d["lagcov_median"] = {ax: {l: round(st.median(x[ax][l] for x in lc if x[ax][l] is not None), 4) for l in LAGS}
                          for ax in ("along", "across")}
    # per-case clean-open rates at H = 2000, for case-level comparisons
    d["per_case"] = {c["label"]: dict(n=len(c["samples"]),
                                      exact=rate([s["exact_first"] for s in c["samples"]], 2000),
                                      recol=rate([s["recol_first"] for s in c["samples"]], 2000),
                                      **{cond: rate([s["tr"][cond]["first"] for s in c["samples"]], 2000) for cond in CONDS})
                     for c in g if c["samples"]}
    return d


def main():
    r047 = json.load(open(ROOT / "results/047_recolour_transplant.json"))["cases"]
    s47 = {c["label"]: {s["t"]: s for s in c["samples"] if s["clean"] and s["open"]} for c in r047}
    tasks = [(label, K, pat, s47[label]) for label, K, pat in e032.cases()]
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -len(t[3])), chunksize=1)
    pooled = {}
    for kind in ("record", "random", "empty"):
        for K in KS:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            if g:
                pooled[f"{kind}_K{K}"] = d = pool(g)
                print(kind, K, "n", d["n"], "exact", d["exact"][2000], "recol", d["recol"][2000],
                      {c: (d[c]["nuc"][2000], d[c]["cover_median"]) for c in CONDS})
                print("   lagcov along", d["lagcov_median"]["along"])
                print("   lagcov across", d["lagcov_median"]["across"])
    json.dump(dict(params=dict(R=R, BS=BS, CONDS=CONDS, LAGS=LAGS, HS=HS, ONSET_CAP=ONSET_CAP,
                               samples="047 clean-open samples"),
                   pooled=pooled, cases=out), open(OUT, "w"))


if __name__ == "__main__":
    main()

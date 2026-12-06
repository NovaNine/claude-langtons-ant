"""
Experiment 077: how heritable is the delay inside the optimiser, by K?
(Phase 2, mechanism; Entry 054's next step (1), "a cheaper first look is heritability by K".)

Entry 054 found that small windows do not give the optimiser fewer distinct tickets; instead a
record's mutants leave its orbit almost at once and, at K = 10-20, die 3-4x faster than the
parent cloud's rate. That was measured on mutants of *final records*. Here we measure what
selection actually works with: the parent-offspring relation among the optimiser's *own*
children (two-parent crossover + 0-3 flips, `compute.crossover.make_child`).

Replays the first G generations of one archived standard job per K (mu 40, lam 400, niche 5,
3000 gens, first seed `*-s01`) with the job's own seed and functions, scoring through a
bitmask cache (exact: the cache does not touch the RNG; checked against the archived
history_every10, as in 075). For every child drawn in two windows (gens 1-50 "early" and
101-G "late") records: both parents' onsets, the child's onset, the child's Hamming distance
to each parent, and whether it is new / a copy of a parent.

Per K and window (children that copy a parent are excluded; each distinct child mask counted
once, at its first draw):
  - parent-offspring regression slope b of log(child) on log(mid-parent) = mean of the two
    parents' log onsets, and correlation r. In quantitative genetics b estimates narrow-sense
    heritability h^2; truncation selection of parents does not bias the slope.
  - the same, stratified by d = Hamming distance to the nearer parent: "near" (d <= 3, a
    mutant-like child) vs "far" (d > 3, a real mosaic).
  - share of children beating the better parent; median child / better-parent ratio.
  - block bootstrap over generations (blocks of 10 gens) for 90% CIs, seed Random(7701).

    python3 experiments/077_heritability.py
Writes results/077_heritability.json. Deterministic.
"""
import glob, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import make_child, select, to_mask, unpack, validate

JOBS = ("cw17-7-K10-s01", "cw17-6-K20-s01", "cw17-4-K40-s01", "cw17-3-K60-s01",
        "cw17-1-K100-s01", "cw17-0-K150-s01", "cw18-0-K200-s01")
G = 200
EARLY = (1, 50)
LATE = (101, G)
OUT = ROOT / "results/077_heritability.json"


def archived():
    arch = {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            if e.get("job_id") in JOBS:
                arch[e["job_id"]] = e
    return arch


def replay(args):
    """Exact replay of a crossover_window job for G generations, logging every child in the windows."""
    job_id, params, hist10 = args
    P = validate(params)
    K = P["K"]
    lo = -(K // 2)
    cache = {}

    def score(pat, m):
        if m not in cache:
            cache[m] = run_fast(pat, max_steps=P["max_steps"], size=P["grid"]).highway_onset
        return cache[m]

    rng = random.Random(P["seed"])
    cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
    cands, seen = {}, set()
    for _ in range(P["pool"]):
        pat = [c for c in cells if rng.random() < 0.5]
        m = to_mask(pat, K)
        if m in seen:
            continue
        seen.add(m)
        v = score(pat, m)
        if v:
            cands[m] = v
    pop = select(cands, P["mu"], P["niche"], K)
    sets, hist, log = {}, [], []
    logged = set()
    for gen in range(1, G + 1):
        cands = dict(pop)
        parents = {m for m, _ in pop}
        on = EARLY[0] <= gen <= EARLY[1] or LATE[0] <= gen <= LATE[1]
        for _ in range(P["lam"]):
            a, b = rng.sample(pop, 2)
            for m in (a[0], b[0]):
                if m not in sets:
                    sets[m] = unpack(format(m, "x"), K)
            k = make_child(sets[a[0]], sets[b[0]], rng, K)
            m = to_mask(k, K)
            s = score(k, m)
            if on and m not in parents and m not in logged:
                logged.add(m)
                log.append((gen, a[1], b[1], s, (m ^ a[0]).bit_count(), (m ^ b[0]).bit_count()))
            if s:
                cands[m] = s
        pop = select(cands, P["mu"], P["niche"], K)
        keep = {m for m, _ in pop}
        sets = {m: v for m, v in sets.items() if m in keep}
        hist.append(pop[0][1])
    check = hist[9::10] == hist10[:len(hist[9::10])]
    return dict(job_id=job_id, K=K, G=G, log=log, best=hist[-1], history_matches_archive=check)


def ols(xs, ys):
    n = len(xs)
    if n < 3:
        return float("nan"), float("nan")
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx == 0 or syy == 0:
        return float("nan"), float("nan")
    return sxy / sxx, sxy / math.sqrt(sxx * syy)


def stats(rows):
    """rows: (gen, sa, sb, s, da, db) with s > 0 (children with onset 0 have no log)."""
    rows = [r for r in rows if r[1] > 0 and r[2] > 0 and r[3] > 0]
    if len(rows) < 3:
        return None
    mid = [(math.log(r[1]) + math.log(r[2])) / 2 for r in rows]
    ch = [math.log(r[3]) for r in rows]
    b, rr = ols(mid, ch)
    best = [max(r[1], r[2]) for r in rows]
    return dict(n=len(rows), slope=b, r=rr,
                sd_mid=st.pstdev(mid), sd_child=st.pstdev(ch),
                beat_better=sum(r[3] > bb for r, bb in zip(rows, best)) / len(rows),
                median_child_over_better=st.median(r[3] / bb for r, bb in zip(rows, best)),
                median_child_over_mid=st.median(math.exp(c - m) for c, m in zip(ch, mid)))


def boot(rows, key, rng, B=400):
    gens = sorted({r[0] for r in rows})
    blocks = {}
    for r in rows:
        blocks.setdefault((r[0] - gens[0]) // 10, []).append(r)
    bl = list(blocks.values())
    vals = []
    for _ in range(B):
        samp = [r for _ in bl for r in rng.choice(bl)]
        s = stats(samp)
        if s and math.isfinite(s[key]):
            vals.append(s[key])
    vals.sort()
    if not vals:
        return None
    return [vals[int(0.05 * len(vals))], vals[int(0.95 * len(vals)) - 1]]


def summarise(r, rng):
    out = dict(job_id=r["job_id"], K=r["K"], best_at_G=r["best"], history_matches_archive=r["history_matches_archive"])
    for name, (a, b) in (("early", EARLY), ("late", LATE)):
        rows = [x for x in r["log"] if a <= x[0] <= b]
        w = dict(children=len(rows), zero_onset_share=sum(x[3] == 0 for x in rows) / max(1, len(rows)),
                 near_share=sum(min(x[4], x[5]) <= 3 for x in rows) / max(1, len(rows)),
                 median_parent_distance=st.median(x[4] + x[5] for x in rows) / 2 / r["K"] ** 2 if rows else None)
        for sub, cond in (("all", lambda x: True), ("near", lambda x: min(x[4], x[5]) <= 3), ("far", lambda x: min(x[4], x[5]) > 3)):
            sr = [x for x in rows if cond(x)]
            s = stats(sr)
            if s:
                s["slope_ci90"] = boot(sr, "slope", rng)
                s["r_ci90"] = boot(sr, "r", rng)
            w[sub] = s
        out[name] = w
    return out


def main():
    arch = archived()
    args = [(j, arch[j]["params"], arch[j]["history_every10"]) for j in JOBS]
    args.sort(key=lambda a: -a[1]["K"])      # longest first
    with Pool(4) as pool:
        res = pool.map(replay, args, chunksize=1)
    res.sort(key=lambda r: r["K"])
    rng = random.Random(7701)
    summ = [summarise(r, rng) for r in res]
    for s in summ:
        print(json.dumps(s))
    json.dump(dict(params=dict(JOBS=JOBS, G=G, EARLY=EARLY, LATE=LATE, boot_seed=7701), summary=summ,
                   raw={r["job_id"]: r["log"] for r in res}), open(OUT, "w"))


if __name__ == "__main__":
    main()

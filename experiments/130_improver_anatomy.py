"""
Experiment 130: how does the optimiser keep improving patterns that no single flip improves? (Entry 078, next step 2)

127 found no (K <= 60) or almost no (K = 100) improving single flip in finished records. Here the optimiser's own late children are
taken apart. Source "late": the 200-member populations of the 12 mu-200 jobs running on the workers (their queue checkpoints of
2026-12-26, generations 420-2110, K = 100-200; `snapshot` stores them compactly in results/130_populations.json). From each, children by
compute.crossover.make_child on random member pairs, exactly as the job would draw them. Source "early": the improvers of 121's replays
(mu 40, first 400 generations, K = 40 and 60; up to 150 per job from generations <= 100 and 150 from later ones).

(A) anatomy of every improver (child whose onset O beats both parents; bar = the better parent's onset):
    p = the parent it follows longer (the ant meets the first cell differing from p later); R = the cells differing from p that the child's
    ant reaches before O (the others cannot matter; checked: p with only R flipped has onset O). Each cell of R is a random *flip* or
    comes from the *other* parent. Which single cells of R, alone on p, beat the bar? Then R is pruned (random order, chunks then
    single cells, a removal is kept if the bar is still beaten) to a set from which no cell can be dropped: its size is `kmin`.
(B) fixed parents (the 12 jobs' current bests, and 127's archived mu-40 records at K = 40, 60, 100): flip k = 1, 2 or 4 cells, the first c1 from
    the cells reached at 0.3-0.6 / 0.6-0.9 T, the others from cells reached between c1 and T. c1 is reached first, so all k share the
    same inherited stretch; a pair whose second cell is not reached before the run ends just repeats the single's onset ("distinct" =
    onset differs from that of c1 alone).

    python3 experiments/130_improver_anatomy.py snapshot CHECKPOINT_DIR
    python3 experiments/130_improver_anatomy.py late | early | fixed | summary
Outputs results/130_{late,early,fixed}.json and results/130_improver_anatomy.json. Seeds: Random("130:<part>:<job or parent>[:chunk]");
bootstrap Random(130). Deterministic. No child is counted if unresolved at 8M steps (reported).
"""
import glob, importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, Tracer
from compute.crossover import make_child, to_mask, unpack

_spec = importlib.util.spec_from_file_location("e126", ROOT / "experiments/126_late_cell_mutation.py")
e126 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e126)
RES = ROOT / "results"
POPS = RES / "130_populations.json"
N_CHUNK, CAP = 500, 60
CHUNKS = lambda K: 12 if K == 100 else 1                  # late: draws per population = CHUNKS * N_CHUNK (a pilot found 0 improvers in 529 children at K = 200)
BINS = ((.3, .6), (.6, .9))
N_FIXED = {1: 80, 2: 200, 4: 200}                         # per parent and bin


def bits(m):
    out = []
    while m:
        b = m & -m
        out.append(b.bit_length() - 1)
        m ^= b
    return out


def flip(m, cells):
    for c in cells:
        m ^= 1 << c
    return m


def onset(m, K):
    """Onset, or None if unresolved."""
    return run_fast(unpack(format(m, "x"), K), max_steps=8_000_000, size=4096).highway_onset


def arrivals(m, K, T):
    return e126.first_arrivals(unpack(format(m, "x"), K), K, T)


def snapshot(d):
    out = {}
    for f in sorted(glob.glob(d + "/*.json")):
        c = json.load(open(f))
        ms = [int(h, 16) for h, _ in c["pop"]]
        job = pathlib.Path(f).stem
        out[job] = dict(K=int(job.split("-K")[1].split("-")[0]), gen=c["gen"], best=format(ms[0], "x"), onsets=[s for _, s in c["pop"]],
                        diff=[bits(ms[0] ^ m) for m in ms])
    json.dump(out, open(POPS, "w"))


def population(d):
    b = int(d["best"], 16)
    return [(flip(b, x), s) for x, s in zip(d["diff"], d["onsets"])]


def anatomy(c, O, par, K, rng):
    """par = [(mask, onset), (mask, onset)] of the two parents; c beats both."""
    bar = max(s for _, s in par)
    fa = arrivals(c, K, O)
    tau = [min((fa.get(i, O) for i in bits(c ^ m)), default=O) for m, _ in par]
    i = tau.index(max(tau))
    (p, Tp), (q, _) = par[i], par[1 - i]
    D = bits(c ^ p)
    R = [x for x in D if x in fa]
    same = onset(flip(p, R), K) == O
    beats = lambda S: (onset(flip(p, S), K) or 0) > bar
    test = R if len(R) <= CAP else rng.sample(R, CAP)
    singles = [x for x in test if beats([x])]
    S = rng.sample(R, len(R))
    size = max(1, len(S) // 2)
    while True:                                           # chunked pruning, ends when a full pass at size 1 removes nothing
        removed, j = False, 0
        while j < len(S):
            rest = S[:j] + S[j + size:]
            if rest and beats(rest):
                S, removed = rest, True
            else:
                j += size
        if size > 1:
            size //= 2
        elif not removed:
            break
    other = lambda x: (p ^ q) >> x & 1
    return dict(K=K, O=O, bar=bar, Tp=Tp, tau=tau[i], n_diff=len(D), n_reached=len(R), other=sum(map(other, R)), arr=sorted(fa[x] for x in R), identity=same,
                tested=len(test), singles=len(singles), kmin=len(S), kmin_other=sum(map(other, S)), kmin_O=onset(flip(p, S), K), kmin_first=min(fa[x] for x in S))


def late(task):
    job, d, ch = task
    K, pop, rng = d["K"], population(d), random.Random(f"130:late:{job}:{ch}")
    seen, rows, un, tau_all = {m for m, _ in pop}, [], 0, []
    for _ in range(N_CHUNK):
        a, b = rng.sample(pop, 2)
        c = to_mask(make_child(e126.cells_of(a[0], K), e126.cells_of(b[0], K), rng, K), K)
        if c in seen:
            continue
        seen.add(c)
        O = onset(c, K)
        un += O is None
        if O and O > max(a[1], b[1]):
            rows.append(dict(anatomy(c, O, [a, b], K, rng), new_best=O > pop[0][1], enters=O > pop[-1][1]))
    return dict(job=job, gen=d["gen"], T=pop[0][1], n=len(seen) - len(pop), unresolved=un, rows=rows)


def early(task):
    job, K, r = task
    par = [(int(r["a"], 16), r["Oa"]), (int(r["b"], 16), r["Ob"])]
    return dict(anatomy(int(r["m"], 16), r["O"], par, K, random.Random(f"130:early:{job}:{r['m']}")), job=job, gen=r["gen"])


def fixed(task):
    group, label, K, T, h = task
    m, rng = int(h, 16), random.Random("130:fixed:" + label)
    fa = arrivals(m, K, T)
    single, rows = {}, []

    def one(c):
        if c not in single:
            single[c] = onset(flip(m, [c]), K)
        return single[c]
    for b, (lo, hi) in enumerate(BINS):
        cells = sorted(c for c, t in fa.items() if lo * T <= t < hi * T)
        for k, n in N_FIXED.items():
            if k == 1:
                draws = [[c] for c in rng.sample(cells, min(n, len(cells)))]
            else:
                draws = []
                for _ in range(n if cells else 0):
                    c = rng.choice(cells)
                    later = sorted(x for x, t in fa.items() if t > fa[c])
                    if len(later) >= k - 1:
                        draws.append([c] + sorted(rng.sample(later, k - 1)))
                draws = [list(x) for x in sorted(set(map(tuple, draws)))]
            for S in draws:
                rows.append((b, k, fa[S[0]], onset(flip(m, S), K), one(S[0])))
    n = [sum(lo * T <= t < hi * T for t in fa.values()) for lo, hi in BINS]
    return dict(group=group, label=label, K=K, T=T, cells=n, later=sum(t >= .3 * T for t in fa.values()), rows=rows)


def fixed_parents():
    out, seen = [], {}
    for f in sorted(glob.glob(str(RES / "*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            p = e["params"]
            if p["K"] in (40, 60, 100) and p["gens"] == 3000 and (p.get("mu", 40), p.get("lam", 400), p.get("niche", 5)) == (40, 400, 5) and e.get("best_pattern_hex"):
                seen[e["job_id"]] = (p["K"], e["best"], e["best_pattern_hex"])
    for K in (40, 60, 100):
        out += [("record", j, *v) for j, v in sorted(seen.items()) if v[0] == K][:16]       # 127's records
    return out + [("running", j, d["K"], d["onsets"][0], d["best"]) for j, d in json.load(open(POPS)).items()]


def run(part):
    if part == "late":
        tasks, f = [(j, d, c) for j, d in json.load(open(POPS)).items() for c in range(CHUNKS(d["K"]))], late
    elif part == "early":
        tasks = []
        for g in sorted((RES / "121_parts").glob("*.json")):
            d = json.load(open(g))
            assert d["history_matches_archive"]
            if d["K"] in (40, 60):
                W = [r for r in d["rows"] if r["win"]]
                for w in ([r for r in W if r["gen"] <= 100], [r for r in W if r["gen"] > 100]):          # up to 150 per job and stage
                    tasks += [(d["job"], d["K"], r) for r in random.Random("130:early:" + d["job"]).sample(w, min(150, len(w)))]
        f = early
    else:
        tasks, f = sorted(fixed_parents(), key=lambda p: -p[3]), fixed
    run_fast([]), Tracer()
    out = []
    with Pool(4) as pool:
        for r in pool.imap(f, tasks, chunksize=1):
            out.append(r)
            if len(out) % max(1, len(tasks) // 10) == 0:
                print(part, len(out), "/", len(tasks), flush=True)
    json.dump(out, open(RES / f"130_{part}.json", "w"))


def quart(v):
    v = sorted(v)
    return [v[int(q * (len(v) - 1))] for q in (.25, .5, .75)]


def shortfall(D, rng):
    """Added after the first reading: improvements by flips at 0.6-0.9 T against three predictions made from the same parent's flips at
    0.3-0.6 T only. Distinct outcomes (cell time, onset) count once. `age`: share of the earlier flips' lives longer than T - f;
    `constant`: one rate per parent, exp(-(T - f) / mean life); `time`: rates by tenth of the run, exp(-sum h(t) dt), h pooled over the group's
    parents. Also the launch rate itself, per T, by tenth of the run. CI: ratio observed / predicted, bootstrap over parents."""
    out = {}
    for g, K in sorted({(d["group"], d["K"]) for d in D}):
        rows, ev, ex = [], [0] * 7, [0.] * 7
        for d in (d for d in D if (d["group"], d["K"]) == (g, K)):
            T = d["T"]
            A, B = (sorted({(r[2], r[3]) for r in d["rows"] if r[0] == b and r[3]}) for b in (0, 1))
            for f, O in A:
                for i in range(7):
                    lo, hi = (.3 + .1 * i) * T, (.4 + .1 * i) * T
                    ex[i] += max(0, min(hi, O) - max(lo, f)) / T
                    ev[i] += lo <= O < hi
            rows.append((T, sorted(O - f for f, O in A), B))
        h, S = [a / b if b else 0 for a, b in zip(ev, ex)], []
        for T, life, B in rows:
            mean = st.mean(life)
            S.append((len(B), sum(O > T for _, O in B), sum(sum(x > T - f for x in life) / len(life) for f, _ in B), sum(math.exp(-(T - f) / mean) for f, _ in B),
                      sum(math.exp(-sum(h[i] * max(0, .4 + .1 * i - max(.3 + .1 * i, f / T)) for i in range(7))) for f, _ in B)))
        tot = [sum(x[i] for x in S) for i in range(5)]
        t = out[f"{g} K={K}"] = dict(parents=len(S), distinct_children=tot[0], improved=tot[1], expected=dict(age=tot[2], constant=tot[3], time=tot[4]), rate_per_T=h, launches=ev, ratio_ci90={})
        for i, k in ((2, "age"), (3, "constant"), (4, "time")):
            bs = sorted(sum(x[1] for x in q) / max(1e-9, sum(x[i] for x in q)) for q in (rng.choices(S, k=len(S)) for _ in range(2000)))
            t["ratio_ci90"][k] = [bs[100], bs[1899]]
        print("shortfall", g, K, tot[0], "improved", tot[1], {k: round(v, 1) for k, v in t["expected"].items()}, {k: [round(x, 2) for x in v] for k, v in t["ratio_ci90"].items()}, "rate/T", [round(x, 1) for x in h], ev)
    return out


def summary():
    rng, out = random.Random(130), dict(anatomy={}, sampling={}, fixed={})
    L, E = json.load(open(RES / "130_late.json")), json.load(open(RES / "130_early.json"))
    for j in sorted({d["job"] for d in L}):
        D = [d for d in L if d["job"] == j]
        r = out["sampling"][j] = dict(gen=D[0]["gen"], T=D[0]["T"], children=sum(d["n"] for d in D), improvers=sum(len(d["rows"]) for d in D),
                                      enter=sum(x["enters"] for d in D for x in d["rows"]), new_best=sum(x["new_best"] for d in D for x in d["rows"]), unresolved=sum(d["unresolved"] for d in D))
        print(j, r)
    groups = {}
    for r in E:
        groups.setdefault(f"early K={r['K']} gen <= 100" if r["gen"] <= 100 else f"early K={r['K']} gen > 100", []).append(r)
    for d in L:
        for r in d["rows"]:
            groups.setdefault(f"late {d['job']}", []).append(r)
    for g, R in sorted(groups.items()):
        n = len(R)
        t = out["anatomy"][g] = dict(
            improvers=n, identity=sum(r["identity"] for r in R), bar=quart([r["bar"] for r in R]), gain=quart([round(r["O"] / r["bar"], 3) for r in R]), differ=quart([r["n_diff"] for r in R]),
            reached=quart([r["n_reached"] for r in R]), tau=quart([round(r["tau"] / r["Tp"], 3) for r in R]), share_other=sum(r["other"] for r in R) / sum(r["n_reached"] for r in R),
            any_single=sum(r["singles"] > 0 for r in R), all_tested=sum(r["tested"] == r["n_reached"] for r in R), one_reached=sum(r["n_reached"] == 1 for r in R),
            multi_no_single=sum(r["n_reached"] > 1 and r["singles"] == 0 and r["tested"] == r["n_reached"] for r in R),
            kmin={k: sum(min(r["kmin"], 4) == k for r in R) for k in (1, 2, 3, 4)}, kmin_from_other=sum(r["kmin_other"] == r["kmin"] for r in R),
            kmin_mixed=sum(0 < r["kmin_other"] < r["kmin"] for r in R), kmin_flips=sum(r["kmin_other"] == 0 for r in R), kmin_same_onset=sum(r["kmin_O"] == r["O"] for r in R),
            single_rate=sum(r["singles"] for r in R) / sum(r["tested"] for r in R))
        print(g, t)
    D = json.load(open(RES / "130_fixed.json"))
    print("fixed: unresolved", sum(r[3] is None for d in D for r in d["rows"]))
    for g, K in sorted({(d["group"], d["K"]) for d in D}):
        G = [d for d in D if (d["group"], d["K"]) == (g, K)]
        print(g, K, "parents", len(G), "T", st.median(d["T"] for d in G), "cells reached at .3-.6 / .6-.9 T", [st.mean(d["cells"][b] for d in G) for b in (0, 1)])
        for b, (lo, hi) in enumerate(BINS):
            cell = {}
            for d in G:                                   # h = the parent's own launch rate after parting, all k and both bins
                Z = [r for r in d["rows"] if r[3]]
                d["h"] = sum(O <= d["T"] for _, _, _, O, _ in Z) / max(1, sum(max(0, min(O, d["T"]) - f) for _, _, f, O, _ in Z))
            for k in N_FIXED:
                c = [[(r[3] > d["T"], r[3] != r[4], math.exp(-d["h"] * (d["T"] - r[2])), r[3] != r[4] and r[3] > d["T"]) for r in d["rows"] if r[0] == b and r[1] == k and r[3]] for d in G]
                f = lambda q, i: sum(x[i] for z in q for x in z) / max(1, sum(map(len, q)))
                bs = sorted(f(rng.choices(c, k=len(c)), 0) for _ in range(2000))
                n = sum(map(len, c))
                cell[k] = dict(children=n, improved=sum(x[0] for z in c for x in z), rate=f(c, 0), ci90=[bs[100], bs[1899]], lottery=f(c, 2), distinct=f(c, 1), improved_distinct=sum(x[3] for z in c for x in z),
                               parents_with_improver=sum(any(x[0] for x in z) for z in c))
                print("   ", (lo, hi), "k", k, {a: (round(v, 5) if isinstance(v, float) else v) for a, v in cell[k].items()})
            out["fixed"][f"{g} K={K} {lo}-{hi}"] = cell
    out["shortfall"] = shortfall(D, rng)
    json.dump(out, open(RES / "130_improver_anatomy.json", "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "snapshot":
        snapshot(sys.argv[2])
    elif sys.argv[1] == "summary":
        summary()
    else:
        run(sys.argv[1])

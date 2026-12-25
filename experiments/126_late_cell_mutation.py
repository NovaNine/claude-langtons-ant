"""
Experiment 126: does mutating only the cells the ant reaches *late* speed up the search? (Entry 074, next step 1)

Entry 074: a child inherits its parent's run up to the step at which the ant first stands on a changed cell, and
children that part late beat their parents ~100x more often than early-parting ones. If late cells *cause* that
advantage, an optimiser that aims its flips at them should gain at K >= 40 and not at K = 20, where the ant has used
up nearly every cell within the first ~0.5% of a run.

Search: the standard optimiser (mu 40, lam 400, niche 5, pool 1000; compute.crossover's select and make_child), except
that each child is, with probability 1/2, a *mutant* of one uniformly drawn parent with 1-3 distinct cells flipped:
  U - cells uniform over the window;
  L - cells uniform over the parent's late cells: first arrival at f with LATE * T <= f < T (T = the parent's onset);
      if fewer than MIN_LATE qualify, the MIN_LATE latest-reached cells before T.
U and L differ only in where the flips go, and seed s starts both from the same random pool. The archived standard jobs
(all children by make_child, mu 40) are the outside reference at equal evaluations. Late children live longer, so an
evaluation costs more ant steps in L; both budgets are reported.

    python3 experiments/126_late_cell_mutation.py run K GENS SEEDS     # one Pool task per (arm, seed)
    python3 experiments/126_late_cell_mutation.py summary
Per-run output results/126_parts/, summary results/126_late_cell_mutation.json. Seeds: Random(f"126:{K}:{seed}") for the
pool, Random(f"126:{arm}:{K}:{seed}") for the search; bootstrap Random(126). Deterministic.
"""
import functools, glob, json, pathlib, random, statistics as st, sys, time
from multiprocessing import Pool
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, Tracer
from compute.crossover import select, make_child, to_mask, unpack

MU, LAM, NICHE, POOL, MAX_STEPS = 40, 400, 5, 1000, 6_000_000
LATE, MIN_LATE = 0.1, 10
cells_of = functools.lru_cache(100)(lambda m, K: unpack(format(m, "x"), K))        # parents are reused many times
PARTS, OUT = ROOT / "results/126_parts", ROOT / "results/126_late_cell_mutation.json"


def first_arrivals(pat, K, T):
    """{cell bit index: step at which the ant first stands on it} for window cells reached before step T."""
    tr = Tracer(pat, size=2048)
    start = tr.st.copy()
    turns, prev = tr.step(T)
    new = np.flatnonzero(prev == 0)
    pos = tr.states(start, turns)[new] >> 2
    lo = -(K // 2)
    x, y = pos % tr.size - tr.size // 2 - lo, pos // tr.size - tr.size // 2 - lo
    ok = (x >= 0) & (x < K) & (y >= 0) & (y < K)
    return dict(zip((y[ok] * K + x[ok]).tolist(), new[ok].tolist()))


def late_cells(m, T, K):
    f = sorted(((t, c) for c, t in first_arrivals(unpack(format(m, "x"), K), K, T).items()), reverse=True)
    late = [c for t, c in f if t >= LATE * T]
    return sorted(late if len(late) >= MIN_LATE else [c for _, c in f[:MIN_LATE]]), len(late)


def search(args):
    arm, K, gens, seed = args
    t0 = time.time()
    lo = -(K // 2)
    cache, steps = {}, 0

    def score(m):
        nonlocal steps
        if m not in cache:
            r = run_fast(unpack(format(m, "x"), K), max_steps=MAX_STEPS, size=4096)
            steps += r.steps_run
            cache[m] = r.highway_onset
            if r.highway_onset is None:
                unresolved.append((format(m, "x"), r.left_grid))
        return cache[m]
    unresolved = []
    prng, rng = random.Random(f"126:{K}:{seed}"), random.Random(f"126:{arm}:{K}:{seed}")
    cands = {}
    for _ in range(POOL):
        m = prng.getrandbits(K * K)
        if score(m):
            cands[m] = cache[m]
    pop = select(cands, MU, NICHE, K)
    late, hist, stat, nlate = {}, [], [], []
    for gen in range(gens):
        cands = dict(pop)
        c = dict(mut=0, mut_win=0, x=0, x_win=0, gains=[])
        for _ in range(LAM):
            if rng.random() < 0.5:
                kind, (a, T) = "mut", rng.choice(pop)
                if arm == "L":
                    if a not in late:
                        late[a], n = late_cells(a, T, K)
                        nlate.append(n)
                    cells = rng.sample(late[a], rng.randint(1, 3))
                else:
                    cells = rng.sample(range(K * K), rng.randint(1, 3))
                m = a
                for i in cells:
                    m ^= 1 << i
            else:
                kind, (a, b) = "x", rng.sample(pop, 2)
                T = max(a[1], b[1])
                m = to_mask(make_child(cells_of(a[0], K), cells_of(b[0], K), rng, K), K)
            if m not in cache:                       # rates count each distinct child once
                c[kind] += 1
                if (score(m) or 0) > T:
                    c[kind + "_win"] += 1
                    if kind == "mut":
                        c["gains"].append(cache[m] / T)
            if cache[m]:
                cands[m] = cache[m]
        pop = select(cands, MU, NICHE, K)
        keep = {m for m, _ in pop}
        late = {m: v for m, v in late.items() if m in keep}
        hist.append([pop[0][1], pop[len(pop) // 2][1], steps, len(cache)])
        stat.append(c)
    ham = st.mean((p ^ q).bit_count() for i, (p, _) in enumerate(pop) for q, _ in pop[:i]) / K ** 2
    out = dict(arm=arm, K=K, gens=gens, seed=seed, best=pop[0][1], best_hex=format(pop[0][0], "x"), hist=hist, stat=stat, final_hamming=ham,
               n_late=nlate, unresolved=unresolved, seconds=round(time.time() - t0))
    PARTS.mkdir(exist_ok=True)
    json.dump(out, open(PARTS / f"{arm}_K{K}_g{gens}_s{seed}.json", "w"))
    return arm, K, seed, out["best"], out["seconds"], len(unresolved)


def ratio(a, b, rng):
    r = sorted(st.median(rng.choices(a, k=len(a))) / st.median(rng.choices(b, k=len(b))) for _ in range(4000))
    return dict(ratio=st.median(a) / st.median(b), ci90=[r[200], r[3799]], p_greater=st.mean((x > y) + .5 * (x == y) for x in a for y in b))


def standard_runs(K):
    """Archived mu-40 / niche-5 runs: best-so-far at generation g = 10, 20, ... (evals 1000 + 400 g)."""
    seen = {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            p = e["params"]
            if p["K"] == K and p.get("mu", 40) == 40 and p.get("lam", 400) == 400 and p.get("niche", 5) == 5 and e.get("history_every10"):
                seen[e["job_id"]] = e["history_every10"]
    return list(seen.values())


def summary():
    rng, out = random.Random(126), {}
    runs = [json.load(open(f)) for f in sorted(PARTS.glob("*.json"))]
    for K in sorted({r["K"] for r in runs}):
        A = {a: sorted((r for r in runs if r["K"] == K and r["arm"] == a), key=lambda r: r["seed"]) for a in "UL"}
        gens, S = A["U"][0]["gens"], standard_runs(K)
        assert all(r["gens"] == gens for a in "UL" for r in A[a]) and [r["seed"] for r in A["U"]] == [r["seed"] for r in A["L"]]
        d = out[f"K={K}"] = dict(n=len(A["L"]), n_standard=len(S), gens=gens, by_gen={}, by_steps={})
        print(f"K={K} n={d['n']} standard n={len(S)}")
        for g in [g for g in (20, 50, 100, 150, 200, 300, 400) if g <= gens]:
            u, l, s = [r["hist"][g - 1][0] for r in A["U"]], [r["hist"][g - 1][0] for r in A["L"]], [h[g // 10 - 1] for h in S]
            e = d["by_gen"][g] = dict(U=st.median(u), L=st.median(l), S=st.median(s), L_over_U=ratio(l, u, rng), L_over_S=ratio(l, s, rng), U_over_S=ratio(u, s, rng),
                                      paired_L_wins=sum(x > y for x, y in zip(l, u)))
            print(f"  g{g}: U {e['U']:.0f} L {e['L']:.0f} S {e['S']:.0f}", {k: (round(v["ratio"], 2), [round(x, 2) for x in v["ci90"]], round(v["p_greater"], 2)) for k, v in e.items() if isinstance(v, dict)}, "paired", e["paired_L_wins"])
        # equal ant steps: compare at the budget every run of both arms reached
        cap = min(r["hist"][-1][2] for a in "UL" for r in A[a])
        for fr in (.1, .25, .5, 1):
            at = lambda r: max([h[0] for h in r["hist"] if h[2] <= fr * cap] or [r["hist"][0][0]])
            u, l = [at(r) for r in A["U"]], [at(r) for r in A["L"]]
            e = d["by_steps"][round(fr * cap)] = dict(U=st.median(u), L=st.median(l), L_over_U=ratio(l, u, rng))
            print(f"  steps {fr * cap / 1e9:.2f}G: U {e['U']:.0f} L {e['L']:.0f}", {k: v for k, v in e["L_over_U"].items()})
        for a in "UL":
            for lab, (i, j) in dict(g1_50=(0, 50), g51_150=(50, 150), g151_=(150, gens)).items():
                c = [x for r in A[a] for x in r["stat"][i:j]]
                tot = {k: sum(x[k] for x in c) for k in ("mut", "mut_win", "x", "x_win")}
                gains = [y for x in c for y in x["gains"]]
                d[f"rates_{a}_{lab}"] = dict(tot, median_gain=st.median(gains) if gains else None)
                print("  ", a, lab, tot, "mut rate %.3f%%" % (100 * tot["mut_win"] / max(1, tot["mut"])), "x rate %.3f%%" % (100 * tot["x_win"] / max(1, tot["x"])), "gain", gains and round(st.median(gains), 3))
            d[f"final_{a}"] = [r["best"] for r in A[a]]
            d[f"hamming_{a}"] = [r["final_hamming"] for r in A[a]]
            d[f"late_gain_{a}"] = [r["hist"][-1][0] / r["hist"][gens * 2 // 3 - 1][0] for r in A[a]]
            print("  ", a, "final", d[f"final_{a}"], "ham", [round(x, 4) for x in d[f"hamming_{a}"]], "last-third gain", [round(x, 2) for x in d[f"late_gain_{a}"]], "Gsteps", [round(r["hist"][-1][2] / 1e9, 1) for r in A[a]], "min", [r["seconds"] // 60 for r in A[a]])
        d["unresolved"] = sum(len(r["unresolved"]) for a in "UL" for r in A[a])
        nl = [n for r in A["L"] for n in r["n_late"]]
        d["n_late_cells_median"], d["share_fallback"] = st.median(nl), st.mean(n < MIN_LATE for n in nl)
        print("   late cells per parent, median", d["n_late_cells_median"], "fallback share", round(d["share_fallback"], 2), "unresolved", d["unresolved"])
    # added after the first reading: are the best runs those whose population concentrated on one family?
    rows = [((r["K"], r["arm"]), r["final_hamming"] < .25, float(np.log(r["best"]))) for r in runs]
    def gap(R):
        d = [st.mean(y for k, c, y in R if k == g and c) - st.mean(y for k, c, y in R if k == g and not c) for g in sorted({k for k, _, _ in R})
             if len({c for k, c, _ in R if k == g}) == 2]
        return st.mean(d)
    obs, null = gap(rows), []
    for _ in range(4000):
        R = []
        for g in sorted({k for k, _, _ in rows}):
            z = [x for x in rows if x[0] == g]
            R += [(k, c, y) for (k, c, _), y in zip(z, rng.sample([y for _, _, y in z], len(z)))]
        null.append(gap(R))
    out["concentration"] = dict(threshold=.25, counts={f"K{k[0]}_{k[1]}": sum(c for g, c, _ in rows if g == k) for k in sorted({k for k, _, _ in rows})},
                                mean_ratio_of_best=float(np.exp(obs)), permutation_p=st.mean(x >= obs for x in null))
    print("concentrated (mean Hamming < 0.25):", out["concentration"])
    json.dump(dict(params=dict(MU=MU, LAM=LAM, NICHE=NICHE, POOL=POOL, LATE=LATE, MIN_LATE=MIN_LATE, MAX_STEPS=MAX_STEPS), table=out), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary()
    else:
        K, gens, n = map(int, sys.argv[2:5])
        run_fast([]), Tracer()                        # build the C libraries before forking
        with Pool(4) as pool:
            for r in pool.imap_unordered(search, [(a, K, gens, s) for s in range(1, n + 1) for a in "LU"], chunksize=1):
                print(*r, flush=True)

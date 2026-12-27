"""
Experiment 132: why do late changes to finished records help ~10x less often than their earlier changes suggest? (Entry 079, next step 2)

130 (C): flips of cells reached at 0.6-0.9 T improve finished records far less often than the lives of the same parents' flips at 0.3-0.6 T
predict. Two readings: *selection* (a pattern whose late changes help is replaced by its better child, so a finished record is one where
they do not), or the end of any long run is *intrinsically* harder. Here 130's test is repeated on parents that never passed that filter:

  random    the 16 longest-lived of N_RANDOM random 50% patterns per K (K = 40, 60, 100). Chosen for their own onset only.
  child     one-flip children of 127's 16 archived records per K that happen to live 0.6-1.0 T of the record. The flipped cell c1 is one the
            record's ant reaches at 0.1-0.3 T, so it lies before the tested cells (0.3-0.9 of the child's own onset). Up to 3 per record, drawn
            at random from those found in up to N_TRY flips. Their own neighbours were never tested by anyone. Confound: a flip of the child
            can send the ant back onto the *record's* path, which is protected up to T; `via_record` counts improvements that are on it
            (a stretch of >= 100 moves the record also makes, 119's definition) when they pass the child's onset.
  early     best patterns of 126's 200-300-generation runs (K = 40, 60): little selection.
  record    130's own rows (results/130_fixed.json), re-read with the same code, for comparison.

Fixed before running: flips as in 130 (B) (1, 2, 4 cells; first cell at 0.3-0.6 or 0.6-0.9 of the parent's onset); the measure is 130 (C)'s
ratio improved / expected for first cells at 0.6-0.9 T, "expected" from the parent's own earlier flips (`age`). Selection predicts ~1 for
random and child, intrinsic hardness predicts ~0.1 as in records.

    python3 experiments/132_unselected_long_runs.py parents | fixed | summary
Outputs results/132_parents.json, 132_fixed.json, 132_unselected_long_runs.json. Seeds: Random("132:random:K:chunk"), Random("132:child:label"),
130's Random("130:fixed:" + label) for the flips; bootstrap over parents (children: over records) Random(132). Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import Tracer, run_fast
from compute.crossover import unpack


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


e130, e119 = _load("e130", "130_improver_anatomy.py"), _load("e119", "119_rejoin.py")
RES = ROOT / "results"
KS, TOP, CHUNK, N_CHUNKS = (40, 60, 100), 16, 2000, 50           # N_RANDOM = 100,000 per K
N_TRY, PER_RECORD = 400, 3


def rand_chunk(task):
    K, c = task
    rng = random.Random(f"132:random:{K}:{c}")
    out = []
    for _ in range(CHUNK):
        m = rng.getrandbits(K * K)
        out.append((e130.onset(m, K) or 0, format(m, "x")))
    return K, sorted(out, reverse=True)[:TOP]


def long_children(task):
    _, label, K, T, h = task
    m, rng = int(h, 16), random.Random("132:child:" + label)
    cells = sorted(c for c, t in e130.arrivals(m, K, T).items() if .1 * T <= t < .3 * T)
    draws = rng.sample(cells, min(N_TRY, len(cells)))
    found = [(c, O) for c in draws for O in [e130.onset(m ^ (1 << c), K)] if O and .6 * T <= O < T]
    return [("child", f"{label}|c{c}", K, O, format(m ^ (1 << c), "x")) for c, O in rng.sample(found, min(PER_RECORD, len(found)))], (label, len(draws), len(found))


def path(m, K, n):
    tr = Tracer(unpack(format(m, "x"), K))
    s = tuple(int(v) for v in tr.st)
    t = tr.step(n)[0]
    return e119.Path(t, tr.states(s, t))


def fixed_task(par):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e130.fixed(par)


def child_task(task):
    """130's flips of a child, with each improvement checked for a return to the record's path."""
    rec, par = task
    d = e130.fixed(par)
    _, label, K, T, h = par
    m, Tr = int(h, 16), rec[3]
    p = path(int(rec[4], 16), K, Tr)
    ix = p.index(100)
    d["record"], d["T_record"], d["via"] = rec[1], Tr, {}
    # redraw 130's flips to know which cells belong to each improved row (same seed and order as e130.fixed)
    for i, S in enumerate(draws(m, K, T, label)):
        b, k, f, O, _ = d["rows"][i]
        assert k == len(S)
        if O and O > T and b == 1 and O not in d["via"]:
            c = path(e130.flip(m, S), K, O)
            d["via"][O] = bool(e119.on_path(c, p, ix, 100)[0][T:min(O, T + 200)].any())
    return d


def draws(m, K, T, label):
    """The flip sets of e130.fixed, in its order."""
    rng, fa, out = random.Random("130:fixed:" + label), e130.arrivals(m, K, T), []
    for lo, hi in e130.BINS:
        cells = sorted(c for c, t in fa.items() if lo * T <= t < hi * T)
        for k, n in e130.N_FIXED.items():
            if k == 1:
                D = [[c] for c in rng.sample(cells, min(n, len(cells)))]
            else:
                D = []
                for _ in range(n if cells else 0):
                    c = rng.choice(cells)
                    later = sorted(x for x, t in fa.items() if t > fa[c])
                    if len(later) >= k - 1:
                        D.append([c] + sorted(rng.sample(later, k - 1)))
                D = [list(x) for x in sorted(set(map(tuple, D)))]
            out += D
    return out


def find_parents():
    t0 = time.time()
    run_fast([]), Tracer()
    parents, note = [], {}
    recs = [p for p in e130.fixed_parents() if p[0] == "record"]
    with Pool(4) as pool:
        best = {K: [] for K in KS}
        for K, top in pool.imap_unordered(rand_chunk, [(K, c) for K in KS for c in range(N_CHUNKS)]):
            best[K] = sorted(best[K] + top, reverse=True)[:TOP]
        for K in KS:
            parents += [("random", f"random_K{K}_r{i + 1}", K, O, h) for i, (O, h) in enumerate(best[K])]
            print("random", K, [O for O, _ in best[K]], round(time.time() - t0), "s", flush=True)
        kids = pool.map(long_children, sorted(recs, key=lambda p: -p[3]), chunksize=1)
        note["child_search"] = [n for _, n in kids]
        ch = [c for cs, _ in kids for c in cs]
        print("children found", len(ch), {K: sum(c[2] == K for c in ch) for K in KS}, round(time.time() - t0), "s", flush=True)
        for f in sorted(e130.e126.PARTS.glob("*.json")):
            d = json.load(open(f))
            if d["K"] in (40, 60):
                parents.append(("early", f.stem, d["K"], d["best"], d["best_hex"]))
    json.dump(dict(parents=parents + ch, **note), open(RES / "132_parents.json", "w"))


def fixed():
    t0 = time.time()
    run_fast([]), Tracer()
    P = [tuple(p) for p in json.load(open(RES / "132_parents.json"))["parents"]]
    byrec = {r[1]: r for r in e130.fixed_parents()}
    parents, ch = [p for p in P if p[0] != "child"], [p for p in P if p[0] == "child"]
    with Pool(4) as pool:
        out = pool.map(fixed_task, sorted(parents, key=lambda p: -p[3]), chunksize=1)
        print("fixed done", round(time.time() - t0), "s", flush=True)
        out += pool.map(child_task, [(byrec[c[1].split("|")[0]], c) for c in sorted(ch, key=lambda p: -p[3])], chunksize=1)
    json.dump(out, open(RES / "132_fixed.json", "w"))
    print("done", round(time.time() - t0), "s")


def measure(G, rng):
    """130 (C) per group: distinct outcomes of first cells at 0.6-0.9 T, improved vs expected from the 0.3-0.6 T flips' lives; launch rate per
    T by tenth of the run. Bootstrap units: parents, or records for `child`."""
    units, ev, ex, via = {}, [0] * 7, [0.] * 7, [0, 0]
    for d in G:
        T = d["T"]
        A, B = (sorted({(r[2], r[3]) for r in d["rows"] if r[0] == b and r[3]}) for b in (0, 1))
        if not A or not B:
            continue
        for f, O in A:
            for i in range(7):
                lo, hi = (.3 + .1 * i) * T, (.4 + .1 * i) * T
                ex[i] += max(0, min(hi, O) - max(lo, f)) / T
                ev[i] += lo <= O < hi
        life = [O - f for f, O in A]
        imp = [O for _, O in B if O > T]
        v = sum(d["via"][str(O)] if str(O) in d["via"] else d["via"][O] for O in imp) if "via" in d else 0
        via[0] += v
        units.setdefault(d.get("record", d["label"]), []).append((len(B), len(imp), sum(sum(x > T - f for x in life) / len(life) for f, _ in B), v, bool(imp)))
    U = [tuple(map(sum, zip(*u))) for u in units.values()]
    ratio = lambda q, i=1: sum(x[1] - (x[3] if i == 2 else 0) for x in q) / max(1e-9, sum(x[2] for x in q))
    ci = lambda i: (lambda b: [b[100], b[1899]])(sorted(ratio(rng.choices(U, k=len(U)), i) for _ in range(2000)))
    return dict(parents=sum(map(len, units.values())), units=len(U), T_median=st.median(d["T"] for d in G), children=sum(x[0] for x in U), improved=sum(x[1] for x in U), expected=sum(x[2] for x in U),
                ratio=ratio(U), ratio_ci90=ci(1), improved_via_record=via[0], ratio_without_via=ratio(U, 2), ratio_without_via_ci90=ci(2), parents_with_improver=sum(x[4] for x in U),
                rate_per_T=[a / b if b else None for a, b in zip(ev, ex)], launches=ev)


def summary():
    rng, out = random.Random(132), {}
    D = json.load(open(RES / "132_fixed.json")) + [d for d in json.load(open(RES / "130_fixed.json")) if d["group"] == "record"]
    print("unresolved", sum(r[3] is None for d in D for r in d["rows"]))
    for g in ("random", "early", "child", "record"):
        for K in KS:
            G = [d for d in D if (d["group"], d["K"]) == (g, K)]
            if G:
                r = out[f"{g} K={K}"] = measure(G, rng)
                print(g, K, {k: ([None if x is None else round(x, 2) for x in v] if isinstance(v, list) else round(v, 3)) for k, v in r.items()})
        G = [d for d in D if d["group"] == g]
        r = out[f"{g} all"] = measure(G, rng)
        print(g, "ALL", r["improved"], round(r["expected"], 1), round(r["ratio"], 3), [round(x, 3) for x in r["ratio_ci90"]], "without via", round(r["ratio_without_via"], 3), [round(x, 3) for x in r["ratio_without_via_ci90"]])
    json.dump(out, open(RES / "132_unselected_long_runs.json", "w"), indent=1)


if __name__ == "__main__":
    dict(parents=find_parents, fixed=fixed, summary=summary)[sys.argv[1]]()

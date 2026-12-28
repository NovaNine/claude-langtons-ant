"""
Experiment 137: can a record be passed by climbing from its long-lived neighbours? (Entry 082, next step 1)

132 / 134: a finished record almost never improves under late flips, but one-flip neighbours that live 0.6-1.0 of its onset T often do.
Two arms with the same budget B of onset evaluations per record and the same move (flip 1-3 cells the current pattern's ant first reaches after
0.3 of its onset, the first drawn uniformly among them, the others from later ones; keep the child if it lives longer):

  direct     starts at the record itself and never gives up.
  neighbour  first S0 single flips of cells the record's ant reaches at 0.1-0.9 T; the N0 longest-lived children below T with distinct onsets become
             starts, climbed in random order; a climb ends after F failures in a row, or carries on until the budget ends once it has passed T. When all are
             used up, a new batch of S0 flips is drawn. All evaluations count, including these.

Fixed before running: B = 4000, S0 = 300, N0 = 10, F = 300; records = 127's 16 mu-40 records at K = 60 and K = 100, and 8 mu-200 K = 200 records (the
4,500,813 one plus 7 drawn from the rest of the archive). Main measure: number of records passed, neighbour vs direct; second: final best / T.
A record passed is only claimed after `verify` (20M steps, 8192 grid).

    python3 experiments/137_climb_past_records.py run | summary | verify
Outputs results/137_parts/*.json, results/137_climb_past_records.json. Seeds Random("137:arm:label"), choice of records Random("137:records"),
bootstrap over records Random(137). Deterministic.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
_s = importlib.util.spec_from_file_location("e130", ROOT / "experiments/130_improver_anatomy.py")
e130 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(e130)
from ant.sim import run_fast
from compute.crossover import unpack
RES, PARTS = ROOT / "results", ROOT / "results/137_parts"
B, S0, N0, F = 4000, 300, 10, 300
TOP = "fill-100-0-K200-mu200-s17"


def records():
    out = [(j, K, T, h) for g, j, K, T, h in e130.fixed_parents() if g == "record" and K in (60, 100)]
    big = {}
    for f in sorted(RES.glob("*worker_batches*.json")):
        for e in json.load(open(f)).get("runs", []):
            if e["params"]["K"] == 200 and e["params"].get("mu") == 200:
                big[e["job_id"]] = (e["job_id"], 200, e["best"], e["best_pattern_hex"])
    return out + [big[TOP]] + [big[j] for j in random.Random("137:records").sample(sorted(set(big) - {TOP}), 7)]


class Budget:
    """Counts distinct evaluations and the ant steps they cost; remembers scores."""
    def __init__(self, m, K, T):
        self.K, self.T, self.seen, self.evals, self.steps, self.none = K, T, {m: T}, 0, 0, 0
        self.best, self.log = (0, m), []

    def score(self, m):
        if m not in self.seen:
            O = e130.onset(m, self.K)
            self.none += O is None
            self.seen[m] = O or 0
            self.evals += 1
            self.steps += O or 8_000_000
            if self.seen[m] > self.best[0]:
                self.best = (O, m)
                self.log.append((self.evals, self.steps, O))
        return self.seen[m]


def late_flip(m, fa, T, rng):
    cells = sorted(c for c, t in fa.items() if t >= .3 * T)
    if not cells:
        return None
    c = rng.choice(cells)
    later = sorted(x for x, t in fa.items() if t > fa[c])
    return e130.flip(m, [c] + rng.sample(later, min(rng.randint(0, 2), len(later))))


def climb(m, T, b, rng, stop, rec):
    """Hill-climb; returns (onset, steps taken). `stop`: failures allowed while below the record."""
    fa, fails, taken = e130.arrivals(m, b.K, T), 0, 0
    while b.evals < B and (stop is None or fails < stop or T > rec):
        c = late_flip(m, fa, T, rng)
        if c is None:
            break
        new = c not in b.seen
        O = b.score(c)
        if O > T:
            m, T, fails, taken = c, O, 0, taken + 1
            fa = e130.arrivals(m, b.K, T)
        else:
            fails += 1
            if not new and fails > 20 * B:                  # neighbourhood exhausted
                break
    return T, taken


def task(t):
    arm, (label, K, T, h) = t
    f = PARTS / f"{arm}_{label}.json"
    t0, m, rng, climbs, pool_found = time.time(), int(h, 16), random.Random(f"137:{arm}:{label}"), [], []
    b = Budget(m, K, T)
    if arm == "direct":
        climbs.append((T, *climb(m, T, b, rng, None, T)))
    else:
        cells = sorted(c for c, a in e130.arrivals(m, K, T).items() if .1 * T <= a < .9 * T)
        rng.shuffle(cells)
        while b.evals < B and cells:
            kids = {}
            batch, cells = cells[:S0], cells[S0:]
            for c in batch:
                O = b.score(m ^ (1 << c))
                if O < T:
                    kids.setdefault(O, m ^ (1 << c))
            starts = sorted(kids.items(), reverse=True)[:N0]
            pool_found.append([o for o, _ in starts])
            rng.shuffle(starts)
            for O, c in starts:
                if b.evals < B:
                    climbs.append((O, *climb(c, O, b, rng, F, T)))
    d = dict(arm=arm, label=label, K=K, T=T, best=b.best[0], best_hex=format(b.best[1], "x"), evals=b.evals, steps=b.steps, unresolved=b.none, log=b.log,
             climbs=climbs, starts=pool_found, flips_from_record=bin(b.best[1] ^ m).count("1"), seconds=round(time.time() - t0, 1))
    json.dump(d, open(f, "w"))
    return d


def run():
    PARTS.mkdir(exist_ok=True)
    run_fast([]), e130.Tracer()
    R = records()
    tasks = sorted([(a, r) for r in R for a in ("direct", "neighbour")], key=lambda t: -t[1][2])
    tasks = [t for t in tasks if not (PARTS / f"{t[0]}_{t[1][0]}.json").exists()]
    t0 = time.time()
    with Pool(4) as pool:
        for i, d in enumerate(pool.imap_unordered(task, tasks, chunksize=1)):
            print(i + 1, "/", len(tasks), d["arm"], d["label"], d["T"], "best", d["best"], round(d["best"] / d["T"], 3), "evals", d["evals"], "climbs", len(d["climbs"]), d["seconds"], "s |", round(time.time() - t0), flush=True)


def summary():
    D = {(d["arm"], d["label"]): d for d in (json.load(open(f)) for f in sorted(PARTS.glob("*.json")))}
    rng, out = random.Random(137), {}
    for K in (60, 100, 200, None):
        L = [r[0] for r in records() if K in (None, r[1])]
        r = out[f"K={K or 'all'}"] = dict(records=len(L))
        for a in ("direct", "neighbour"):
            G = [D[a, l] for l in L]
            q = sorted(d["best"] / d["T"] for d in G)
            r[a] = dict(passed=sum(d["best"] > d["T"] for d in G), best_over_T_median=st.median(q), best_over_T=q, evals=sum(d["evals"] for d in G), steps=sum(d["steps"] for d in G),
                        unresolved=sum(d["unresolved"] for d in G), climbs=sum(len(d["climbs"]) for d in G),
                        first_pass_evals=sorted(next(e for e, _, o in d["log"] if o > d["T"]) for d in G if d["best"] > d["T"]))
        w = [(D["neighbour", l]["best"] > D["neighbour", l]["T"]) - (D["direct", l]["best"] > D["direct", l]["T"]) for l in L]
        r["only_neighbour"], r["only_direct"] = w.count(1), w.count(-1)
        x = [math.log(D["neighbour", l]["best"] / D["direct", l]["best"]) for l in L]
        bs = sorted(st.mean(rng.choices(x, k=len(x))) for _ in range(2000))
        r["neighbour_over_direct_geomean"], r["ci90"] = math.exp(st.mean(x)), [math.exp(bs[100]), math.exp(bs[1899])]
        C = [c for l in L for c in D["neighbour", l]["climbs"] for c in [(c[0] / D["neighbour", l]["T"], c[1] / D["neighbour", l]["T"], c[2])]]
        r["climb_start_over_T_median"], r["climb_end_over_T_median"], r["climb_steps_median"] = (st.median(c[i] for c in C) for i in range(3))
        r["climbs_passing"] = sum(c[1] > 1 for c in C)
        print(K, json.dumps({k: v if not isinstance(v, dict) else {a: b if a != "best_over_T" else [round(z, 3) for z in b] for a, b in v.items()} for k, v in r.items()}))
    json.dump(out, open(RES / "137_climb_past_records.json", "w"), indent=1)


def check(d):
    r = run_fast(unpack(d["best_hex"], d["K"]), max_steps=20_000_000, size=8192)
    return d["label"], d["arm"], d["T"], d["best"], r.highway_onset, r.left_grid


def verify():
    D = [d for d in (json.load(open(f)) for f in sorted(PARTS.glob("*.json"))) if d["best"] > d["T"]]
    with Pool(4) as pool:
        v = pool.map(check, D)
    for x in v:
        print(*x, "OK" if x[3] == x[4] and not x[5] else "MISMATCH")
    out = json.load(open(RES / "137_climb_past_records.json"))
    out["verified_20M_8192"] = v
    json.dump(out, open(RES / "137_climb_past_records.json", "w"), indent=1)


if __name__ == "__main__":
    dict(run=run, summary=summary, verify=verify)[sys.argv[1]]()

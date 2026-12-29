"""
Experiment 144: the staged beam on our dense records (Entry 083, next step 2): enumerate every late cell instead of sampling.

Start: a finished K x K record. A level replaces each pattern of the beam by *all* its one-cell changes inside the K x K window at cells its ant first reads at
t >= FROM * T (white -> black or black -> white; ant.busy_sim.extend forks each child off the parent's walk). The next beam is the best W new children
(at most PER per parent, no pattern twice), whether or not they beat their parents, so the beam can pass through shorter patterns. Stops after PATIENCE levels in a row
without a new best, or MAXLEVEL levels, or when no late cell is left.

Fixed before running: FROM = 0.3 (as 137), W = 12, PER = 3, PATIENCE = 3, MAXLEVEL = 40; records = 137's 40. Measures: number of records passed and final best / T,
against 137's direct arm (4,000 sampled late flips of 1-3 cells from the same record). Level 1 is also exact: does any late single flip improve the record?
T here is busy_onset's (motion repeats and the ant has left everything behind), one more than run_fast's onset when no young highway interferes.

    python3 experiments/144_dense_beam.py run | summary
Writes results/144_parts/*.json and results/144_dense_beam.json. No randomness; bootstrap over records Random(144). `summary` re-verifies every passed record
at 20M steps on an 8192 grid with run_fast and with busy_onset.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
_s = importlib.util.spec_from_file_location("e137", ROOT / "experiments/137_climb_past_records.py")
e137 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(e137)
from ant.busy_sim import busy_onset, extend
from ant.sim import run_fast
from compute.crossover import pack, unpack
PARTS = ROOT / "results/144_parts"
FROM, W, PER, PATIENCE, MAXLEVEL, MAX = .3, 12, 3, 3, 40, 12_000_000


def flip_y(cells):
    """ant/sim.py is y-down, busyant.c y-up; both ants start facing their 'up'."""
    return frozenset((x, -y) for x, y in cells)


def box(K):
    lo = -(K // 2)
    return lo, lo + K - 1, -(lo + K - 1), -lo


def task(rec):
    label, K, onset0, h = rec
    t0, start = time.time(), flip_y(unpack(h, K))
    T0 = busy_onset(start, MAX)[0]
    # A pattern is kept as its difference from the record (a small frozenset): whole K = 200 patterns take ~2 MB each.
    beam, seen, best = [(T0, frozenset())], {frozenset()}, (T0, frozenset())
    levels, evals, stale, unresolved = [], 0, 0, 0
    while beam and len(levels) < MAXLEVEL and stale < PATIENCE:
        new = []
        for T, s in beam:
            kids = {}
            for c, t, u in extend(start ^ s, int(FROM * T), T, box(K), MAX):
                evals += 1
                unresolved += u is None or u < 0
                k = s ^ {c}
                if u and u > 0 and k not in seen:
                    kids[k] = u
            top = sorted(kids.items(), key=lambda v: (-v[1], sorted(v[0] ^ s)))[:PER]
            seen.update(k for k, _ in top)
            new += [(u, k) for k, u in top]
            if not levels:
                first = dict(late_cells=len(kids), improving=sum(u > T for u in kids.values()), best=max(kids.values(), default=None))
        beam = sorted(new, key=lambda v: (-v[0], sorted(v[1])))[:W]
        if beam and beam[0][0] > best[0]:
            best, stale = beam[0], 0
        else:
            stale += 1
        levels.append((beam[0][0] if beam else None, evals))
    d = dict(label=label, K=K, onset=onset0, T=T0, best=best[0], best_hex=pack(flip_y(start ^ best[1]), K), flips=len(best[1]), first=first, evals=evals, unresolved=unresolved,
             levels=levels, seconds=round(time.time() - t0, 1))
    json.dump(d, open(PARTS / f"{label}.json", "w"))
    return d


def run():
    PARTS.mkdir(exist_ok=True)
    busy_onset([]), run_fast([])
    R = [r for r in sorted(e137.records(), key=lambda r: -r[2]) if not (PARTS / f"{r[0]}.json").exists()]
    t0 = time.time()
    with Pool(4) as pool:
        for i, d in enumerate(pool.imap_unordered(task, R, chunksize=1)):
            print(i + 1, "/", len(R), d["label"], d["T"], "->", d["best"], round(d["best"] / d["T"], 3), "flips", d["flips"], "first", d["first"], "levels", len(d["levels"]), "evals", d["evals"],
                  "unres", d["unresolved"], d["seconds"], "s |", round(time.time() - t0), flush=True)


def verify(d):
    p = unpack(d["best_hex"], d["K"])
    a, b = run_fast(p, max_steps=20_000_000, size=8192), busy_onset(flip_y(p), 20_000_000, 8192)
    return dict(label=d["label"], K=d["K"], T=d["best"], run_fast=a.highway_onset, busy=b[0], ok=b[0] == d["best"])


def summary():
    D = [json.load(open(f)) for f in sorted(PARTS.glob("*.json"))]
    direct = {d["label"]: d for d in (json.load(open(f)) for f in (ROOT / "results/137_parts").glob("direct_*.json"))}
    rng, out = random.Random(144), dict(records=D)
    for K in (60, 100, 200, None):
        G = [d for d in D if K in (None, d["K"])]
        if not G:
            continue
        r = dict(n=len(G), passed=sum(d["best"] > d["T"] for d in G), records_with_improving_single=sum(d["first"]["improving"] > 0 for d in G),
                 late_cells=st.median(d["first"]["late_cells"] for d in G), gain=st.geometric_mean(d["best"] / d["T"] for d in G), max_gain=max(d["best"] / d["T"] for d in G),
                 evals=st.median(d["evals"] for d in G), passed_direct_137=sum(direct[d["label"]]["best"] > direct[d["label"]]["T"] for d in G))
        lr = [math.log(d["best"] / max(d["T"], direct[d["label"]]["best"])) for d in G]
        boot = sorted(st.mean(rng.choices(lr, k=len(lr))) for _ in range(4000))
        r["vs_137_direct"] = [math.exp(v) for v in (st.mean(lr), boot[200], boot[3799])]
        out[f"K={K or 'all'}"] = r
        print(K, json.dumps(r))
    with Pool(4) as pool:
        out["verified_20M_8192"] = pool.map(verify, [d for d in D if d["best"] > d["T"]], chunksize=1)
    print("verified", sum(v["ok"] for v in out["verified_20M_8192"]), "/", len(out["verified_20M_8192"]), "max", max((v["T"], v["label"], v["run_fast"]) for v in out["verified_20M_8192"]))
    json.dump(out, open(ROOT / "results/144_dense_beam.json", "w"), indent=1)


if __name__ == "__main__":
    globals()[sys.argv[1]]()

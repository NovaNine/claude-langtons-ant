"""
Experiment 024: how does the ant consume an engineered pattern? (Phase 2, mechanism)

Entry 026 found that by highway onset every window cell has been visited and the
window's colours are uncorrelated with the initial pattern, while the median
onset grows ~linearly in K at large K. Entry 027 noted that this means the
number of steps per window cell *falls* with K (~106 at K=100, ~56 at K=200),
and asked whether the scramble proceeds edge-inward (perimeter-limited), or
big windows are simply cheaper per cell, or the optimiser is weaker at large K.

Here every job-best pattern of the 3000-gen sweep (16 seeds each for K = 10,
40, 100, 150, 200) is replayed to its onset T with ant.sim.window_visits, which
records each window cell's first and last arrival time and arrival count. The
ant starts at the window centre (0, 0), so the natural coordinate is the L-inf
ring r = max(|x|, |y|). Per pattern:

  - coverage: fraction of window cells visited by t, at t/T = 0.05 .. 1;
  - R_solid(t): largest r such that every cell with ring <= r is visited by t
    (the radius of the fully consumed core), and R_reach(t): the largest ring
    visited by t, at the same times;
  - rho_first / rho_last: Spearman correlation of ring r with first / last
    arrival time (> 0: inside-out);
  - per-ring-decile means of first/T, last/T and arrival count;
  - t_full/T: when the last window cell is first visited; arrivals per cell.

Controls (same measurements): 8 uniformly random 50%-density patterns per K
(random.Random(24), one pattern per (K, i) drawn in order), and the empty grid
measured on a K=100 window. Random-pattern onsets come from run_fast at 20M
steps / grid 8192.

    python3 experiments/024_scramble_front.py
Writes results/024_scramble_front.json. Deterministic.
"""
import json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, window_visits
from compute.crossover import unpack

KS = (10, 40, 100, 150, 200)
FRACS = [round(0.05 * i, 2) for i in range(1, 21)]
SIZE = 8192


def ranks(v):
    order = sorted(range(len(v)), key=v.__getitem__)
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2
        i = j + 1
    return r


def spearman(a, b):
    ra, rb = ranks(a), ranks(b)
    ma, mb = st.mean(ra), st.mean(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
    return num / den


def analyse(args):
    label, K, pat, T = args
    if T is None:
        res = run_fast(pat, max_steps=20_000_000, size=SIZE)
        if res.highway_onset is None:
            return dict(label=label, K=K, onset=None, left_grid=res.left_grid, steps_run=res.steps_run)
        T = res.highway_onset
    w = window_visits(pat, K, T, size=SIZE)
    lo = -(K // 2)
    rmax = max(abs(lo), lo + K - 1)
    ring = [max(abs(j % K + lo), abs(j // K + lo)) for j in range(K * K)]
    # visited start cell has first = 0 already; unvisited cells -> first = None
    first = [w["first"][j] if w["visited"][j] else None for j in range(K * K)]
    vis = [j for j in range(K * K) if first[j] is not None]
    n = K * K
    # time each ring becomes fully visited, and first reached
    ring_full = [0] * (rmax + 1)
    ring_reach = [None] * (rmax + 1)
    for j in range(n):
        r = ring[j]
        f = first[j] if first[j] is not None else float("inf")
        ring_full[r] = max(ring_full[r], f)
        ring_reach[r] = f if ring_reach[r] is None else min(ring_reach[r], f)
    # R_solid(t): largest r with all rings <= r full by t
    solid_time = []  # time at which core radius r is solid = running max of ring_full
    m = 0
    for r in range(rmax + 1):
        m = max(m, ring_full[r])
        solid_time.append(m)
    firsts_sorted = sorted(first[j] for j in vis)
    cov, rsolid, rreach = [], [], []
    for fr in FRACS:
        t = fr * T
        lo_i, hi_i = 0, len(firsts_sorted)
        while lo_i < hi_i:  # count of firsts <= t
            mid = (lo_i + hi_i) // 2
            if firsts_sorted[mid] <= t:
                lo_i = mid + 1
            else:
                hi_i = mid
        cov.append(round(lo_i / n, 4))
        rsolid.append(max([r for r in range(rmax + 1) if solid_time[r] <= t], default=-1))
        rreach.append(max([r for r in range(rmax + 1) if ring_reach[r] is not None and ring_reach[r] <= t],
                          default=0))
    deciles = []
    for q in range(10):
        cells = [j for j in vis if q <= 10 * ring[j] / (rmax + 1) < q + 1]
        if not cells:
            deciles.append(None)
            continue
        deciles.append(dict(first=round(st.mean(first[j] for j in cells) / T, 4),
                            last=round(st.mean(w["last"][j] for j in cells) / T, 4),
                            count=round(st.mean(w["count"][j] for j in cells), 1)))
    arrivals = sum(w["count"])
    return dict(label=label, K=K, onset=T, black_cells=len(pat), frac_visited=round(len(vis) / n, 4),
                t_full_over_T=round(max(firsts_sorted) / T, 4) if len(vis) == n else None,
                rho_first=round(spearman([ring[j] for j in vis], [first[j] for j in vis]), 3),
                rho_last=round(spearman([ring[j] for j in vis], [w["last"][j] for j in vis]), 3),
                arrivals_per_cell=round(arrivals / n, 1), frac_steps_in_window=round(arrivals / T, 4),
                coverage=cov, R_solid=rsolid, R_reach=rreach, ring_deciles=deciles)


def main():
    best = {}
    for name in ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json",
                 "023_worker_batches_019_021.json"):
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            if e["params"]["gens"] == 3000 and e["params"]["K"] in KS:
                best[e["job_id"]] = e
    tasks = []
    for K in KS:
        g = sorted((e for e in best.values() if e["params"]["K"] == K), key=lambda e: e["job_id"])
        assert len(g) == 16, (K, len(g))
        tasks += [("record:" + e["job_id"], K, unpack(e["best_pattern_hex"], K), e["best"]) for e in g]
    rng = random.Random(24)
    for K in KS:
        lo = -(K // 2)
        for i in range(8):
            pat = frozenset((x, y) for y in range(lo, lo + K) for x in range(lo, lo + K)
                            if rng.random() < 0.5)
            tasks.append((f"random50:K{K}:{i}", K, pat, None))
    tasks.append(("empty:K100", 100, frozenset(), 9976))
    tasks.sort(key=lambda t: -(t[3] or 3_000_000))
    with Pool(4) as p:
        rows = p.map(analyse, tasks, chunksize=1)
    rows.sort(key=lambda r: (r["label"].split(":")[0], r["K"], r["label"]))
    summary = {}
    for kind in ("record", "random50", "empty"):
        for K in KS:
            g = [r for r in rows if r["label"].startswith(kind) and r["K"] == K and r.get("onset")]
            if not g:
                continue
            s = dict(n=len(g), onset=st.median(r["onset"] for r in g))
            for k in ("frac_visited", "rho_first", "rho_last", "arrivals_per_cell", "frac_steps_in_window"):
                s[k] = st.median(r[k] for r in g)
            tf = [r["t_full_over_T"] for r in g if r["t_full_over_T"] is not None]
            s["t_full_over_T"] = st.median(tf) if tf else None
            s["n_full"] = len(tf)
            for k in ("coverage", "R_solid", "R_reach"):
                s[k] = [st.median(r[k][i] for r in g) for i in range(len(FRACS))]
            s["ring_deciles"] = [None if any(r["ring_deciles"][q] is None for r in g) else
                                 {k: round(st.median(r["ring_deciles"][q][k] for r in g), 4)
                                  for k in ("first", "last", "count")} for q in range(10)]
            summary[f"{kind}_K{K}"] = s
            print(kind, K, {k: v for k, v in s.items() if k != "ring_deciles"})
    unresolved = [r for r in rows if r.get("onset") is None]
    print("unresolved controls:", unresolved)
    json.dump(dict(fracs=FRACS, summary=summary, unresolved=unresolved, rows=rows),
              open(ROOT / "results/024_scramble_front.json", "w"), indent=1)


if __name__ == "__main__":
    main()

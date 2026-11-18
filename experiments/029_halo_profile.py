"""
Experiment 029: how is the debris halo built, and where does the highway leave it?
(Phase 2, mechanism; follows Entry 031's next step.)

Entry 031: records spend ~20 steps per halo cell (outside the K x K window) vs ~5
for random patterns, and a longer outside phase within a K means a bigger halo.
Here every 3000-gen job-best pattern at K = 10, 40, 100, 200 (16 each, the same
records as experiments 024/027) is replayed to its onset T with
ant.sim.box_visits (per-cell arrival counts and first-arrival times on the window
plus a 300-cell margin, and a time series of visited area), and measured:

  1. Occupation profile vs L-inf distance d from the window edge (d < 0 inside,
     d = 1 first ring outside): arrivals per visited cell and fraction of the
     ring visited, in bins of d. Does the ~20 per halo cell fall off outward, and
     how sharp is the halo's edge?
  2. Growth: halo area (outside cells visited) and halo depth vs t / T at 10
     sample points; log-log slope of halo area vs t over [0.1 T, T]; the time the
     halo reached 50% / 90% of its final area and its final depth.
  3. Launch site: ant's depth beyond the window edge at T, as a fraction of the
     halo's final depth, and how many steps before T the cell it stands on was
     first visited (is the highway born on fresh ground at the halo's rim?).
  4. The highway's path: for TAIL = 30,000 steps after T (~288 periods, ~577 cells
     of diagonal travel), the share of steps landing on cells visited before T, in
     step ranges [0,1k), [1k,5k), [5k,30k), and the last tail step on such a cell.

Controls: 8 random 50%-density patterns per K (random.Random(29), drawn in order of
K then i), and the empty grid (K = 10 window).

    python3 experiments/029_halo_profile.py
Writes results/029_halo_profile.json. Deterministic.
"""
import json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, box_visits
from compute.crossover import unpack

KS = (10, 40, 100, 200)
ARCHIVES = ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json",
            "023_worker_batches_019_021.json", "025_worker_batch_021_and_ceiling.json",
            "026_worker_batches_021_023_025.json")
SIZE, MARGIN, TAIL = 8192, 300, 30_000
# distance bins (inclusive ranges of d); inside bins are measured from the edge inward
BINS = [(-199, -50), (-49, -20), (-19, -10), (-9, -1), (1, 5), (6, 10), (11, 20), (21, 30), (31, 40),
        (41, 50), (51, 60), (61, 80), (81, 100), (101, 130), (131, 170), (171, 300)]


def spearman(a, b):
    def rank(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        for k, i in enumerate(o):
            r[i] = k
        return r
    ra, rb = rank(a), rank(b)
    ma, mb = st.mean(ra), st.mean(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = math.sqrt(sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb))
    return num / den if den else None


def analyse(args):
    label, K, pat, T = args
    if T is None:
        res = run_fast(pat, max_steps=20_000_000, size=SIZE)
        if res.highway_onset is None:
            return dict(label=label, K=K, onset=None, left_grid=res.left_grid)
        T = res.highway_onset
    b = box_visits(pat, K, T, margin=MARGIN, samples=100, size=SIZE, tail=TAIL)
    B, lo_box, count, first = b["B"], b["lo_box"], b["count"], b["first"]
    lo, hi = -(K // 2), -(K // 2) + K - 1
    nb = len(BINS)
    cells, vis, arr = [0] * nb, [0] * nb, [0] * nb
    # map d -> bin index
    bidx = {}
    for k, (a, c) in enumerate(BINS):
        for dd in range(a, c + 1):
            bidx[dd] = k
    for by in range(B):
        y = by + lo_box
        for bx in range(B):
            x = bx + lo_box
            if lo <= x <= hi and lo <= y <= hi:
                dd = -min(x - lo, hi - x, y - lo, hi - y) - 1  # -1 = edge ring of the window
            else:
                dd = max(x - hi, lo - x, y - hi, lo - y)
            k = bidx.get(dd)
            if k is None:
                continue
            j = by * B + bx
            cells[k] += 1
            if first[j] >= 0:
                vis[k] += 1
                arr[k] += count[j]
    profile = [dict(d=list(BINS[k]), cells=cells[k], frac_visited=round(vis[k] / cells[k], 4) if cells[k] else None,
                    arrivals_per_visited=round(arr[k] / vis[k], 2) if vis[k] else None) for k in range(nb)]
    ser = b["series"]
    area_T, depth_T = ser[-1][2], ser[-1][3]
    pts = [s for s in ser if s[0] >= 0.1 * T and s[2] > 0]
    slope = None
    if len(pts) >= 5:
        lx = [math.log(s[0]) for s in pts]
        ly = [math.log(s[2]) for s in pts]
        mx, my = st.mean(lx), st.mean(ly)
        slope = round(sum((u - mx) * (v - my) for u, v in zip(lx, ly)) / sum((u - mx) ** 2 for u in lx), 3)
    t_area = {f: next((round(s[0] / T, 3) for s in ser if s[2] >= f * area_T), None) for f in (0.5, 0.9)}
    t_depth_final = next(round(s[0] / T, 3) for s in ser if s[3] >= depth_T)
    x, y = b["end"]
    tl = b["tail_old"]
    jl = (y - lo_box) * B + (x - lo_box)
    dT = max(x - hi, lo - x, y - hi, lo - y)
    return dict(label=label, K=K, onset=T, halo_area=area_T, halo_depth=depth_T,
                inside_visited=ser[-1][1], profile=profile,
                halo_area_at_tenths=[ser[10 * k - 1][2] for k in range(1, 11)],
                halo_depth_at_tenths=[ser[10 * k - 1][3] for k in range(1, 11)],
                area_growth_slope=slope, t_area_frac=t_area, t_depth_final=t_depth_final,
                launch=dict(pos=(x, y), depth_at_T=dT, steps_since_first_visit=T - first[jl]),
                depth_at_T_over_halo_depth=round(dT / depth_T, 3) if depth_T else None,
                tail_old_share={f"{a}-{c}": round(sum(tl[a:c]) / (c - a), 4) for a, c in ((0, 1000), (1000, 5000), (5000, TAIL))},
                tail_last_old_step=max((k for k in range(TAIL) if tl[k]), default=-1) + 1)


def main():
    runs = {}
    for name in ARCHIVES:
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            runs[e["job_id"]] = e
    tasks = []
    for K in KS:
        g = sorted((e for e in runs.values() if e["params"]["K"] == K and e["params"]["gens"] == 3000
                    and e["job_id"].startswith(("cw17-", "cw18-", "cw19-", "cw21-"))), key=lambda e: e["job_id"])
        g = g[:16]
        tasks += [(f"record:{e['job_id']}", K, unpack(e["best_pattern_hex"], K), e["best"]) for e in g]
    rng = random.Random(29)
    for K in KS:
        lo = -(K // 2)
        for i in range(8):
            pat = frozenset((x, y) for y in range(lo, lo + K) for x in range(lo, lo + K) if rng.random() < 0.5)
            tasks.append((f"random:K{K}:{i}", K, pat, None))
    tasks.append(("empty", 10, frozenset(), None))
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -(t[3] or 0)), chunksize=1)
    out = [o for o in out if o.get("onset")]
    summary = {}
    for kind in ("record", "random", "empty"):
        for K in KS:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            if not g:
                continue
            prof = []
            for k in range(len(BINS)):
                fv = [o["profile"][k]["frac_visited"] for o in g if o["profile"][k]["frac_visited"] is not None]
                ap = [o["profile"][k]["arrivals_per_visited"] for o in g if o["profile"][k]["arrivals_per_visited"]]
                prof.append(dict(d=list(BINS[k]), median_frac_visited=round(st.median(fv), 3) if fv else None,
                                 median_arrivals_per_visited=round(st.median(ap), 1) if ap else None, n=len(ap)))
            s = dict(n=len(g), median_onset=st.median(o["onset"] for o in g),
                     median_halo_area=st.median(o["halo_area"] for o in g),
                     median_halo_depth=st.median(o["halo_depth"] for o in g),
                     median_area_growth_slope=st.median(o["area_growth_slope"] for o in g if o["area_growth_slope"] is not None)
                     if any(o["area_growth_slope"] is not None for o in g) else None,
                     median_area_frac_at_tenths=[round(st.median(o["halo_area_at_tenths"][k] / o["halo_area"] for o in g
                                                                 if o["halo_area"]), 3) for k in range(10)],
                     median_depth_frac_at_tenths=[round(st.median(o["halo_depth_at_tenths"][k] / o["halo_depth"] for o in g
                                                                  if o["halo_depth"]), 3) for k in range(10)],
                     median_t_area50=st.median(o["t_area_frac"][0.5] for o in g),
                     median_t_area90=st.median(o["t_area_frac"][0.9] for o in g),
                     median_t_depth_final=st.median(o["t_depth_final"] for o in g),
                     median_depth_at_T_over_halo_depth=st.median(o["depth_at_T_over_halo_depth"] for o in g
                                                                 if o.get("depth_at_T_over_halo_depth") is not None),
                     median_steps_since_first_visit_of_launch_cell=st.median(o["launch"]["steps_since_first_visit"] for o in g),
                     median_tail_old_share={r: round(st.median(o["tail_old_share"][r] for o in g), 4)
                                            for r in g[0]["tail_old_share"]},
                     median_tail_last_old_step=st.median(o["tail_last_old_step"] for o in g),
                     max_tail_last_old_step=max(o["tail_last_old_step"] for o in g),
                     profile=prof)
            if kind == "record" and len(g) >= 5:
                s["spearman_onset_vs_area_growth_slope"] = spearman([o["onset"] for o in g], [o["area_growth_slope"] for o in g])
                s["spearman_onset_vs_halo_depth"] = spearman([o["onset"] for o in g], [o["halo_depth"] for o in g])
            summary[f"{kind}_K{K}"] = s
            print(kind, K, {k: v for k, v in s.items() if k != "profile"})
            print("   profile (d, frac visited, arrivals/visited):",
                  [(p["d"], p["median_frac_visited"], p["median_arrivals_per_visited"]) for p in prof])
    json.dump(dict(note="Replays of 3000-gen job bests (16 per K) and controls with ant.sim.box_visits; margin 300, "
                        "grid 8192. d = L-inf distance from the window edge (d<0 inside, -1 = window edge ring).",
                   bins=BINS, summary=summary, cases=out), open(ROOT / "results/029_halo_profile.json", "w"), indent=1)


if __name__ == "__main__":
    main()

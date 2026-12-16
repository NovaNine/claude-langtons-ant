"""
Experiment 101: is a record's own ant neighbourhood unusually "close to launching"?
(Phase 2, mechanism; Entry 065's next step (1).)

Entry 065 (099) found that one-cell flips at the ant's own cell end a generic orbit
~2x sooner than flips 20-30 cells away, and that this near-ant flip is deadlier in the
largest clouds (mean life 0.46 of the case mean at K = 200, 0.36 for the 4.06M record,
against 0.53-0.55 at K = 10-150). If a record's ant habitually stands on ground where a
small change would launch a highway (a record "balanced on the edge"), that should show
as near-ant flips being deadlier, relative to far flips, in records than in random
patterns' clouds of the same K. Here: a fine distance scan.

Cases: K = 200 standard records (068's 8, mu 40), K = 200 mu-200 records (the 8 archived
mu-200 3000-gen runs, incl. the 4,058,600 record), 16 random K = 200 patterns (density 0.5,
random.Random(101)); and as a small-K contrast K = 20 standard records (068's 8) and 8
random K = 20 patterns. Per case: NT = 40 uniform times t_i = i T / NT (T = the case's own
highway onset); at each, flips at every cell of distance bands (ant frame, ant faces up =
(0, -1)):
    d0    the ant's own cell                      (1 flip)
    d1    r^2 = 1  (ahead, behind, left, right)   (all 4)
    d1.4  r^2 = 2  (the 4 diagonal neighbours)    (all 4)
    d2    2 <= r < 3                              (6 random cells)
    d3-5  3 <= r < 6                              (6)
    d6-9  6 <= r < 10                             (6)
    d20   20 <= r < 30                            (8; the reference band)
each run to its own highway onset (run_fast, cap CAP, grid SIZE; censored = CAP).
Random cells: random.Random(f"101:{label}:{i}:{band}:{k}").

Per case and band: rel = mean life / mean life of the d20 band at the same case, and
quick = share of orbits ending within 0.05 x the d20 mean life. Group medians with 90%
bootstrap CIs over cases (random.Random(101)), and record / random ratios.

Part B (added after part A's first reading): divergence times. A flip at cell c changes
the orbit only when the ant first stands on c (`ant.sim.first_visits`, replayed from the
same snapshot, capped at min(T - t, VCAP)); until then the flipped orbit IS the record's
own orbit, which has no highway until T. So a far flip's lifetime = tau (inherited,
protected path) + post-divergence life. For record cases only (random patterns' far flips
are mostly not reached before their short onsets: part A's d20 mean life ~0.5 T there, i.e.
the parent's own remaining time, so part A's random-pattern ratios are not comparable).
Times at which the unflipped restart itself stops early (experiment 102) are dropped from all
statistics when results/102_restart_phase_check.json exists. Per band: share diverged within the cap, mean tau (diverged orbits) / d20 mean life, and mean
post-divergence life (life - tau, diverged orbits only) over the d0 band's mean life. life - tau
can be slightly negative: the flip can rescue a young highway the parent had already started
(onset is dated to the start of the periodic run).

    python3 experiments/101_flip_distance_scan.py [--check]
Writes results/101_flip_distance_scan.json (per-case lifetimes in results/101_parts/,
divergence times in results/101_parts/div_*.json).
Deterministic.
"""
import glob, importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import first_visits, run_fast, state_snapshots
from compute.crossover import unpack

_spec = importlib.util.spec_from_file_location("e068", ROOT / "experiments/068_lottery_across_K.py")
e068 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e068)

NT = 40
CAP = 8_000_000
SIZE = 4096
SNAP_SIZE = 8192
QUICK = 0.05
VCAP = 2_000_000
N_RAND = {200: 16, 20: 8}
OUT = ROOT / "results/101_flip_distance_scan.json"
PARTS = ROOT / "results/101_parts"


def ring(lo2, hi2):
    """All offsets with lo2 <= x^2 + y^2 < hi2, in a fixed order."""
    r = int(math.isqrt(hi2)) + 1
    return [(x, y) for y in range(-r, r + 1) for x in range(-r, r + 1) if lo2 <= x * x + y * y < hi2]


# band name -> (candidate offsets, number of flips; None = all candidates in order)
BANDS = {
    "d0": (ring(0, 1), None),
    "d1": (ring(1, 2), None),
    "d1.4": (ring(2, 3), None),
    "d2": (ring(4, 9), 6),
    "d3-5": (ring(9, 36), 6),
    "d6-9": (ring(36, 100), 6),
    "d20": (ring(400, 900), 8),
}
REF = "d20"


def build_cases():
    std = [c for c in e068.cases() if c[0].startswith("record") and c[1] in (20, 200)]
    arch = {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            if "best_pattern_hex" in e:
                arch[e["job_id"]] = e
    mu200 = sorted((e for e in arch.values() if e["params"]["K"] == 200 and e["params"]["gens"] == 3000
                    and (e["params"]["mu"], e["params"]["lam"], e["params"]["niche"]) == (200, 2000, 5)),
                   key=lambda e: e["job_id"])
    out = [("std:" + c[0], c[1], c[2], c[3]) for c in std]
    out += [(f"mu200:record:{e['job_id']}", 200, sorted(unpack(e["best_pattern_hex"], 200)), e["best"]) for e in mu200]
    rng = random.Random(101)
    for K, n in N_RAND.items():
        lo = -(K // 2)
        for i in range(n):
            pat = sorted((x, y) for y in range(lo, lo + K) for x in range(lo, lo + K) if rng.random() < 0.5)
            out.append((f"random:K{K}:{i}", K, pat, None))
    return out


def group(label, K):
    return label.split(":")[0] + f":K{K}"


def analyse(args):
    label, K, pat, best = args
    part = PARTS / (label.replace(":", "_") + ".json")
    if part.exists():
        return json.load(open(part))
    T = run_fast(pat, CAP, size=SNAP_SIZE).highway_onset
    assert best is None or T == best, (label, T, best)
    ts = [i * T // NT for i in range(NT)]
    snaps = state_snapshots(pat, ts, size=SNAP_SIZE)
    life = {b: [] for b in BANDS}     # per band: list of (i, (dx, dy), lifetime)
    for i, t in enumerate(ts):
        cells = snaps[t][3]
        S = set(cells)
        for b, (cand, n) in BANDS.items():
            if n is None:
                picks = cand
            else:
                picks = [random.Random(f"101:{label}:{i}:{b}:{k}").choice(cand) for k in range(n)]
            for c in picks:
                new = [p for p in cells if p != c] if c in S else cells + [c]
                res = run_fast(new, CAP, size=SIZE)
                life[b].append((i, list(c), res.highway_onset if res.highway_onset is not None else -1))
    out = dict(label=label, K=K, T=T, group=group(label, K), life=life)
    json.dump(out, open(part, "w"))
    return out


def divergence(c):
    """Part B: tau for every flip of a record case (None = not reached within the cap)."""
    part = PARTS / ("div_" + c["label"].replace(":", "_") + ".json")
    if part.exists():
        return json.load(open(part))
    pat = c["pattern"]
    T = c["T"]
    ts = [i * T // NT for i in range(NT)]
    snaps = state_snapshots(pat, ts, size=SNAP_SIZE)
    tau = {b: [] for b in BANDS}
    for i, t in enumerate(ts):
        tg = {tuple(cc) for rows in c["life"].values() for j, cc, _ in rows if j == i}
        fv = first_visits(snaps[t][3], tg, min(T - t, VCAP), size=SIZE)
        for b, rows in c["life"].items():
            tau[b] += [fv.get(tuple(cc)) for j, cc, _ in rows if j == i]
    out = dict(label=c["label"], cap=VCAP, tau=tau)
    json.dump(out, open(part, "w"))
    return out


def div_stats(c, dv):
    bad = set(drop_early(c).get("dropped_times", []))
    if bad:
        keep = {b: [r[0] not in bad for r in rows] for b, rows in c["life"].items()}
        dv = dict(dv, tau={b: [x for x, k in zip(v, keep[b]) if k] for b, v in dv["tau"].items()})
        c = drop_early(c)
    L = {b: [v if v >= 0 else CAP for _, _, v in rows] for b, rows in c["life"].items()}
    ref = st.mean(L[REF])
    post = {b: [l - x for l, x in zip(L[b], dv["tau"][b]) if x is not None] for b in BANDS}
    p0 = st.mean(post["d0"])
    return dict(label=c["label"], group=c["group"], dropped_times=len(bad),
                tau_over_ref={b: st.mean(x for x in dv["tau"][b] if x is not None) / ref for b in BANDS},   # diverged only
                life_over_ref={b: st.mean(L[b]) / ref for b in BANDS},
                life_d_over_ref={b: st.mean(l for l, x in zip(L[b], dv["tau"][b]) if x is not None) / ref for b in BANDS},
                diverged={b: sum(x is not None for x in dv["tau"][b]) / len(dv["tau"][b]) for b in BANDS},
                post_over_d0={b: (st.mean(v) / p0 if v else None) for b, v in post.items()},
                post_over_ref={b: (st.mean(v) / ref if v else None) for b, v in post.items()},
                negative_post=sum(x < 0 for v in post.values() for x in v),
                min_post=min(x for v in post.values() for x in v) if any(post.values()) else None)


def _div(args):
    c, pat = args
    c = dict(c, pattern=pat)
    return c, divergence(c)


def drop_early(c):
    """Remove the times at which a restart of the UNFLIPPED orbit stops before T - t
    (experiment 102: run_fast's 2000-step check grid shifts with the restart, so a young
    periodic run the full run stepped over can end every restart from that time)."""
    f = ROOT / "results/102_restart_phase_check.json"
    if not f.exists():
        return c
    bad = {r["label"]: {e[0] for e in r["early"]} for r in json.load(open(f))["cases"]}.get(c["label"], set())
    if not bad:
        return c
    return dict(c, life={b: [r for r in rows if r[0] not in bad] for b, rows in c["life"].items()}, dropped_times=sorted(bad))


def case_stats(c):
    c = drop_early(c)
    L = {b: [v if v >= 0 else CAP for _, _, v in rows] for b, rows in c["life"].items()}
    ref = st.mean(L[REF])
    s = dict(label=c["label"], K=c["K"], T=c["T"], group=c["group"], ref_mean=ref, ref_over_T=ref / c["T"],
             censored=sum(v < 0 for rows in c["life"].values() for _, _, v in rows),
             rel={b: st.mean(v) / ref for b, v in L.items()},
             quick={b: sum(x < QUICK * ref for x in v) / len(v) for b, v in L.items()})
    # the four orthogonal neighbours in the ant's frame (ant faces up = (0, -1))
    names = {(0, -1): "ahead", (0, 1): "behind", (-1, 0): "left", (1, 0): "right"}
    side = {n: [] for n in names.values()}
    for _, (dx, dy), v in c["life"]["d1"]:
        side[names[(dx, dy)]].append(v if v >= 0 else CAP)
    s["rel_d1_side"] = {n: st.mean(v) / ref for n, v in side.items()}
    return s


def boot(vals, rng, n=2000):
    vals = [v for v in vals if v is not None and math.isfinite(v)]
    bs = sorted(st.median([rng.choice(vals) for _ in vals]) for _ in range(n))
    return [round(st.median(vals), 3), round(bs[int(0.05 * n)], 3), round(bs[int(0.95 * n) - 1], 3)]


def boot_ratio(a, b, rng, n=2000):
    """Ratio of group medians a / b with a 90% bootstrap CI and P(resampled a < b)."""
    bs, lower = [], 0
    for _ in range(n):
        ma = st.median([rng.choice(a) for _ in a])
        mb = st.median([rng.choice(b) for _ in b])
        bs.append(ma / mb)
        lower += ma < mb
    bs.sort()
    return [round(st.median(a) / st.median(b), 3), round(bs[int(0.05 * n)], 3), round(bs[int(0.95 * n) - 1], 3),
            round(lower / n, 3)]


def main():
    global NT, PARTS
    cs = build_cases()
    if "--check" in sys.argv:   # timing on the 4.06M record with a tiny design; writes nothing
        import tempfile, time
        NT, PARTS = 2, pathlib.Path(tempfile.mkdtemp())
        c = [c for c in cs if "cw82-0-K200-mu200-s05" in c[0]][0]
        t0 = time.time()
        r = analyse(c)
        print(r["T"], json.dumps(case_stats(r)), "%.1f s" % (time.time() - t0))
        return
    PARTS.mkdir(exist_ok=True)
    cs.sort(key=lambda c: -(c[3] or 0))
    with Pool(4) as pool:
        raw = list(pool.imap_unordered(analyse, cs, chunksize=1))
    stats = sorted((case_stats(c) for c in raw), key=lambda s: (s["K"], s["group"], s["label"]))
    rng = random.Random(101)
    groups = sorted({s["group"] for s in stats})
    table = {}
    for g in groups:
        gs = [s for s in stats if s["group"] == g]
        table[g] = dict(n=len(gs), T_median=st.median(s["T"] for s in gs), ref_over_T=boot([s["ref_over_T"] for s in gs], rng),
                        censored=sum(s["censored"] for s in gs),
                        rel={b: boot([s["rel"][b] for s in gs], rng) for b in BANDS},
                        quick={b: boot([s["quick"][b] for s in gs], rng) for b in BANDS},
                        rel_d1_side={n: boot([s["rel_d1_side"][n] for s in gs], rng) for n in ("ahead", "behind", "left", "right")})
        print(g, json.dumps(table[g]))
    comps = {}
    for a, b in (("std:K200", "random:K200"), ("mu200:K200", "random:K200"), ("mu200:K200", "std:K200"), ("std:K20", "random:K20")):
        A = [s for s in stats if s["group"] == a]
        B = [s for s in stats if s["group"] == b]
        comps[f"{a} / {b}"] = dict(rel={x: boot_ratio([s["rel"][x] for s in A], [s["rel"][x] for s in B], rng) for x in BANDS},
                                   quick_d0=boot_ratio([s["quick"]["d0"] + 1e-9 for s in A], [s["quick"]["d0"] + 1e-9 for s in B], rng))
        print(a, "/", b, json.dumps(comps[f"{a} / {b}"]))
    rec = [s for s in stats if "cw82-0-K200-mu200-s05" in s["label"]]
    if rec:
        print("4.06M record", json.dumps({k: rec[0][k] for k in ("T", "ref_over_T", "rel", "quick", "rel_d1_side")}))
    # part B: divergence times, record cases only
    pats = {c[0]: c[2] for c in cs}
    rec = [c for c in raw if not c["label"].startswith("random")]
    rec.sort(key=lambda c: -c["T"])
    with Pool(4) as pool:
        dres = list(pool.imap_unordered(_div, [(c, pats[c["label"]]) for c in rec], chunksize=1))
    dstats = sorted((div_stats(c, dv) for c, dv in dres), key=lambda s: (s["group"], s["label"]))
    dtable = {}
    for g in sorted({s["group"] for s in dstats}):
        gs = [s for s in dstats if s["group"] == g]
        dtable[g] = dict(n=len(gs), negative_post=sum(s["negative_post"] for s in gs),
                         **{k: {b: boot([s[k][b] for s in gs], rng) for b in BANDS}
                            for k in ("tau_over_ref", "diverged", "life_over_ref", "life_d_over_ref", "post_over_d0", "post_over_ref")})
        print("B", g, json.dumps(dtable[g]))
    for s in dstats:
        if "cw82-0-K200-mu200-s05" in s["label"]:
            print("B 4.06M record", json.dumps(s))
    json.dump(dict(params=dict(NT=NT, BANDS={b: [len(c), n] for b, (c, n) in BANDS.items()}, REF=REF, CAP=CAP, SIZE=SIZE,
                               SNAP_SIZE=SNAP_SIZE, QUICK=QUICK, N_RAND=N_RAND,
                               seeds="random patterns Random(101); flips Random('101:label:i:band:k'); bootstrap Random(101)"),
                   table=table, comparisons=comps, cases=stats, VCAP=VCAP, div_table=dtable, div_cases=dstats), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

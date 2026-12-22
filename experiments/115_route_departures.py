"""
Experiment 115: where and why the ant leaves a launch route, time-matched. (Entry 071's next step (1).)

Entry 071 (112 / 113): launches at a site arrive along a shared *route*. A record's ant passes the far
route states (m = 1,000-2,000 moves before the site) as often as generic orbits, but the near ones only
~0.4x as often, and none of its passes ever launched. Those comparisons were pooled over time. Here:

  (A) time-matched pass rates: record vs generic passes of each route state counted in the *same*
      absolute windows (t_i, t_i + O_i] (108's pairing), and again with each window cut CUT = 2,500 steps
      before the generic orbit's own launch ("before launch"): a generic orbit is followed up to a launch,
      a record by definition is not, so the final run-in inflates generic near-site passes.
  (B) time-matched progress: a pass at time t through the state m moves before a known launch stays on the
      route exactly as long as every cell the route reads has the launch's colour. `off` = the first move
      whose cell is wrong (m if none). Observed number of record passes with off >= g, against the
      expectation from generic passes of the same state within +-WIN T. The same statistic for generic
      passes against *other* generic orbits' passes calibrates the method (should be ~1).
  (C) the cell that turns the ant off: its age (steps since the ant last flipped it) and whether it is one
      of the cells the launch itself wrote in its 200 moves before the route state ('trail', i.e. the ant
      arrived differently) or older debris ('debris').
  (D) route openness at regular times (every EVERY steps), debris cells only, in the same windows: are
      routes broken more of the time in the record's cloud than in generic orbits'?

Routes: held-out design of 113 (launches of even-indexed orbits; passes counted in the odd-indexed orbits
and the record). Same 24 records; needs results/112_parts_holdout_h2000/
(H=2000 python3 experiments/112_site_approach.py holdout, ~1.5 min).

    python3 experiments/115_route_departures.py
Writes results/115_route_departures.json. Replays are deterministic; bootstrap over records Random(115).
"""
import collections, importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import fork_site_passes, approach_path

_spec = importlib.util.spec_from_file_location("e113", ROOT / "experiments/113_route_entries.py")
e113 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e113)                 # sets the held-out flag and H = 2000 for 110 / 112
e112, e110, e108 = e113.e112, e113.e110, e113.e108

M = (20, 50, 100, 200, 500, 1000, 1800)        # 1800 + TRAIL = the 2,000 recorded moves
TRAIL = 200
CUT = 2500
CUTS = (0, 1000, 2500, 5000, 10000)             # (A) sensitivity to the cut (added after the first reading)
WIN = 0.1
EVERY = 2000
GOALS = (10, 20, 50, 100, 200, 500, 1000, 1800)
SIZE = 2048                                    # fork_site_passes raises if an orbit reaches the edge
TAIL = 200
OUT = ROOT / "results/115_route_departures.json"


def routes(c):
    """{route state: {(P, m, segment)}}; segment = tuple of (offset, cell index, colour, in_trail) for every
    cell the launch reads for the first time in its last m moves."""
    half = SIZE // 2
    par = collections.defaultdict(set)
    for j, s in enumerate(c["sites"]):
        par[s["j108"]].add(j)
    ent = {}
    for P, js in par.items():
        x, y, d = c["sites"][min(js)]["state"]
        for f, b in zip(c["forks"], c["branch"]):
            if f["i"] % 2:
                continue
            for cls, p in e112.visits(b["passes"], js):
                if cls != "launch" or not (f["t"] < p[0] <= f["t"] + f["O"] + 200):
                    continue
                h = p[7]
                sb, path = e113.states_back(x, y, d, h), approach_path(x, y, d, h)
                for m in M:
                    if len(h) < m + TRAIL:
                        continue
                    trail = set(path[len(h) - m - TRAIL:len(h) - m])
                    seen, seg = set(), []
                    for o in range(m):
                        q = path[len(h) - m + o]
                        if q not in seen:
                            seen.add(q)
                            seg.append((o, (q[1] + half) * SIZE + q[0] + half, int(h[len(h) - m + o]), q in trail))
                    ent.setdefault(sb[-m], set()).add((P, m, tuple(seg)))
    return ent


def analyse(case):
    label, K, pat, _ = case
    c = json.load(open(e110.PARTS / (label.replace(":", "_") + ".json")))
    T = c["T"]
    ent = routes(c)
    states = sorted(ent)
    base = dict(label=label, group=e112.gname(c), T=T, rows=[], open=[], windows=[])
    if not states:
        return base
    odd = [f for f in c["forks"] if f["i"] % 2]
    forks = [(f["t"], f["O"]) for f in odd]
    ends = {-1: (0, T - 200), **{i: (f["t"], f["t"] + f["O"] + 200) for i, f in enumerate(odd)}}
    by_state = [collections.defaultdict(list) for _ in states]
    for k, s in enumerate(states):
        for (P, m, seg) in sorted(ent[s]):
            by_state[k][(P, m)].append(seg)
    segs = {}                                  # distinct routes per (P, m), for openness (D)
    for k in range(len(states)):
        for (P, m), v in by_state[k].items():
            if m in (100, 500, 1800):
                segs.setdefault((P, m), []).extend([[(i, col) for _, i, col, tr in seg if not tr] for seg in v])
    raw, opn = [], []

    def probe(f, t, k, grid, last):
        lo, hi = ends[f]
        if not lo < t <= hi:
            return
        if k is None:
            for (P, m), v in segs.items():
                o = sum(all(grid[i] == col for i, col in seg) for seg in v)
                opn.append((f, t, m, o, len(v)))
            return
        for (P, m), v in by_state[k].items():
            best = None
            for seg in v:                      # several launches can share the state: keep the longest match
                r = (m, None, None)
                for (o, i, col, tr) in seg:
                    if grid[i] != col:
                        r = (o, tr, t - last[i] if last[i] else None)
                        break
                if best is None or r[0] > best[0]:
                    best = r
            raw.append((f, t, P, m, k) + best)

    res = fork_site_passes(pat, T, forks, states, tail=TAIL, size=SIZE, probe=probe, probe_every=EVERY)
    # check: a pass with no wrong cell must be exactly at the site after m moves (and conversely in 113's sense)
    sites = {(s["j108"]): None for s in c["sites"]}
    at = collections.defaultdict(set)
    for f, o in [(-1, c["main"])] + list(enumerate(b for g, b in zip(c["forks"], c["branch"]) if g["i"] % 2)):
        for p in o["passes"]:
            at[(f, c["sites"][p[1]]["j108"])].add(p[0])
    chk = collections.Counter()
    rows, prev = [], {}
    for (f, t, P, m, k, off, tr, age) in raw:
        if t + m <= ends[f][1]:
            chk[(off == m, (t + m) in at[(f, P)])] += 1
        key = (f, P, m, k)
        merged = key in prev and t - prev[key] < 2 * m          # the ant circling: one pass (113)
        prev[key] = t
        if not merged and t + m <= ends[f][1]:
            rows.append((f, t, P, m, k, off, tr, age))
    base.update(rows=rows, open=opn, windows=[(f["t"], f["O"]) for f in odd],
                check={f"{a}|{b}": n for (a, b), n in chk.items()})
    return base


def ratio(cases, num, den, rng, B=2000):
    """Ratio of sums over records with a 90% bootstrap interval over records."""
    v = [(num(c), den(c)) for c in cases]
    n, d = sum(a for a, _ in v), sum(b for _, b in v)
    bs = []
    for _ in range(B):
        s = [v[rng.randrange(len(v))] for _ in v]
        sd = sum(b for _, b in s)
        if sd > 0:
            bs.append(sum(a for a, _ in s) / sd)
    bs.sort()
    return dict(num=n, den=d, ratio=n / d if d else None,
                ci90=[bs[int(.05 * (len(bs) - 1))], bs[int(.95 * (len(bs) - 1))]] if bs else None)


def progress(rows, T, B, tag):
    """(B) observed and expected numbers of passes that stay on the route for >= g moves; adds to B."""
    near = collections.defaultdict(list)
    for x in rows:
        if x[0] >= 0:
            near[(x[2], x[3], x[4])].append(x)
    for x in rows:
        kind = ("rec" if x[0] == -1 else "gen") + tag
        byorb = collections.defaultdict(list)          # weight orbits equally: one orbit can circle through often
        for g in near[(x[2], x[3], x[4])]:
            if g[0] != x[0] and abs(g[1] - x[1]) <= WIN * T:
                byorb[g[0]].append(g[5])
        if not byorb:
            continue
        B[(kind, x[3], "n")] += 1
        for g in GOALS:
            if g <= x[3]:
                B[(kind, x[3], g, "obs")] += x[5] >= g
                B[(kind, x[3], g, "exp")] += st.mean(sum(v >= g for v in q) / len(q) for q in byorb.values())


def prepare(r):
    """Per record: paired counts (A), matched progress (B), departures (C), paired openness (D)."""
    T, W = r["T"], r["windows"]
    o = dict(A=collections.Counter(), B=collections.Counter(), C=[], D=collections.Counter())
    rec = [x for x in r["rows"] if x[0] == -1]
    gen = [x for x in r["rows"] if x[0] >= 0]
    for tag, cut in ((c, c) for c in CUTS):
        for i, (t0, O) in enumerate(W):
            hi = t0 + O - cut
            for x in rec:
                if t0 < x[1] <= min(hi, T - 200):
                    o["A"][(tag, x[3], "rec")] += 1
        for x in gen:
            t0, O = W[x[0]]
            if x[1] <= min(t0 + O - cut, T - 200):
                o["A"][(tag, x[3], "gen")] += 1
    progress(r["rows"], T, o["B"], "")
    # "_cut" (added after the first reading): only passes more than CUT steps before the orbit's own launch
    progress([x for x in r["rows"] if x[1] <= (T if x[0] < 0 else sum(W[x[0]])) - CUT], T, o["B"], "_cut")
    o["C"] = [("rec" if x[0] == -1 else "gen",) + tuple(x[3:4]) + tuple(x[5:]) for x in r["rows"]]
    ot = collections.defaultdict(dict)
    for (f, t, m, k, n) in r["open"]:
        a = ot[(f, t)].setdefault(m, [0, 0])
        a[0] += k
        a[1] += n
    for (f, t), ms in ot.items():
        if f < 0 or t > min(W[f][0] + W[f][1] - CUT, T - 200) or (-1, t) not in ot:
            continue
        for m, (k, n) in ms.items():
            o["D"][(m, "gen")] += k
            o["D"][(m, "rec")] += ot[(-1, t)][m][0]
            o["D"][(m, "n")] += n
    return o


def bands(v):
    """Share of departures by age of the wrong cell."""
    n = len(v)
    b = collections.Counter("never" if a is None else "<=200" if a <= 200 else "<=2k" if a <= 2000 else
                            "<=20k" if a <= 20000 else ">20k" for a in v)
    return {k: b[k] / n for k in ("<=200", "<=2k", "<=20k", ">20k", "never")} if n else None


def main():
    cs = [c for c in e110.e104.cases() if e108.want(c[0], c[1])]
    have = {p.stem for p in e110.PARTS.glob("*.json")}
    cs = [c for c in cs if c[0].replace(":", "_") in have]
    cs.sort(key=lambda c: -(c[3] or 0))
    print(len(cs), "cases", flush=True)
    res, chk = [], collections.Counter()
    with Pool(4) as pool:
        for r in pool.imap_unordered(analyse, cs, chunksize=1):
            print("done", r["label"], len(r["rows"]), r.get("check"), flush=True)
            chk.update(r.get("check", {}))
            res.append((r["group"], r["label"], prepare(r)))
    res.sort(key=lambda r: (r[0], r[1]))
    rng = random.Random(115)
    summ = {}
    for g in sorted({r[0] for r in res}) + ["pooled"]:
        C = [r[2] for r in res if g in (r[0], "pooled")]
        s = summ[g] = dict(records=len(C), A={}, B={}, C={}, D={})
        for tag in CUTS:
            s["A"][tag] = {m: ratio(C, lambda c: c["A"][(tag, m, "rec")], lambda c: c["A"][(tag, m, "gen")], rng) for m in M}
        for kind in ("rec", "gen", "rec_cut", "gen_cut"):
            s["B"][kind] = {m: dict(n=sum(c["B"][(kind, m, "n")] for c in C),
                                    goals={go: ratio(C, lambda c: c["B"][(kind, m, go, "obs")], lambda c: c["B"][(kind, m, go, "exp")], rng)
                                           for go in GOALS if go <= m}) for m in M}
        for kind in ("rec", "gen"):
            s["C"][kind] = {}
            for m in M:
                v = [x for c in C for x in c["C"] if x[0] == kind and x[1] == m]
                dep = [x for x in v if x[2] < m]
                s["C"][kind][m] = dict(n=len(v), stayed=len(v) - len(dep),
                                       off_median=st.median([x[2] for x in v]) if v else None,
                                       trail_share=sum(x[3] for x in dep) / len(dep) if dep else None,
                                       age_trail=bands([x[4] for x in dep if x[3]]), age_debris=bands([x[4] for x in dep if not x[3]]))
        for m in (100, 500, 1800):
            n = sum(c["D"][(m, "n")] for c in C)
            s["D"][m] = dict(n=n, rec=sum(c["D"][(m, "rec")] for c in C) / n, gen=sum(c["D"][(m, "gen")] for c in C) / n,
                             ratio=ratio(C, lambda c: c["D"][(m, "rec")], lambda c: c["D"][(m, "gen")], rng)) if n else None
    print("CHECK (stayed | at site after m moves):", dict(chk))
    json.dump(dict(M=M, TRAIL=TRAIL, CUT=CUT, WIN=WIN, EVERY=EVERY, check=dict(chk), summary=summ), open(OUT, "w"), indent=1)
    f = lambda r: "%d/%.1f=%s %s" % (r["num"], r["den"], "%.2f" % r["ratio"] if r["ratio"] is not None else "-",
                                     ["%.2f" % x for x in r["ci90"]] if r["ci90"] else "")
    for g, s in summ.items():
        print("==", g, s["records"])
        for m in M:
            print(" A m", m, " | ".join("cut %d: %s" % (c, f(s["A"][c][m])) for c in CUTS))
        for kind in ("rec", "gen", "rec_cut", "gen_cut"):
            for m in M:
                b = s["B"][kind][m]
                print(" B", kind, "m", m, "n", b["n"], {go: f(r) for go, r in b["goals"].items()})
        for kind in ("rec", "gen"):
            for m in M:
                print(" C", kind, m, json.dumps(s["C"][kind][m]))
        for m, v in s["D"].items():
            print(" D", m, v and (v["n"], round(v["rec"], 3), round(v["gen"], 3), f(v["ratio"])))


if __name__ == "__main__":
    main()

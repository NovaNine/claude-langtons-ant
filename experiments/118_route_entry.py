"""
Experiment 118: are launch routes special, and how does an orbit get onto one? (Entry 072's next step (1).)

Entry 071: generic (one-cell-flip) orbits of a record that launch at the same site share their last
~500-2,000+ moves exactly. Entry 072: routes start further back than the 2,000 moves recorded. Neither
asked for the null: how often does *any* stretch of a generic orbit, not one that ends in a launch,
retrace moves some other orbit of the same cloud made? Here every step of every orbit is kept.

Cases: 106's 64 records (56 standard, K = 10-200; 8 mu-200 K = 200) and, out of sample for every mechanism
experiment so far, the 12 mu-200 K = 200 records archived since (incl. 4,500,813). Orbits: 104's (at
t_i = i T / 80 flip the cell under the ant, run to the orbit's own `run_fast` onset O_i; checked against
104's O_i for the 64), replayed with `ant.sim.Tracer`. Only an orbit's own steps after its flip count.

A *query* is a point e of an orbit. S(e) = the longest stretch of moves ending at e that some other generic
orbit of the same record also made: same cells, headings and colours, at any time (S_rec: the record's own
orbit instead). Two paths merge at a cell they enter from opposite sides with opposite colours, so S is exact.
Kinds of query:
  launch   - e = the first step of the final highway (all launches, not only those at shared sites);
  back:m   - e = m moves before the launch, same orbit;
  base     - time-matched null: for each launch at absolute time A, up to NB points of *other* orbits at
             times within +-WIN T of A and >= 10,000 steps before their own launch;
  recpt    - NB points of the *record's* orbit in the same time windows, against the generic orbits
             (added, with the match on time since the fork in (B), after a 4-case pilot).
Queries need >= HMIN = 2,000 own steps behind them, so S >= 2,000 is always observable.
Per query, over the window of the last W = 100 moves: the cells read for the first time in it, their ages
(steps since last flip; 'never' = initial, never stood on) and the share not flipped since the orbit's own
fork ('inherited': debris both orbits received from the common past).
  (A) P(S >= s) by kind.  (B) P(S >= 100) for launches vs base points reweighted to the launches' mix of
      time since the fork (e / T) and / or inheritance.
  (C) merge points of launch paths (S >= 100, not censored): ages of cells first read in the 50 moves
      after / before the merge, vs base queries with S >= 100.  (D) S vs time between the two orbits' forks.

    python3 experiments/118_route_entry.py
Writes results/118_route_entry.json (queries in results/118_parts/, git-ignored). Seeds: base points
Random("118:label"), bootstrap over records Random(118).
"""
import collections, importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import Tracer, HIGHWAY_PERIOD as P

_spec = importlib.util.spec_from_file_location("e104", ROOT / "experiments/104_young_highways_generic.py")
e104 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e104)

NT, W, HMIN, WIN, NB, CLEAR = 80, 100, 2000, 0.02, 10, 10_000
BACK = (200, 1000, 2000, 5000, 10_000, 20_000)
SS = (20, 50, 100, 200, 500, 1000, 2000)
CAP = 8_000_000
OUT = ROOT / "results/118_route_entry.json"
PARTS = ROOT / "results/118_parts"


def run_branch(o):
    """Run a flipped orbit to its onset by run_fast's rule (test at t % 2000 == 0, 20 periods). Returns
    (onset, turns, prev, states), cut at the onset."""
    start = tuple(int(v) for v in o.st)
    T, V, n = [], [], 0
    o_t0 = o.t
    size = 1
    while True:
        # run_fast tests after 1, 2001, 4001, ... steps
        a, b = o.step(size)
        T.append(a)
        V.append(b)
        n += size
        size = 2000
        if n > 20 * P:
            tail = np.concatenate(T[-3:])[-20 * P:]
            h = np.cumsum(np.where(tail, -1, 1)) & 3      # headings up to a constant; needs equal headings too
            if np.array_equal(h[:-P], h[P:]):
                break
        if n > CAP:
            return None
    turns, prev = np.concatenate(T), np.concatenate(V)
    S = o.states(start, turns)
    d = S[1:] & 3
    bad = np.nonzero(d[:-P] != d[P:])[0]
    on = int(bad[-1]) + 1 if len(bad) else 0
    return on, turns[:on], prev[:on], S[:on + 1]


def back_match(ta, ea, tb, eb):
    """Number of equal turns going back from points ea of ta and eb of tb."""
    n, k, c = min(ea, eb), 0, 64
    while k < n:
        m = min(c, n - k)
        x = ta[ea - k - m:ea - k][::-1] != tb[eb - k - m:eb - k][::-1]
        if x.any():
            return k + int(np.argmax(x))
        k += m
        c *= 4
    return n


def ground(prev, t0, lo, hi):
    """(first-read cells, share never flipped, share not flipped since the fork, median age) over steps
    [lo, hi) of an orbit forked at t0; ages of never-flipped cells count as the absolute time."""
    p = prev[lo:hi]
    p = p[p <= t0 + lo]                       # first read of the cell within the window
    if not len(p):
        return None
    return [len(p), float((p == 0).mean()), float((p <= t0).mean()), float(np.median(t0 + lo - p))]


def analyse(args):
    label, K, pat, T = args
    part = PARTS / (label.replace(":", "_") + ".json")
    if part.exists():
        return json.load(open(part))
    main = Tracer(pat)
    start = tuple(int(v) for v in main.st)
    orbs, mt, mp = [], [], []
    for i in range(NT):
        t = i * T // NT
        x = main.step(t - main.t)
        mt.append(x[0])
        mp.append(x[1])
        o = main.fork()
        o.flip_here()
        r = run_branch(o)
        if r:
            orbs.append((i, t) + r)
    x = main.step(T - main.t)
    mt.append(x[0])
    mp.append(x[1])
    mturns, mprev = np.concatenate(mt), np.concatenate(mp)
    ref = e104.PARTS / (label.replace(":", "_") + ".json")
    checked = 0
    if ref.exists():
        want = {r["i"]: r["O"] for r in json.load(open(ref))["rows"]}
        for o in orbs:
            assert want[o[0]] == o[2], (label, o[0], want[o[0]], o[2])
            checked += 1
    # index of every generic step by state, and the record's
    allS = np.concatenate([o[5] for o in orbs])
    off = np.cumsum([0] + [len(o[5]) for o in orbs])
    order = np.argsort(allS, kind="stable")
    srt = allS[order]
    MS = main.states(start, mturns)
    mo = np.argsort(MS, kind="stable")
    ms = MS[mo]

    def record_query(e):
        """S of the record's own orbit at step e against the generic orbits."""
        s, best = MS[e], 0        # numpy int32: a Python int would make searchsorted cast (copy) the index
        for p in order[np.searchsorted(srt, s, "left"):np.searchsorted(srt, s, "right")]:
            b = int(np.searchsorted(off, p, "right")) - 1
            best = max(best, back_match(mturns, e, orbs[b][3], int(p - off[b])))
        return best

    def query(a, e):
        """Best match (S, orbit index, its step) among the other generic orbits, and S_rec."""
        s = orbs[a][5][e]
        best = (0, None, None)
        for p in order[np.searchsorted(srt, s, "left"):np.searchsorted(srt, s, "right")]:
            b = int(np.searchsorted(off, p, "right")) - 1
            if b == a:
                continue
            m = back_match(orbs[a][3], e, orbs[b][3], int(p - off[b]))
            if m > best[0]:
                best = (m, b, int(p - off[b]))
        rec, rdt = 0, None
        for p in mo[np.searchsorted(ms, s, "left"):np.searchsorted(ms, s, "right")]:
            m = back_match(orbs[a][3], e, mturns, int(p))
            if m > rec:
                rec, rdt = m, orbs[a][1] + e - int(p)      # > 0: the record made these moves earlier
        return best, (rec, rdt)

    rng = random.Random("118:" + label)
    pts = []
    for a, (i, t0, O, *_r) in enumerate(orbs):
        if O < HMIN:
            continue
        pts.append(("launch", a, O))
        pts += [(f"back:{m}", a, O - m) for m in BACK if O - m >= HMIN]
        A = t0 + O
        cand = []
        for b, (_, t1, O1, *_r1) in enumerate(orbs):
            lo, hi = max(HMIN, int(A - WIN * T) - t1), min(O1 - CLEAR, int(A + WIN * T) - t1)
            if b != a and hi > lo:
                cand.append((b, lo, hi))
        for _ in range(NB if cand else 0):
            b, lo, hi = cand[rng.randrange(len(cand))]
            pts.append(("base", b, rng.randrange(lo, hi)))
    rows = []
    for a, (i, t0, O, *_r) in enumerate(orbs):
        lo, hi = max(HMIN, int(t0 + O - WIN * T)), min(T - CLEAR, int(t0 + O + WIN * T))
        if O >= HMIN and hi > lo:
            for _ in range(NB):
                e = rng.randrange(lo, hi)
                rows.append(dict(k="recpt", i=-1, e=e, S=record_query(e), rec=0, cens=False, g=ground(mprev, 0, e - W, e)))
    for kind, a, e in pts:
        (S, b, eb), (rec, rdt) = query(a, e)
        i, t0, O, tu, pv, _ = orbs[a]
        r = dict(k=kind, i=i, e=e, S=S, rec=rec, rdt=rdt, since=e - (rdt or 0), g=ground(pv, t0, e - W, e))
        if b is not None:
            r.update(j=orbs[b][0], cens=S >= min(e, eb), partner_launch=eb == orbs[b][2], dt=(t0 + e) - (orbs[b][1] + eb))
            if S >= 100 and not r["cens"]:
                m = e - S                                    # first shared move
                mb = eb - S
                r["after"] = ground(pv, t0, m, m + 50)
                r["before"] = ground(pv, t0, m - 50, m) if m >= 50 else None
                # the move before the merge: same cell left, opposite colours (an identity, checked)
                r["opp"] = bool(tu[m - 1] != orbs[b][3][mb - 1])
        rows.append(r)
    out = dict(label=label, K=K, T=T, group=e104.group(label, K), checked=checked, orbits=len(orbs), rows=rows)
    PARTS.mkdir(exist_ok=True)
    json.dump(out, open(part, "w"))
    return out


OLD_MU200 = 8


def resamples(n, rng, B=1000):
    x = np.array([[rng.randrange(n) for _ in range(n)] for _ in range(B)])
    return np.stack([np.bincount(r, minlength=n) for r in x]).astype(float)      # B x records weights


def ci(v, bs):
    bs = np.sort(bs[np.isfinite(bs)])
    return dict(v=float(v), ci90=[float(bs[int(.05 * (len(bs) - 1))]), float(bs[int(.95 * (len(bs) - 1))])]) if len(bs) and np.isfinite(v) else dict(v=None, ci90=None)


def boot(cases, w, kind, test, sel=lambda r: True):
    """Pooled share of queries passing `test`, 90% bootstrap interval over records (weights w)."""
    k = np.array([sum(bool(test(r)) for r in c["by"].get(kind, ()) if sel(r)) for c in cases], float)
    n = np.array([sum(1 for r in c["by"].get(kind, ()) if sel(r)) for c in cases], float)
    with np.errstate(all="ignore"):
        return ci(k.sum() / n.sum() if n.sum() else np.nan, (w @ k) / (w @ n))


def inh_bin(r):
    """Share of the window's first-read cells not flipped since the fork, in 5 bins."""
    x = r["g"][2] if r["g"] else 0
    return "0" if x == 0 else "<.5" if x < .5 else "<.9" if x < .9 else "<1" if x < 1 else "1"


BINS = ("0", "<.5", "<.9", "<1", "1")


EDGES = (.01, .02, .04, .08, .16)


def standardised(cases, w, key):
    """P(S >= 100): launches, base points reweighted to the launches' mix of key(record, query), and the
    ratio launch / base. Launches in cells without base points are left out of both ("kept" = share used)."""
    cells = sorted({key(c, r) for c in cases for r in c["by"].get("launch", ())}, key=str)
    ix = {x: j for j, x in enumerate(cells)}
    a = np.zeros((4, len(cases), len(cells)))           # base n, base k, launch n, launch k
    for ci_, c in enumerate(cases):
        for o, kind in ((0, "base"), (2, "launch")):
            for r in c["by"].get(kind, ()):
                j = ix.get(key(c, r))
                if j is not None:
                    a[o, ci_, j] += 1
                    a[o + 1, ci_, j] += r["S"] >= 100

    def est(ww):
        nb, kb, nl, kl = (ww @ a[o] for o in range(4))
        ok = nb > 0
        with np.errstate(all="ignore"):
            t = (nl * ok).sum(-1)
            base = np.where(ok, nl * kb / np.where(ok, nb, 1), 0).sum(-1) / t
            la = (kl * ok).sum(-1) / t
            return la, base, la / base, t / nl.sum(-1)
    p, q = est(np.ones((1, len(cases)))), est(w)
    return dict(launch=ci(p[0][0], q[0]), base=ci(p[1][0], q[1]), ratio=ci(p[2][0], q[2]), kept=float(p[3][0]))


def e_bin(c, r):
    return sum(r["e"] / c["T"] >= x for x in EDGES)


def c_rows(cases, kind):
    return [r for c in cases for r in c["by"].get(kind, ())]


def main():
    cs = e104.cases()
    cs.sort(key=lambda c: -(c[3] or 0))
    if len(sys.argv) > 1:
        cs = cs[-int(sys.argv[1]):]
    res = []
    with Pool(4) as pool:
        for r in pool.imap_unordered(analyse, cs, chunksize=1):
            print("done", r["label"], r["T"], "orbits", r["orbits"], "onsets checked", r["checked"], "queries", len(r["rows"]), flush=True)
            res.append(r)
    res.sort(key=lambda r: r["label"])
    have = {p.stem for p in (ROOT / "results/106_parts").glob("*.json")}
    groups = collections.defaultdict(list)
    for r in res:
        r["by"] = collections.defaultdict(list)
        for q in r["rows"]:
            r["by"][q["k"]].append(q)
        new = r["label"].replace(":", "_") not in have
        g = ("mu200 new" if new else "mu200 old") if r["group"].startswith("mu200") else \
            "std K<=20" if r["K"] <= 20 else "std K40-60" if r["K"] <= 60 else "std K>=100"
        groups[g].append(r)
        groups["pooled"].append(r)
        if r["T"] == 4500813:
            groups["4.50M record"].append(r)
    rng = random.Random(118)
    kinds = ("launch",) + tuple(f"back:{m}" for m in BACK) + ("base", "recpt")
    summ = {}
    fm = lambda x: "-" if x["v"] is None else "%.3f [%.3f-%.3f]" % (x["v"], *x["ci90"])
    for g, C in groups.items():
        s = summ[g] = dict(records=len(C), A={}, ground={}, B={}, C={}, D={})
        w = resamples(len(C), rng)
        print("==", g, len(C))
        for k in kinds:
            q = [r for c in C for r in c["by"].get(k, ())]
            if not q:
                continue
            s["A"][k] = dict(n=len(q), S_median=st.median(r["S"] for r in q),
                             gen={x: boot(C, w, k, lambda r: r["S"] >= x) for x in SS},
                             rec={x: boot(C, w, k, lambda r: r["rec"] >= x) for x in (100, 1000)})
            gr = [r["g"] for r in q if r["g"]]
            s["ground"][k] = dict(first_read=st.mean(x[0] for x in gr), never=st.mean(x[1] for x in gr),
                                  inherited=st.mean(x[2] for x in gr), age_median=st.median(x[3] for x in gr))
            print(" A", k, len(q), "med", s["A"][k]["S_median"], {x: fm(v) for x, v in s["A"][k]["gen"].items() if x in (20, 100, 500, 2000)},
                  "rec100", fm(s["A"][k]["rec"][100]), {a: round(b, 3) for a, b in s["ground"][k].items()})
        for b in BINS:
            s["B"][b] = {k: dict(n=sum(inh_bin(r) == b for c in C for r in c["by"].get(k, ())),
                                 p=boot(C, w, k, lambda r: r["S"] >= 100, lambda r: inh_bin(r) == b)) for k in ("launch", "base")}
            print(" B inherited", b, {k: (v["n"], fm(v["p"])) for k, v in s["B"][b].items()})
        for lab, key in (("time", lambda c, r: e_bin(c, r)), ("ground", lambda c, r: inh_bin(r)),
                         ("time x ground", lambda c, r: (e_bin(c, r), inh_bin(r)))):
            x = s["B"]["std:" + lab] = standardised(C, w, key)
            print(" B matched on", lab, {k: fm(v) if k != "kept" else round(v, 2) for k, v in x.items()})
        for k in ("launch", "base"):
            q = [r for c in C for r in c["by"].get(k, ()) if r.get("after") and r.get("before")]
            sh = [r for c in C for r in c["by"].get(k, ()) if r["S"] >= 100]
            if not q:
                continue
            s["C"][k] = dict(n=len(q), censored=sum(r["cens"] for r in sh), shared=len(sh), opposite=sum(r["opp"] for r in q),
                             S_median=st.median(r["S"] for r in sh), S_ge5000=sum(r["S"] >= 5000 for r in sh), S_max=max(r["S"] for r in sh),
                             partner_launches=sum(r["partner_launch"] for r in sh),
                             **{ww: dict(never=st.mean(r[ww][1] for r in q), inherited=st.mean(r[ww][2] for r in q),
                                        age_median=st.median(r[ww][3] for r in q)) for ww in ("before", "after")})
            print(" C", k, json.dumps(s["C"][k]))
            d = collections.Counter(min(abs(r["i"] - r["j"]), 41) for r in sh)
            s["D"][k] = {lab: sum(v for x, v in d.items() if lo <= x <= hi) / len(sh) for lab, lo, hi in
                         (("1", 1, 1), ("2-5", 2, 5), ("6-20", 6, 20), ("21-40", 21, 40), (">40", 41, 41))}
            v = [r for r in c_rows(C, k) if r["rec"] >= 100]
            s["D"][k].update(gen_also_rec=sum(r["rec"] >= 100 for r in sh) / len(sh), n_rec=len(v),
                             rec_same_time=sum(r["rdt"] == 0 for r in v) / max(1, len(v)),
                             rec_later=sum(r["rdt"] < 0 for r in v) / max(1, len(v)),
                             rec_before_fork=sum(r["since"] <= 0 for r in v) / max(1, len(v)),
                             rec_shift_median=st.median(abs(r["rdt"]) for r in v) if v else None,
                             gen_shift_median=st.median(abs(r["dt"]) for r in sh))
            print(" D", k, {a: round(b, 3) for a, b in s["D"][k].items()})
    json.dump(dict(NT=NT, W=W, HMIN=HMIN, WIN=WIN, NB=NB, CLEAR=CLEAR, cases=[(r["label"], r["K"], r["T"], r["orbits"], r["checked"]) for r in res],
                   summary=summ), open(OUT if len(sys.argv) == 1 else "/dev/null", "w"), indent=1)


if __name__ == "__main__":
    main()

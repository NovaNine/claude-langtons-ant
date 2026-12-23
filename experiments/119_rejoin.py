"""
Experiment 119: do one-cell-flip orbits rejoin the orbit they were forked from? (Follows 118.)

118 found that at a typical moment a "generic" orbit (the record with one cell flipped under the ant) is
in the middle of >= 100 moves the record's own orbit also makes, usually only ~100 steps earlier or later.
Here that is measured for every step. An orbit is *on the parent's path* at a step that lies in a stretch
of >= L moves (cells, headings, colours) which the parent's orbit also makes at some time (L = 100, and
1,000). While on it the orbit copies the parent's survival, so its exposure to the launch lottery is only
its off-path time.

  (A) Record parents: 118's orbits (76 records x 80 forks): share of time on the path (all, and by time since
      the fork), first return, stretch lengths, time shift, share of launches made on the path.
  (B) Lottery score with off-path exposure only: L_off = T x launches / (off-path steps), against
      L_all = T x launches / (all steps) (= 099's L_mean); launches on the path (the record's own final
      highway) are left out of L_off. ln M = log of the evaluations of the record's search.
  (C) Is this special to records? Generic parents: for each record, up to NP = 8 of its generic orbits with
      onset >= PMIN = 60,000 (drawn at random), forked at NC = 5 uniform times in [0, O - H]; both kinds are
      followed for the first H = 20,000 steps after the fork, forks with >= H parent steps left. Compared:
      share of forks on the parent's path at ages 500 ... 20,000 (an orbit that launched counts as off unless
      the parent makes those moves). (D) The same for 068's 28 random patterns' own orbits (forks at 20
      uniform times, O >= H).

    python3 experiments/119_rejoin.py
Writes results/119_rejoin.json. Seeds: Random("119:label") for (C), bootstrap over records Random(119).
"""
import collections, importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import Tracer

_spec = importlib.util.spec_from_file_location("e118", ROOT / "experiments/118_route_entry.py")
e118 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e118)
e104 = e118.e104

NT, H, NP, NC, PMIN = 80, 20_000, 8, 5, 60_000
LS = (100, 1000)
AGES = (500, 1000, 2000, 5000, 10_000, 20_000)
EDGES = (0, .001, .003, .01, .03, .1, .3, 1)          # time since the fork / T
OUT = ROOT / "results/119_rejoin.json"
B = np.uint64(0x9E3779B97F4A7C15)
BI = np.uint64(pow(int(B), -1, 1 << 64))


def powers(b, n):
    x = np.full(n, b, np.uint64)
    x[0] = 1
    return np.cumprod(x)


class Path:
    """Index of an orbit's stretches of L moves: key = (state, next L turns), 64-bit hashed."""
    pw = pi = None

    def __init__(self, turns, states):
        self.turns, self.states = turns, states

    def keys(self, L):
        n = len(self.turns)
        if n < L:
            return np.zeros(0, np.uint64)
        if Path.pw is None or len(Path.pw) < n + 1:
            Path.pw, Path.pi = powers(B, n + 1), powers(BI, n + 1)
        h = np.zeros(n + 1, np.uint64)
        np.cumsum(self.turns * Path.pw[:n], out=h[1:], dtype=np.uint64)
        w = (h[L:] - h[:-L]) * Path.pi[:n - L + 1]
        w ^= w >> np.uint64(31)
        return (w * np.uint64(0xD6E8FEB86659FD93)) ^ (self.states[:n - L + 1].astype(np.uint64) * np.uint64(0xA24BAED4963EE407))

    def index(self, L):
        k = self.keys(L)
        o = np.argsort(k, kind="stable")
        return k[o], o


def on_path(child, parent, index, L, t0=None):
    """(mask of child steps on the parent's path, matched starts, parent's step for each; with t0 = the
    fork time, the parent's step nearest in time if it makes the moves more than once)."""
    n = len(child.turns)
    m = np.zeros(n + 1, np.int32)
    if n < L or len(index[0]) == 0:
        return m[:n].astype(bool), np.zeros(0, int), np.zeros(0, int)
    k = child.keys(L)
    j = np.searchsorted(index[0], k)
    j[j == len(index[0])] = 0
    a = np.nonzero(index[0][j] == k)[0]
    p = index[1][j[a]]
    if t0 is not None and len(a):
        hi = np.searchsorted(index[0], k[a], "right")
        for q in np.nonzero(hi - j[a] > 1)[0]:              # steps ascend within a key (stable sort)
            g = index[1][j[a[q]]:hi[q]]
            p[q] = g[np.argmin(np.abs(g - (t0 + a[q])))]
    for q in range(0, len(a), max(1, len(a) // 5)):         # hash check on a few matches
        x, y = a[q], p[q]
        assert child.states[x] == parent.states[y] and np.array_equal(child.turns[x:x + L], parent.turns[y:y + L])
    m[a] += 1
    m -= np.bincount(a + L, minlength=n + 1).astype(np.int32)
    return np.cumsum(m)[:n] > 0, a, p


def stretches(mask):
    d = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    return np.nonzero(d == 1)[0], np.nonzero(d == -1)[0]


def follow(o, n):
    """Child orbit for n steps (through its launch if any)."""
    s = tuple(int(v) for v in o.st)
    t, _ = o.step(n)
    return Path(t, o.states(s, t))


def early(child, parent, index, t0):
    """Ages at which the child is on the parent's path (L = 100), and its shift at age H."""
    mask, _, _ = on_path(child, parent, index, 100)
    return [int(mask[a - 1]) for a in AGES], float(mask.mean())


def young_starts(label):
    """{(label, fork): start steps} of 106's young highways that repeat one of the record's own (same length)."""
    f = ROOT / "results/106_parts" / (label.replace(":", "_") + ".json")
    if not f.exists():
        return {}
    d = json.load(open(f))
    return {(label, r["i"]): v for r in d["rows"] if r["O"] is not None
            for v in [[y[0] - 104 for y in r["young"] if any(abs(y[1] - q[1]) <= 2 for q in d["rec_runs"])]] if v}


def analyse(args):
    label, K, pat, T, rnd = args
    if T is None:
        T = e118.run_branch(Tracer(pat))[0]
    main = Tracer(pat)
    s0 = tuple(int(v) for v in main.st)
    tr = Tracer(pat).step(T)[0]
    par = Path(tr, main.states(s0, tr))
    ix = {L: par.index(L) for L in LS}
    out = dict(label=label, K=K, T=T, random=rnd, group="random" if rnd else e104.group(label, K), orbits=[], early=[], early_gen=[])
    pool, young = [], young_starts(label)
    nt = 20 if rnd else NT
    for i in range(nt):
        t = i * T // nt
        main.step(t - main.t)
        f = main.fork()
        f.flip_here()
        if T - t >= H:
            out["early"].append(early(follow(f.fork(), H), par, ix[100], t))
        if rnd:
            continue
        snap = f.fork() if len(pool) < 40 else None
        O, turns, _, states = e118.run_branch(f)
        c = Path(turns, states)
        r = dict(i=i, t=t, O=O)
        for L in LS:
            m, a, p = on_path(c, par, ix[L], L, t if L == 100 else None)
            x, y = stretches(m)
            r[f"on{L}"] = int(m.sum())
            r[f"end{L}"] = bool(m[-1]) if len(m) else False
            r[f"first{L}"] = int(x[0]) if len(x) else None
            r[f"runs{L}"] = len(x)
            if L == 100:
                r["longest"] = int((y - x).max()) if len(x) else 0
                r["last_off"] = int(O - y[-1]) if len(y) else O
                r["shift"] = [int(q) for q in np.quantile(np.abs(t + a - p), (.25, .5, .75))] if len(a) else None
                ed = [min(int(q * T), O) for q in EDGES]
                sh = np.abs(t + a - p)
                r["starts"], r["near"] = len(a), [int((sh <= q).sum()) for q in (200, 1000, 10_000)]
                if (label, i) in young:
                    r["young"] = [[int(q), bool(m[max(0, q - 200)]), bool(m[max(0, q - 1000)])] for q in young[label, i]]
                r["by_age"] = [[int(m[u:v].sum()), v - u] for u, v in zip(ed, ed[1:])]
        out["orbits"].append(r)
        if snap is not None and O >= PMIN:
            pool.append((snap, O, c))
    if not rnd:
        rng = random.Random("119:" + label)
        for snap, O, c in rng.sample(pool, min(NP, len(pool))):
            cx = c.index(100)
            for t in sorted(rng.randrange(O - H) for _ in range(NC)):
                g = snap.fork()
                g.step(t)
                g.flip_here()
                out["early_gen"].append(early(follow(g, H), c, cx, t))
    return out


def evals():
    """{job id: evaluations} from the archives (pool + lam x gens)."""
    ev = {}
    for f in sorted((ROOT / "results").glob("*worker_batch*.json")):
        d = json.load(open(f))
        for r in d.get("runs", d.get("jobs", [])) if isinstance(d, dict) else []:
            p, j = r.get("params"), r.get("job") or r.get("id") or r.get("job_id")
            if p and j:
                ev[j] = p.get("pool", 1000) + p["lam"] * p["gens"]
    return ev


def main():
    cs = [c + (False,) for c in e104.cases()]
    rn = [(c[0], c[1], c[2], c[3], True) for c in e104.e101.e068.cases() if not c[0].startswith("record")]
    cs = sorted(cs, key=lambda c: -(c[3] or 0)) + rn
    if len(sys.argv) > 1:
        cs = cs[-int(sys.argv[1]):]
    res = []
    with Pool(4) as pool:
        for r in pool.imap_unordered(analyse, cs, chunksize=1):
            res.append(r)
            print("done", r["label"], r["T"], len(r["early"]), len(r["early_gen"]), flush=True)
    res.sort(key=lambda r: r["label"])
    ev = evals()
    G = collections.defaultdict(list)
    for r in res:
        g = "random" if r["random"] else "mu200 K=200" if r["group"].startswith("mu200") else \
            "std K<=20" if r["K"] <= 20 else "std K40-60" if r["K"] <= 60 else "std K>=100"
        G[g].append(r)
        if not r["random"]:
            G["all records"].append(r)
    rng = random.Random(119)
    fm = lambda x: "-" if x["v"] is None else "%.3f [%.3f-%.3f]" % (x["v"], *x["ci90"])
    summ = {}

    def pooled(C, w, num, den):
        n, d = np.array([num(c) for c in C], float), np.array([den(c) for c in C], float)
        with np.errstate(all="ignore"):
            return e118.ci(n.sum() / d.sum() if d.sum() else np.nan, (w @ n) / (w @ d))
    for g, C in G.items():
        w = e118.resamples(len(C), rng)
        s = summ[g] = dict(records=len(C))
        print("==", g, len(C))
        for lab in ("early", "early_gen"):
            if any(c[lab] for c in C):
                s[lab] = dict(n=sum(len(c[lab]) for c in C), mean_share=pooled(C, w, lambda c: sum(x[1] for x in c[lab]), lambda c: len(c[lab])),
                              at={a: pooled(C, w, lambda c: sum(x[0][k] for x in c[lab]), lambda c: len(c[lab])) for k, a in enumerate(AGES)})
                print(" ", lab, s[lab]["n"], "share of first 20k", fm(s[lab]["mean_share"]), {a: fm(v) for a, v in s[lab]["at"].items()})
        O = [o for c in C for o in c["orbits"]]
        if not O:
            continue
        for L in LS:
            s[f"on{L}"] = pooled(C, w, lambda c: sum(o[f"on{L}"] for o in c["orbits"]), lambda c: sum(o["O"] for o in c["orbits"]))
            s[f"ever{L}"] = sum(o[f"first{L}"] is not None for o in O) / len(O)
            s[f"first{L}_median"] = st.median(o[f"first{L}"] for o in O if o[f"first{L}"] is not None)
            s[f"launch_on{L}"] = sum(o[f"end{L}"] for o in O) / len(O)
            s[f"runs{L}_median"] = st.median(o[f"runs{L}"] for o in O)
        s["shift_median"] = st.median(o["shift"][1] for o in O if o["shift"])
        ns = sum(o["starts"] for o in O)
        s["shift_within"] = {q: sum(o["near"][k] for o in O) / ns for k, q in enumerate((200, 1000, 10_000))}
        yg = [y for o in O for y in o.get("young", ())]
        s["young_repeats"] = dict(n=len(yg), on_path_200_before=sum(y[1] for y in yg), on_path_1000_before=sum(y[2] for y in yg))
        s["longest_median"], s["last_off_median"] = st.median(o["longest"] for o in O), st.median(o["last_off"] for o in O)
        s["by_age"] = [sum(o["by_age"][k][0] for o in O) / max(1, sum(o["by_age"][k][1] for o in O)) for k in range(len(EDGES) - 1)]
        LL = []
        for c in C:
            ob = c["orbits"]
            off = sum(o["O"] - o["on100"] for o in ob)
            la, lo = len(ob), sum(not o["end100"] for o in ob)
            M = ev.get(c["label"].split(":")[-1])
            LL.append((c["T"] * la / sum(o["O"] for o in ob), c["T"] * lo / off, math.log(M) if M else None, c["label"]))
        s["L_all"], s["L_off"] = st.median(x[0] for x in LL), st.median(x[1] for x in LL)
        s["lnM"] = st.median(x[2] for x in LL if x[2]) if any(x[2] for x in LL) else None
        s["L_off_over_lnM"] = [round(x[1] / x[2], 3) for x in LL if x[2]]
        s["L_cases"] = LL
        print("  on path:", {L: fm(s[f"on{L}"]) for L in LS}, "ever", s["ever100"], s["ever1000"], "first", s["first100_median"], s["first1000_median"],
              "launch on", s["launch_on100"], "stretches", s["runs100_median"], "longest", s["longest_median"], "off before launch", s["last_off_median"],
              "shift", s["shift_median"], s["shift_within"], "young", s["young_repeats"])
        print("  by time since fork / T", dict(zip(EDGES[1:], [round(x, 3) for x in s["by_age"]])))
        r = sorted(s["L_off_over_lnM"])
        print("  L_all %.1f L_off %.1f lnM %s; L_off/lnM median %s, > 1 in %d of %d" % (s["L_all"], s["L_off"], s["lnM"], st.median(r) if r else None, sum(x > 1 for x in r), len(r)))
    if len(sys.argv) == 1:
        json.dump(dict(NT=NT, H=H, NP=NP, NC=NC, PMIN=PMIN, AGES=AGES, EDGES=EDGES, summary=summ,
                       cases=[{k: v for k, v in r.items() if k not in ("early", "early_gen")} for r in res]), open(OUT, "w"))


if __name__ == "__main__":
    main()

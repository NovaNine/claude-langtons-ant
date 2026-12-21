"""
Experiment 112: how the ant arrives at a launch site. (Entry 070's next step (1).)

Entry 070 (experiment 110) split every visit to a launch site (an exact ant state (x, y, d))
into: launch; *approach* failure (all footprint cells the reference launch reads are right
except some that the reference's own last 200 steps wrote, typically the cell under the ant
(k = 0) or just behind it (k = 1-3)); and *static* failure (older debris wrong). Even at an
open site (static footprint right) only ~36-64% of generic visits launched. Here we record the
ant's last H = 200 turns before every pass (`fork_site_gates(..., history=H)`), which fixes
its last 200 moves exactly (`approach_path`), and ask:

  (a) Do launching arrivals share a path? For each visit, S = the longest common suffix of its
      turn string with the turn string of any *library* launch at the same site (same end state,
      so S equal turns = the same last S cells and moves). Distribution of S for launches,
      approach failures and static failures, record vs generic.
  (b) P(launch | open visit, S >= m) for m = 0 .. 200: is a site effectively "state + short
      path"? Note the tautology: if the last S moves equal a launch's and they cover every
      approach cell that launch wrote, the approach cells are right, so long S must launch.
      What is informative is how short a suffix suffices, and how many launching suffixes exist.
  (c) The k = 0 failures: was the site cell itself (under the ant on arrival) stood on in the
      ant's last 200 steps? Count passes over it, launches vs approach failures.
  (d) Records: are their open visits' paths farther from launching paths than generic ones?

Library: in the default run, the launches of all *other* generic orbits of the same record
(leave-own-orbit-out); with `holdout` (108's held-out sites, chosen from even-indexed orbits),
the launches of even-indexed orbits, and visits are counted in odd-indexed orbits and the
record only.

Cases and sites exactly 110's (std K = 20 x8, std K = 200 x8, mu-200 K = 200 x8; cluster + own
sites, traps skipped; 80 one-flip generic orbits per record).

    python3 experiments/112_site_approach.py
    python3 experiments/112_site_approach.py holdout
    H=2000 python3 experiments/112_site_approach.py [holdout]     (2,000-turn histories; suffix _h2000)
Writes results/112_site_approach.json (/ _holdout.json); per-case parts in results/112_parts*/
(not committed, git-ignored; regenerated in ~2 min). Deterministic (no RNG).
"""
import collections, functools, importlib.util, json, os, pathlib, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import ant.sim as sim
from ant.sim import approach_path

_spec = importlib.util.spec_from_file_location("e110", ROOT / "experiments/110_site_gates.py")
e110 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e110)       # reads sys.argv for 'holdout' itself
e108 = e110.e108

H = int(os.environ.get("H", 200))     # added after the first reading: H=2000 (how far back do shared paths go?)
HOLDOUT = e110.HOLDOUT
_sfx = ("_holdout" if HOLDOUT else "") + (f"_h{H}" if H != 200 else "")
OUT = ROOT / f"results/112_site_approach{_sfx}.json"
e110.PARTS = ROOT / f"results/112_parts{_sfx}"
e110.fork_site_gates = functools.partial(sim.fork_site_gates, history=H)
MS = tuple(m for m in (0, 1, 2, 3, 5, 10, 20, 30, 50, 100, 150, 200, 300, 500, 1000, 1500, 2000) if m <= H)


def analyse(c):
    """Module-level wrapper (Pool cannot pickle importlib-loaded functions)."""
    return e110.analyse(c)


_HW = None


def hw_suffix(h):
    """(Added after the first reading.) Length of the longest suffix of h that is a stretch of the
    highway's own turn word (any phase). A launching pass is often reached already ~30+ steps into
    highway motion, and every highway shares that word, so S must be read beyond this part."""
    global _HW
    if _HW is None:
        _HW = "".join(str(c) for c in sim.highway_turns()) * (len(h) // sim.HIGHWAY_PERIOD + 3)
    lo, hi = 0, len(h)
    while lo < hi:
        m = (lo + hi + 1) // 2
        if h[len(h) - m:] in _HW:
            lo = m
        else:
            hi = m - 1
    return lo


def suffix(a, b):
    n = min(len(a), len(b))
    k = 0
    while k < n and a[-1 - k] == b[-1 - k]:
        k += 1
    return k


def visits(passes, js):
    """Visits (passes < GAP apart merged, as 108/110) to one site with sub-sites js. Returns
    [(cls, pass), ...]; cls 'launch' (pass = the launching pass), 'approach' or 'static' (pass =
    the first pass's sub-site entry closest to open, as 110)."""
    ps = sorted(p for p in passes if p[1] in js)
    groups = []
    for p in ps:
        if groups and p[0] - groups[-1][-1][0] < e110.GAP:
            groups[-1].append(p)
        else:
            groups.append([p])
    out = []
    for g in groups:
        ln = [p for p in g if p[3] == 0]
        if ln:
            out.append(("launch", ln[0]))
            continue
        first = [p for p in g if p[0] == g[0][0]]
        rep = min(first, key=lambda p: (p[4], p[3]))
        out.append(("approach" if rep[4] == 0 else "static", rep))
    return out


def per_case(c):
    """All visits of one case with their suffix statistics."""
    T = c["T"]
    par = collections.defaultdict(list)
    for j, s in enumerate(c["sites"]):
        par[s["j108"]].append(j)
    orbs = [("rec", -1, 0, T - 200, c["main"])] + [("gen", f["i"], f["t"], f["t"] + f["O"] + 200, b)
                                                  for f, b in zip(c["forks"], c["branch"])]
    rows = []
    for P, js in par.items():
        sk = c["sites"][js[0]]["kind"]
        x, y, d = c["sites"][js[0]]["state"]
        V = []
        for kind, oi, t0, t1, o in orbs:
            for cls, p in visits(o["passes"], set(js)):
                if t0 < p[0] <= t1:
                    V.append((kind, oi, cls, p))
        if HOLDOUT:
            lib = [(oi, p[7]) for kind, oi, cls, p in V if kind == "gen" and oi % 2 == 0 and cls == "launch"]
            V = [v for v in V if v[0] == "rec" or v[1] % 2 == 1]
        else:
            lib = [(oi, p[7]) for kind, oi, cls, p in V if kind == "gen" and cls == "launch"]
        for kind, oi, cls, p in V:
            h = p[7]
            S = max((suffix(h, lh) for li, lh in lib if li != oi), default=-1)   # -1: empty library
            path = approach_path(x, y, d, h)
            on_site = sum(1 for q in path if q == (x, y))
            last_on = next((len(path) - i for i, q in reversed(list(enumerate(path))) if q == (x, y)), None)
            rows.append(dict(site=P, sk=sk, kind=kind, cls=cls, S=S, hw=hw_suffix(h), nlib=len(lib), depth=p[2],
                             on_site=on_site, last_on=last_on, h=h))
    return rows


def gname(c):
    return c["group"] if c["group"].startswith("mu200") else f"std:K{c['K']}"


def q(v, f):
    v = sorted(v)
    return v[int(f * (len(v) - 1))] if v else None


def summarise(rows):
    out = {}
    by = collections.defaultdict(list)
    for r in rows:
        by[(r["g"], r["sk"], r["kind"])].append(r)
    for (g, sk, kind), rs in sorted(by.items()):
        rs = [r for r in rs if r["S"] >= 0]
        o = dict(n=len(rs))
        for cls in ("launch", "approach", "static"):
            v = [r["S"] for r in rs if r["cls"] == cls]
            o[cls] = dict(n=len(v), S_median=st.median(v) if v else None, S_q25=q(v, .25), S_q75=q(v, .75),
                          S_ge20=sum(s >= 20 for s in v), S_geH=sum(s >= H for s in v),
                          hw_median=st.median([r["hw"] for r in rs if r["cls"] == cls]) if v else None,
                          beyond_hw_gt5=sum(r["S"] - r["hw"] > 5 for r in rs if r["cls"] == cls),
                          on_site_median=st.median([r["on_site"] for r in rs if r["cls"] == cls]) if v else None,
                          site_in_path=sum(r["on_site"] > 0 for r in rs if r["cls"] == cls))
        # (b) open visits only (launch + approach): P(launch | S >= m)
        op = [r for r in rs if r["cls"] != "static"]
        o["p_launch_given_S"] = {m: [sum(r["cls"] == "launch" for r in op if r["S"] >= m), sum(r["S"] >= m for r in op)] for m in MS}
        o["p_launch_given_S_lt"] = {m: [sum(r["cls"] == "launch" for r in op if r["S"] < m), sum(r["S"] < m for r in op)] for m in MS[1:]}
        # (c) approach failures: depth 0 (under the ant) vs 1-3 vs 4+, and whether the site cell was in the path
        ap = [r for r in rs if r["cls"] == "approach"]
        o["approach_depth"] = {lab: dict(n=len(a), site_in_path=sum(r["on_site"] > 0 for r in a),
                                         last_on_median=st.median([r["last_on"] for r in a if r["last_on"]]) if any(r["last_on"] for r in a) else None)
                               for lab, a in (("k0", [r for r in ap if r["depth"] == 0]), ("k1-3", [r for r in ap if 1 <= r["depth"] <= 3]),
                                              ("k4+", [r for r in ap if r["depth"] >= 4]))}
        la = [r for r in rs if r["cls"] == "launch"]
        o["launch_last_on_median"] = st.median([r["last_on"] for r in la if r["last_on"]]) if any(r["last_on"] for r in la) else None
        out[f"{g}:{sk}:{kind}"] = o
    return out


def distinct_paths(rows):
    """(Per group, cluster sites, generic launches) how many distinct launching suffixes of length m
    a site has, relative to its number of launches: few distinct = 'state + short path'."""
    out = {}
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        if r["kind"] == "gen" and r["cls"] == "launch" and r["sk"] == "cluster":
            by[r["g"]][(r["label"], r["site"])].append(r["h"])
    for g, sites in sorted(by.items()):
        o = {}
        for m in tuple(m for m in (5, 10, 20, 50, 100, 200, 500, 1000, 2000) if m <= H):
            nl = sum(len(v) for v in sites.values())
            nd = sum(len({h[-m:] for h in v}) for v in sites.values())
            top = sum(collections.Counter(h[-m:] for h in v).most_common(1)[0][1] for v in sites.values())
            o[m] = dict(launches=nl, distinct=nd, modal=top)
        out[g] = o
    return out


def main():
    cs = [c for c in e110.e104.cases() if e108.want(c[0], c[1])]
    have = {p.stem for p in e108.PARTS.glob("*.json")}
    cs = [c for c in cs if c[0].replace(":", "_") in have]
    cs.sort(key=lambda c: -(c[3] or 0))
    print(len(cs), "cases", "holdout" if HOLDOUT else "", flush=True)
    rows = []
    with Pool(4) as pool:
        for c in pool.imap_unordered(analyse, cs, chunksize=1):
            print("done", c["label"], "verify", c["verify"], flush=True)
            for r in per_case(c):
                r["g"], r["label"] = gname(c), c["label"]
                rows.append(r)
    rows.sort(key=lambda r: (r["g"], r["label"], r["site"], r["kind"], r["cls"], r["S"], r["h"]))
    summ = summarise(rows)
    for k, v in summ.items():
        print("SUMMARY", k, json.dumps(v))
    dp = distinct_paths(rows)
    for k, v in dp.items():
        print("PATHS", k, json.dumps(v))
    json.dump(dict(HOLDOUT=HOLDOUT, H=H, summary=summ, distinct_paths=dp,
                   visits=[{k: r[k] for k in ("g", "label", "site", "sk", "kind", "cls", "S", "hw", "nlib", "depth", "on_site", "last_on")} for r in rows]),
              open(OUT, "w"), indent=0)


if __name__ == "__main__":
    main()

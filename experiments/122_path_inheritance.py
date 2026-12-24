"""
Experiment 122: do the optimiser's children inherit their parents' *paths*? (Entry 073's next step (2).)

Uses 121's replays (8 standard jobs, K = 20-100, first 300-400 generations). Every pattern is replayed in
the window's absolute frame up to its onset. A step of a child is *on a parent's path* if it lies in a
stretch of >= L moves (cells, headings, colours) which that parent's orbit also makes before the parent's
own onset, at any time (119's `on_path`; L = 100, and 1,000 as a check). "On" below = on either parent's.

  (A) Sharing: share of a child's steps on its parents' paths, for ordinary children and improvers (onset
      above both parents'), by distance to the nearer parent. Null: the path of the final best of the *other*
      seed's job at the same K (same window, unrelated pattern).
  (B) Protection: at every multiple of STEP = 5,000 steps of an ordinary child, is the ant on a parent's
      path, and does the child launch within the next STEP? Hazard on vs off, with the off hazard also
      restricted to children that were on path earlier. "On path" could merely mark children of better
      stock, so the on / off ratio is also given Mantel-Haenszel-pooled over strata (job, age / Tp bin,
      distance to the nearer parent), and "parted" rows leave out the stretch before the child's path first
      departs from its parent's (child and parent are the same orbit there). (F) What copying buys an improver: with the ordinary children's hazards
      per (age bin, on / off), its expected log-risk as it ran, and if its on-path time had been off-path.
  (C) Landmarks: among ordinary children alive at f x (better parent's onset), does the share on path in
      [f/2, f] predict surviving to 2f?
  (D) Improvers: how much of the run is copied, how far into the parent's run the copying reaches, and how
      many steps are new; and (added after the first reading) whether improvements are trivial: moves made
      before the paths first part, and improvers that end with the *parent's own* launch, reached later. Matched control for the improvers' share: ordinary children cut at the same age
      are compared over the same first f x Tp steps (improvers survive by definition, so whole-run shares are
      not comparable).
  (E) Lineage of each job's final best: chain of ancestors (at each link the parent whose path covers more
      of the child); for each step of the final path, the earliest chain ancestor that already made it.

    python3 experiments/122_path_inheritance.py
Writes results/122_path_inheritance.json (per-child rows in results/121_parts/, git-ignored).
Seeds: improver subsample Random("122:job"); bootstrap over (job, 20-generation block) Random(122).
"""
import collections, importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import Tracer
from compute.crossover import unpack

_spec = importlib.util.spec_from_file_location("e119", ROOT / "experiments/119_rejoin.py")
e119 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e119)

PARTS = ROOT / "results/121_parts"
OUT = ROOT / "results/122_path_inheritance.json"
LS, STEP, FS, MAXWIN = (100, 1000), 5000, (.05, .1, .2, .4), 150


def orbit(h, K, O, cache, index=True):
    if h not in cache:
        if len(cache) > 30:
            cache.pop(next(iter(cache)))
        o = Tracer(unpack(h, K))
        s = tuple(int(v) for v in o.st)
        t, _ = o.step(O)
        p = e119.Path(t, o.states(s, t))
        cache[h] = (p, {L: p.index(L) for L in LS} if index else None)
    return cache[h]


def children(args):
    """Path measures for a chunk of 121's rows of one job."""
    job, K, rows, null = args
    cache, out = {}, []
    for r in rows:
        O, Tp = r["O"], max(r["Oa"], r["Ob"])
        c, _ = orbit(r["m"], K, O, {}, False)
        par = [orbit(r[q], K, r["O" + q], cache) for q in "ab"]
        on, reach = {}, 0.0
        for L in LS:
            ms = [e119.on_path(c, p, ix[L], L) for p, ix in par]
            on[L] = ms[0][0] | ms[1][0]
            if L == 100:
                for (m, a, p), q in zip(ms, "ab"):
                    if len(p):
                        reach = max(reach, float(p.max() + L) / r["O" + q])
        m = on[100]
        pre = 0                                             # identical start: moves shared before the paths first part
        for p, _ in par:
            n = min(O, len(p.turns))
            x = c.turns[:n] != p.turns[:n]
            pre = max(pre, int(np.argmax(x)) if x.any() else n)
        np_, nix = orbit(null[0], K, null[1], cache)
        idx = np.nonzero(m)[0]
        cs = np.concatenate([[0], np.cumsum(m)])
        g = np.arange(STEP, O, STEP)
        lm = []
        for f in FS:
            x = int(f * Tp)
            lm.append(None if O <= x or x < 200 else [float((cs[x] - cs[x // 2]) / (x - x // 2)), float(cs[x] / x), O >= 2 * x])
        out.append(dict(job=job, K=K, gen=r["gen"], O=O, Tp=Tp, win=r["win"], samp=r["samp"],
                        d=min((int(r["m"], 16) ^ int(r[q], 16)).bit_count() for q in "ab"),
                        on100=int(m.sum()), on1000=int(on[1000].sum()), null=int(e119.on_path(c, np_, nix[100], 100)[0].sum()),
                        first=int(idx[0]) if len(idx) else None, last=int(idx[-1]) + 1 if len(idx) else 0, reach=reach, pre=pre, end_on=bool(m[-1]),
                        # (B): [on at t, launched within STEP, on path at some earlier step] on the STEP grid
                        haz=[[int(m[t]), int(O <= t + STEP), int(cs[t] > 0)] for t in g], lm=lm))
    return out


def lineage(args):
    job, d, null = args
    K, tree, cache = d["K"], d["tree"], {}
    x, chain = d["best"], []
    while True:
        g, s, a, b = tree[x]
        link = dict(gen=g, O=s, h=x)
        chain.append(link)
        if a is None:
            break
        c, _ = orbit(x, K, s, {}, False)
        cov = []
        for q in (a, b):
            p, ix = orbit(q, K, tree[q][1], cache)
            cov.append((int(e119.on_path(c, p, ix[100], 100)[0].sum()), q))
        cov.sort(reverse=True)
        link.update(on_parent=cov[0][0] / s, on_other=cov[1][0] / s, Op=tree[cov[0][1]][1])
        x = cov[0][1]
    # age of each step of the final path: the oldest chain ancestor that made it
    f, _ = orbit(chain[0]["h"], K, chain[0]["O"], {}, False)
    n = chain[0]["O"]
    age = {L: np.zeros(n, int) for L in LS}                # 0 = the final pattern itself
    for i, l in enumerate(chain[1:], 1):
        p, ix = orbit(l["h"], K, l["O"], {})
        l["on_final"] = 0.0
        for L in LS:
            m = e119.on_path(f, p, ix[L], L)[0]
            age[L][m] = i
            if L == 100:
                l["on_final"] = float(m.mean())
    p, ix = orbit(null[0], K, null[1], {})
    nl = float(e119.on_path(f, p, ix[100], 100)[0].mean())
    out = dict(job=job, K=K, links=[{k: v for k, v in l.items() if k != "h"} for l in chain], null=nl)
    for L in LS:
        a = age[L]
        T = [l["O"] for l in chain]
        out[f"age{L}"] = dict(new_in_final=float((a == 0).mean()),
                              made_by_ancestor_with_onset_below={q: float(np.isin(a, [i for i in range(1, len(T)) if T[i] < q * n]).mean()) for q in (.25, .5, .75)},
                              share_first_made=[float(v) for v in np.bincount(a, minlength=len(T)) / n])
    return out


def ratio_ci(rows, num, den, rng, B=1000):
    """Pooled sum(num) / sum(den), 90% bootstrap over (job, 20-generation block)."""
    bl = collections.defaultdict(lambda: [0.0, 0.0])
    for r in rows:
        b = bl[r["job"], r["gen"] // 20]
        b[0] += num(r)
        b[1] += den(r)
    v = np.array(list(bl.values()))
    if not len(v) or v[:, 1].sum() == 0:
        return None
    w = np.stack([np.bincount([rng.randrange(len(v)) for _ in v], minlength=len(v)) for _ in range(B)])
    with np.errstate(all="ignore"):
        q = (w @ v[:, 0]) / (w @ v[:, 1])
    q = np.sort(q[np.isfinite(q)])
    return [float(v[:, 0].sum() / v[:, 1].sum()), float(q[int(.05 * len(q))]), float(q[int(.95 * len(q)) - 1])]


fm = lambda x: "-" if x is None else "%.4g [%.3g-%.3g]" % tuple(x)


AGE = (.1, .3, 1.0)                 # age / Tp bin edges


def d_bin(r):
    return 0 if r["d"] <= 3 else 1 if r["d"] <= max(3, .05 * r["K"] ** 2) else 2


def windows(r, parted=False):
    """(age bin, on, launched) for every STEP window of a child (`parted`: only after the paths first part)."""
    return [(sum((n + 1) * STEP / r["Tp"] >= x for x in AGE), h[0], h[1]) for n, h in enumerate(r["haz"]) if not parted or (n + 1) * STEP >= r["pre"]]


def mh_ratio(rows, rng, B=1000, parted=False):
    """Mantel-Haenszel risk ratio on / off over strata (job, age bin, distance bin), 90% block bootstrap."""
    strata, blocks, c = {}, {}, collections.Counter()
    for r in rows:
        b = blocks.setdefault((r["job"], r["gen"] // 20), len(blocks))
        for a, on, l in windows(r, parted):
            s = strata.setdefault((r["job"], a, d_bin(r)), len(strata))
            c[b, s, on, 0] += 1
            c[b, s, on, 1] += l
    if not c:
        return None
    a = np.zeros((len(blocks), len(strata), 2, 2))
    for k, v in c.items():
        a[k] = v

    def est(w):
        x = np.tensordot(w, a, 1)
        n1, k1, n0, k0 = x[..., 1, 0], x[..., 1, 1], x[..., 0, 0], x[..., 0, 1]
        N = np.maximum(n1 + n0, 1)
        with np.errstate(all="ignore"):
            return (k1 * n0 / N).sum(-1) / (k0 * n1 / N).sum(-1)
    m = len(blocks)
    w = np.stack([np.bincount([rng.randrange(m) for _ in range(m)], minlength=m) for _ in range(B)]).astype(float)
    q = est(w)
    q = np.sort(q[np.isfinite(q)])
    return [float(est(np.ones((1, m)))[0]), float(q[int(.05 * len(q))]), float(q[int(.95 * len(q)) - 1])] if len(q) else None


def copying_value(samp, win):
    n = collections.Counter()
    for r in samp:
        for a, on, l in windows(r):
            n[a, on, 0] += 1
            n[a, on, 1] += l
    h = {(a, on): (n[a, on, 1] / n[a, on, 0] if n[a, on, 0] else None) for a in range(4) for on in (0, 1)}
    # -ln(1 - hazard); bins without data (or with hazard 1) fall back to the previous age bin
    H = {}
    for on in (0, 1):
        last = 0.0
        for a in range(4):
            if h[a, on] is not None and h[a, on] < 1 and n[a, on, 0] >= 20:
                last = -math.log(1 - h[a, on])
            H[a, on] = last
    as_run = [sum(H[a, on] for a, on, _ in windows(r)) for r in win]
    off = [sum(H[a, 0] for a, on, _ in windows(r)) for r in win]
    return dict(windows={f"{a}:{'on' if on else 'off'}": (n[a, on, 0], h[a, on]) for a in range(4) for on in (0, 1)},
                log_risk_as_run=st.median(as_run), log_risk_if_off=st.median(off), saved_median=st.median(y - x for x, y in zip(as_run, off)),
                saved_quartiles=[float(q) for q in np.quantile([y - x for x, y in zip(as_run, off)], (.25, .75))])


def summarise(rows, rng):
    S = {}
    samp, win = [r for r in rows if r["samp"]], [r for r in rows if r["win"]]
    S["n"] = dict(ordinary=len(samp), improvers=len(win))
    S["A"] = {}
    strata = dict(all=lambda r: True, near=lambda r: r["d"] <= 3, mid=lambda r: 3 < r["d"] <= .05 * r["K"] ** 2, far=lambda r: r["d"] > max(3, .05 * r["K"] ** 2))
    for k, c in strata.items():
        for lab, R in (("ordinary", samp), ("improvers", win)):
            q = [r for r in R if c(r)]
            if q:
                S["A"][f"{lab}:{k}"] = dict(n=len(q), on100=ratio_ci(q, lambda r: r["on100"], lambda r: r["O"], rng), on1000=ratio_ci(q, lambda r: r["on1000"], lambda r: r["O"], rng),
                                            null=ratio_ci(q, lambda r: r["null"], lambda r: r["O"], rng), median_child_share=st.median(r["on100"] / r["O"] for r in q),
                                            ever=sum(r["first"] is not None for r in q) / len(q))
    S["B"] = {}
    for lab, sel in (("on", lambda h: h[0]), ("off", lambda h: not h[0]), ("off, on earlier", lambda h: not h[0] and h[2]), ("off, never on", lambda h: not h[0] and not h[2])):
        S["B"][lab] = dict(n=sum(1 for r in samp for h in r["haz"] if sel(h)),
                           launch=ratio_ci(samp, lambda r: sum(h[1] for h in r["haz"] if sel(h)), lambda r: sum(1 for h in r["haz"] if sel(h)), rng))
    S["B"]["MH on/off"] = mh_ratio(samp, rng)
    # the same without the trivial stretch before the paths first part
    for lab, on in (("on, parted", 1), ("off, parted", 0)):
        S["B"][lab] = dict(n=sum(x[1] == on for r in samp for x in windows(r, True)),
                           launch=ratio_ci(samp, lambda r: sum(x[2] for x in windows(r, True) if x[1] == on), lambda r: sum(x[1] == on for x in windows(r, True)), rng))
    S["B"]["MH on/off, parted"] = mh_ratio(samp, rng, parted=True)
    S["parting"] = {lab: dict(over_Tp=[float(x) for x in np.quantile([r["pre"] / r["Tp"] for r in R], (.25, .5, .75))],
                              copied_after=ratio_ci(R, lambda r: max(0, r["on100"] - r["pre"]), lambda r: max(1, r["O"] - r["pre"]), rng)) for lab, R in (("ordinary", samp), ("improvers", win)) if R}
    if win:
        S["F"] = copying_value(samp, win)
    S["C"] = {}
    for j, f in enumerate(FS):
        q = [dict(r, x=r["lm"][j]) for r in samp if r["lm"][j]]
        cell = S["C"][f] = {}
        for lab, sel in (("<.1", lambda v: v < .1), (".1-.5", lambda v: .1 <= v < .5), (">=.5", lambda v: v >= .5)):
            z = [r for r in q if sel(r["x"][0])]
            cell[lab] = dict(n=len(z), survive=ratio_ci(z, lambda r: r["x"][2], lambda r: 1, rng))
        w = [r for r in win if r["lm"][j]]
        # ordinary children alive at f against improvers, over the same first f x Tp steps
        cell["share_to_f"] = dict(ordinary=st.mean(r["x"][1] for r in q) if q else None, improvers=st.mean(r["lm"][j][1] for r in w) if w else None, n=(len(q), len(w)))
    if win:
        S["D"] = dict(gain=st.median(r["O"] / r["Tp"] for r in win), copied_share=st.median(r["on100"] / r["O"] for r in win), new_steps_over_Tp=st.median((r["O"] - r["on100"]) / r["Tp"] for r in win),
                      reach=[float(x) for x in np.quantile([r["reach"] for r in win], (.1, .25, .5, .75, .9))], after_last_over_O=st.median(1 - r["last"] / r["O"] for r in win),
                      # trivial improvements? never / late parted, or the parent's own launch reached late
                      before_parting=st.median(r["pre"] / r["O"] for r in win), copied_after_parting=st.median((r["on100"] - r["pre"]) / r["O"] for r in win),
                      parting_quantiles=[float(x) for x in np.quantile([r["pre"] / r["Tp"] for r in win], (.1, .5, .9))],
                      ends_with_parents_launch=sum(r["end_on"] for r in win) / len(win), reach_ge_95=sum(r["reach"] >= .95 for r in win) / len(win),
                      reach_ge_95_other_launch=sum(r["reach"] >= .95 and not r["end_on"] for r in win) / len(win),
                      gain_if_parents_launch=st.median([r["O"] / r["Tp"] for r in win if r["end_on"]] or [0]), gain_if_other_launch=st.median([r["O"] / r["Tp"] for r in win if not r["end_on"]] or [0]),
                      ordinary_reach_ge_95=sum(r["reach"] >= .95 for r in samp) / max(1, len(samp)),
                      copied_ge_half=sum(r["on100"] >= .5 * r["O"] for r in win) / len(win), copied_lt_tenth=sum(r["on100"] < .1 * r["O"] for r in win) / len(win))
    return S


def main():
    jobs = {p.stem: json.load(open(p)) for p in sorted(PARTS.glob("cw*.json"))}
    assert all(d["history_matches_archive"] for d in jobs.values())
    tasks, lin = [], []
    for j, d in jobs.items():
        other = next(o for q, o in jobs.items() if q != j and o["K"] == d["K"])
        null = (other["best"], other["tree"][other["best"]][1])
        rng = random.Random("122:" + j)
        w, s = [r for r in d["rows"] if r["win"] and not r["samp"]], [r for r in d["rows"] if r["samp"] and r["O"]]
        w = rng.sample(w, min(MAXWIN, len(w)))
        # `win` children that were also sampled stay in the ordinary sample and count as improvers too
        R = sorted(w + s, key=lambda r: (r["gen"], r["a"]))
        tasks += [(j, d["K"], R[i:i + 40], null) for i in range(0, len(R), 40)]
        lin.append((j, d, null))
    tasks.sort(key=lambda t: -t[1])
    if len(sys.argv) > 1:
        tasks, lin = tasks[::int(sys.argv[1])], lin[-2:]
    with Pool(4) as pool:
        L = pool.map_async(lineage, lin, chunksize=1)
        rows = [r for c in pool.imap_unordered(children, tasks, chunksize=1) for r in c]
        L = L.get()
    rows.sort(key=lambda r: (r["job"], r["gen"], r["O"], r["d"]))
    rng = random.Random(122)
    summ = {}
    for K in sorted({r["K"] for r in rows}) + ["K>=40", "K>=40 early", "K>=40 late"]:
        q = [r for r in rows if r["K"] == K] if K not in ("K>=40", "K>=40 early", "K>=40 late") else \
            [r for r in rows if r["K"] >= 40 and ("early" not in str(K) or r["gen"] <= 50) and ("late" not in str(K) or r["gen"] > 150)]
        S = summ[str(K)] = summarise(q, rng)
        S["improver_rate"] = {j: sum(r["win"] for r in jobs[j]["rows"]) / jobs[j]["new_children"] for j in jobs if jobs[j]["K"] == K}
        print("==", K, S["n"], S["improver_rate"])
        for k, v in S["A"].items():
            print("  A", k, v["n"], "on100", fm(v["on100"]), "on1000", fm(v["on1000"]), "null", fm(v["null"]), "median", round(v["median_child_share"], 3), "ever", round(v["ever"], 3))
        for k, v in S["B"].items():
            print("  B", k, *((v["n"], fm(v["launch"])) if isinstance(v, dict) else (fm(v),)))
        print("  F", S.get("F"))
        print("  P", S["parting"]) if "parting" in S else None
        for f, c in S["C"].items():
            print("  C", f, {k: (v["n"], fm(v["survive"])) for k, v in c.items() if k != "share_to_f"}, c["share_to_f"])
        print("  D", S.get("D"))
    for l in L:
        k = l["links"]
        print("E", l["job"], "links", len(k), "O", [x["O"] for x in k][:12], "on parent", [round(x["on_parent"], 2) for x in k if "on_parent" in x][:12], "null", round(l["null"], 4),
              "| L100 new %.2f" % l["age100"]["new_in_final"], l["age100"]["made_by_ancestor_with_onset_below"], "| L1000 new %.2f" % l["age1000"]["new_in_final"], l["age1000"]["made_by_ancestor_with_onset_below"])
    json.dump(dict(L=LS, STEP=STEP, FS=FS, jobs={j: dict(K=d["K"], G=d["G"], new_children=d["new_children"], improvers=sum(r["win"] for r in d["rows"]), best=d["hist"][-1]) for j, d in jobs.items()},
                   summary=summ, lineages=L), open(OUT if len(sys.argv) == 1 else "/dev/null", "w"), indent=1)


if __name__ == "__main__":
    main()

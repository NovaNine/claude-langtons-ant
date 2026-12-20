"""
Experiment 110: what opens a launch site? (Entry 069's next step (1).)

Entry 069 (experiment 108) found that a record's genuine launch sites are exact ant states
(x, y, d), that a visit to one launches a permanent highway ~1 time in 4-6, and that failed
visits break within the first highway period at a depth the site repeats. Here we make that
exact. Take, per site, one *reference launch* (a pass that did launch); `highway_footprint`
lists every cell the first SUCCESS steps of that launch read, with the step k that first reads it
and its colour then. A later pass through the same state retraces the reference until it reads
the first footprint cell whose colour differs ("mismatch"), so
    depth of a pass = smallest mismatched k,   and   pass launches  <=>  no mismatches (site *open*).
`fork_site_gates` tracks the mismatch set of every site through the record's orbit and its 80
one-flip generic orbits (exactly 104/106/108's), so we can ask:
  (a) verification: does depth = smallest mismatched k reproduce 108's depths?
  (b) at a failed visit, how many footprint cells are wrong, and is the first wrong one (the
      "gate") the same cell every time? How long before the visit was the gate last flipped
      (a gate flipped within ~200 steps was closed by the ant on its way in)?
  (c) open windows: how much of the time is each site open, and does an open window end with a
      launch (a pass) or with the ant flipping a footprint cell first? Record vs generic orbits,
      also paired at the same absolute times.

Cases and sites: 108's (non-held-out) parts: std K = 20 (8 records), std K = 200 (8), mu-200
K = 200 (8); sites 'own' (reference = the record's own final launch) and 'cluster' (reference =
the earliest launching visit among the generic orbits); traps are skipped.
Caveat: cluster sites were chosen because generic orbits launched there, so generic launch
rates at them are selected upward (108's held-out check); (b) and the record-vs-generic open-time
comparison are much less exposed to that.

    python3 experiments/110_site_gates.py
    python3 experiments/110_site_gates.py holdout     (108's held-out sites; generic stats from odd orbits)
    APPROACH=50 python3 experiments/110_site_gates.py  (robustness of the approach / static split)
Writes results/110_site_gates.json (/ _holdout.json); per-case parts in results/110_parts*/ (~60 MB,
not committed; regenerated in ~1 min each). Deterministic (no RNG).
"""
import collections, importlib.util, json, math, os, pathlib, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import replay_state, highway_footprint, fork_site_gates

_spec = importlib.util.spec_from_file_location("e108", ROOT / "experiments/108_site_lottery.py")
e108 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e108)
e104 = e108.e104

SUCCESS = e108.SUCCESS     # 10,000: footprint length and launch threshold
TAIL = e108.TAIL
SIZE = 4096
GAP = e108.GAP
SAMPLE = 500
APPROACH = 200             # footprint cells the reference's last APPROACH steps wrote are not "static"
NEAR_APPROACH = 200        # a static gate flipped this recently was closed on the ant's way in
OUT = ROOT / "results/110_site_gates.json"
PARTS = ROOT / "results/110_parts"
# Held-out variant (108's): sites chosen from even-indexed generic orbits (108_parts_holdout); generic
# statistics read from odd-indexed orbits only.  `python3 experiments/110_site_gates.py holdout`
HOLDOUT = len(sys.argv) > 1 and sys.argv[1] == "holdout"
if HOLDOUT:
    OUT = ROOT / "results/110_site_gates_holdout.json"
    PARTS = ROOT / "results/110_parts_holdout"
    e108.PARTS = ROOT / "results/108_parts_holdout"
# Robustness (added after the first reading): APPROACH=50 / 1000 in the environment changes how many of the
# reference's last steps count as "approach" (default 200); outputs get an _a<N> suffix.
if os.environ.get("APPROACH"):
    APPROACH = int(os.environ["APPROACH"])
    OUT = OUT.with_name(OUT.stem + f"_a{APPROACH}.json")
    PARTS = PARTS.with_name(PARTS.name + f"_a{APPROACH}")


def references(p108):
    """Per non-trap site of a 108 part and per *launch phase* seen there (a highway can be entered at
    several phases of its first period from the same state; 39 of 118 sites show 2-4 phases): the
    earliest launching pass with that phase in any orbit (record or generic) as the reference.
    Returns [(site index in 108, state, kind, phase, fork index or None (= record), t_ref), ...]."""
    out = []
    for j, s in enumerate(p108["sites"]):
        if s["kind"] == "trap":
            continue
        best = {}
        for f, hits in [(None, p108["main"])] + list(enumerate(p108["branch"])):
            for h in hits:
                if h[1] == j and h[2] >= SUCCESS and (h[3] not in best or h[0] < best[h[3]][1]):
                    best[h[3]] = (f, h[0])
        for ph, (f, t) in sorted(best.items(), key=lambda kv: kv[1][1]):
            out.append((j, tuple(s["state"]), s["kind"], ph, f, t))
    return out


def analyse(args):
    label, K, pat, T = args
    part = PARTS / (label.replace(":", "_") + ".json")
    if part.exists():
        return json.load(open(part))
    p108 = json.load(open(e108.PARTS / (label.replace(":", "_") + ".json")))
    T = p108["T"]
    refs = references(p108)
    fps, excl = [], []
    for (j, state, kind, ph, f, tref) in refs:
        flip = p108["forks"][f]["t"] if f is not None else None
        g, x, y, d, appr = replay_state(pat, tref, flip_at=flip, size=SIZE, trail=APPROACH)
        assert (x, y, d) == state, (label, j, (x, y, d), state)
        fp = highway_footprint(g, x, y, d, SUCCESS, size=SIZE)
        fps.append(fp)
        excl.append({k for fx, fy, k, c in fp if (fx, fy) in appr})
        del g
    forks = [(f["t"], f["O"]) for f in p108["forks"]]
    res = fork_site_gates(pat, T, forks, [r[1] for r in refs], fps, tail=TAIL, size=SIZE, sample_every=SAMPLE,
                          exclude=excl)
    # (a) verification against 108's depths (max over phases), keyed by (t, 108 site index)
    jmap = [r[0] for r in refs]

    def check(mine, theirs):
        """Site-level launch verdict per pass time: launched iff some phase sub-site has no
        mismatch; must agree with 108 (depth >= SUCCESS at some phase)."""
        th = {(h[0], h[1]): h[2] for h in theirs}
        mv = collections.defaultdict(list)
        for p in mine:
            mv[(p[0], jmap[p[1]])].append(p)
        eq = le = n = 0
        for key, ps in mv.items():
            dep108 = th.get(key)
            if dep108 is None:
                continue
            n += 1
            eq += any(p[3] == 0 for p in ps) == (dep108 >= SUCCESS)
            le += all(p[3] == 0 or p[2] <= dep108 for p in ps)    # reference depth <= any-phase depth
        return n, eq, le

    ver = [check(res["main"]["passes"], p108["main"])] + [check(b["passes"], h) for b, h in zip(res["forks"], p108["branch"])]
    out = dict(label=label, K=K, T=T, group=p108["group"],
               sites=[dict(j108=r[0], state=list(r[1]), kind=r[2], phase=r[3], ref_fork=r[4], ref_t=r[5],
                           fp_cells=len(fp), fp_near=sum(k < 1040 for _, _, k, _ in fp),
                           fp_black=sum(c for _, _, _, c in fp),
                           fp_black_near=sum(c for _, _, k, c in fp if k < 1040),
                           approach_cells=len(ex), approach_k=sorted(ex)[:40]) for r, fp, ex in zip(refs, fps, excl)],
               forks=p108["forks"], main=res["main"], branch=res["forks"],
               verify=dict(n=sum(v[0] for v in ver), equal=sum(v[1] for v in ver), le=sum(v[2] for v in ver)))
    PARTS.mkdir(exist_ok=True)
    json.dump(out, open(part, "w"))
    return out


def site_visits(passes, js):
    """Visits to one site (all its phase sub-sites js): passes < GAP apart are merged, as in 108.
    Returns [(launched, rep), ...] where rep is, among the sub-site entries of the visit's first
    pass, the one closest to open (fewest static, then fewest total mismatches)."""
    ps = sorted(p for p in passes if p[1] in js)
    out = []
    for p in ps:
        if out and p[0] - out[-1][2] < GAP:
            v = out[-1]
            v[2] = p[0]
            v[0] = v[0] or p[3] == 0
            if p[0] == v[3]:
                v[1].append(p)
        else:
            out.append([p[3] == 0, [p], p[0], p[0]])
    return [(v[0], min(v[1], key=lambda p: (p[4], p[3]))) for v in out]


def gname(c):
    return c["group"] if c["group"].startswith("mu200") else f"std:K{c['K']}"


def collect(res):
    """Per group and orbit kind ('rec' over (0, T), 'gen' over (t_i, t_i + O_i]): failed-visit
    gate statistics, open windows (per phase sub-site), open-time fractions (a site counts as
    statically open if any of its sub-sites is), paired open fractions."""
    G = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in res:
        g = gname(c)
        T = c["T"]
        parents = collections.defaultdict(list)
        for j, s in enumerate(c["sites"]):
            parents[s["j108"]].append(j)
        orbits = [("rec", 0, T - 200, c["main"])] + [("gen", f["t"], f["t"] + f["O"], b) for f, b in zip(c["forks"], c["branch"])
                                                     if not (HOLDOUT and f["i"] % 2 == 0)]

        def site_val(v, js):
            if any(v[j] < 0 for j in js):
                return -1
            return min(v[j] for j in js)

        msamp = {t: v for t, v in c["main"]["samples"]}
        for kind, t0, t1, o in orbits:
            for P, js in parents.items():
                sk = c["sites"][js[0]]["kind"]
                key = (g, sk)
                for ln, p in site_visits(o["passes"], set(js)):
                    if not (t0 < p[0] <= t1 + (200 if kind == "gen" else 0)):
                        continue
                    if ln:
                        G[key][kind + "_launch"].append(1)
                        continue
                    t, _, depth, nmis, nstat, gk, age = p
                    G[key][kind + "_fail_nmis"].append(nmis)
                    G[key][kind + "_fail_static"].append(nstat)
                    G[key][kind + "_fail_depth"].append(depth)
                    if nstat:
                        G[key][kind + "_fail_age"].append(age)
                        G[key][kind + "_fail_gate"].append((c["label"], p[1], gk))
                    else:
                        G[key][kind + "_fail_approach_only"].append(depth)
                seen_launch = []
                for (jj, a, b, how, k) in sorted(o["windows"], key=lambda w: w[2]):
                    if jj not in js:
                        continue
                    if how == "launch":        # one launch per visit, whichever phase sub-site
                        if seen_launch and b - seen_launch[-1] < 20 * GAP:
                            continue
                        seen_launch.append(b)
                    a2, b2 = max(a, t0), min(b, t1)
                    if b2 <= a2 and not (how == "launch" and t0 < b <= t1 + 200):
                        continue
                    G[key][kind + "_win"].append((how if b <= t1 + 200 else "end", max(0, b2 - a2), k))
                samp = [(t, site_val(v, js)) for t, v in o["samples"] if t0 < t <= t1]
                samp = [(t, v) for t, v in samp if v >= 0]
                G[key][kind + "_samples"].append(len(samp))
                G[key][kind + "_open"].append(sum(v == 0 for _, v in samp))
                G[key][kind + "_one"].append(sum(v == 1 for _, v in samp))
                G[key][kind + "_nmis_samples"] += [v for _, v in samp][::10]
                if kind == "gen":
                    # paired: same absolute sample times in the record's orbit (before its own launch)
                    pr = [(v, site_val(msamp[t], js)) for t, v in samp if t <= T - 200 and t in msamp]
                    pr = [(a, b) for a, b in pr if b >= 0]
                    G[key]["pair_n"].append(len(pr))
                    G[key]["pair_gen_open"].append(sum(a == 0 for a, _ in pr))
                    G[key]["pair_rec_open"].append(sum(b == 0 for _, b in pr))
    return G


def visit_classes(res):
    """(Added after the first reading.) Every visit classified as 'launch', 'approach' (failed although
    the static footprint matched: only cells the approach writes were wrong; with the first wrong k)
    or 'static' (static mismatches), crossed with the site's static state at the sample 500-1000 steps
    before the visit ('open' / 'closed' / 'na'). Record visits are also counted when restricted to
    times covered by some (held-out) generic orbit ('rec_paired'), the windows where generic rates are
    measured."""
    R = collections.defaultdict(collections.Counter)
    for c in res:
        T = c["T"]
        g = gname(c)
        par = collections.defaultdict(list)
        for j, s in enumerate(c["sites"]):
            par[s["j108"]].append(j)
        gw = [(f["t"], f["t"] + f["O"]) for f in c["forks"] if not (HOLDOUT and f["i"] % 2 == 0)]
        orbs = [("rec", 0, T - 200, c["main"])] + [("gen", f["t"], f["t"] + f["O"], b) for f, b in zip(c["forks"], c["branch"])
                                                   if not (HOLDOUT and f["i"] % 2 == 0)]
        for kind, t0, t1, o in orbs:
            samp = {t: v for t, v in o["samples"]}
            for P, js in par.items():
                sk = c["sites"][js[0]]["kind"]
                for ln, p in site_visits(o["passes"], set(js)):
                    if not (t0 < p[0] <= t1 + (200 if kind == "gen" else 0)):
                        continue
                    tb = (p[0] - SAMPLE) // SAMPLE * SAMPLE
                    v = samp.get(tb)
                    before = "na"
                    if v is not None and tb > t0 and all(v[j] >= 0 for j in js):
                        before = "open" if min(v[j] for j in js) == 0 else "closed"
                    cls = "launch" if ln else ("approach" if p[4] == 0 else "static")
                    R[f"{g}:{sk}:{kind}"][f"{cls}:{before}"] += 1
                    if cls == "approach":
                        R[f"{g}:{sk}:{kind}"]["approach_k" + ("0" if p[2] == 0 else "1-3" if p[2] <= 3 else "4+")] += 1
                    if kind == "rec" and any(a < p[0] <= b for a, b in gw):
                        R[f"{g}:{sk}:rec_paired"][f"{cls}:{before}"] += 1
    return {k: dict(sorted(v.items())) for k, v in sorted(R.items())}


def q(v, f):
    v = sorted(v)
    return v[int(f * (len(v) - 1))] if v else None


def summarise(G):
    out = {}
    for (g, sk), d in sorted(G.items()):
        o = {}
        for kind in ("rec", "gen"):
            nm = d[kind + "_fail_nmis"]
            ages = d[kind + "_fail_age"]
            gates = d[kind + "_fail_gate"]
            per = collections.defaultdict(collections.Counter)
            for lab, j, gk in gates:
                per[(lab, j)][gk] += 1
            modal = sum(cn.most_common(1)[0][1] for cn in per.values())
            wins = d[kind + "_win"]
            how = collections.Counter(w[0] for w in wins)
            nsamp = sum(d[kind + "_samples"])
            o[kind] = dict(
                launches=len(d[kind + "_launch"]), fails=len(nm),
                fail_nmis=dict(median=st.median(nm) if nm else None, q10=q(nm, .1), q90=q(nm, .9),
                               share_1=(sum(x == 1 for x in nm) / len(nm)) if nm else None,
                               share_le3=(sum(x <= 3 for x in nm) / len(nm)) if nm else None),
                fail_static=dict(median=st.median(d[kind + "_fail_static"]) if nm else None,
                                 share_0=(sum(x == 0 for x in d[kind + "_fail_static"]) / len(nm)) if nm else None,
                                 share_1=(sum(x == 1 for x in d[kind + "_fail_static"]) / len(nm)) if nm else None,
                                 q90=q(d[kind + "_fail_static"], .9)),
                approach_only_depth_median=(st.median(d[kind + "_fail_approach_only"]) if d[kind + "_fail_approach_only"] else None),
                fail_depth_median=st.median(d[kind + "_fail_depth"]) if nm else None,
                gate_modal_share=(modal / len(gates)) if gates else None,
                gate_age=dict(n=len(ages), never_flipped=sum(a is None for a in ages),
                              le_approach=sum(a is not None and a <= NEAR_APPROACH for a in ages),
                              le_1000=sum(a is not None and a <= 1000 for a in ages),
                              median=st.median([a for a in ages if a is not None]) if any(a is not None for a in ages) else None),
                windows=dict(n=len(wins), **{k: how[k] for k in ("launch", "close", "end")},
                             launch_share_of_ended=(how["launch"] / (how["launch"] + how["close"])) if (how["launch"] + how["close"]) else None,
                             median_len=st.median([w[1] for w in wins]) if wins else None,
                             close_k_median=st.median([w[2] for w in wins if w[0] == "close"]) if how["close"] else None),
                samples=nsamp, open_frac=(sum(d[kind + "_open"]) / nsamp) if nsamp else None,
                one_frac=(sum(d[kind + "_one"]) / nsamp) if nsamp else None,
                nmis_median=st.median(d[kind + "_nmis_samples"]) if d[kind + "_nmis_samples"] else None)
            open_M = sum(d[kind + "_open"]) * SAMPLE / 1e6
            o[kind]["open_Msteps"] = open_M
            if open_M:
                # per million steps of (static) open time: launches, and windows closed by the ant
                o[kind]["launches_per_open_M"] = o[kind]["launches"] / open_M
                o[kind]["closes_per_open_M"] = how["close"] / open_M
                o[kind]["fails_per_M"] = len(nm) / (nsamp * SAMPLE / 1e6)
        pn = sum(d["pair_n"])
        o["paired"] = dict(n=pn, gen_open=sum(d["pair_gen_open"]) / pn if pn else None,
                           rec_open=sum(d["pair_rec_open"]) / pn if pn else None)
        out[f"{g}:{sk}"] = o
    return out


def main():
    cs = [c for c in e104.cases() if e108.want(c[0], c[1])]
    have = {p.stem for p in e108.PARTS.glob("*.json")}
    cs = [c for c in cs if c[0].replace(":", "_") in have]
    cs.sort(key=lambda c: -(c[3] or 0))
    print(len(cs), "cases", flush=True)
    res = []
    with Pool(4) as pool:
        for r in pool.imap_unordered(analyse, cs, chunksize=1):
            print("done", r["label"], len(r["sites"]), "sites; verify", r["verify"], flush=True)
            res.append(r)
    res.sort(key=lambda r: (r["group"], r["K"], r["label"]))
    ver = {k: sum(r["verify"][k] for r in res) for k in ("n", "equal", "le")}
    print("VERIFY", ver)
    summ = summarise(collect(res))
    for k, v in summ.items():
        print("SUMMARY", k, json.dumps(v))
    vc = visit_classes(res)
    for k, v in vc.items():
        print("VISITS", k, json.dumps(v))
    json.dump(dict(HOLDOUT=HOLDOUT, SUCCESS=SUCCESS, SAMPLE=SAMPLE, APPROACH=APPROACH, NEAR_APPROACH=NEAR_APPROACH, verify=ver,
                   sites=[dict(label=r["label"], K=r["K"], T=r["T"], sites=r["sites"]) for r in res],
                   summary=summ, visit_classes=vc), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

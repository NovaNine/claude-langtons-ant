"""
Experiment 108: the lottery per launch site (Entry 068's next step (1)).

Entry 068 (experiment 106) found that a record's debris cloud offers a slowly changing set of
durable launch sites: one-cell-flip ("generic") orbits of a record launch their final highway at
the same few dozen sites, and young highways re-launch at fixed "trap" sites. Here we ask, per
site: how often does an orbit *pass* the site's exact launch state, and how often does a pass
launch a highway? And does the record's own ant visit its genuine sites less often than generic
orbits do, or as often and lose?

Cases: 106's records at K = 20 (8 standard), K = 200 (8 standard) and the 8 mu-200 K = 200 records.
Generic orbits: exactly 104's / 106's (flip the cell under the ant after step t_i = i T / 80, run to
the branch's own onset O_i), replayed by `ant.sim.fork_site_passes`, which forks them off one replay
of the record's orbit.

Sites (absolute ant states (x, y, d) after the first matched step of a stretch, as 106 stores them):
  - own:     the record's own final highway;
  - cluster: the 5 largest single-linkage clusters (106's `same_site`, size >= 3) of the generic
             final highways that are not the own site; canonical state = the members' most common
             exact start state;
  - trap:    the record's own young highways (106 part A: re-launched, re-broken).
A *pass* is a step after which the ant is exactly in a site state; passes < GAP steps apart form one
*visit* (a running highway re-passes its start state ~4 times in its first period). A visit's depth = how many following
turns match the highway's turn word at some phase (`highway_depth`, cap TAIL); depth >= SUCCESS
counts as a launch (young highways in these records are <= ~3,300 moves).

Per site we count passes and launches in the record's orbit over (0, T] and in each generic orbit
over (t_i, t_i + O_i + TAIL], plus a *paired* rate comparison: record passes vs generic passes over
the same absolute time window (t_i, t_i + O_i] (orbit i alive), summed over orbits.

    python3 experiments/108_site_lottery.py
Writes results/108_site_lottery.json (per-case parts in results/108_parts/). Deterministic (no RNG).
"""
import collections, importlib.util, json, math, pathlib, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import fork_site_passes

_spec = importlib.util.spec_from_file_location("e106", ROOT / "experiments/106_launch_sites.py")
e106 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e106)
e104 = e106.e104

TAIL = 20_000
SUCCESS = 10_000          # depth counted as a launch (longest young highway seen: 3,295)
NCLUSTER = 5
MINCLUSTER = 3
SIZE = 4096
GAP = 2 * 104             # passes closer than this form one visit
OUT = ROOT / "results/108_site_lottery.json"
PARTS = ROOT / "results/108_parts"
# Held-out variant (added after the first reading): cluster sites chosen from the even-indexed
# generic orbits only; per-visit launch rates then read from the odd-indexed ones, so a site is
# not credited with the launches that selected it.  `python3 experiments/108_site_lottery.py holdout`
HOLDOUT = len(sys.argv) > 1 and sys.argv[1] == "holdout"
if HOLDOUT:
    OUT = ROOT / "results/108_site_lottery_holdout.json"
    PARTS = ROOT / "results/108_parts_holdout"
WIN = 0.1                 # time-local generic rate: generic visits within +-WIN*T of a record visit


def want(label, K):
    return (label.startswith("std") and K in (20, 200)) or label.startswith("mu200")


def build_sites(p106):
    """Site list [(kind, state, extra)] from a 106 part."""
    sites = []
    own = p106["rec_final"]
    if own:
        sites.append(("own", tuple(own[2]), dict(cluster_size=None)))
    fin = [(r["i"], r["final"]) for r in p106["rows"] if r["O"] is not None and r["final"]
           and (not HOLDOUT or r["i"] % 2 == 0)]
    cl = e106.clusters(fin)
    cl = [g for g in cl if len(g) >= MINCLUSTER and not (own and e106.same_site(own, fin[g[0]][1]))]
    cl.sort(key=lambda g: (-len(g), min(fin[a][0] for a in g)))
    for g in cl[:NCLUSTER]:
        states = collections.Counter(tuple(fin[a][1][2]) for a in g)
        st_, _ = states.most_common(1)[0]
        sites.append(("cluster", st_, dict(cluster_size=len(g), members=sorted(fin[a][0] for a in g),
                                          exact_share=states[st_] / len(g))))
    # own-site members too (for coverage)
    if own:
        sites[0][2]["members"] = sorted(i for i, f in fin if e106.same_site(own, f))
    for r in p106["rec_runs"]:
        sites.append(("trap", tuple(r[2]), dict(length=r[1], start=r[0])))
    seen, out = set(), []
    for s in sites:
        if s[1] not in seen:
            seen.add(s[1])
            out.append(s)
    return out


def analyse(args):
    label, K, pat, T = args
    part = PARTS / (label.replace(":", "_") + ".json")
    if part.exists():
        return json.load(open(part))
    p106 = json.load(open(e106.PARTS / (label.replace(":", "_") + ".json")))
    T = p106["T"]
    sites = build_sites(p106)
    rows = [r for r in p106["rows"] if r["O"] is not None]
    forks = [(r["t"], r["O"]) for r in rows]
    res = fork_site_passes(pat, T, forks, [s[1] for s in sites], tail=TAIL, size=SIZE)
    out = dict(label=label, K=K, T=T, group=e104.group(label, K),
               sites=[dict(kind=k, state=list(s), **x) for k, s, x in sites],
               forks=[dict(i=r["i"], t=r["t"], O=r["O"]) for r in rows],
               main=res["main"], branch=res["forks"])
    PARTS.mkdir(exist_ok=True)
    json.dump(out, open(part, "w"))
    return out


def visits(hits, j):
    """Group one site's passes (t, j, depth, phase) into visits: passes less than GAP steps apart
    belong to one visit (a running highway re-passes its start state several times in its first
    period). A visit is (first t, max depth)."""
    out = []
    for h in sorted(x for x in hits if x[1] == j):
        if out and h[0] - out[-1][2] < GAP:
            out[-1][1] = max(out[-1][1], h[2])
            out[-1][2] = h[0]
        else:
            out.append([h[0], h[2], h[0]])
    return [(t, dep, j, None) for t, dep, _ in out]


def site_stats(c):
    """Per-site pass / launch counts for one case."""
    T = c["T"]
    stats = []
    for j, s in enumerate(c["sites"]):
        rec = [(t, j, dep) for t, dep, _, _ in visits(c["main"], j) if t <= T + 200]
        rec_pre = [h for h in rec if h[0] <= T - 200]      # passes before the record's own launch
        rec_launch = [h for h in rec if h[2] >= SUCCESS]
        g_pass = g_launch = 0
        g_fail_depths = []
        paired_rec = paired_gen = 0
        covered = 0
        members = set(s.get("members", []))
        gvis = []
        for f, hits in zip(c["forks"], c["branch"]):
            if HOLDOUT and f["i"] % 2 == 0:
                continue
            end = f["t"] + f["O"]
            vis = [(t, j, dep) for t, dep, _, _ in visits(hits, j)]
            mine = [h for h in vis if h[0] <= end + 200]
            g_pass += len(mine)
            ln = [h for h in mine if h[2] >= SUCCESS]
            g_launch += len(ln)
            g_fail_depths += [h[2] for h in mine if h[2] < SUCCESS]
            gvis += [(h[0], h[2] >= SUCCESS, h[2]) for h in mine]
            covered += bool(ln) and f["i"] in members
            paired_gen += sum(1 for h in vis if h[0] <= end)
            paired_rec += sum(1 for h in rec if f["t"] < h[0] <= min(end, T - 200))
        rec_fail_depths = [h[2] for h in rec_pre if h[2] < SUCCESS]
        # time-local expectation: for each record visit, the launch share of generic visits within +-WIN*T
        exp_local, n_local = 0.0, 0
        for h in rec_pre:
            near = [g for g in gvis if abs(g[0] - h[0]) <= WIN * T]
            if near:
                exp_local += sum(g[1] for g in near) / len(near)
                n_local += 1
        # stereotyped failures: share of record failed visits whose depth equals a generic failed depth here
        gdepths = collections.Counter(g[2] for g in gvis if not g[1])
        modal = gdepths.most_common(1)[0][0] if gdepths else None
        stats.append(dict(kind=s["kind"], state=s["state"], cluster_size=s.get("cluster_size"),
                          length=s.get("length"), members=len(members),
                          members_launching_at_state=covered,
                          rec_passes=len(rec_pre), rec_launches=len(rec_launch),
                          rec_first_pass=(rec_pre[0][0] / T if rec_pre else None),
                          rec_pass_times=[round(h[0] / T, 4) for h in rec_pre],
                          gen_passes=g_pass, gen_launches=g_launch,
                          paired_rec=paired_rec, paired_gen=paired_gen,
                          rec_expected_local=exp_local, rec_visits_with_local_generic=n_local,
                          rec_fail_depth_seen_in_generic=sum(gdepths[d] > 0 for d in rec_fail_depths),
                          rec_fail_depth_modal=sum(d == modal for d in rec_fail_depths), gen_modal_depth=modal,
                          gen_fail_modal_share=(gdepths[modal] / sum(gdepths.values()) if modal is not None else None),
                          rec_fail_depth=dist(rec_fail_depths), gen_fail_depth=dist(g_fail_depths),
                          rec_fail_depths=sorted(rec_fail_depths)[-10:],
                          gen_fail_depths_top=sorted(g_fail_depths)[-10:]))
    return stats


def dist(v):
    if not v:
        return None
    v = sorted(v)
    return dict(n=len(v), median=st.median(v), q90=v[int(0.9 * (len(v) - 1))], max=v[-1],
                ge104=sum(x >= 104 for x in v), ge500=sum(x >= 500 for x in v))


def ratio_ci(num, den, z=1.645):
    """Poisson ratio of two counts with a log-normal 90% interval."""
    if num == 0 or den == 0:
        return dict(ratio=(num / den if den else None), ci90=None)
    r = num / den
    se = math.sqrt(1 / num + 1 / den)
    return dict(ratio=r, ci90=[r * math.exp(-z * se), r * math.exp(z * se)])


def summarise(allstats):
    by = {}
    for c, stats in allstats:
        g = c["group"] if c["group"].startswith("mu200") else f"std:K{c['K']}"
        for s in stats:
            by.setdefault((g, s["kind"]), []).append((c["label"], s))
    out = {}
    for (g, kind), v in sorted(by.items()):
        tot = lambda k: sum(s[k] for _, s in v)
        rec_fd = [d for _, s in v for d in ([] if s["rec_fail_depth"] is None else [s["rec_fail_depth"]])]
        o = dict(sites=len(v), rec_passes=tot("rec_passes"), rec_launches=tot("rec_launches"),
                 gen_passes=tot("gen_passes"), gen_launches=tot("gen_launches"),
                 members=tot("members"), members_launching_at_state=tot("members_launching_at_state"),
                 paired_rec=tot("paired_rec"), paired_gen=tot("paired_gen"),
                 sites_never_passed_by_record=sum(s["rec_passes"] == 0 for _, s in v),
                 rec_expected_local=sum(s["rec_expected_local"] for _, s in v),
                 rec_visits_with_local_generic=tot("rec_visits_with_local_generic"),
                 rec_fail_depth_seen_in_generic=tot("rec_fail_depth_seen_in_generic"),
                 rec_fail_depth_modal=tot("rec_fail_depth_modal"))
        o["p_zero_launches_local"] = math.exp(-o["rec_expected_local"])
        o["gen_launch_per_pass"] = o["gen_launches"] / o["gen_passes"] if o["gen_passes"] else None
        o["paired_rate_ratio_rec_over_gen"] = ratio_ci(o["paired_rec"], o["paired_gen"])
        o["rec_expected_launches_at_gen_rate"] = (o["rec_passes"] * o["gen_launch_per_pass"]
                                                  if o["gen_launch_per_pass"] is not None else None)
        o["rec_fail_ge104"] = sum(d["ge104"] for d in rec_fd)
        o["rec_fail_n"] = sum(d["n"] for d in rec_fd)
        gen_fd = [s["gen_fail_depth"] for _, s in v if s["gen_fail_depth"]]
        o["gen_fail_ge104"] = sum(d["ge104"] for d in gen_fd)
        o["gen_fail_n"] = sum(d["n"] for d in gen_fd)
        out[f"{g}:{kind}"] = o
    return out


def timing(res):
    """(D, added after reading the summaries) Are the record's visits at 'cold' times? For each visit to
    a cluster site, the launch share of *other* generic orbits' visits to that site within +-WIN*T
    (held-out orbits only in HOLDOUT). Compared between the record's visits (all fail) and generic
    orbits' failed visits. Returns per group: n, mean local share, share of visits with any local launch."""
    out = {}
    for c in res:
        g = c["group"] if c["group"].startswith("mu200") else f"std:K{c['K']}"
        T = c["T"]
        for j, s in enumerate(c["sites"]):
            if s["kind"] != "cluster":
                continue
            per = []
            for f, hits in zip(c["forks"], c["branch"]):
                if HOLDOUT and f["i"] % 2 == 0:
                    continue
                end = f["t"] + f["O"]
                per.append((f["i"], [(t, dep >= SUCCESS) for t, dep, _, _ in visits(hits, j) if t <= end + 200]))
            rec = [t for t, dep, _, _ in visits(c["main"], j) if t <= T - 200]

            def local(t, skip):
                near = [ok for i, v in per if i != skip for tt, ok in v if abs(tt - t) <= WIN * T]
                return (sum(near) / len(near)) if near else None

            o = out.setdefault(g, dict(rec=[], gen_fail=[]))
            o["rec"] += [x for x in (local(t, None) for t in rec) if x is not None]
            o["gen_fail"] += [x for x in (local(t, i) for i, v in per for t, ok in v if not ok) if x is not None]
    summ = {}
    for g, o in out.items():
        summ[g] = {k: dict(n=len(v), mean_local_share=(sum(v) / len(v) if v else None),
                           share_any=(sum(x > 0 for x in v) / len(v) if v else None)) for k, v in o.items()}
    return summ


def main():
    cs = [c for c in e104.cases() if want(c[0], c[1])]
    rec = json.load(open(ROOT / "results/102_restart_phase_check.json"))["part_b"]
    keep = {c["label"] for c in rec["cases"]}
    cs = [c for c in cs if c[0] in keep]
    cs.sort(key=lambda c: -(c[3] or 0))
    print(len(cs), "cases", flush=True)
    res = []
    with Pool(4) as pool:
        for r in pool.imap_unordered(analyse, cs, chunksize=1):
            print("done", r["label"], len(r["sites"]), "sites", len(r["main"]), "record passes", flush=True)
            res.append(r)
    res.sort(key=lambda r: (r["group"], r["K"], r["label"]))
    allstats = []
    for c in res:
        stats = site_stats(c)
        allstats.append((c, stats))
        for s in stats:
            print(c["label"], s["kind"], s["cluster_size"] or s["length"] or "", "| rec", s["rec_passes"], s["rec_launches"],
                  "| gen", s["gen_passes"], s["gen_launches"], "| paired", s["paired_rec"], s["paired_gen"],
                  "| cover", s["members_launching_at_state"], "/", s["members"])
    summ = summarise(allstats)
    D = timing(res)
    print("TIMING", json.dumps(D))
    for k, v in summ.items():
        print("SUMMARY", k, json.dumps(v))
    json.dump(dict(HOLDOUT=HOLDOUT, WIN=WIN, TAIL=TAIL, SUCCESS=SUCCESS, NCLUSTER=NCLUSTER, MINCLUSTER=MINCLUSTER,
                   by_case=[dict(label=c["label"], K=c["K"], T=c["T"], group=c["group"], sites=s) for c, s in allstats],
                   summary=summ, timing=D), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

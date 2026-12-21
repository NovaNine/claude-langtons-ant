"""
Experiment 113: launch routes. Is the launch decided upstream of the site? (Follows 112.)

Experiment 112 found that the generic orbits' launches at one site mostly arrive along the *same*
long path: their last 500-2,000+ turns are identical (two different orbits, the same moves through
the same debris), while failed visits share almost nothing with them (median 0-1 turns). So a
launch site behaves like the end of a *route*. Here we test whether the route is a conveyor: if
an orbit passes through a route state m moves before the site, how often does it reach the site
exactly m moves later, and launch?

Held-out design (112's holdout parts with 2,000-turn histories): routes come from the launches of
even-indexed generic orbits (the orbits 108's held-out sites were chosen from); for every such
launch and m in M, its state m moves before the launch ("entry state E_m") is reconstructed from
its history. Passes through every E_m are then counted, with `fork_site_passes`, in the record's
orbit (0, T - 200] and in the odd-indexed generic orbits (t_i, t_i + O_i + 200]. A pass at time t
through E_m of site P is followed up in 112's site passes of the same orbit:
  'launch' - a launching pass through P at exactly t + m;
  'fail'   - a failed pass through P at exactly t + m (reached the site, wrong debris);
  'off'    - no pass through P at t + m (left the route).
Passes within 2 x m of an earlier pass of the same entry state are merged (the ant circling).

    python3 experiments/113_route_entries.py
Writes results/113_route_entries.json. Deterministic (no RNG); needs results/112_parts_holdout_h2000/
(H=2000 python3 experiments/112_site_approach.py holdout regenerates it).
"""
import collections, importlib.util, json, pathlib, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import fork_site_passes, approach_path, DX, DY

sys.argv = sys.argv[:1] + ["holdout"]          # 110/112 read the held-out flag from argv at import
import os
os.environ["H"] = "2000"
_spec = importlib.util.spec_from_file_location("e112", ROOT / "experiments/112_site_approach.py")
e112 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e112)
e110, e108 = e112.e110, e112.e108
assert e112.HOLDOUT and e112.H == 2000

M = (20, 50, 100, 200, 500, 1000, 2000)
TAIL = 2500
OUT = ROOT / "results/113_route_entries.json"


def states_back(x, y, d, turns):
    """Ant states (x, y, d) *before* each of the last len(turns) moves, oldest first; element
    -m is the state m moves before (x, y, d)."""
    out = []
    for c in reversed(turns):
        x -= DX[d]
        y -= DY[d]
        d = (d + 1) & 3 if c == "1" else (d - 1) & 3
        out.append((x, y, d))          # the state one move earlier
    return out[::-1]


def routes(c):
    """Entry states per (site j108, m) from launches in even-indexed generic orbits."""
    par = collections.defaultdict(list)
    for j, s in enumerate(c["sites"]):
        par[s["j108"]].append(j)
    ent = {}
    for P, js in par.items():
        x, y, d = c["sites"][js[0]]["state"]
        for f, b in zip(c["forks"], c["branch"]):
            if f["i"] % 2:
                continue
            for cls, p in e112.visits(b["passes"], set(js)):
                if cls != "launch" or not (f["t"] < p[0] <= f["t"] + f["O"] + 200):
                    continue
                sb = states_back(x, y, d, p[7])
                for m in M:
                    if len(sb) >= m:
                        ent.setdefault(sb[-m], set()).add((P, m))
    return par, ent


def analyse(case):
    label, K, pat, T = case
    c = json.load(open(e110.PARTS / (label.replace(":", "_") + ".json")))
    par, ent = routes(c)
    states = sorted(ent)
    if not states:
        return dict(label=label, group=e112.gname(c), K=c["K"], rows=[])
    forks = [(f["t"], f["O"]) for f in c["forks"]]
    res = fork_site_passes(pat, c["T"], forks, states, tail=TAIL, size=e110.SIZE)
    # site passes per orbit: {(P, t): launched}
    def site_pass(o):
        sp = {}
        for P, js in par.items():
            for p in o["passes"]:
                if p[1] in js:
                    sp[(P, p[0])] = sp.get((P, p[0]), False) or p[3] == 0
        return sp
    rows = []
    orbs = [("rec", -1, 0, c["T"] - 200, c["main"], res["main"])] + \
           [("gen", f["i"], f["t"], f["t"] + f["O"] + 200, b, h) for f, b, h in zip(c["forks"], c["branch"], res["forks"]) if f["i"] % 2]
    for kind, oi, t0, t1, o, hits in orbs:
        sp = site_pass(o)
        last = {}
        for (t, k, depth, ph) in sorted(hits):
            if not (t0 < t <= t1):
                continue
            for (P, m) in sorted(ent[states[k]]):
                key = (P, m, k)
                if key in last and t - last[key] < 2 * m:
                    last[key] = t
                    continue
                last[key] = t
                if t + m > t1:          # outcome must lie inside the orbit's window (a record never launches before T)
                    continue
                v = sp.get((P, t + m))
                rows.append((kind, P, m, "off" if v is None else ("launch" if v else "fail")))
    steps = dict(rec=c["T"] - 200, gen=sum(f["O"] + 200 for f in c["forks"] if f["i"] % 2))
    return dict(label=label, group=e112.gname(c), K=c["K"], rows=rows, steps=steps)


def main():
    cs = [c for c in e110.e104.cases() if e108.want(c[0], c[1])]
    have = {p.stem for p in e110.PARTS.glob("*.json")}
    cs = [c for c in cs if c[0].replace(":", "_") in have]
    cs.sort(key=lambda c: -(c[3] or 0))
    print(len(cs), "cases", flush=True)
    out = collections.defaultdict(lambda: collections.Counter())
    steps = collections.Counter()
    with Pool(4) as pool:
        for r in pool.imap_unordered(analyse, cs, chunksize=1):
            print("done", r["label"], len(r["rows"]), flush=True)
            for kind in ("rec", "gen"):
                steps[f"{r['group']}:{kind}"] += r.get("steps", {}).get(kind, 0)
            for kind, P, m, oc in r["rows"]:
                out[f"{r['group']}:{kind}:m{m}"][oc] += 1
    summ = {k: dict(v, n=sum(v.values()), p_launch=v["launch"] / sum(v.values()) if sum(v.values()) else None,
                    p_launch_if_reached=v["launch"] / (v["launch"] + v["fail"]) if v["launch"] + v["fail"] else None)
            for k, v in sorted(out.items(), key=lambda kv: (kv[0].rsplit(":", 1)[0], int(kv[0].rsplit("m", 1)[1])))}
    for k, v in summ.items():
        v["passes_per_Msteps"] = v["n"] / (steps[k.rsplit(":", 1)[0]] / 1e6)
    # record passes vs the generic per-pass chance of launching from the same offset
    for k, v in summ.items():
        if ":rec:" in k:
            gk = k.replace(":rec:", ":gen:")
            if gk in summ:
                v["expected_launches_at_gen_rate"] = v["n"] * summ[gk]["p_launch"]
                v["pass_rate_ratio_rec_gen"] = v["passes_per_Msteps"] / summ[gk]["passes_per_Msteps"]
    for k, v in summ.items():
        print(k, json.dumps(v))
    json.dump(dict(M=M, steps=steps, summary=summ), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

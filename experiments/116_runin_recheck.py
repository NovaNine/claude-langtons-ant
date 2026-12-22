"""
Experiment 116: do Entry 069 / 070's record-vs-generic contrasts survive removing the run-in? (After 115.)

115 found that the record's apparent drop-off along launch routes is mostly the *run-in*: a generic orbit is
followed up to its own launch and a record's comparison window is not, so the last ~1,000-2,500 steps before
the generic launch add near-site passes no non-launching orbit has. Entry 069 (108: records visit cluster
sites at 0.6-0.86x the generic rate) and Entry 070 (110: at K = 200 records find them open less often) used the
same windows. Here both are recomputed from stored passes with every generic window cut CUT steps before
the orbit's launch (record visits counted in the same cut windows; for the open share, visits before T - CUT).

    python3 experiments/112_site_approach.py                 (regenerates results/112_parts/)
    H=2000 python3 experiments/112_site_approach.py holdout  (regenerates results/112_parts_holdout_h2000/)
    python3 experiments/116_runin_recheck.py
Writes results/116_runin_recheck.json. No simulation; bootstrap over records Random(116).
"""
import collections, importlib.util, json, pathlib, random, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.argv = sys.argv[:1]
_spec = importlib.util.spec_from_file_location("e115", ROOT / "experiments/115_route_departures.py")
e115 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e115)
e112, ratio = e115.e112, e115.ratio
CUTS = (0, 1000, 2500, 5000, 10000)


def load(folder, odd_only):
    """Per record: visits (t, class) of cluster sites in the record's and each generic orbit."""
    out = []
    for p in sorted((ROOT / "results" / folder).glob("*.json")):
        c = json.load(open(p))
        par = collections.defaultdict(set)
        for j, s in enumerate(c["sites"]):
            if s["kind"] == "cluster":
                par[s["j108"]].add(j)
        vis = lambda o: [(q[0], cls) for js in par.values() for cls, q in e112.visits(o["passes"], js)]
        out.append(dict(g=e112.gname(c), T=c["T"], rec=vis(c["main"]),
                        gen=[(f["t"], f["O"], vis(b)) for f, b in zip(c["forks"], c["branch"]) if not odd_only or f["i"] % 2]))
    return out


def counts(c, cut):
    T, o = c["T"], collections.Counter()
    for t0, O, v in c["gen"]:
        hi = min(t0 + O - cut, T - 200)
        o["rate_gen"] += sum(t0 < t <= hi for t, _ in v)
        o["rate_rec"] += sum(t0 < t <= hi for t, _ in c["rec"])
        hi = t0 + O + (200 if cut == 0 else -cut)              # cut 0 = 110's window, launch included
        o["gen_n"] += sum(t0 < t <= hi for t, _ in v)
        o["gen_open"] += sum(t0 < t <= hi and k != "static" for t, k in v)
    hi = T - max(cut, 200)
    o["rec_n"] = sum(0 < t <= hi for t, _ in c["rec"])
    o["rec_open"] = sum(0 < t <= hi and k != "static" for t, k in c["rec"])
    return o


def main():
    rng, summ = random.Random(116), {}
    for name, folder, odd in (("all", "112_parts", False), ("holdout", "112_parts_holdout_h2000", True)):
        cs = load(folder, odd)
        print("==", name, len(cs), "records")
        for g in sorted({c["g"] for c in cs}) + ["pooled"]:
            C = [c for c in cs if g in (c["g"], "pooled")]
            for cut in CUTS:
                k = [counts(c, cut) for c in C]
                s = dict(rate_ratio=ratio(k, lambda x: x["rate_rec"], lambda x: x["rate_gen"], rng),
                         open_rec=ratio(k, lambda x: x["rec_open"], lambda x: x["rec_n"], rng),
                         open_gen=ratio(k, lambda x: x["gen_open"], lambda x: x["gen_n"], rng))
                summ[f"{name}:{g}:cut{cut}"] = s
                print(name, g, "cut", cut, {a: "%d/%d=%.2f [%.2f, %.2f]" % (r["num"], r["den"], r["ratio"], *r["ci90"]) for a, r in s.items()})
    json.dump(dict(CUTS=CUTS, summary=summ), open(ROOT / "results/116_runin_recheck.json", "w"), indent=1)


if __name__ == "__main__":
    main()

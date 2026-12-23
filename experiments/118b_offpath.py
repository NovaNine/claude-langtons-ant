"""
Experiment 118b: re-read of 118's queries (no simulation), after 118 showed that much sharing runs through the
record's own path. Among queries whose last 100 moves are *not* a stretch of the record's path (S_rec < 100),
do launches still end stretches shared with other generic orbits more often than base points at the same time
since the fork and on the same ground?

    python3 experiments/118b_offpath.py      (needs results/118_parts/, ~30 s: 118_route_entry.py)
Writes results/118b_offpath.json. Bootstrap over records Random(1182).
"""
import collections, importlib.util, json, pathlib, random

ROOT = pathlib.Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("e118", ROOT / "experiments/118_route_entry.py")
e = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e)

G = collections.defaultdict(list)
for f in sorted(e.PARTS.glob("*.json")):
    c = json.load(open(f))
    c["by"] = collections.defaultdict(list)
    for r in c["rows"]:
        if r["rec"] < 100 and r["k"] != "recpt":
            c["by"][r["k"]].append(r)
    G["mu200 K=200" if c["group"].startswith("mu200") else "std K<=20" if c["K"] <= 20 else "std K>=40"].append(c)
    G["all"].append(c)
rng, out = random.Random(1182), {}
fm = lambda x: "%.3f [%.3f-%.3f]" % (x["v"], *x["ci90"])
for g, C in sorted(G.items()):
    w = e.resamples(len(C), rng)
    o = out[g] = dict(records=len(C), raw={k: dict(n=sum(len(c["by"][k]) for c in C), p100=e.boot(C, w, k, lambda r: r["S"] >= 100),
                                                 p1000=e.boot(C, w, k, lambda r: r["S"] >= 1000))
                                          for k in ("launch",) + tuple(f"back:{m}" for m in e.BACK) + ("base",)})
    o["matched_time"] = e.standardised(C, w, e.e_bin)
    o["matched_time_ground"] = e.standardised(C, w, lambda c, r: (e.e_bin(c, r), e.inh_bin(r)))
    print("==", g, {k: (v["n"], fm(v["p100"]), fm(v["p1000"])) for k, v in o["raw"].items()})
    for k in ("matched_time", "matched_time_ground"):
        print("  ", k, {a: fm(b) if a != "kept" else b for a, b in o[k].items()})
json.dump(out, open(ROOT / "results/118b_offpath.json", "w"), indent=1)

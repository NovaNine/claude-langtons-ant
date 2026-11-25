"""
Experiment 046: archive the first finished `cw41-*` jobs (K=150 / 60 mu 160, K=30
mu 160 at 6000 gens, the first K=10 mu 200 at 6000 gens, one more K=100 mu 160)
with experiment 036's protocol unchanged (re-verify every best >= 1.5M at 20M
steps / 8192 grid; summaries per (K, gens, variant); variant vs standard),
bootstrap seed random.Random(46), plus 044's population-size table and a
**mu-160 delay-vs-K curve** (every K with >= 4 mu-160 / lam-1600 / niche-5
3000-gen runs) against the standard and mu-80 curves at the same Ks: log-log slope,
90% bootstrap CI (seeds resampled within K), slope differences.

    python3 experiments/046_collect_041_044.py ../queue

Writes results/046_worker_batches_041_044.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


e036 = _load("e036", "036_collect_031_034.py")
e044 = _load("e044", "044_collect_038_041.py")

e036.ARCHIVES = e036.ARCHIVES + ("036_worker_batches_031_034.json", "038_worker_batches_034_036.json",
                                "041_worker_batches_036_038.json", "044_worker_batches_038_041.json")
e036.NEW_PREFIXES = ("cw41-", "cw44-")
e036.PREFIXES = tuple(dict.fromkeys(e036.PREFIXES + e036.NEW_PREFIXES + ("cw38-",)))
e036.OUT = ROOT / "results/046_worker_batches_041_044.json"
_Random = random.Random
e036.random = type("R", (), {"Random": staticmethod(lambda seed: _Random(46))})
SEED = 46


def verify(e):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e036.e031.verify(e)


e036.verify = verify


def by_variant(runs, gens, mu):
    g = defaultdict(list)
    for e in runs:
        p = e["params"]
        if p["gens"] == gens and p.get("mu", 40) == mu and p.get("niche", 5) == 5 and p.get("lam", 400) == 10 * mu:
            g[p["K"]].append(e["best"])
    return g


def curve_compare(runs, mu=160, min_n=4):
    rng = _Random(SEED)
    data = {m: by_variant(runs, 3000, m) for m in (40, 80, mu)}
    Ks = sorted(K for K, v in data[mu].items() if len(v) >= min_n and len(data[40].get(K, [])) >= 16)
    out = dict(Ks=Ks)
    for m in (40, 80, mu):
        if all(K in data[m] for K in Ks):
            out[f"mu{m}"] = dict(n=[len(data[m][K]) for K in Ks], medians=[st.median(data[m][K]) for K in Ks],
                                 slope=round(e036.loglog_slope(Ks, [st.median(data[m][K]) for K in Ks]), 3),
                                 ci90=e036.boot_slope(Ks, data[m], rng))
    for m in (40, 80):
        if f"mu{m}" not in out:
            continue
        d = sorted(e036.loglog_slope(Ks, [st.median([rng.choice(data[mu][K]) for _ in data[mu][K]]) for K in Ks]) -
                   e036.loglog_slope(Ks, [st.median([rng.choice(data[m][K]) for _ in data[m][K]]) for K in Ks])
                   for _ in range(2000))
        out[f"slope_diff_mu{mu}_minus_mu{m}"] = dict(point=round(out[f"mu{mu}"]["slope"] - out[f"mu{m}"]["slope"], 3),
                                                      ci90=[round(d[100], 3), round(d[1899], 3)])
    out["ratio_to_mu40_per_K"] = {K: round(st.median(data[mu][K]) / st.median(data[40][K]), 3) for K in Ks}
    return out


if __name__ == "__main__":
    e036.main()
    d = json.load(open(e036.OUT))
    d["source"] = "compute branch results/cw41-* at collection 2026-11-25 ~04:40 UTC; earlier archives 019-044"
    allruns = list(e036.load_archives().values()) + d["runs"]
    d["population_series"] = e044.population_table(allruns)
    for K, row in d["population_series"].items():
        print("pop K=%s" % K, {mu: (r["n"], r["median"], r["ratio_to_mu40"]) for mu, r in row.items()})
    d["mu160_curve"] = curve_compare(allruns)
    print("mu160 curve", json.dumps(d["mu160_curve"]))
    g6 = {}
    for m, G in ((160, 6000), (200, 6000), (40, 12000), (40, 6000)):
        for K, v in sorted(by_variant(allruns, G, m).items()):
            g6[f"K{K}_mu{m}_g{G}"] = dict(n=len(v), median=st.median(v), max=max(v))
    d["long_runs"] = g6
    print("long runs", json.dumps(g6))
    json.dump(d, open(e036.OUT, "w"), indent=1)

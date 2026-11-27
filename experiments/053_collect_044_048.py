"""
Experiment 053: archive the finished `cw44-*` (K=120 / K=40 mu 160) and `cw46-*`
(K=20 / K=40 mu 160) jobs with experiment 036's protocol unchanged (re-verify every
best >= 1.5M at 20M steps / 8192 grid), bootstrap seed random.Random(53), plus 044's
population table, 046's mu-160 curve (all Ks with n >= 4) and 048's long-run table.

    python3 experiments/053_collect_044_048.py ../queue

Writes results/053_worker_batches_044_048.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


e046 = _load("e046", "046_collect_041_044.py")
e036, e044 = e046.e036, e046.e044
e036.ARCHIVES = e036.ARCHIVES + ("046_worker_batches_041_044.json", "048_worker_batches_041_046.json")
e036.NEW_PREFIXES = ("cw44-", "cw46-", "cw48-")
e036.PREFIXES = tuple(dict.fromkeys(e036.PREFIXES + e036.NEW_PREFIXES))
e036.OUT = ROOT / "results/053_worker_batches_044_048.json"
_Random = random.Random
e036.random = type("R", (), {"Random": staticmethod(lambda seed: _Random(53))})
e046.SEED = 53


def verify(e):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e036.e031.verify(e)


e036.verify = verify

if __name__ == "__main__":
    e036.main()
    d = json.load(open(e036.OUT))
    d["source"] = "compute branch results/cw44-*, cw46-* at collection 2026-11-27 ~04:35 UTC; earlier archives 019-048"
    allruns = list(e036.load_archives().values()) + d["runs"]
    d["population_series"] = e044.population_table(allruns)
    for K, row in d["population_series"].items():
        print("pop K=%s" % K, {mu: (r["n"], r["median"], r["ratio_to_mu40"]) for mu, r in row.items()})
    d["mu160_curve"] = e046.curve_compare(allruns)
    print("mu160 curve", json.dumps(d["mu160_curve"]))
    g6 = {}
    for m, G in ((160, 6000), (200, 6000), (40, 12000), (40, 6000)):
        for K, v in sorted(e046.by_variant(allruns, G, m).items()):
            g6[f"K{K}_mu{m}_g{G}"] = dict(n=len(v), median=st.median(v), max=max(v))
    d["long_runs"] = g6
    json.dump(d, open(e036.OUT, "w"), indent=1)

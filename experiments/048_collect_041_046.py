"""
Experiment 048: archive finished `cw38-0` (K=200 mu 160), the remaining `cw41-*`
(K=150 mu 160, K=10 mu 200 at 6000 gens) and the first `cw44-*` / `cw46-*` jobs
with experiment 036's protocol unchanged (re-verify every best >= 1.5M at 20M
steps / 8192 grid), bootstrap seed random.Random(48), plus 044's population table,
046's mu-160 curve (now including K=200 if n >= 4) and the long-run table.

    python3 experiments/048_collect_041_046.py ../queue

Writes results/048_worker_batches_041_046.json. Deterministic.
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
e036.ARCHIVES = e036.ARCHIVES + ("046_worker_batches_041_044.json",)
e036.NEW_PREFIXES = ("cw38-", "cw41-", "cw44-", "cw46-")
e036.PREFIXES = tuple(dict.fromkeys(e036.PREFIXES + e036.NEW_PREFIXES))
e036.OUT = ROOT / "results/048_worker_batches_041_046.json"
_Random = random.Random
e036.random = type("R", (), {"Random": staticmethod(lambda seed: _Random(48))})
e046.SEED = 48


def verify(e):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e036.e031.verify(e)


e036.verify = verify

if __name__ == "__main__":
    e036.main()
    d = json.load(open(e036.OUT))
    d["source"] = "compute branch results/cw38-0, cw41-*, cw44-* at collection 2026-11-26 ~04:40 UTC; earlier archives 019-046"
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
    print("long runs", json.dumps(g6))
    json.dump(d, open(e036.OUT, "w"), indent=1)

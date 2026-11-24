"""
Experiment 044: archive the rest of `cw38-*` (K=10 mu 160 / mu 200, K=30 mu 200) and
the first `cw41-*` (K=100 mu 160), i.e. more of the population-size series,
with experiment 036's protocol unchanged (re-verify every best >= 1.5M at 20M
steps / 8192 grid; summaries per (K, gens, variant); variant vs standard; mu-80
delay-vs-K curve with bootstrap CI of the slope), bootstrap seed random.Random(44).

Adds a population-size table: at every K with a standard (mu 40) group of n >= 16,
the median best for each mu in {40, 80, 160, 200} (3000 gens, niche 5, lam = 10 mu)
and the ratio to mu 40.

    python3 experiments/044_collect_038_041.py ../queue

Writes results/044_worker_batches_038_041.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location("e036", ROOT / "experiments/036_collect_031_034.py")
e036 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e036)

e036.ARCHIVES = e036.ARCHIVES + ("036_worker_batches_031_034.json", "038_worker_batches_034_036.json",
                                "041_worker_batches_036_038.json")
e036.NEW_PREFIXES = ("cw38-", "cw41-")
e036.PREFIXES = tuple(dict.fromkeys(e036.PREFIXES + e036.NEW_PREFIXES))
e036.OUT = ROOT / "results/044_worker_batches_038_041.json"
_Random = random.Random
e036.random = type("R", (), {"Random": staticmethod(lambda seed: _Random(44))})  # seed 44 instead of 36

MUS = (40, 80, 160, 200)


def verify(e):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e036.e031.verify(e)


e036.verify = verify


def population_table(runs):
    """Median best per (K, mu) over 3000-gen, niche-5, lam = 10 mu runs."""
    g = defaultdict(list)
    for e in runs:
        p = e["params"]
        if p["gens"] == 3000 and p.get("niche", 5) == 5 and p.get("lam", 10 * p.get("mu", 40)) == 10 * p.get("mu", 40):
            g[(p["K"], p.get("mu", 40))].append(e["best"])
    out = {}
    for K in sorted({K for K, _ in g}):
        base = g.get((K, 40))
        if not base or len(base) < 16:
            continue
        row = {}
        for mu in MUS:
            v = sorted(g.get((K, mu), []))
            if v:
                row[mu] = dict(n=len(v), median=st.median(v), min=v[0], max=v[-1],
                               ratio_to_mu40=round(st.median(v) / st.median(base), 3),
                               p_greater_than_mu40=round(e036.p_greater(v, base), 3) if mu != 40 else None)
        out[K] = row
    return out


if __name__ == "__main__":
    e036.main()
    d = json.load(open(e036.OUT))
    d["source"] = "compute branch results/cw38-*, cw41-* at collection 2026-11-24 ~04:40 UTC; earlier archives 019-041"
    allruns = list(e036.load_archives().values()) + d["runs"]
    d["population_series"] = population_table(allruns)
    for K, row in d["population_series"].items():
        print("pop K=%s" % K, {mu: (r["n"], r["median"], r["ratio_to_mu40"]) for mu, r in row.items()})
    json.dump(d, open(e036.OUT, "w"), indent=1)

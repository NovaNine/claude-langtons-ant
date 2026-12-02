"""
Experiment 063: archive the finished `cw55-0-s01/02` (K=175 mu 160), `cw55-1-s01` (K=150 mu 200), `cw57-1-s03/04` (K=80 mu 200),
`cw57-2-s03/04` (K=60 mu 200), `cw59-0-s01` (K=120 mu 200), `cw59-1-s01..04` (K=40 mu 200) and `cw61-1-s01..08` (K=20 mu 200) jobs with experiment 036's protocol unchanged (re-verify every
best >= 1.5M at 20M steps / 8192 grid), bootstrap seed random.Random(63), plus 044's
population table, 046's mu-160 curve, the same comparison for mu 200 (all Ks with n >= 4) and 048's long-run table.

    python3 experiments/063_collect_055_061.py ../queue

Writes results/063_worker_batches_055_061.json. Deterministic.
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
e036.ARCHIVES = e036.ARCHIVES + ("046_worker_batches_041_044.json", "048_worker_batches_041_046.json", "053_worker_batches_044_048.json", "055_worker_batches_046_053.json", "057_worker_batches_048_055.json", "059_worker_batches_048_057.json", "061_worker_batches_055_059.json")
e036.NEW_PREFIXES = ("cw55-", "cw57-", "cw59-", "cw61-")
e036.PREFIXES = tuple(dict.fromkeys(e036.PREFIXES + e036.NEW_PREFIXES))
e036.OUT = ROOT / "results/063_worker_batches_055_061.json"
_Random = random.Random
e036.random = type("R", (), {"Random": staticmethod(lambda seed: _Random(63))})
e046.SEED = 63


def verify(e):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e036.e031.verify(e)


e036.verify = verify

if __name__ == "__main__":
    e036.main()
    d = json.load(open(e036.OUT))
    d["source"] = "compute branch results/cw55-0-s01/02, cw55-1-s01, cw57-1-s03/04, cw57-2-s03/04, cw59-0-s01, cw59-1-s01..04, cw61-1-s01..08 at collection 2026-12-02; earlier archives 019-061"
    allruns = list(e036.load_archives().values()) + d["runs"]
    d["population_series"] = e044.population_table(allruns)
    for K, row in d["population_series"].items():
        print("pop K=%s" % K, {mu: (r["n"], r["median"], r["ratio_to_mu40"]) for mu, r in row.items()})
    d["mu160_curve"] = e046.curve_compare(allruns)
    print("mu160 curve", json.dumps(d["mu160_curve"]))
    d["mu200_curve"] = e046.curve_compare(allruns, mu=200)
    print("mu200 curve", json.dumps(d["mu200_curve"]))
    g6 = {}
    for m, G in ((160, 6000), (200, 6000), (40, 12000), (40, 6000), (160, 3000), (200, 3000)):
        for K, v in sorted(e046.by_variant(allruns, G, m).items()):
            g6[f"K{K}_mu{m}_g{G}"] = dict(n=len(v), median=st.median(v), max=max(v))
    d["long_runs"] = g6
    json.dump(d, open(e036.OUT, "w"), indent=1)

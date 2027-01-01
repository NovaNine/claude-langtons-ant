"""
Experiment 156: archive the finished fill-135 mu-200 jobs with experiment 036's protocol unchanged (re-verify every
best >= 1.5M at 20M steps / 8192 grid), bootstrap seed random.Random(156), plus 044's
population table, 046's mu-160 curve, the same comparison for mu 200 (all Ks with n >= 4) and 048's long-run table.

    python3 experiments/156_collect_135.py ../queue

Writes results/156_worker_batches_135.json. Deterministic.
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
e036.ARCHIVES = e036.ARCHIVES + ("046_worker_batches_041_044.json", "048_worker_batches_041_046.json", "053_worker_batches_044_048.json", "055_worker_batches_046_053.json", "057_worker_batches_048_055.json", "059_worker_batches_048_057.json", "061_worker_batches_055_059.json", "063_worker_batches_055_061.json", "065_worker_batches_059_063.json", "067_worker_batches_061_063.json", "070_worker_batches_061_067.json", "076_worker_batches_065_069.json", "078_worker_batches_069.json", "082_worker_batches_069_076.json", "085_worker_batches_067_078.json", "087_worker_batches_078_085.json", "089_worker_batches_085.json", "092_worker_batches_082_089.json", "094_worker_batches_082_089.json", "096_worker_batches_089_092.json", "098_worker_batches_092_094.json", "100_worker_batches_092_094.json", "103_worker_batches_094_096.json", "105_worker_batches_096.json", "107_worker_batches_094_103.json", "109_worker_batches_096_105.json", "111_worker_batches_096_107.json", "114_worker_batches_096_109.json", "117_worker_batches_109_111.json", "120_worker_batches_109_117.json", "125_worker_batches_098_117.json", "128_worker_batches_117_120.json", "131_worker_batches_120.json", "135_worker_batches_120_125.json", "141_worker_batches_117_128.json", "148_worker_batches_125_128.json", "152_worker_batches_128_135.json")
e036.NEW_PREFIXES = ("fill-135-",)
e036.PREFIXES = tuple(dict.fromkeys(e036.PREFIXES + e036.NEW_PREFIXES))
e036.OUT = ROOT / "results/156_worker_batches_135.json"
_Random = random.Random
e036.random = type("R", (), {"Random": staticmethod(lambda seed: _Random(156))})
e046.SEED = 156


def verify(e):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e036.e031.verify(e)


e036.verify = verify

if __name__ == "__main__":
    e036.main()
    d = json.load(open(e036.OUT))
    d["source"] = "compute branch results (5 fill- jobs) at collection 2027-01-01 UTC; earlier archives 019-152"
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
    # niche variants at small K (mu 200, 3000 gens): Entry 054 predicted no gain over niche 5
    nt = {}
    for e in allruns:
        p = e["params"]
        if p["K"] <= 20 and p.get("mu", 40) == 200 and p["gens"] == 3000:
            nt.setdefault(f"K{p['K']}_n{p.get('niche', 5)}", []).append(e["best"])
    d["niche_table"] = {k: dict(n=len(v), median=st.median(v), max=max(v), values=sorted(v)) for k, v in sorted(nt.items())}
    print("niche", json.dumps({k: (v["n"], v["median"], v["max"]) for k, v in d["niche_table"].items()}))
    json.dump(d, open(e036.OUT, "w"), indent=1)

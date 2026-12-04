"""
Experiment 069: lottery decomposition of the mu-200 optimiser's records (follow-up to 068).

068 found that the standard optimiser's records have a lottery score L = n_nat * p of
~5 at K = 10-20 and ~10 at K >= 60 (L / ln(M) 0.36-0.39 vs 0.67-0.73). Question: does
the 5x larger population (mu 200, lam 2000, niche 5, 3000 gens, M ~ 6M children),
which helps small K most (x1.8-3.2 at K <= 40), raise L, lower p, or lengthen the
steps per visit s? Under independent draws L should stay <= ln(M) ~ 15.6.
Same protocol and code as 068 (68's analyse / case_stats; seeds keyed by label), 8
mu-200 records (first 8 job ids) at each K in KS. Bootstrap random.Random(6901).

    python3 experiments/069_lottery_mu200.py
Writes results/069_lottery_mu200.json. Deterministic.
"""
import glob, importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from compute.crossover import unpack

_spec = importlib.util.spec_from_file_location("e068", ROOT / "experiments/068_lottery_across_K.py")
e068 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e068)

KS = (10, 20, 40, 100, 150)
OUT = ROOT / "results/069_lottery_mu200.json"


def analyse(a):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e068.analyse(a)


def cases():
    arch = {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            if "best_pattern_hex" in e:
                arch[e["job_id"]] = e
    out = []
    for K in KS:
        g = sorted((e for e in arch.values() if e["params"]["K"] == K and e["params"]["gens"] == 3000
                    and (e["params"]["mu"], e["params"]["lam"], e["params"]["niche"]) == (200, 2000, 5)),
                   key=lambda e: e["job_id"])[:8]
        out += [(f"record:{e['job_id']}", K, sorted(unpack(e["best_pattern_hex"], K)), e["best"],
                 e.get("evals") or e["params"]["pool"] + e["params"]["lam"] * e["params"]["gens"]) for e in g]
    return out


def main():
    cs = sorted(cases(), key=lambda a: -a[3])
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    S = [e068.case_stats(c) for c in out]
    std = {c["label"]: c for c in json.load(open(ROOT / "results/068_lottery_across_K.json"))["cases"]}
    rng = random.Random(6901)
    table = {}
    for K in KS:
        g = [s for s in S if s["K"] == K]
        h = [s for s in std.values() if s["label"].startswith("record") and s["K"] == K]
        row = dict(n=len(g), T_median=st.median(s["T"] for s in g), p_pooled=round(e068.pooled_p(g), 5),
                   p_ci90=e068.boot(g, e068.pooled_p, rng), s_nat=round(st.median(s["s_nat"] for s in g)),
                   s_gen=round(st.median(s["s_gen"] for s in g)), n_nat_median=st.median(s["n_nat"] for s in g),
                   L_median=round(st.median(s["L"] for s in g), 2),
                   L_ci90=e068.boot(g, lambda cs: st.median(s["L"] for s in cs), rng),
                   L_over_lnM_median=round(st.median(s["L_over_lnM"] for s in g), 3),
                   logP_median=round(st.median(s["logP_survive"] for s in g), 2))
        if h:
            row["vs_standard"] = dict(T=round(row["T_median"] / st.median(s["T"] for s in h), 3),
                                      p=round(row["p_pooled"] / e068.pooled_p(h), 3),
                                      s_nat=round(row["s_nat"] / st.median(s["s_nat"] for s in h), 3),
                                      L=round(row["L_median"] / st.median(s["L"] for s in h), 3))
        table[f"K{K}"] = row
        print(K, json.dumps(row))
    json.dump(dict(params=dict(KS=KS, protocol="068", bootstrap="Random(6901)"), table=table, cases=S,
                   raw=[dict(label=c["label"], natural_visits=c["n_nat"], orbits=c["orbits"]) for c in out]),
              open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

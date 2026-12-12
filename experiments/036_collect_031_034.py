"""
Experiment 036: archive the rest of `cw31-*` (mu 80 / lam 800 at K = 200 / 150 /
30 / 10; mu 160 / lam 1600 at K=100) and the first `cw34-*` (mu 80 at K=100),
then:

  - re-verify every best >= 1.5M at 20M steps / 8192 grid (protocol of 021-034);
  - summarise every (K, gens, variant) group over all archives;
  - compare each variant with the standard 3000-gen runs at the same K;
  - mu 80 delay-vs-K curve over every K with >= 4 mu-80 runs, vs the standard
    curve at the same Ks (bootstrap of seeds within K, random.Random(36), 2000
    resamples), plus the a + b K^2 / power-law fits to the mu-80 medians.

    python3 experiments/036_collect_031_034.py ../queue

Writes results/036_worker_batches_031_034.json. Deterministic.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from collections import defaultdict
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from compute.crossover import pack, unpack

_spec = importlib.util.spec_from_file_location("e031", ROOT / "experiments/031_collect_026_028.py")
e031 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e031)
loglog_slope, fit_a_bK2, p_greater, variant = e031.loglog_slope, e031.fit_a_bK2, e031.p_greater, e031.variant

VERIFY_AT = e031.VERIFY_AT
GENS_KEPT = e031.GENS_KEPT
ARCHIVES = e031.ARCHIVES + ("031_worker_batches_026_028.json", "034_worker_batches_028_031.json")
NEW_PREFIXES = ("cw31-", "cw34-")
PREFIXES = e031.PREFIXES + NEW_PREFIXES
STANDARD = e031.STANDARD
MU80 = "mu80_lam800_niche5"
OUT = ROOT / "results/036_worker_batches_031_034.json"


def verify(e):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e031.verify(e)


def load_archives():
    out = {}
    for name in ARCHIVES:
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            e["best_at_gen"] = {int(k): v for k, v in e["best_at_gen"].items()}
            out[e["job_id"]] = e
    return out


def collect(queue, prev):
    runs, other = [], []
    for f in sorted((queue / "results").glob("*.json")):  # filtered by NEW_PREFIXES below (was "cw*.json", which skipped fill- jobs; Entry 062)
        d = json.load(open(f))
        if d["job_id"] in prev or not d["job_id"].startswith(NEW_PREFIXES):
            continue
        if d["status"] != "ok":
            other.append(dict(job_id=d["job_id"], status=d["status"], detail=d.get("detail")))
            continue
        r = d["result"]
        h, K = r["best_history"], r["params"]["K"]
        pat = unpack(r["top"][0]["pattern_hex"], K)
        runs.append(dict(job_id=d["job_id"], worker=d["worker"], hours_last_segment=round(d["seconds"] / 3600, 3),
                         params=r["params"], evals=r["evals"], non_ok=r["non_ok"], best=r["best"],
                         black_cells=len(pat), best_at_gen={g: h[g - 1] for g in GENS_KEPT if g <= len(h)},
                         gen_final_best_reached=h.index(h[-1]) + 1, history_every10=h[9::10],
                         best_pattern_hex=pack(pat, K)))
    return runs, other


def boot_slope(Ks, data, rng, n=2000):
    pts = sorted(loglog_slope(Ks, [st.median([rng.choice(data[K]) for _ in data[K]]) for K in Ks]) for _ in range(n))
    return [round(pts[n // 20], 3), round(pts[n - 1 - n // 20], 3)]


def fits(Ks, meds):
    a, b = fit_a_bK2(Ks, meds)
    s = loglog_slope(Ks, meds)
    c = math.exp(st.mean([math.log(m) - s * math.log(K) for K, m in zip(Ks, meds)]))
    return dict(Ks=Ks, medians=meds, a=round(a), b=round(b, 2), power_s=round(s, 3),
                rms_rel_quad=round(math.sqrt(st.mean([((a + b * K * K) / m - 1) ** 2 for K, m in zip(Ks, meds)])), 4),
                rms_rel_power=round(math.sqrt(st.mean([(c * K ** s / m - 1) ** 2 for K, m in zip(Ks, meds)])), 4),
                K250_quad_power=[round(a + b * 250 ** 2), round(c * 250 ** s)])


def main():
    queue = pathlib.Path(sys.argv[1])
    prev = load_archives()
    runs, other = collect(queue, prev)
    with Pool(4) as p:
        ver = dict(p.map(verify, [e for e in runs if e["best"] >= VERIFY_AT], chunksize=1))
    for e in runs:
        if e["job_id"] in ver:
            v = ver[e["job_id"]]
            e["verify_20M_8192"] = v
            print(e["job_id"], "claimed", e["best"], "verify", v,
                  "OK" if v["onset"] == e["best"] and not v["left_grid"] else "MISMATCH")
    print(len(runs), "new runs archived; non-ok:", other)

    groups = defaultdict(list)
    for e in list(prev.values()) + runs:
        if e["job_id"].startswith(PREFIXES):
            groups[(e["params"]["K"], e["params"]["gens"], variant(e["params"]))].append(e)
    summary = {}
    for (K, G, V), g in sorted(groups.items()):
        v = sorted(e["best"] for e in g)
        summary[f"K{K}_g{G}_{V}"] = dict(K=K, gens=G, variant=V, n=len(v), median=st.median(v), min=v[0], max=v[-1],
                                         q25_q75=[v[len(v) // 4], v[(3 * len(v)) // 4]] if len(v) >= 4 else None,
                                         non_ok_total=sum(e["non_ok"] for e in g),
                                         median_hours=st.median([e.get("hours_last_segment", 0) for e in g]))
        print(f"K={K} g={G} {V}", summary[f"K{K}_g{G}_{V}"])

    rng = random.Random(36)
    strict = {K: [e["best"] for e in g] for (K, G, V), g in groups.items() if G == 3000 and V == STANDARD and len(g) >= 16}
    Ks40 = sorted(K for K in strict if K >= 40)
    std_fits = fits(Ks40, [st.median(strict[K]) for K in Ks40])
    print("standard fits K>=40", std_fits)

    variants = {}
    for (K, G, V), g in sorted(groups.items()):
        if V != STANDARD and K in strict:
            var, std = [e["best"] for e in g], strict[K]
            variants[f"K{K}_g{G}_{V}"] = dict(n=len(var), median=st.median(var), min=min(var), max=max(var),
                                               n_standard=len(std), median_standard=st.median(std),
                                               ratio_of_medians=round(st.median(var) / st.median(std), 4),
                                               p_variant_greater=round(p_greater(var, std), 4),
                                               median_hours=st.median([e.get("hours_last_segment", 0) for e in g]))
            print("variant", K, G, V, variants[f"K{K}_g{G}_{V}"])

    mu80 = {K: [e["best"] for e in g] for (K, G, V), g in groups.items() if G == 3000 and V == MU80 and len(g) >= 4}
    Ks = sorted(K for K in mu80 if K in strict)
    curve = {}
    for name, data in (("mu80", mu80), ("standard", strict)):
        curve[name] = dict(Ks=Ks, n=[len(data[K]) for K in Ks], medians=[st.median(data[K]) for K in Ks],
                           slope=round(loglog_slope(Ks, [st.median(data[K]) for K in Ks]), 3), ci90=boot_slope(Ks, data, rng))
    diffs = sorted(loglog_slope(Ks, [st.median([rng.choice(mu80[K]) for _ in mu80[K]]) for K in Ks]) -
                   loglog_slope(Ks, [st.median([rng.choice(strict[K]) for _ in strict[K]]) for K in Ks]) for _ in range(2000))
    curve["slope_diff_mu80_minus_standard"] = dict(point=round(curve["mu80"]["slope"] - curve["standard"]["slope"], 3),
                                                   ci90=[round(diffs[100], 3), round(diffs[1899], 3)])
    curve["ratio_per_K"] = {K: round(st.median(mu80[K]) / st.median(strict[K]), 3) for K in Ks}
    k40 = [K for K in Ks if K >= 40]
    if len(k40) >= 3:
        curve["mu80_fits_K40up"] = fits(k40, [st.median(mu80[K]) for K in k40])
    print("mu80 curve", json.dumps(curve))

    json.dump(dict(source="compute branch results/cw31-*, cw34-* at collection 2026-11-21 ~04:40 UTC; "
                          "earlier archives 019-034 (summary/fits use all)",
                   note="best_pattern_hex: compute.crossover.pack/unpack with the job's K. Groups keyed by variant.",
                   summary=summary, standard_fits_K40up=std_fits, variants=variants, mu80_curve=curve,
                   non_ok_results=other, runs=runs), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

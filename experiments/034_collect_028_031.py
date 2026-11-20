"""
Experiment 034: archive the rest of `cw28-*` (K=200 standard; K=100 / K=60
mu 80 / lam 800; K=60 niche 0 and niche 15) and the first `cw31-*` (mu 80 at
K = 150 / 30), then:

  - refit the standard 3000-gen delay-vs-K data (same protocol as 031);
  - compare each optimiser variant with the standard 3000-gen runs at the same K
    (ratio of medians, P(variant > standard) by pair counting, evals ratio);
  - build the mu 80 / lam 800 delay-vs-K curve from whatever Ks have >= 5 runs
    and compare its log-log slope with the standard curve at the same Ks
    (bootstrap of seeds within K, random.Random(34), 2000 resamples).

Archive protocol as in experiments 021-031 (bit-packed best, best every 10
gens, every best >= 1.5M re-verified at 20M / 8192). Reuses 031's helpers.

    python3 experiments/034_collect_028_031.py ../queue

Writes results/034_worker_batches_028_031.json. Deterministic.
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
ARCHIVES = e031.ARCHIVES + ("031_worker_batches_026_028.json",)
PREFIXES = e031.PREFIXES + ("cw31-",)
STANDARD = e031.STANDARD
MU80 = "mu80_lam800_niche5"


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
    for f in sorted((queue / "results").glob("cw*.json")):
        d = json.load(open(f))
        if d["job_id"] in prev or not d["job_id"].startswith(("cw28-", "cw31-")):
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


def main():
    queue = pathlib.Path(sys.argv[1])
    prev = load_archives()
    runs, other = collect(queue, prev)
    with Pool(4) as p:
        ver = dict(p.map(verify, [e for e in runs if e["best"] >= VERIFY_AT], chunksize=1))
    for e in runs:
        if e["job_id"] in ver:
            e["verify_20M_8192"] = ver[e["job_id"]]
            ok = ver[e["job_id"]]["onset"] == e["best"] and not ver[e["job_id"]]["left_grid"]
            print(e["job_id"], "claimed", e["best"], "verify", ver[e["job_id"]], "OK" if ok else "MISMATCH")
    print(len(runs), "new runs archived; non-ok:", other)

    allruns = list(prev.values()) + [dict(e) for e in runs]
    groups = defaultdict(list)
    for e in allruns:
        if e["job_id"].startswith(PREFIXES):
            groups[(e["params"]["K"], e["params"]["gens"], variant(e["params"]))].append(e)
    summary = {}
    for key in sorted(groups):
        K, G, V = key
        v = sorted(e["best"] for e in groups[key])
        summary[f"K{K}_g{G}_{V}"] = dict(K=K, gens=G, variant=V, n=len(v), median=st.median(v), min=v[0], max=v[-1],
                                         q25_q75=[v[len(v) // 4], v[(3 * len(v)) // 4]] if len(v) >= 4 else None,
                                         non_ok_total=sum(e["non_ok"] for e in groups[key]),
                                         median_hours=st.median([e["hours_last_segment"] for e in groups[key]
                                                                 if "hours_last_segment" in e] or [0]))
        print(f"K={K} g={G} {V}", summary[f"K{K}_g{G}_{V}"])

    strict = {K: [e["best"] for e in g] for (K, G, V), g in groups.items()
              if G == 3000 and V == STANDARD and len(g) >= 16}
    rng = random.Random(34)
    fits = {}
    for label, kmin in (("10-200", 0), ("60-200", 60), ("100-200", 100), ("150-200", 150)):
        Ks = sorted(K for K in strict if K >= kmin)
        pt = loglog_slope(Ks, [st.median(strict[K]) for K in Ks])
        boots = sorted(loglog_slope(Ks, [st.median([rng.choice(strict[K]) for _ in strict[K]]) for K in Ks])
                       for _ in range(2000))
        fits[f"strict16_{label}_median"] = dict(Ks=Ks, n=[len(strict[K]) for K in Ks], slope=round(pt, 3),
                                                ci90=[round(boots[100], 3), round(boots[1899], 3)])
        print("strict", label, fits[f"strict16_{label}_median"])
    Ks = sorted(K for K in strict if K >= 40)
    meds = [st.median(strict[K]) for K in Ks]
    a, b = fit_a_bK2(Ks, meds)
    s = loglog_slope(Ks, meds)
    c = math.exp(st.mean([math.log(m) - s * math.log(K) for K, m in zip(Ks, meds)]))
    quad = dict(Ks=Ks, n=[len(strict[K]) for K in Ks], a=round(a), b=round(b, 2), power_s=round(s, 3),
                rms_rel_quad=round(math.sqrt(st.mean([((a + b * K * K) / m - 1) ** 2 for K, m in zip(Ks, meds)])), 4),
                rms_rel_power=round(math.sqrt(st.mean([(c * K ** s / m - 1) ** 2 for K, m in zip(Ks, meds)])), 4),
                K200_obs_quad_power=[st.median(strict[200]), round(a + b * 4e4), round(c * 200 ** s)])
    print("fits K>=40 strict", quad)

    variants = {}
    for (K, G, V), g in sorted(groups.items()):
        if V != STANDARD and (K, 3000, STANDARD) in groups:
            std = [e["best"] for e in groups[(K, 3000, STANDARD)]]
            var = [e["best"] for e in g]
            variants[f"K{K}_g{G}_{V}"] = dict(n=len(var), median=st.median(var), min=min(var), max=max(var),
                                               n_standard=len(std), median_standard=st.median(std),
                                               ratio_of_medians=round(st.median(var) / st.median(std), 4),
                                               p_variant_greater=round(p_greater(var, std), 4),
                                               evals_ratio=round(st.median(e["evals"] for e in g) /
                                                                 st.median(e["evals"] for e in groups[(K, 3000, STANDARD)]), 3),
                                               median_hours=st.median([e["hours_last_segment"] for e in g]))
            print("variant", K, G, V, variants[f"K{K}_g{G}_{V}"])

    # mu 80 curve vs standard curve at the same Ks
    mu80 = {K: [e["best"] for e in g] for (K, G, V), g in groups.items() if G == 3000 and V == MU80 and len(g) >= 5}
    curve = {}
    Ks = sorted(K for K in mu80 if K in strict)
    if len(Ks) >= 2:
        for name, data in (("mu80", mu80), ("standard", strict)):
            pt = loglog_slope(Ks, [st.median(data[K]) for K in Ks])
            boots = sorted(loglog_slope(Ks, [st.median([rng.choice(data[K]) for _ in data[K]]) for K in Ks])
                           for _ in range(2000))
            curve[name] = dict(Ks=Ks, n=[len(data[K]) for K in Ks], medians=[st.median(data[K]) for K in Ks],
                               slope=round(pt, 3), ci90=[round(boots[100], 3), round(boots[1899], 3)])
        diff = sorted(loglog_slope(Ks, [st.median([rng.choice(mu80[K]) for _ in mu80[K]]) for K in Ks]) -
                      loglog_slope(Ks, [st.median([rng.choice(strict[K]) for _ in strict[K]]) for K in Ks])
                      for _ in range(2000))
        curve["slope_diff_mu80_minus_standard"] = dict(point=round(curve["mu80"]["slope"] - curve["standard"]["slope"], 3),
                                                       ci90=[round(diff[100], 3), round(diff[1899], 3)])
        curve["ratio_per_K"] = {K: round(st.median(mu80[K]) / st.median(strict[K]), 3) for K in Ks}
        print("mu80 curve", json.dumps(curve))

    json.dump(dict(source="compute branch results/cw28-*, cw31-* at collection 2026-11-20 ~04:35 UTC; "
                          "earlier archives 019-031 (summary/fits use all)",
                   note="best_pattern_hex: compute.crossover.pack/unpack with the job's K. Groups keyed by variant.",
                   summary=summary, fits=fits, fits_K40up=quad, variants=variants, mu80_curve=curve,
                   non_ok_results=other, runs=runs),
              open(ROOT / "results/034_worker_batches_028_031.json", "w"), indent=1)


if __name__ == "__main__":
    main()

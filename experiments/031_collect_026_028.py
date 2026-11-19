"""
Experiment 031: archive the finished `cw26-*` (K=200 / 150 / 120 extra 3000-gen
seeds) and first `cw28-*` (K=200 standard; optimiser-variant controls at K=100 /
60) results, then:

  - refit the 3000-gen delay-vs-K data with the new seeds (strict = standard
    params, mu 40 / lam 400 / niche 5, Ks with >= 16 seeds), a + b K^2 vs power law;
  - compare each optimiser variant with the standard 3000-gen runs at the same K
    (onset; Mann-Whitney-style P(variant > standard) by direct pair counting).

Runs are grouped by (K, gens, variant), variant = "mu{mu}_lam{lam}_niche{niche}",
so variant runs never enter the standard fits. Archive protocol as in experiments
021-028 (bit-packed best, best every 10 gens, every best >= 1.5M re-verified at
20M / 8192). Bootstrap random.Random(31), 2000 resamples.

    python3 experiments/031_collect_026_028.py ../queue

Writes results/031_worker_batches_026_028.json. Deterministic.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from collections import defaultdict
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import pack, unpack

_spec = importlib.util.spec_from_file_location("e028", ROOT / "experiments/028_collect_025_026.py")
e028 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e028)
loglog_slope, fit_a_bK2 = e028.loglog_slope, e028.fit_a_bK2

VERIFY_AT = 1_500_000
GENS_KEPT = e028.GENS_KEPT
ARCHIVES = e028.ARCHIVES + ("028_worker_batches_025_026.json",)
PREFIXES = e028.PREFIXES + ("cw28-",)
STANDARD = "mu40_lam400_niche5"


def variant(p):
    return f"mu{p['mu']}_lam{p['lam']}_niche{p['niche']}"


def load_archives():
    out = {}
    for name in ARCHIVES:
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            e["best_at_gen"] = {int(k): v for k, v in e["best_at_gen"].items()}
            out[e["job_id"]] = e
    return out


def collect(queue, prev):
    runs, other = [], []
    for f in sorted((queue / "results").glob("cw2[68]-*.json")):
        d = json.load(open(f))
        if d["job_id"] in prev:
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


def verify(e):
    pat = unpack(e["best_pattern_hex"], e["params"]["K"])
    res = run_fast(pat, max_steps=20_000_000, size=8192)
    return e["job_id"], dict(onset=res.highway_onset, steps_run=res.steps_run, left_grid=res.left_grid)


def p_greater(a, b):
    """P(X > Y) + 0.5 P(X = Y) for X from a, Y from b (all pairs)."""
    return sum((x > y) + 0.5 * (x == y) for x in a for y in b) / (len(a) * len(b))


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
                                         median_hours=st.median([e["hours_last_segment"] for e in groups[key] if "hours_last_segment" in e] or [0]))
        print(f"K={K} g={G} {V}", summary[f"K{K}_g{G}_{V}"])

    strict = {K: [e["best"] for e in g] for (K, G, V), g in groups.items()
              if G == 3000 and V == STANDARD and len(g) >= 16}
    at3000 = defaultdict(list)
    for (K, G, V), g in groups.items():
        if V == STANDARD:
            for e in g:
                at3000[K].append(e["best"] if G == 3000 else e["best_at_gen"][3000])
    pooled = {K: v for K, v in at3000.items() if len(v) >= 8}
    rng = random.Random(31)
    fits = {}
    for setname, data in (("strict16", strict), ("pooled", pooled)):
        for label, kmin in (("10-200", 0), ("60-200", 60), ("100-200", 100), ("150-200", 150)):
            Ks = sorted(K for K in data if K >= kmin)
            pt = loglog_slope(Ks, [st.median(data[K]) for K in Ks])
            boots = sorted(loglog_slope(Ks, [st.median([rng.choice(data[K]) for _ in data[K]]) for K in Ks])
                           for _ in range(2000))
            fits[f"{setname}_{label}_median"] = dict(Ks=Ks, n=[len(data[K]) for K in Ks], slope=round(pt, 3),
                                                     ci90=[round(boots[100], 3), round(boots[1899], 3)])
            print(setname, label, fits[f"{setname}_{label}_median"])
    quad = {}
    for setname, data in (("strict16", strict), ("pooled", pooled)):
        Ks = sorted(K for K in data if K >= 40)
        meds = [st.median(data[K]) for K in Ks]
        a, b = fit_a_bK2(Ks, meds)
        s = loglog_slope(Ks, meds)
        c = math.exp(st.mean([math.log(m) - s * math.log(K) for K, m in zip(Ks, meds)]))
        quad[setname] = dict(Ks=Ks, n=[len(data[K]) for K in Ks], a=round(a), b=round(b, 2), power_s=round(s, 3),
                             obs_quad_power={K: [m, round(a + b * K * K), round(c * K ** s)] for K, m in zip(Ks, meds)},
                             rms_rel_quad=round(math.sqrt(st.mean([((a + b * K * K) / m - 1) ** 2 for K, m in zip(Ks, meds)])), 4),
                             rms_rel_power=round(math.sqrt(st.mean([(c * K ** s / m - 1) ** 2 for K, m in zip(Ks, meds)])), 4),
                             pred_K250=[round(a + b * 250 ** 2), round(c * 250 ** s)])
        print("fits K>=40", setname, quad[setname])
    variants = {}
    for (K, G, V), g in sorted(groups.items()):
        if V != STANDARD and (K, 3000, STANDARD) in groups:
            std = [e["best"] for e in groups[(K, 3000, STANDARD)]]
            var = [e["best"] for e in g]
            variants[f"K{K}_g{G}_{V}"] = dict(n=len(var), median=st.median(var), n_standard=len(std),
                                               median_standard=st.median(std),
                                               ratio_of_medians=round(st.median(var) / st.median(std), 4),
                                               p_variant_greater=round(p_greater(var, std), 4),
                                               evals_ratio=round(st.median(e["evals"] for e in g) /
                                                                 st.median(e["evals"] for e in groups[(K, 3000, STANDARD)]), 3))
            print("variant", K, G, V, variants[f"K{K}_g{G}_{V}"])
    json.dump(dict(source="compute branch results/cw26-*, cw28-* at collection 2026-11-19 ~04:35 UTC; "
                          "earlier archives 019-028 (summary/fits use all)",
                   note="best_pattern_hex: compute.crossover.pack/unpack with the job's K. Groups keyed by variant.",
                   summary=summary, fits=fits, fits_K40up=quad, variants=variants, non_ok_results=other, runs=runs),
              open(ROOT / "results/031_worker_batches_026_028.json", "w"), indent=1)


if __name__ == "__main__":
    main()

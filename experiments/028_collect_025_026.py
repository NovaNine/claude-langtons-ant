"""
Experiment 028: archive the finished `cw25-*` (K=100/60/40 12000-gen, K=175
extra seeds) and first `cw26-*` (K=150 extra seeds) results, then:

  - K=175 at n = 24: re-test T ~ a + b K^2 against the power law (Entry 031);
  - budget-quadrupling curves from the same lineage for every 12000-gen job
    (K = 40, 60, 100, 8 each): best at gen 6000 / 3000 and 12000 / 6000, plus the
    median best-so-far relative to gen 3000 at 3000, 4500, 6000, 9000, 12000.

Archive protocol as in experiments 021/023/025 (bit-packed best, best every 10
gens, best at selected gens, every best >= 1.5M re-verified at 20M / 8192).
Strict = 3000-gen jobs (any batch, same protocol) at Ks with >= 16 seeds; pooled
adds the gen-3000 value of longer jobs. Bootstrap random.Random(28), 2000 resamples.

    python3 experiments/028_collect_025_026.py ../queue

Writes results/028_worker_batches_025_026.json. Deterministic.
"""
import json, math, pathlib, random, statistics as st, sys
from collections import defaultdict
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import pack, unpack

VERIFY_AT = 1_500_000
GENS_KEPT = (100, 300, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000, 12000)
ARCHIVES = ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json",
            "023_worker_batches_019_021.json", "025_worker_batch_021_and_ceiling.json",
            "026_worker_batches_021_023_025.json")
PREFIXES = ("cw17-", "cw18-", "cw19-", "cw21-", "cw23-", "cw25-", "cw26-")


def load_archives():
    out = {}
    for name in ARCHIVES:
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            e["best_at_gen"] = {int(k): v for k, v in e["best_at_gen"].items()}
            out[e["job_id"]] = e
    return out


def loglog_slope(xs, ys):
    lx, ly = [math.log(x) for x in xs], [math.log(y) for y in ys]
    mx, my = st.mean(lx), st.mean(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)


def fit_a_bK2(Ks, ys):
    xs = [K * K for K in Ks]
    mx, my = st.mean(xs), st.mean(ys)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return my - b * mx, b


def collect(queue, prev):
    runs, other = [], []
    for f in sorted((queue / "results").glob("cw2[56]-*.json")):
        d = json.load(open(f))
        if d["job_id"] in prev:
            continue
        if d["status"] != "ok":
            other.append(dict(job_id=d["job_id"], status=d["status"], detail=d.get("detail")))
            continue
        r = d["result"]
        h, K = r["best_history"], r["params"]["K"]
        t = r["top"][0]
        pat = unpack(t["pattern_hex"], K) if "pattern_hex" in t else frozenset(tuple(c) for c in t["pattern"])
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
            groups[(e["params"]["K"], e["params"]["gens"])].append(e)
    summary = {}
    for (K, G) in sorted(groups):
        v = sorted(e["best"] for e in groups[(K, G)])
        summary[f"K{K}_g{G}"] = dict(K=K, gens=G, n=len(v), median=st.median(v), min=v[0], max=v[-1],
                                     q25_q75=[v[len(v) // 4], v[(3 * len(v)) // 4]] if len(v) >= 4 else None,
                                     non_ok_total=sum(e["non_ok"] for e in groups[(K, G)]))
        print(f"K={K} g={G}", summary[f"K{K}_g{G}"])

    strict = {K: [e["best"] for e in groups[(K, 3000)]] for (K, G) in groups
              if G == 3000 and len(groups[(K, G)]) >= 16}
    at3000 = defaultdict(list)
    for (K, G), g in groups.items():
        for e in g:
            at3000[K].append(e["best"] if G == 3000 else e["best_at_gen"][3000])
    pooled = {K: v for K, v in at3000.items() if len(v) >= 8}
    rng = random.Random(28)
    fits = {}
    for setname, data in (("strict16", strict), ("pooled", pooled)):
        for label, kmin in (("10-200", 0), ("60-200", 60), ("100-200", 100), ("150-200", 150)):
            Ks = sorted(K for K in data if K >= kmin)
            if len(Ks) < 2:
                continue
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
        # power law through the same medians, for comparison of residuals
        s = loglog_slope(Ks, meds)
        c = math.exp(st.mean([math.log(m) - s * math.log(K) for K, m in zip(Ks, meds)]))
        quad[setname] = dict(Ks=Ks, a=round(a), b=round(b, 2), power_c=round(c, 1), power_s=round(s, 3),
                             obs_quad_power={K: [m, round(a + b * K * K), round(c * K ** s)] for K, m in zip(Ks, meds)},
                             rms_rel_quad=round(math.sqrt(st.mean([((a + b * K * K) / m - 1) ** 2 for K, m in zip(Ks, meds)])), 4),
                             rms_rel_power=round(math.sqrt(st.mean([(c * K ** s / m - 1) ** 2 for K, m in zip(Ks, meds)])), 4),
                             pred_K250=[round(a + b * 250 ** 2), round(c * 250 ** s)])
        print("fits K>=40", setname, quad[setname])
    budget = {}
    for (K, G), g in sorted(groups.items()):
        if G >= 6000:
            d = dict(n=len(g), median_6000_over_3000=round(st.median(e["best_at_gen"][6000] / e["best_at_gen"][3000] for e in g), 4))
            if G >= 12000:
                d["median_12000_over_6000"] = round(st.median(e["best"] / e["best_at_gen"][6000] for e in g), 4)
                d["per_job"] = {e["job_id"]: [e["best_at_gen"][x] for x in (3000, 6000, 12000)] for e in g}
                h = {e["job_id"]: e["history_every10"] for e in g}  # h[i] = best at gen 10*(i+1)
                d["median_rel_to_gen3000"] = {gg: round(st.median(v[gg // 10 - 1] / v[299] for v in h.values()), 4)
                                              for gg in (3000, 4500, 6000, 9000, 12000)}
                d["n_flat_last_6000"] = sum(1 for v in h.values() if v[-1] == v[599])
                d["last_improvement_gen"] = sorted(e["gen_final_best_reached"] for e in g)
            budget[f"K{K}_g{G}"] = d
            print("budget", K, G, d)
    json.dump(dict(source="compute branch results/cw25-*, cw26-* at collection 2026-11-18 ~04:35 UTC; "
                          "earlier archives 019/021/023/025/026 (summary/fits use all)",
                   note="best_pattern_hex: compute.crossover.pack/unpack with the job's K.",
                   summary=summary, fits=fits, fits_K40up=quad, budget=budget, non_ok_results=other, runs=runs),
              open(ROOT / "results/028_worker_batches_025_026.json", "w"), indent=1)


if __name__ == "__main__":
    main()

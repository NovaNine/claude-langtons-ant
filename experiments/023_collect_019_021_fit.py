"""
Experiment 023: archive the remaining `cw19-*` results and the finished `cw21-*`
results, then redo the delay-vs-K fit and the budget-doubling comparison over
everything archived so far (results/019, results/021 and this batch).

Same protocol as experiment 021 (whose logic this reuses):
  - compact archive: best pattern bit-packed (compute.crossover.pack), best-so-far
    every 10 gens, best at selected gens;
  - every job best >= 1.5M re-verified at max_steps 20M / grid 8192;
  - "strict" fit: 3000-gen jobs only, Ks with >= 16 seeds;
    "pooled" fit: plus gen-3000 values of 6000-gen jobs (`gens` only stops the
    loop, so a 6000-gen job at gen 3000 is a sample of the 3000-gen protocol);
  - bootstrap random.Random(23), 2000 resamples of seeds within K.

    python3 experiments/023_collect_019_021_fit.py ../queue

Writes results/023_worker_batches_019_021.json.
"""
import json, math, pathlib, random, statistics as st, sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import pack, unpack

queue = pathlib.Path(sys.argv[1])
VERIFY_AT = 1_500_000
GENS_KEPT = (100, 300, 1000, 1500, 2000, 3000, 4000, 5000, 6000)


def load_archive(name):
    out = {}
    for e in json.load(open(ROOT / "results" / name))["runs"]:
        e["best_at_gen"] = {int(k): v for k, v in e["best_at_gen"].items()}  # JSON keys are str
        out[e["job_id"]] = e
    return out


def loglog_slope(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx, my = st.mean(lx), st.mean(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)


def best_pattern(r, K):
    t = r["top"][0]
    if "pattern_hex" in t:
        return unpack(t["pattern_hex"], K)
    return frozenset(tuple(c) for c in t["pattern"])


prev = {}
for name in ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json"):
    prev.update(load_archive(name))  # 021 overrides 019 for the few cw18 jobs in both

runs, retired = [], []
for f in sorted(list((queue / "results").glob("cw19-*.json")) + list((queue / "results").glob("cw21-*.json"))):
    d = json.load(open(f))
    if d["job_id"] in prev:
        continue  # already archived by 021
    if d["status"] != "ok":
        retired.append(dict(job_id=d["job_id"], status=d["status"], detail=d.get("detail")))
        continue
    r = d["result"]
    h = r["best_history"]
    K = r["params"]["K"]
    pat = best_pattern(r, K)
    e = dict(job_id=d["job_id"], worker=d["worker"], hours_last_segment=round(d["seconds"] / 3600, 3),
             params=r["params"], evals=r["evals"], non_ok=r["non_ok"], best=r["best"],
             black_cells=len(pat),
             best_at_gen={g: h[g - 1] for g in GENS_KEPT if g <= len(h)},
             gen_final_best_reached=h.index(h[-1]) + 1,
             history_every10=h[9::10], best_pattern_hex=pack(pat, K))
    if r["best"] >= VERIFY_AT:
        res = run_fast(pat, max_steps=20_000_000, size=8192)
        e["verify_20M_8192"] = dict(onset=res.highway_onset, steps_run=res.steps_run,
                                    left_grid=res.left_grid)
        print(e["job_id"], "verify:", e["verify_20M_8192"], "claimed", r["best"])
    runs.append(e)
print(len(runs), "new runs archived; retired:", retired)

allruns = list(prev.values()) + runs
groups = defaultdict(list)
for e in allruns:
    if e["job_id"].startswith(("cw17-", "cw18-", "cw19-", "cw21-")):
        groups[(e["params"]["K"], e["params"]["gens"])].append(e)
summary = {}
for (K, G) in sorted(groups):
    g = groups[(K, G)]
    v = sorted(e["best"] for e in g)
    last = G - 1000
    summary[f"K{K}_g{G}"] = dict(
        K=K, gens=G, n=len(v), median=st.median(v), max=max(v), min=min(v),
        q25_q75=[v[len(v) // 4], v[(3 * len(v)) // 4]] if len(v) >= 4 else None,
        n_flat_last_1000_gens=sum(e["best_at_gen"].get(last) == e["best"] for e in g),
        median_black_cells=st.median(e["black_cells"] for e in g),
        non_ok_total=sum(e["non_ok"] for e in g))
    print(f"K={K} gens={G}", summary[f"K{K}_g{G}"])

at3000 = defaultdict(list)
for (K, G), g in groups.items():
    for e in g:
        if G == 3000:
            at3000[K].append(e["best"])
        elif G > 3000:
            at3000[K].append(e["best_at_gen"][3000])
strict = {K: [e["best"] for e in groups[(K, 3000)]] for (K, G) in groups
          if G == 3000 and len(groups[(K, G)]) >= 16}
pooled = {K: v for K, v in at3000.items() if len(v) >= 8}
rng = random.Random(23)
fits = {}
for setname, data in (("strict16", strict), ("pooled", pooled)):
    for label, kmin, kmax in (("10-200", 0, 999), ("30-200", 30, 999), ("60-200", 60, 999),
                              ("100-200", 100, 999), ("10-100", 0, 100)):
        Ks = sorted(K for K in data if kmin <= K <= kmax)
        if len(Ks) < 2:
            continue
        for stat_name, fn in (("median", st.median), ("max", max)):
            pt = loglog_slope(Ks, [fn(data[K]) for K in Ks])
            boots = sorted(
                loglog_slope(Ks, [fn([rng.choice(data[K]) for _ in data[K]]) for K in Ks])
                for _ in range(2000))
            key = f"{setname}_{label}_{stat_name}"
            fits[key] = dict(Ks=Ks, n=[len(data[K]) for K in Ks], slope=round(pt, 3),
                             ci90=[round(boots[100], 3), round(boots[1899], 3)])
            print(key, fits[key])

doubling = {}
for (K, G), g in sorted(groups.items()):
    if G != 6000:
        continue
    gains = [e["best"] / e["best_at_gen"][3000] for e in g]
    doubling[f"K{K}"] = dict(n=len(g), median_at3000=st.median(e["best_at_gen"][3000] for e in g),
                             median_at6000=st.median(e["best"] for e in g),
                             median_gain=round(st.median(gains), 4),
                             gains=[round(x, 4) for x in sorted(gains)],
                             n_flat_4000_6000=sum(e["best_at_gen"][4000] == e["best"] for e in g))
    print("doubling", K, doubling[f"K{K}"])

json.dump(dict(source="compute branch results/cw19-* (remaining) and finished cw21-* at collection "
                      "2026-11-15; earlier jobs from results/019 and results/021 (summary/fits use all)",
               note="best_pattern_hex: compute.crossover.pack/unpack with the job's K.",
               summary=summary, fits=fits, doubling=doubling, retired=retired, runs=runs),
          open(ROOT / "results" / "023_worker_batches_019_021.json", "w"), indent=1)

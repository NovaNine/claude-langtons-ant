"""
Experiment 021: (a) archive all finished `cw18-*` and `cw19-*` crossover_window
worker results compactly (best pattern bit-packed, best-so-far every 10 gens),
reading both result formats (coordinate-list `top` before the 1fd0b53 rebuild,
`pattern_hex` after); (b) re-verify every job best >= 1.5M at max_steps 20M /
grid 8192 (reusing 019's verifications where the job was already archived);
(c) delay-vs-K bootstrap log-log fit over the 3000-gen sweep now that K=200 has
16 seeds; (d) the budget-doubling test: for 6000-gen jobs, best at gen 3000 vs
gen 6000 of the same lineage.

Note: `gens` only stops the generation loop in compute/crossover.py, so a
6000-gen job's best at gen 3000 is an independent sample of the 3000-gen
protocol (different seed). Fits are given both on the 16-seed 3000-gen jobs
alone and pooled with those gen-3000 values.

    python3 experiments/021_collect_018_019_fit_K200.py ../queue

Writes results/021_worker_batches_018_019.json and compute/jobs_021_plan.json.
Deterministic: bootstrap uses random.Random(21), 2000 resamples of seeds within K.
"""
import json, math, pathlib, random, statistics as st, sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import pack, unpack

queue = pathlib.Path(sys.argv[1])
VERIFY_AT = 1_500_000
prev = {}
for name in ("018_worker_batch_017.json", "019_worker_batches_017_018.json"):
    for e in json.load(open(ROOT / "results" / name))["runs"]:
        e["best_at_gen"] = {int(k): v for k, v in e["best_at_gen"].items()}  # JSON keys are str
        prev[e["job_id"]] = e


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


runs, retired = [], []
for f in sorted((queue / "results").glob("cw1[89]-*.json")):
    d = json.load(open(f))
    if d["status"] != "ok":
        retired.append(dict(job_id=d["job_id"], status=d["status"], detail=d.get("detail")))
        continue
    r = d["result"]
    h = r["best_history"]
    K, G = r["params"]["K"], r["params"]["gens"]
    pat = best_pattern(r, K)
    e = dict(job_id=d["job_id"], worker=d["worker"], hours_last_segment=round(d["seconds"] / 3600, 3),
             params=r["params"], evals=r["evals"], non_ok=r["non_ok"], best=r["best"],
             black_cells=len(pat),
             best_at_gen={g: h[g - 1] for g in (100, 300, 1000, 1500, 2000, 3000, 4000, 5000, 6000)
                          if g <= len(h)},
             gen_final_best_reached=h.index(h[-1]) + 1,
             history_every10=h[9::10],
             best_pattern_hex=pack(pat, K))
    if r["best"] >= VERIFY_AT:
        old = prev.get(d["job_id"], {})
        if "verify_20M_8192" in old and old["best"] == r["best"]:
            e["verify_20M_8192"] = old["verify_20M_8192"]
        else:
            res = run_fast(pat, max_steps=20_000_000, size=8192)
            e["verify_20M_8192"] = dict(onset=res.highway_onset, steps_run=res.steps_run,
                                        left_grid=res.left_grid)
            print(e["job_id"], "verify:", e["verify_20M_8192"], "claimed", r["best"])
    runs.append(e)

# Earlier 3000-gen jobs (cw17 sweep) come from the 019 archive.
old3000 = [e for e in prev.values() if e["job_id"].startswith("cw17-") or e["job_id"].startswith("cw18-")]
seen = {e["job_id"] for e in runs}
allruns = runs + [e for e in old3000 if e["job_id"] not in seen]

groups = defaultdict(list)
for e in allruns:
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
        median_gain_last_1000=round(st.median(e["best"] / e["best_at_gen"][last] for e in g), 4),
        median_black_cells=st.median(e["black_cells"] for e in g),
        non_ok_total=sum(e["non_ok"] for e in g))
    print(f"K={K} gens={G}", summary[f"K{K}_g{G}"])

# (c) fits. "strict": 3000-gen jobs only, Ks with 16 seeds.
# "pooled": plus gen-3000 values of 6000-gen jobs (same protocol up to gen 3000).
at3000 = defaultdict(list)
for (K, G), g in groups.items():
    for e in g:
        if G == 3000:
            at3000[K].append(e["best"])
        elif G > 3000:
            at3000[K].append(e["best_at_gen"][3000])
strict = {K: [e["best"] for e in groups[(K, 3000)]] for (K, G) in groups
          if G == 3000 and len(groups[(K, G)]) == 16}
pooled = {K: v for K, v in at3000.items() if len(v) >= 8}
rng = random.Random(21)
fits = {}
for setname, data in (("strict16", strict), ("pooled", pooled)):
    for label, kmin, kmax in (("10-200", 0, 999), ("30-200", 30, 999), ("60-200", 60, 999),
                              ("10-150", 0, 150), ("100-200", 100, 999)):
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

# (d) budget doubling, same lineage.
doubling = {}
for (K, G), g in sorted(groups.items()):
    if G != 6000:
        continue
    gains = [e["best"] / e["best_at_gen"][3000] for e in g]
    doubling[f"K{K}"] = dict(n=len(g), median_at3000=st.median(e["best_at_gen"][3000] for e in g),
                             median_at6000=st.median(e["best"] for e in g),
                             median_gain=round(st.median(gains), 4),
                             gains=[round(x, 4) for x in gains],
                             n_flat_4000_6000=sum(e["best_at_gen"][4000] == e["best"] for e in g))
    print("doubling", K, doubling[f"K{K}"])

fail_reports = sorted(p.name for p in (queue / "failures").glob("cw1[89]-*.json"))
print("retired:", [r["job_id"] for r in retired], "failure reports:", len(fail_reports))
json.dump(dict(source="compute branch results/cw18-* (all 32 ok + 6 retired) and finished cw19-* at "
                      "collection 2026-11-14 ~04:30 UTC; cw17 3000-gen jobs taken from results/019",
               note="best_pattern_hex: compute.crossover.pack/unpack with the job's K. hours_last_segment "
                    "is the worker's last uninterrupted segment only (resumed jobs look short).",
               summary=summary, fits=fits, doubling=doubling, retired=retired,
               failure_reports=fail_reports, runs=runs),
          open(ROOT / "results" / "021_worker_batches_018_019.json", "w"), indent=1)

# (e) next batch (compute/jobs_021_plan.json), current image (1fd0b53), no new kinds/params.
# Claim order = sorted id; the 32 pending cw19 jobs sort first and run first.
# cw21-0: K=200, 6000 gens x 8 seeds: budget-doubling test at the largest K.
# cw21-1: K=175, 3000 gens x 16 seeds: fills the 150-200 gap, where the local slope is ~1.
# cw21-2/3: K=20 and K=10, 6000 gens x 8 seeds: completes the 6000-gen sweep at small K.
def cw(id_, K, seed, gens):
    return dict(id=id_, kind="crossover_window",
                params=dict(K=K, seed=seed, gens=gens, lam=400, mu=40, niche=5, pool=1000,
                            max_steps=6_000_000, ckpt_every=10))

jobs = [cw(f"cw21-0-K200-g6000-s{i:02d}", 200, 21_500_000 + 1000 * 200 + i, 6000) for i in range(1, 9)]
jobs += [cw(f"cw21-1-K175-s{i:02d}", 175, 21_000_000 + 1000 * 175 + i, 3000) for i in range(1, 17)]
for n, K in ((2, 20), (3, 10)):
    jobs += [cw(f"cw21-{n}-K{K}-g6000-s{i:02d}", K, 21_500_000 + 1000 * K + i, 6000) for i in range(1, 9)]
(ROOT / "compute" / "jobs_021_plan.json").write_text(
    "[\n" + ",\n".join(" " + json.dumps(j) for j in jobs) + "\n]\n")
print(len(jobs), "jobs planned")

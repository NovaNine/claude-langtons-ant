"""
Experiment 019: (a) archive ALL 128 `cw17-*` crossover_window worker results
(experiment 018 archived only the first 56) plus the finished `cw18-*` jobs,
compactly (best pattern bit-packed, best-so-far every 10 gens); (b) re-verify
every job best >= 1,500,000 not already verified in 018 at max_steps 20M /
grid 8192; (c) per-(K, gens) summary and the full delay-vs-K bootstrap
log-log fit over K = 10..150 (16 seeds each, 3000 gens), also restricted to
K >= 30 and K >= 60; (d) list worker failures (retired jobs).

    python3 experiments/019_collect_full_017_and_018_partial.py ../queue

Writes results/019_worker_batches_017_018.json.
Deterministic: bootstrap uses random.Random(19), 2000 resamples of seeds within K.
"""
import json, math, pathlib, random, statistics as st, sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import pack

queue = pathlib.Path(sys.argv[1])
VERIFY_AT = 1_500_000
prev = {e["job_id"]: e for e in json.load(open(ROOT / "results/018_worker_batch_017.json"))["runs"]}


def loglog_slope(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx, my = st.mean(lx), st.mean(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)


runs, retired = [], []
for f in sorted((queue / "results").glob("cw1[78]-*.json")):
    d = json.load(open(f))
    if d["status"] != "ok":
        retired.append(dict(job_id=d["job_id"], status=d["status"], detail=d.get("detail")))
        continue
    r = d["result"]
    h = r["best_history"]
    K, G = r["params"]["K"], r["params"]["gens"]
    best_pat = [tuple(c) for c in r["top"][0]["pattern"]]
    e = dict(job_id=d["job_id"], worker=d["worker"], hours=round(d["seconds"] / 3600, 3),
             params=r["params"], evals=r["evals"], non_ok=r["non_ok"], best=r["best"],
             black_cells=len(best_pat),
             best_at_gen={g: h[g - 1] for g in (100, 300, 1000, 1500, 2000, 3000, 4000, 5000, 6000)
                          if g <= len(h)},
             gen_final_best_reached=h.index(h[-1]) + 1,
             history_every10=h[9::10],
             best_pattern_hex=pack(best_pat, K))
    if r["best"] >= VERIFY_AT:
        if d["job_id"] in prev and "verify_20M_8192" in prev[d["job_id"]]:
            e["verify_20M_8192"] = prev[d["job_id"]]["verify_20M_8192"]
        else:
            res = run_fast(best_pat, max_steps=20_000_000, size=8192)
            e["verify_20M_8192"] = dict(onset=res.highway_onset, steps_run=res.steps_run,
                                        left_grid=res.left_grid)
            print(e["job_id"], "verify:", e["verify_20M_8192"], "claimed", r["best"])
    runs.append(e)

groups = defaultdict(list)
for e in runs:
    groups[(e["params"]["K"], e["params"]["gens"])].append(e)
summary = {}
for (K, G) in sorted(groups):
    g = groups[(K, G)]
    v = [e["best"] for e in g]
    last = G - 1000
    summary[f"K{K}_g{G}"] = dict(
        K=K, gens=G, n=len(v), median=st.median(v), max=max(v), min=min(v),
        q25_q75=[sorted(v)[len(v) // 4], sorted(v)[(3 * len(v)) // 4]] if len(v) >= 4 else None,
        median_hours=round(st.median(e["hours"] for e in g), 2),
        n_flat_last_1000_gens=sum(e["best_at_gen"].get(last) == e["best"] for e in g),
        median_gain_last_1000=round(st.median(e["best"] / e["best_at_gen"][last] for e in g), 4),
        median_gen_final_best=st.median(e["gen_final_best_reached"] for e in g),
        median_black_cells=st.median(e["black_cells"] for e in g),
        non_ok_total=sum(e["non_ok"] for e in g))
    print(f"K={K} gens={G}", summary[f"K{K}_g{G}"])

# Full fit over the 3000-gen sweep, Ks with 16 seeds.
byK = {K: groups[(K, 3000)] for (K, G) in groups if G == 3000 and len(groups[(K, G)]) == 16}
rng = random.Random(19)
fits = {}
for label, kmin in (("all", 0), ("K>=30", 30), ("K>=60", 60)):
    Ks = sorted(K for K in byK if K >= kmin)
    for stat_name, fn in (("median", st.median), ("max", max)):
        pt = loglog_slope(Ks, [fn([e["best"] for e in byK[K]]) for K in Ks])
        boots = sorted(
            loglog_slope(Ks, [fn([rng.choice(byK[K])["best"] for _ in byK[K]]) for K in Ks])
            for _ in range(2000))
        fits[f"{label}_{stat_name}"] = dict(Ks=Ks, slope=round(pt, 3),
                                            ci90=[round(boots[100], 3), round(boots[1899], 3)])
        print(label, stat_name, fits[f"{label}_{stat_name}"])

# Same-seed comparison for the 6000-gen K=100 runs is not possible (different seeds);
# report their gain from gen 3000 to 6000 instead.
g6 = groups.get((100, 6000), [])
plateau = [dict(job_id=e["job_id"], at3000=e["best_at_gen"][3000], at6000=e["best"],
                gain=round(e["best"] / e["best_at_gen"][3000], 4),
                gen_final_best=e["gen_final_best_reached"]) for e in g6]
print("K100 6000-gen:", plateau)

fail_reports = sorted(p.name for p in (queue / "failures").glob("cw1[78]-*.json"))
print("retired:", [r["job_id"] for r in retired], "failure reports:", len(fail_reports))

json.dump(dict(source="compute branch results/cw17-* (all 128) and finished cw18-* at collection time",
               note="best_pattern_hex: compute.crossover.pack/unpack with the job's K. "
                    "Retired cw18-0-K200 jobs were SIGKILLed (exit -9, OOM) on azuriel during the "
                    "initial 1000-pattern pool (~2 GB per job at K=200).",
               summary=summary, fits=fits, k100_6000=plateau, retired=retired,
               failure_reports=fail_reports, runs=runs),
          open(ROOT / "results" / "019_worker_batches_017_018.json", "w"), indent=1)

# (e) next batch (compute/jobs_019_plan.json), current worker image, no new kinds/params.
# Claim order = sorted id. Memory: a K=200 job peaks at ~2 GB while building its
# 1000-pattern pool, which OOM-killed 6 K=200 jobs on azuriel (8 GB, 6 slots).
# Order chosen so one K=150 job goes first (likely claimed by azuriel), then the
# K=200 retries (likely claimed by the 16 GB desktop when its 6 slots free together).
# cw19-0/2: K=150, 6000 gens, max_steps 6M (budget-doubling test at the largest complete K).
# cw19-1:   retries of the 6 retired cw18-0-K200 jobs, identical params/seeds; s14 resumes
#           from the retired job's gen-940 checkpoint (copied, data only).
# cw19-3..6: 6000-gen runs at K=80, 60, 40, 30 (8 seeds each), so the delay-vs-K fit can be
#           redone at 2x budget.  cw19-7: K=120 seeds 9-16, 3000 gens (cw18-2 protocol).
def cw(id_, K, seed, gens, max_steps):
    return dict(id=id_, kind="crossover_window",
                params=dict(K=K, seed=seed, gens=gens, lam=400, mu=40, niche=5, pool=1000,
                            max_steps=max_steps, ckpt_every=10))

jobs = [cw("cw19-0-K150-g6000-s01", 150, 19_500_000 + 150_000 + 1, 6000, 6_000_000)]
for i in (8, 9, 10, 11, 13, 14):
    jobs.append(cw(f"cw19-1-K200-retry-s{i:02d}", 200, 18_000_000 + 1000 * 200 + i, 3000, 6_000_000))
for i in range(2, 9):
    jobs.append(cw(f"cw19-2-K150-g6000-s{i:02d}", 150, 19_500_000 + 150_000 + i, 6000, 6_000_000))
for n, K in ((3, 80), (4, 60), (5, 40), (6, 30)):
    for i in range(1, 9):
        jobs.append(cw(f"cw19-{n}-K{K}-g6000-s{i:02d}", K, 19_500_000 + 1000 * K + i, 6000, 6_000_000))
for i in range(9, 17):
    jobs.append(cw(f"cw19-7-K120-s{i:02d}", 120, 18_000_000 + 1000 * 120 + i, 3000, 6_000_000))
(ROOT / "compute" / "jobs_019_plan.json").write_text(
    "[\n" + ",\n".join(" " + json.dumps(j) for j in jobs) + "\n]\n")
print(len(jobs), "jobs planned")

"""
Experiment 018: (a) archive the finished `cw17-*` crossover_window worker
results (the 017 plan) from a checkout of the compute branch, compactly
(best pattern bit-packed, best-so-far history every 10 gens); (b) re-verify
every job best >= 1,500,000 at max_steps 20M / grid 8192; (c) per-K summary
and a bootstrap log-log slope of median and max onset vs K over the Ks that
are complete; (d) write the next job batch (compute/jobs_018_plan.json).

    python3 experiments/018_collect_017_batch_and_plan.py ../queue

Writes results/018_worker_batch_017.json and compute/jobs_018_plan.json.
Deterministic: bootstrap uses random.Random(18); job seeds are listed below.
"""
import json, math, pathlib, random, statistics as st, sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import pack

queue = pathlib.Path(sys.argv[1])
VERIFY_AT = 1_500_000


def loglog_slope(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx, my = st.mean(lx), st.mean(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)


runs = []
for f in sorted((queue / "results").glob("cw17-*.json")):
    d = json.load(open(f))
    r = d["result"]
    h = r["best_history"]
    K = r["params"]["K"]
    best_pat = [tuple(c) for c in r["top"][0]["pattern"]]
    e = dict(job_id=d["job_id"], worker=d["worker"], status=d["status"],
             hours=round(d["seconds"] / 3600, 3), params=r["params"], evals=r["evals"],
             non_ok=r["non_ok"], best=r["best"], black_cells=len(best_pat),
             best_at_gen={g: h[g - 1] for g in (100, 300, 1000, 1500, 2000, 3000) if g <= len(h)},
             gen_final_best_reached=h.index(h[-1]) + 1,
             history_every10=h[9::10],
             best_pattern_hex=pack(best_pat, K))
    if r["best"] >= VERIFY_AT:
        res = run_fast(best_pat, max_steps=20_000_000, size=8192)
        e["verify_20M_8192"] = dict(onset=res.highway_onset, steps_run=res.steps_run,
                                    left_grid=res.left_grid)
        print(e["job_id"], "verify:", e["verify_20M_8192"], "claimed", r["best"])
    runs.append(e)

byK = defaultdict(list)
for e in runs:
    byK[e["params"]["K"]].append(e)
summary = {}
for K in sorted(byK):
    v = [e["best"] for e in byK[K]]
    flat = [e for e in byK[K] if e["best_at_gen"].get(2000) == e["best"]]
    summary[K] = dict(n=len(v), median=st.median(v), max=max(v), min=min(v),
                      median_hours=round(st.median(e["hours"] for e in byK[K]), 2),
                      n_flat_last_1000_gens=len(flat),
                      median_gain_2000_to_3000=round(st.median(
                          e["best"] / e["best_at_gen"][2000] for e in byK[K]), 4),
                      median_black_cells=st.median(e["black_cells"] for e in byK[K]))
    print(K, summary[K])

# Bootstrap slope over Ks with all 16 seeds done.
complete = [K for K in sorted(byK) if len(byK[K]) == 16]
rng = random.Random(18)
fits = {}
for stat_name, fn in (("median", st.median), ("max", max)):
    pt = loglog_slope(complete, [fn([e["best"] for e in byK[K]]) for K in complete])
    boots = sorted(
        loglog_slope(complete, [fn([rng.choice(byK[K])["best"] for _ in byK[K]]) for K in complete])
        for _ in range(2000))
    fits[stat_name] = dict(Ks=complete, slope=round(pt, 3),
                           ci90=[round(boots[100], 3), round(boots[1899], 3)])
    print(stat_name, fits[stat_name])

json.dump(dict(source="compute branch results/cw17-*, jobs from compute/jobs_017_plan.json",
               note="best_pattern_hex: compute.crossover.pack/unpack with the job's K",
               summary=summary, fits=fits, runs=runs),
          open(ROOT / "results" / "018_worker_batch_017.json", "w"), indent=1)

# (d) next batch, for the current worker image (no new kinds or params).
# cw18-0: K=200 x 16 seeds, 3000 gens (same protocol as 017) but max_steps 6M
#   so onsets above ~2.9M are not clipped (K=150 already reached 1.94M).
# cw18-1: K=100 x 8 seeds, 6000 gens: does best-so-far plateau with 2x budget?
# cw18-2: K=120 x 8 seeds, 3000 gens, max_steps 6M: fills the gap between 100 and 150.
jobs = []
for i in range(1, 17):
    jobs.append(dict(id=f"cw18-0-K200-s{i:02d}", kind="crossover_window",
                     params=dict(K=200, seed=18_000_000 + 1000 * 200 + i, gens=3000, lam=400,
                                 mu=40, niche=5, pool=1000, max_steps=6_000_000, ckpt_every=10)))
for i in range(1, 9):
    jobs.append(dict(id=f"cw18-1-K100-g6000-s{i:02d}", kind="crossover_window",
                     params=dict(K=100, seed=18_500_000 + 1000 * 100 + i, gens=6000, lam=400,
                                 mu=40, niche=5, pool=1000, max_steps=6_000_000, ckpt_every=10)))
for i in range(1, 9):
    jobs.append(dict(id=f"cw18-2-K120-s{i:02d}", kind="crossover_window",
                     params=dict(K=120, seed=18_000_000 + 1000 * 120 + i, gens=3000, lam=400,
                                 mu=40, niche=5, pool=1000, max_steps=6_000_000, ckpt_every=10)))
(ROOT / "compute" / "jobs_018_plan.json").write_text(
    "[\n" + ",\n".join(" " + json.dumps(j) for j in jobs) + "\n]\n")
print(len(jobs), "jobs planned")

"""
Experiment 017: (a) archive the four 1500-gen `crossover_window` worker results
(the 016 plan) from a checkout of the compute branch, (b) re-verify every top
pattern >= 1,000,000 at max_steps 20M / grid 8192, (c) write the next job batch
(compute/jobs_017_plan.json): a scaling sweep with more seeds and 3000 gens.

    python3 experiments/017_collect_016_batch_and_plan.py ../queue

Writes results/017_worker_batch_016.json and compute/jobs_017_plan.json.
Deterministic; job seeds are 17_000_000 + 1000*K + i.
"""
import json, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast

queue = pathlib.Path(sys.argv[1])
IDS = ["cw-K10-s11-g1500", "cw-K60-s11-g1500", "cw-K100-s11-g1500", "cw-K100-s12-g1500"]

runs = []
for jid in IDS:
    d = json.load(open(queue / "results" / f"{jid}.json"))
    r = d["result"]
    h = r["best_history"]
    entry = dict(job_id=jid, worker=d["worker"], seconds=d["seconds"],
                 params=r["params"], evals=r["evals"], non_ok=r["non_ok"],
                 best=r["best"],
                 best_at_gen={g: h[g - 1] for g in (100, 300, 500, 1000, 1500)},
                 gen_final_best_reached=h.index(h[-1]) + 1,
                 best_history=h, top=r["top"])
    best_pat = [tuple(c) for c in r["top"][0]["pattern"]]
    if r["best"] >= 1_000_000:
        res = run_fast(best_pat, max_steps=20_000_000, size=8192)
        entry["verify_20M_8192"] = dict(onset=res.highway_onset, steps_run=res.steps_run,
                                        left_grid=res.left_grid, black_cells=len(best_pat))
        print(jid, "verify:", entry["verify_20M_8192"])
    runs.append(entry)
    print(jid, r["best"], entry["best_at_gen"], "final best at gen", entry["gen_final_best_reached"])

json.dump(dict(source="compute branch results/, jobs from compute/jobs_016_plan.json",
               runs=runs), open(ROOT / "results" / "017_worker_batch_016.json", "w"), indent=1)

# (c) next batch. Ids sort so the most expensive jobs are claimed first
# (worker claims jobs in sorted filename order).
Ks = [150, 100, 80, 60, 40, 30, 20, 10]
SEEDS = 16
jobs = []
for rank, K in enumerate(Ks):
    for i in range(1, SEEDS + 1):
        jobs.append(dict(id=f"cw17-{rank}-K{K}-s{i:02d}", kind="crossover_window",
                         params=dict(K=K, seed=17_000_000 + 1000 * K + i, gens=3000,
                                     lam=400, mu=40, niche=5, pool=1000, ckpt_every=10)))
(ROOT / "compute" / "jobs_017_plan.json").write_text(
    "[\n" + ",\n".join(" " + json.dumps(j) for j in jobs) + "\n]\n")
print(len(jobs), "jobs planned")

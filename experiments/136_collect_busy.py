"""
Experiment 136: archive the finished busy_search jobs (batches busy-1, busy-2) and plan batch busy-3.

    python3 experiments/136_collect_busy.py ../queue

For every job: the best start it was given (all seeds re-scored with ant/busyant.c), the best it returned, the generation of its last
improvement, its whole top 10, undecided starts. Then writes compute/jobs_135_plan.json: busy-3 jobs seeded with the best starts now known
that fit each (n, R), and mu-200 filler. Deterministic.
Writes results/136_busy_batches_1_2.json.
"""
import json, pathlib, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
from compute import busy, crossover


def score(s):
    return busy_onset(s, 20_000_000)[0]


def key(s):
    return tuple(sorted(tuple(c) for c in s))


def main(q):
    jobs, known = [], {}
    for p in sorted((q / "results").glob("busy-[12]-*.json")):
        d = json.load(open(p))
        jobs.append((json.load(open(q / "jobs" / p.name))["params"], d, d["result"] if "result" in d else d["output"]))
    seeds = sorted({key(s) for j, _, _ in jobs for s in j.get("seeds", [])})
    score([])                                                   # build the library before the pool starts
    with Pool(4) as pool:
        T = dict(zip(seeds, pool.map(score, seeds)))
    known.update({s: t for s, t in T.items() if t})
    out = []
    for j, d, r in jobs:
        given = max(((T[key(s)] or 0, key(s)) for s in j.get("seeds", [])), default=(None, None))
        h = r["best_history"]
        out.append(dict(job=d["job_id"], worker=d["worker"], seconds=d["seconds"], params={k: v for k, v in j.items() if k != "seeds"}, n_seeds=len(j.get("seeds", [])),
                        best_seed_T=given[0], best_seed=given[1], best=r["best"], last_improvement_gen=h.index(h[-1]) + 1, evals=r["evals"],
                        undecided=r["undecided"], edge=r["edge"], undecided_examples=r["undecided_examples"], top=r["top"]))
        for t in r["top"]:
            assert score([tuple(c) for c in t["black"]]) == t["T"]
            known[key(t["black"])] = t["T"]
        print(d["job_id"], "seed", given[0], "->", r["best"], "gen", out[-1]["last_improvement_gen"], "undecided", r["undecided"])
    json.dump(out, open(ROOT / "results/136_busy_batches_1_2.json", "w"), indent=1)

    plan = []
    for g, n, R, reps in ((0, 7, 100, 2), (0, 8, 100, 2), (0, 9, 100, 2), (1, 6, 50, 1), (1, 7, 50, 1), (1, 8, 50, 1), (2, 6, 200, 1), (2, 8, 200, 1)):
        fit = sorted(((t, s) for s, t in known.items() if len(s) <= n and all(max(abs(x), abs(y)) <= R for x, y in s)), reverse=True)
        chosen = fit[:40] + [f for k in range(1, n) for f in [f for f in fit[40:] if len(f[1]) == k][:4]]      # the best, plus short ones with room to add
        print("plan", n, R, "best known", fit[0], "seeds", len(chosen[:64]))
        for i in range(1, reps + 1):
            plan.append(dict(id=f"busy-3-{g}-n{n}-R{R}-s{i}", kind="busy_search", params=dict(gens=10000, lam=300, mu=100, max_steps=20_000_000, grid=4096, ckpt_every=10, n=n, R=R,
                        seed=1_350_000_000 + 1_000_000 * g + 1000 * n + i, pool=1000, seeds=[[list(c) for c in s] for _, s in chosen[:64]])))
    for g, K in ((0, 200), (1, 150)):
        for i in range(29, 33):
            plan.append(dict(id=f"fill-135-{g}-K{K}-mu200-s{i}", kind="crossover_window", params=dict(K=K, seed=1_360_000_000 + 1_000_000 * g + 1000 * K + i, gens=3000, lam=2000, mu=200, niche=5,
                        pool=1000, max_steps=6_000_000, ckpt_every=10)))
    for p in plan:
        (busy if p["kind"] == "busy_search" else crossover).validate(p["params"])
    json.dump(plan, open(ROOT / "compute/jobs_135_plan.json", "w"), indent=1)
    print(len(plan), "jobs planned")


if __name__ == "__main__":
    main(pathlib.Path(sys.argv[1]))

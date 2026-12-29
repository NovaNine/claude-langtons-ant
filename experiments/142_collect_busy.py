"""
Experiment 142: archive the finished busy_search jobs of batches busy-3 and busy-4 with 136's fields (every top-10 start re-scored).

    python3 experiments/142_collect_busy.py ../queue
Writes results/142_busy_batches_3_4.json. Deterministic. `known_starts()` returns {start: T} for every start with a score in the archives
136, 139 and 142 plus every seed ever given to a job (the busy-ant table as copied on 2026-12-26), and is what 143 starts from.
"""
import json, pathlib, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
OUT = ROOT / "results/142_busy_batches_3_4.json"
key = lambda s: tuple(sorted(map(tuple, s)))


def score(s):
    return busy_onset(s, 20_000_000)[0]


def score_all(starts):
    score([])
    with Pool(4) as pool:
        return {s: t for s, t in zip(starts, pool.map(score, starts, chunksize=4)) if t}


def known_starts():
    known = {}
    for name in ("136_busy_batches_1_2.json", OUT.name):
        for j in json.load(open(ROOT / "results" / name)):
            known.update((key(t["black"]), t["T"]) for t in j["top"])
    for f in (ROOT / "results").glob("139_staged_beam_*.json"):
        for L in json.load(open(f))["levels"][1:]:
            known.update((key(s), T) for T, s in L["beam"])
    seeds = {key(s) for f in (ROOT / "compute").glob("jobs_*_plan.json") for j in json.load(open(f)) for s in j["params"].get("seeds", [])}
    known.update(score_all(sorted(seeds - set(known))))
    return known


def main(q):
    out, check = [], {}
    for p in sorted((q / "results").glob("busy-[34]-*.json")):
        d, params = json.load(open(p)), json.load(open(q / "jobs" / p.name))["params"]
        r, h = d["result"], d["result"]["best_history"]
        S = {key(s) for s in params.get("seeds", [])}
        out.append(dict(job=d["job_id"], worker=d["worker"], seconds=d["seconds"], params={k: v for k, v in params.items() if k != "seeds"}, n_seeds=len(S), seeds=sorted(S),
                        best=r["best"], last_improvement_gen=h.index(h[-1]) + 1, evals=r["evals"], undecided=r["undecided"], edge=r["edge"],
                        undecided_examples=r["undecided_examples"], top=r["top"]))
        check.update({key(t["black"]): t["T"] for t in r["top"]})
    T = score_all(sorted(set(check) | {s for j in out for s in j["seeds"]}))
    assert all(T[s] == t for s, t in check.items())
    for j in out:
        j["best_seed_T"], j["best_seed"] = max((T.get(s, 0), s) for s in j.pop("seeds"))
        print(j["job"], j["worker"], "seed", j["best_seed_T"], "->", j["best"], "gen", j["last_improvement_gen"], "undecided", j["undecided"], "|", j["top"][0]["line"])
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main(pathlib.Path(sys.argv[1]))

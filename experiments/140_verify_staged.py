"""
Experiment 140: check the best starts of 138 / 139 independently and compare them with the best known before (batches busy-1/2 and all
their seeds, i.e. the busy-ant table as copied on 2026-12-26). Checks: 133's plain dictionary ant (T, shift, and that the highway has left every
square visited or black before T behind), ant/busyant.c on an 8192 grid, squares distinct and inside the box. (133 finds the least T, so T - 1 fails by construction.)
Writes certificates/busy-n<n>-R<R>-<T>.json for every start that is the best known for its (n, R), and results/140_verify_staged.json.

    python3 experiments/140_verify_staged.py
Deterministic.
"""
import importlib.util, json, pathlib, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
_s = importlib.util.spec_from_file_location("e133", ROOT / "experiments/133_verify_busy_start.py")
e133 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(e133)
key = lambda s: tuple(sorted(map(tuple, s)))


def score(s):
    return busy_onset(s, 20_000_000)[0]


def check(task):
    s, T = task
    c = e133.check(s, T + e133.EXTRA)
    return dict(c, fast_8192=busy_onset(s, 20_000_000, 8192)[0], ok=c["T"] == T and c["clear_of_everything_before_T"] and busy_onset(s, 20_000_000, 8192)[0] == T)


if __name__ == "__main__":
    score([])
    seeds = {key(s) for b in (131, 135) for j in json.load(open(ROOT / f"compute/jobs_{b}_plan.json")) for s in j["params"].get("seeds", [])}
    J = json.load(open(ROOT / "results/136_busy_batches_1_2.json"))
    before = {key(t["black"]): t["T"] for j in J for t in j["top"]}
    with Pool(4) as pool:
        seeds = sorted(seeds - set(before))
        before.update(zip(seeds, pool.map(score, seeds)))
        rows = []
        for f in sorted((ROOT / "results").glob("139_staged_beam_*.json")):
            d = json.load(open(f))
            for L in d["levels"][1:]:
                T, s = L["beam"][0]
                old = max(t for k, t in before.items() if len(k) <= L["n"] and max(abs(v) for c in k for v in c) <= d["R"])
                rows.append(dict(source=f.stem, n=L["n"], R=d["R"], T=T, black=s, before=old, new_best=T > old))
        best = {}
        for r in rows:
            if r["new_best"] and r["T"] > best.get((r["n"], r["R"]), dict(T=0))["T"]:
                best[r["n"], r["R"]] = r
        six = next(j for j in J if j["job"] == "busy-2-n6-R100-seeded-s1")
        best[6, 100] = dict(source=six["job"], n=6, R=100, T=six["best"], black=six["top"][0]["black"], before=six["best_seed_T"], new_best=True)
        B = [best[k] for k in sorted(best, key=lambda k: (k[1], k[0]))]
        for r, c in zip(B, pool.map(check, [(r["black"], r["T"]) for r in B], chunksize=1)):
            assert len(key(r["black"])) == r["n"] == len(set(key(r["black"]))) and max(abs(v) for p in r["black"] for v in p) <= r["R"]
            r["check"], r["line"] = c, f"{r['n']}: " + " ".join(f"{a},{b}" for a, b in r["black"])
            r["shared_with_earlier_starts"] = max(((len(set(k) & set(key(r["black"]))), t) for k, t in before.items()))
            print(r["R"], r["n"], r["before"], "->", r["T"], "x%.2f" % (r["T"] / r["before"]), "OK" if c["ok"] else "MISMATCH", c["shift"], "shares", r["shared_with_earlier_starts"], r["source"], "|", r["line"])
            if c["ok"]:
                json.dump(dict(ant=[0, 0], heading=0, black=r["black"], T=r["T"], shift=c["shift"]), open(ROOT / f"certificates/busy-n{r['n']}-R{r['R']}-{r['T']}.json", "w"))
    json.dump(dict(best=B, all_levels=rows), open(ROOT / "results/140_verify_staged.json", "w"), indent=1)
    for r in rows:
        print(r["source"], r["n"], r["T"], "before", r["before"], round(r["T"] / r["before"], 2))

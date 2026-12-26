"""
Experiment 129: replication of 126's one positive result (Entry 078, next step 1).

126 found arm L (mutations aimed at late-reached cells) ahead of arm U (uniform) at K = 20: ratio 1.35 (90% CI 1.02-1.70), 5 of 8
seed pairs, against the prediction and as one of several comparisons. This runs 24 *new* seeds per arm (9-32), everything else as in 126.
Fixed in advance (Entry 078): the only test is L vs U at 200 generations on the new seeds; the rest is description.

    python3 experiments/129_k20_late_replication.py run        # ~20 min on 4 cores; parts in results/129_parts/ (git-ignored)
    python3 experiments/129_k20_late_replication.py summary    # results/129_k20_late_replication.json
Seeds: 126's scheme, Random(f"126:20:{seed}") and Random(f"126:{arm}:20:{seed}"); bootstrap Random(129). Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
_spec = importlib.util.spec_from_file_location("e126", ROOT / "experiments/126_late_cell_mutation.py")
e126 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e126)
e126.PARTS = ROOT / "results/129_parts"
OUT = ROOT / "results/129_k20_late_replication.json"
K, GENS, SEEDS = 20, 200, range(9, 33)


def search(task):
    return e126.search(task)


def summary():
    rng = random.Random(129)
    R = {a: [json.load(open(e126.PARTS / f"{a}_K{K}_g{GENS}_s{s}.json")) for s in SEEDS] for a in "UL"}
    out = dict(K=K, gens=GENS, seeds=list(SEEDS), by_gen={})
    for g in (20, 50, 100, 150, 200):
        u, l = ([r["hist"][g - 1][0] for r in R[a]] for a in "UL")
        d = sorted(st.median(x / y for x, y in rng.choices(list(zip(l, u)), k=len(u))) for _ in range(4000))
        out["by_gen"][g] = dict(U=st.median(u), L=st.median(l), L_over_U=e126.ratio(l, u, rng), pairs_won_by_L=sum(x > y for x, y in zip(l, u)),
                                median_pair_ratio=st.median(x / y for x, y in zip(l, u)), median_pair_ratio_ci90=[d[200], d[3799]])
        print(g, out["by_gen"][g])
    for a in "UL":
        out[f"final_{a}"], out[f"hamming_{a}"] = [r["best"] for r in R[a]], [round(r["final_hamming"], 4) for r in R[a]]
        out[f"gsteps_{a}"] = [r["hist"][-1][2] / 1e9 for r in R[a]]
        out[f"mut_rates_{a}"] = {f"{i}-{j}": [sum(x[k] for r in R[a] for x in r["stat"][i:j]) for k in ("mut", "mut_win")] for i, j in ((0, 50), (50, 150), (150, 200))}
        print(a, sorted(out[f"final_{a}"]), "concentrated", sum(h < .25 for h in out[f"hamming_{a}"]), out[f"mut_rates_{a}"], "Gsteps", round(st.median(out[f"gsteps_{a}"]), 1))
    out["unresolved"] = sum(len(r["unresolved"]) for a in "UL" for r in R[a])
    print("unresolved", out["unresolved"])
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary()
    else:
        e126.run_fast([]), e126.Tracer()              # build the C libraries before forking
        with Pool(4) as pool:
            for r in pool.imap_unordered(search, [(a, K, GENS, s) for s in SEEDS for a in "LU"], chunksize=1):
                print(*r, flush=True)

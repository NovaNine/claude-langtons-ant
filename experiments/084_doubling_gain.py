"""
Experiment 084: gain from doubling generations, measured *within* each 6000-generation run (best at gen 6000 / best at gen 3000
of the same run, from the archived `best_at_gen`), by K and population size. Entries 054-056 compared 6000-gen runs with other
seeds' 3000-gen runs, which mixes the doubling gain with seed-to-seed spread. No simulation; deterministic (bootstrap Random(84)).

    python3 experiments/084_doubling_gain.py

Writes results/084_doubling_gain.json.
"""
import glob, json, math, pathlib, random, statistics as st

ROOT = pathlib.Path(__file__).resolve().parents[1]
runs = {}
for f in sorted(glob.glob(str(ROOT / "results/*_worker_batches_*.json"))):
    for r in json.load(open(f)).get("runs", []):
        runs[r.get("job_id") or r.get("id")] = r
rng = random.Random(84)
tab = {}
for jid, r in sorted(runs.items()):
    p, b = r["params"], r.get("best_at_gen") or {}
    if p["gens"] != 6000 or "3000" not in b:
        continue
    tab.setdefault((p.get("mu", 40), p["K"]), []).append((jid, b["3000"], r["best"]))
out = {}
for (mu, K), v in sorted(tab.items()):
    g = [math.log(f / h) for _, h, f in v]
    bs = sorted(st.median(rng.choices(g, k=len(g))) for _ in range(2000))
    out[f"mu{mu}_K{K}"] = dict(mu=mu, K=K, n=len(v), median_ratio=round(math.exp(st.median(g)), 3),
                               ci90=[round(math.exp(bs[100]), 3), round(math.exp(bs[1899]), 3)],
                               share_improved=round(sum(x > 0 for x in g) / len(g), 2), runs=v)
    print(f"mu{mu} K{K}: n {len(v)} median x{out[f'mu{mu}_K{K}']['median_ratio']} CI {out[f'mu{mu}_K{K}']['ci90']} improved {out[f'mu{mu}_K{K}']['share_improved']}")
json.dump(out, open(ROOT / "results/084_doubling_gain.json", "w"), indent=1)

"""
Experiment 091: how the best delay grows with the number of independent optimiser runs (seeds), mu 200 / lam 2000 /
niche 5 crossover jobs at 3000 generations, per K. No simulation. (Entry 058's next step (3); Entry 060's (3).)

For each K, the 3000-gen bests of all archived mu-200 runs (3000-gen runs' final best, plus 6000-gen runs'
best_at_gen["3000"], which is the same algorithm up to gen 3000; deduplicated by job id). With N runs, the expected
best of a random n-subset is exact (no resampling): E[max_n] = sum_i x_(i) C(i-1, n-1) / C(N, n), x sorted ascending.
Reported: E[max_n] / median for n = 1, 2, 4, 8 (and 16 where N >= 16), and the gain per doubling of seeds
g_seed = (E[max_8] / E[max_1])^(1/3), set beside 084's within-run gain per doubling of generations (3000 -> 6000).
90% CIs by bootstrap over runs, random.Random(91).

    python3 experiments/091_best_of_n_seeds.py

Writes results/091_best_of_n_seeds.json. Deterministic.
"""
import glob, json, math, pathlib, random, statistics as st

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results/091_best_of_n_seeds.json"
NS = (1, 2, 4, 8, 16)


def runs_by_K(mu=200, lam=2000, niche=5):
    seen = {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            p = e["params"]
            if p.get("mu", 40) != mu or p.get("lam", 400) != lam or p.get("niche", 5) != niche:
                continue
            if p["gens"] == 3000:
                v = e["best"]
            elif p["gens"] > 3000 and "3000" in e.get("best_at_gen", {}):
                v = e["best_at_gen"]["3000"]
            else:
                continue
            seen[e["job_id"]] = (p["K"], v)
    out = {}
    for K, v in seen.values():
        out.setdefault(K, []).append(v)
    return {K: sorted(v) for K, v in sorted(out.items())}


def e_max(xs, n):
    """Exact expected max of a uniformly random n-subset (without replacement) of xs."""
    x = sorted(xs)
    N = len(x)
    c = math.comb(N, n)
    return sum(x[i] * math.comb(i, n - 1) for i in range(n - 1, N)) / c


def per_K(xs):
    med = st.median(xs)
    row = dict(n_runs=len(xs), median=med, max=max(xs),
               e_max={n: round(e_max(xs, n)) for n in NS if n <= len(xs)})
    row["ratio_to_median"] = {n: round(v / med, 3) for n, v in row["e_max"].items()}
    row["gain_per_doubling_seeds"] = round((e_max(xs, 8) / e_max(xs, 1)) ** (1 / 3), 3) if len(xs) >= 8 else None
    return row


def boot(xs, f, B=2000, seed=91):
    rng = random.Random(seed)
    v = []
    for _ in range(B):
        r = f(rng.choices(xs, k=len(xs)))
        if r is not None and math.isfinite(r):
            v.append(r)
    v.sort()
    return [round(v[int(0.05 * len(v))], 3), round(v[int(0.95 * len(v)) - 1], 3)]


def main():
    data = runs_by_K()
    g084 = json.load(open(ROOT / "results/084_doubling_gain.json"))
    out = dict(source="all results/*worker_batches*.json, mu 200 / lam 2000 / niche 5, best at gen 3000", per_K={})
    for K, xs in data.items():
        if len(xs) < 8:
            continue
        row = per_K(xs)
        row["gain_per_doubling_seeds_ci90"] = boot(xs, lambda s: (e_max(s, 8) / e_max(s, 1)) ** (1 / 3))
        out["per_K"][K] = row
        print(f"K={K:3d} N={len(xs):2d} median {row['median']:>9.0f}  E[max_n]/median {row['ratio_to_median']}  "
              f"per doubling of seeds x{row['gain_per_doubling_seeds']} {row['gain_per_doubling_seeds_ci90']}")
    # equal-compute comparison: best of 2 x 3000-gen runs vs one run doubled to 6000 gens (084, median within-run ratio)
    out["equal_compute"] = {}
    for K, row in out["per_K"].items():
        x = data[K]
        r2 = e_max(x, 2) / e_max(x, 1)
        g = g084.get(f"mu200_K{K}", {})
        out["equal_compute"][K] = dict(best_of_2_seeds_over_1=round(r2, 3),
                                       ci90=boot(x, lambda s: e_max(s, 2) / e_max(s, 1)),
                                       doubling_gens_084_median_ratio=g.get("median_ratio"), n_084=g.get("n"))
        print("K", K, out["equal_compute"][K])
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

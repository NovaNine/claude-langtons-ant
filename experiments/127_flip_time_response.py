"""
Experiment 127: the chance of an improvement against the time a flipped cell is reached, *within* a fixed parent.

Entry 074 (124) found that children parting late from a parent's path improve ~100x more often than early-parting ones.
That pooled children over parents, search stages and operators. Here the flipped cell is the only thing varied: for each
parent (onset T), window cells are binned by the ant's first arrival f / T, up to N cells per bin are sampled, each is
flipped on its own and the child is run to its onset O. Reported per bin: share with O > T, median gain O / T of those,
the share of window cells in the bin, and a one-parameter lottery prediction: exp(-h (T - f)), with h the parent's own
pooled rate (children with O <= T / steps lived between f and min(O, T)).

Parents: "record" - best patterns of 16 archived standard jobs (mu 40, 3000 gens) per K; "early" - the final bests of
126's runs (both arms), i.e. patterns from the stage of the search that 126 and 121 cover; "pool" (added after the first
reading) - weak parents: the 10th and 30th best of 126's eight random starting pools per K, i.e. generation-0 members.
Also per parent: how many of its K^2 single flips would beat it (sum over bins of cells x its own rate).

    python3 experiments/127_flip_time_response.py
Writes results/127_flip_time_response.json. Seeds: Random("127:" + parent label); bootstrap over parents Random(127).
"""
import glob, importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import unpack

_spec = importlib.util.spec_from_file_location("e126", ROOT / "experiments/126_late_cell_mutation.py")
e126 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e126)
EDGES, N = (0, .001, .01, .1, .3, .6, .9, 1), 60
OUT = ROOT / "results/127_flip_time_response.json"


def parents():
    out, seen = [], {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            p = e["params"]
            if p["K"] in (20, 40, 60, 100) and p["gens"] == 3000 and (p.get("mu", 40), p.get("lam", 400), p.get("niche", 5)) == (40, 400, 5) and e.get("best_pattern_hex"):
                seen[e["job_id"]] = (p["K"], e["best"], e["best_pattern_hex"])
    for K in (20, 40, 60, 100):
        out += [("record", j, *v) for j, v in sorted(seen.items()) if v[0] == K][:16]
    for f in sorted(e126.PARTS.glob("*.json")):
        d = json.load(open(f))
        out.append(("early", pathlib.Path(f).stem, d["K"], d["best"], d["best_hex"]))
    for K in (20, 40, 60):
        for seed in range(1, 9):
            prng = random.Random(f"126:{K}:{seed}")
            c = {m: run_fast(unpack(format(m, "x"), K), max_steps=6_000_000, size=4096).highway_onset for m in (prng.getrandbits(K * K) for _ in range(e126.POOL))}
            pop = e126.select({m: s for m, s in c.items() if s}, e126.MU, e126.NICHE, K)
            out += [("pool", f"pool_K{K}_s{seed}_r{r}", K, pop[r - 1][1], format(pop[r - 1][0], "x")) for r in (10, 30)]
    return out


def one(task):
    group, label, K, T, h = task
    m, rng = int(h, 16), random.Random("127:" + label)
    fa, rows = e126.first_arrivals(unpack(h, K), K, T), []
    for b, (lo, hi) in enumerate(zip(EDGES, EDGES[1:])):
        cells = sorted(c for c, t in fa.items() if lo * T <= t < hi * T)
        for c in rng.sample(cells, min(N, len(cells))):
            r = run_fast(unpack(format(m ^ (1 << c), "x"), K), max_steps=8_000_000, size=4096)
            rows.append((b, fa[c], r.highway_onset if r.highway_onset is not None else -1))
    n = [sum(lo * T <= t < hi * T for t in fa.values()) for lo, hi in zip(EDGES, EDGES[1:])]
    return dict(group=group, label=label, K=K, T=T, cells=n, rows=rows)


def main():
    P = parents()
    with Pool(4) as pool:
        D = list(pool.imap_unordered(one, sorted(P, key=lambda p: -p[3]), chunksize=1))
    D.sort(key=lambda d: (d["group"], d["K"], d["label"]))
    rng, out = random.Random(127), {}
    print("unresolved children:", sum(r[2] < 0 for d in D for r in d["rows"]))
    for d in D:
        T, R = d["T"], [r for r in d["rows"] if r[2] >= 0]
        # a child's run after the flip is met: from f to min(O, T); O can precede f only through the detector's grid
        h = sum(O <= T for _, _, O in R) / max(1, sum(max(0, min(O, T) - f) for _, f, O in R))
        d["h_T"] = h * T
        d["bins"] = {b: (len(z), sum(O > T for _, _, O in z), sum(math.exp(-h * (T - f)) for _, f, _ in z), [O / T for _, _, O in z if O > T])
                     for b in range(len(EDGES) - 1) for z in [[r for r in R if r[0] == b]]}
    for g, K in sorted({(d["group"], d["K"]) for d in D}):
        S = [d for d in D if (d["group"], d["K"]) == (g, K)]
        t = out[f"{g} K={K}"] = dict(parents=len(S), T_median=st.median(d["T"] for d in S), hT_median=st.median(d["h_T"] for d in S), bins={})
        print(f"{g} K={K} n={len(S)} T {t['T_median']:.0f} hT {t['hT_median']:.1f}")
        for b, (lo, hi) in enumerate(zip(EDGES, EDGES[1:])):
            n, w, e = (sum(d["bins"][b][i] for d in S) for i in range(3))
            if not n:
                continue
            bs = []
            for _ in range(2000):
                q = rng.choices(S, k=len(S))
                m = sum(d["bins"][b][0] for d in q)
                bs.append(sum(d["bins"][b][1] for d in q) / m if m else 0)
            bs.sort()
            gains = [x for d in S for x in d["bins"][b][3]]
            c = t["bins"][f"{lo}-{hi}"] = dict(children=n, improved=w, rate=w / n, ci90=[bs[100], bs[1899]], lottery=e / n, gain=st.median(gains) if gains else None,
                                               parents_with_improver=sum(d["bins"][b][1] > 0 for d in S), cell_share=sum(d["cells"][b] for d in S) / (len(S) * K * K))
            print(f"  {lo}-{hi}: n {n} improved {w} rate {100 * w / n:.2f}% ({100 * bs[100]:.2f}-{100 * bs[1899]:.2f}) lottery {100 * e / n:.2f}% gain {c['gain'] and round(c['gain'], 3)} parents {c['parents_with_improver']} cells {100 * c['cell_share']:.1f}%")
        tot = [sum(d["cells"][b] * d["bins"][b][1] / d["bins"][b][0] for b in d["bins"] if d["bins"][b][0]) for d in S]
        t["improving_flips_per_parent"] = dict(mean=st.mean(tot), median=st.median(tot), parents_with_any=sum(x > 0 for x in tot))
        print("  improving single flips per parent", t["improving_flips_per_parent"])
    json.dump(dict(EDGES=EDGES, N=N, table=out, raw=[{k: d[k] for k in ("group", "label", "K", "T", "cells", "rows", "h_T")} for d in D]), open(OUT, "w"))


if __name__ == "__main__":
    main()

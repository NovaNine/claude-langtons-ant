"""
Experiment 080: at small K, is the optimiser better than "sample fresh random patterns, keep the best"?
(Phase 2, mechanism; follows Entries 054-055: at K = 10-20 children inherit nothing measurable.)

If selection at K = 10-20 really accumulates nothing, the optimiser should do about as well as pure
random sampling with the same number of evaluations. Here we draw N random 50% patterns per K (the
optimiser's own initial-pool distribution: each window cell black with probability 1/2), score each
with run_fast (max_steps 3M, grid 4096, as the standard jobs), and build the best-of-n curve
max over the first n draws, for chunk sizes n = 1000 .. N. The curve for "best of n" is estimated
from disjoint chunks (median and quartiles of chunk maxima) so it has a spread.

Compared with every archived standard job's best-so-far curve (mu 40, lam 400, 3000 gens;
history_every10 -> best at gens 10, 20, ...; evals after gen g = pool_evals + 400 g, pool ~1000).

Seeds: pattern i of K uses random.Random(f"080:{K}:{i}").

    python3 experiments/080_random_sampling_baseline.py
Writes results/080_random_sampling_baseline.json. Deterministic.
"""
import glob, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast

KS = (10, 20)
N = 1_228_800            # ~ evals of a 3000-gen mu-40 job (1000 + 400 * 3000 = 1.2M); = 100 * CHUNK
CHUNK = 12_288           # divides N exactly (a non-divisor once extended the list past N and shifted the quantiles)
OUT = ROOT / "results/080_random_sampling_baseline.json"


def score_chunk(args):
    K, start = args
    lo = -(K // 2)
    cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
    out = []
    for i in range(start, start + CHUNK):
        rng = random.Random(f"080:{K}:{i}")
        pat = [c for c in cells if rng.random() < 0.5]
        o = run_fast(pat, max_steps=3_000_000, size=4096).highway_onset
        out.append(-1 if o is None else o)
    return K, start, out


def best_of_curve(vals, sizes):
    res = {}
    for n in sizes:
        m = [max(vals[j:j + n]) for j in range(0, len(vals) - n + 1, n)]
        m.sort()
        res[n] = dict(chunks=len(m), median=st.median(m), q25=m[len(m) // 4], q75=m[(3 * len(m)) // 4], max=m[-1])
    return res


def archived_curves(K):
    out = []
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            p = e["params"]
            if p["K"] == K and p.get("mu", 40) == 40 and p.get("lam", 400) == 400 and p.get("niche", 5) == 5 \
                    and p["gens"] == 3000 and e.get("history_every10"):
                out.append((e["job_id"], e["history_every10"], e["best"], e.get("evals")))
    seen, uniq = set(), []
    for o in out:
        if o[0] not in seen:
            seen.add(o[0]); uniq.append(o)
    return uniq


def main():
    tasks = [(K, s) for K in KS for s in range(0, N, CHUNK)]
    vals = {K: [None] * N for K in KS}
    with Pool(4) as pool:
        for K, s, out in pool.imap_unordered(score_chunk, tasks):
            vals[K][s:s + CHUNK] = out
    sizes = [1200, 4800, 12000, 48000, 120000, 409600, N]
    res = {}
    for K in KS:
        v = vals[K]
        unresolved = sum(x < 0 for x in v)
        assert len(v) == N and None not in v
        vv = [x if x >= 0 else 3_000_000 for x in v]
        srt = sorted(vv)
        curves = archived_curves(K)
        opt = {}
        for g in (1, 10, 30, 100, 300, 1000, 3000):
            idx = g // 10 - 1 if g >= 10 else None
            if idx is None:
                continue
            bests = [c[1][idx] for c in curves if len(c[1]) > idx]
            opt[g] = dict(evals_approx=1000 + 400 * g, n=len(bests), median=st.median(bests), min=min(bests), max=max(bests))
        res[K] = dict(N=N, unresolved=unresolved, zero_onset=sum(x == 0 for x in v),
                      quantiles={q: srt[int(q * (N - 1))] for q in (0.5, 0.9, 0.99, 0.999, 0.9999, 0.99999)},
                      top10=srt[-10:], best_of=best_of_curve(vv, sizes), optimiser_mu40=opt,
                      optimiser_final=sorted(c[2] for c in curves))
        print(K, json.dumps(res[K]), flush=True)
    json.dump(dict(params=dict(KS=KS, N=N, CHUNK=CHUNK, seed="080:{K}:{i}"), results=res), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

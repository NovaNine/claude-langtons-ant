"""
Experiment 081: is the neighbourhood quality Q inherited by single-flip mutants?
(Phase 2, mechanism; follow-up to 079 in the same run.)

079 found that Q(pattern) = mean log onset of 24 single-flip mutants is repeatable at every K
(split-half r 0.70 at K=10 up to 0.95 at K=60), but crossover children's Q is only weakly
predicted by their parents' Q at K = 10-20. By construction a mutant's *expected own* log onset is
its parent's Q. The question for selection on averaged scores is the next generation: does a
mutant's own Q equal its parent's Q (slope of Q(mutant) on Q(parent) ~ 1), or does it regress to
the population mean?

For each K in (10, 20, 40, 60): the first M = 40 crossover children of 079 (their Q is already
known), and for each, m = 6 single-flip mutants (the first 6 of 079's own mutant draws for that
child, same seed stream random.Random(f"079:{job}:{hex}")). For every mutant, Q from R = 24 of its
own single-flip mutants, seed random.Random(f"079:{job}:{mutant_hex}") (079's function).
Regress Q(mutant) on Q(parent) over all M*m pairs; bootstrap over parents (families), seed
Random(8101). Also: one-step mutant's own log onset vs parent's Q (should have slope ~1 by
construction; a sanity check).

    python3 experiments/081_mutant_Q_heritability.py
Writes results/081_mutant_Q_heritability.json. Deterministic. Needs results/079_parts/*.json.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from compute.crossover import to_mask, unpack

_spec = importlib.util.spec_from_file_location("e079", ROOT / "experiments/079_averaged_heritability.py")
e079 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e079)

JOBS = {10: "cw17-7-K10-s01", 20: "cw17-6-K20-s01", 40: "cw17-4-K40-s01", 60: "cw17-3-K60-s01"}
M, m = 40, 6
OUT = ROOT / "results/081_mutant_Q_heritability.json"


def mutants(task):
    return e079.mutants(task)


def lgmean(v):
    return st.mean(math.log(max(x, 1)) for x in v)


def stats(pairs):
    xs = [p[1] for p in pairs]; ys = [p[2] for p in pairs]; zs = [p[3] for p in pairs]
    b, r = e079.ols(xs, ys)
    b1, r1 = e079.ols(xs, zs)
    return dict(n=len(pairs), b=b, r=r, b_own=b1, r_own=r1, mean_parentQ=st.mean(xs), mean_mutantQ=st.mean(ys),
                sd_parentQ=st.pstdev(xs), sd_mutantQ=st.pstdev(ys))


def main():
    tasks, meta = [], {}
    for K, job in JOBS.items():
        part = json.load(open(ROOT / f"results/079_parts/{job}.json"))
        steps, grid = 3_000_000, 4096
        for f in part["children"][:M]:
            h = f["child"]
            pat = set(unpack(h, K))
            lo = -(K // 2)
            rng = random.Random(f"079:{job}:{h}")
            for j in range(m):
                c = (lo + rng.randrange(K), lo + rng.randrange(K))
                q = pat ^ {c}
                mh = format(to_mask(q, K), "x")
                own = part["mutants"][h][j]
                meta.setdefault(K, []).append((h, mh, lgmean(part["mutants"][h]), math.log(max(own, 1))))
                tasks.append((job, K, mh, steps, grid))
    with Pool(4) as pool:
        Qm = {(t[1], h): lgmean(v) for t, (h, v) in zip(tasks, pool.imap(mutants, tasks, chunksize=4))}
    res = {}
    for K, rows in meta.items():
        pairs = [(h, qp, Qm[(K, mh)], own) for h, mh, qp, own in rows]
        out = stats(pairs)
        fams = {}
        for p in pairs:
            fams.setdefault(p[0], []).append(p)
        fl = list(fams.values())
        rng = random.Random(8101)
        bs, rs = [], []
        for _ in range(1000):
            s = stats([p for _ in fl for p in rng.choice(fl)])
            if math.isfinite(s["b"]):
                bs.append(s["b"]); rs.append(s["r"])
        bs.sort(); rs.sort()
        out["b_ci90"] = [bs[int(0.05 * len(bs))], bs[int(0.95 * len(bs)) - 1]]
        out["r_ci90"] = [rs[int(0.05 * len(rs))], rs[int(0.95 * len(rs)) - 1]]
        res[K] = out
        print(K, json.dumps(out), flush=True)
    json.dump(dict(params=dict(JOBS=JOBS, M=M, m=m, R=e079.R, boot_seed=8101), results=res), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

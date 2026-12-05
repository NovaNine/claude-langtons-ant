"""
Experiment 072: the lottery score integrated over the whole transient, including its
young-cloud start. (Phase 2, mechanism; follows 071 in the same run.)

068 measured a record's lottery score as L = n_nat * p, with p the success chance per
clean-open visit of one-flip orbits started at 20 *uniform* times in [0, T]: almost all
of them in the grown cloud. 071 found that a record's children leave the parent orbit in
the first ~0.1-3% of T and, at K = 10-20, then die 3-4x faster than that p predicts. So
the young-cloud phase may carry much of a small-K record's improbability, which L misses.

Here, without visit counting: the survival of a perturbed orbit over consecutive slices
of the parent's timeline. At times t_0 = 0 < t_1 < ... < t_m = T (fractions FRACS of T)
take the parent's exact state (state_snapshots), flip one cell (N_FLIP flips per time,
split over 068's three bands: the ant's cell, distance [3, 6), distance [20, 30);
random.Random(f"072:{label}:{i}:{j}")), and run the perturbed orbit for the slice length
D_i = t_{i+1} - t_i (+ TAIL so that a highway starting before D_i is detected). S_i =
share of perturbed orbits with no highway onset <= D_i. Then

    L_int = sum_i -ln S_i

is the cumulative hazard a generic orbit meets along the parent's timeline, and exp(-L_int)
estimates the chance that a fresh orbit at the parent's cloud state survives from step 0
to T (product-limit; assumes the hazard depends on the cloud state the slice starts in,
as 068 did). Slices with S_i = 0 are given S_i = 0.5 / N and flagged. Flips the ant does
not reach within the slice give the parent's own outcome, which is "survived" by
construction (the parent survives every slice); they are counted, as in 068. We also
report L_int split at 0.05 T (young part / rest), and L_int / ln M (M = children evaluated).
068's cases (8 standard records per K, 4 random 50% patterns per K); bootstrap over cases
random.Random(7201).

    python3 experiments/072_integrated_hazard.py
Writes results/072_integrated_hazard.json. Deterministic.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, state_snapshots

_spec = importlib.util.spec_from_file_location("e068", ROOT / "experiments/068_lottery_across_K.py")
e068 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e068)

FRACS = [0, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4,
         0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0]
BANDS = [(0, 1), (3, 6), (20, 30)]
N_FLIP = 42
TAIL = 20_000
SIZE = 8192
CAP = 12_000_000
SPLIT = 0.05
OUT = ROOT / "results/072_integrated_hazard.json"


def analyse(args):
    label, K, pat, best, evals = args
    T = run_fast(pat, CAP, size=SIZE).highway_onset
    ts = sorted(set(int(round(f * T)) for f in FRACS))
    snaps = state_snapshots(pat, ts[:-1], size=SIZE)
    slices = []
    for i in range(len(ts) - 1):
        t, D = ts[i], ts[i + 1] - ts[i]
        if D <= 0:
            continue
        cells = snaps[t][3]
        S = set(cells)
        surv = 0
        for j in range(N_FLIP):
            lo, hi = BANDS[j % 3]
            r = random.Random(f"072:{label}:{i}:{j}")
            cand = [(x, y) for x in range(-hi, hi + 1) for y in range(-hi, hi + 1) if lo * lo <= x * x + y * y < hi * hi]
            c = r.choice(cand)
            new = [b for b in cells if b != c] if c in S else cells + [c]
            on = run_fast(new, D + TAIL, size=SIZE).highway_onset
            surv += not (on is not None and on <= D)
        slices.append((t, D, surv))
    return dict(label=label, K=K, T=T, evals=evals, slices=slices)


def case_stats(c):
    T = c["T"]
    Lint = young = 0.0
    zero = 0
    for t, D, s in c["slices"]:
        S = s / N_FLIP
        if s == 0:
            zero += 1
            S = 0.5 / N_FLIP
        h = -math.log(S)
        Lint += h
        if t < SPLIT * T:
            young += h
    return dict(label=c["label"], K=c["K"], T=T, L_int=Lint, L_young=young, L_rest=Lint - young, zero_slices=zero,
                L_int_over_lnM=Lint / math.log(c["evals"]) if c["evals"] else None)


def boot(vals, rng, n=1000):
    vals = [v for v in vals if v is not None and math.isfinite(v)]
    bs = sorted(st.median([rng.choice(vals) for _ in vals]) for _ in range(n))
    return [round(st.median(vals), 3), round(bs[int(0.05 * n)], 3), round(bs[int(0.95 * n)], 3)]


def main():
    cs = e068.cases()
    cs.sort(key=lambda c: -(c[3] or 0))
    with Pool(4) as pool:
        raw = pool.map(analyse, cs, chunksize=1)
    ref = {c["label"]: c for c in json.load(open(ROOT / "results/068_lottery_across_K.json"))["cases"]}
    stats = [case_stats(c) for c in raw]
    for s in stats:
        s["L_068"] = ref[s["label"]]["L"]
    rng = random.Random(7201)
    table = {}
    for grp in ("record", "random"):
        for K in e068.KS:
            g = [s for s in stats if s["label"].startswith(grp) and s["K"] == K]
            row = dict(n=len(g), T_median=st.median(s["T"] for s in g), L_int=boot([s["L_int"] for s in g], rng),
                       L_young=boot([s["L_young"] for s in g], rng), L_rest=boot([s["L_rest"] for s in g], rng),
                       L_068=boot([s["L_068"] for s in g], rng), zero_slices=sum(s["zero_slices"] for s in g))
            if grp == "record":
                row["L_int_over_lnM"] = boot([s["L_int_over_lnM"] for s in g], rng)
            table[f"{grp}_K{K}"] = row
            print(f"{grp}_K{K}", json.dumps(row))
    json.dump(dict(params=dict(FRACS=FRACS, BANDS=BANDS, N_FLIP=N_FLIP, TAIL=TAIL, SIZE=SIZE, SPLIT=SPLIT,
                               seeds="Random('072:label:i:j'), bootstrap Random(7201)"),
                   table=table, cases=stats, raw=raw), open(OUT, "w"))


if __name__ == "__main__":
    main()

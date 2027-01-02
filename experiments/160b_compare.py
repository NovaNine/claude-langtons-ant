"""
Experiment 160 (b): comparisons within the archived lazy_beam jobs (results/160_lazy_jobs.json); no simulation. Ratios of medians with 90% bootstrap intervals, Random(1602).
  rules against unread_t at the same K (5e10 moves); effort at K = 20 and 40; one long run against the best of several short ones with the same total moves; width at K = 20.
"""
import json, pathlib, random, statistics as st

ROOT = pathlib.Path(__file__).resolve().parents[1]
J = {j["job"]: j for j in json.load(open(ROOT / "results/160_lazy_jobs.json"))}
R, out = random.Random(1602), {}


def ratio(name, a, b, k=1):
    """median of a / median of b; with k > 1, b is replaced by the best of k draws (without replacement) from b."""
    top = lambda v: st.median(max(R.sample(v, k)) for _ in range(400)) if k > 1 else st.median(v)
    bs = sorted(st.median(R.choices(a, k=len(a))) / top(R.choices(b, k=len(b))) for _ in range(2000))
    out[name] = dict(ratio=st.median(a) / top(b), ci=[bs[100], bs[1899]])
    print(f"{name:55s} {out[name]['ratio']:.2f} ({bs[100]:.2f}-{bs[1899]:.2f})")


T = lambda j: J[j]["T"]
for K in (7, 10, 20, 40):
    for r in ("random", "unread_random", "detours_t", "time_unread"):
        if f"lazy-1-1-K{K}-{r}" in J:
            ratio(f"K={K} {r} / unread_t", T(f"lazy-1-1-K{K}-{r}"), T(f"lazy-1-0-K{K}-unread_t"))
for K in (20, 40):
    b2, b10, b50 = T(f"lazy-1-2-K{K}-B2e9"), T(f"lazy-1-2-K{K}-B10e9"), T(f"lazy-1-0-K{K}-unread_t")
    ratio(f"K={K} 1e10 / 2e9 moves", b10, b2); ratio(f"K={K} 5e10 / 1e10 moves", b50, b10)
    ratio(f"K={K} one 1e10 run / best of 5 2e9 runs", b10, b2, 5)
    ratio(f"K={K} one 5e10 run / best of 5 1e10 runs", b50, b10, 5)
    ratio(f"K={K} one 5e10 run / best of 25 2e9 runs", b50, b2, 25)
for w in ("W10-U1", "W30-U1", "W100-U4", "W300-U4", "W1000-U20"):
    ratio(f"K=20 {w} / W100-U1", T(f"lazy-1-3-K20-{w}"), T("lazy-1-0-K20-unread_t"))


def rank(v):
    o = sorted(range(len(v)), key=v.__getitem__); r = [0] * len(v)
    for i, k in enumerate(o):
        r[k] = i
    return r


def corr(a, b):
    a, b = rank(a), rank(b); m = (len(a) - 1) / 2
    return sum((x - m) * (y - m) for x, y in zip(a, b)) / sum((x - m) ** 2 for x in a)


print("unread_t runs: rank correlation over runs of the time at which 75 / 50 / 25% of the window is still unread with (a) the final T, (b) the moves still to come")
for j in ("lazy-1-2-K20-B2e9", "lazy-1-2-K20-B10e9", "lazy-1-0-K20-unread_t", "lazy-1-2-K40-B2e9", "lazy-1-2-K40-B10e9", "lazy-1-0-K40-unread_t", "lazy-1-0-K100-unread_t", "lazy-1-0-K200-unread_t"):
    o = J[j]; out["early " + j] = e = {}
    for q in ("75", "50", "25"):
        t = o["t_unread_runs"][q]; pairs = list(zip(t, o["T"]))
        bs = sorted(corr(*zip(*((x, y - x) for x, y in R.choices(pairs, k=len(pairs))))) for _ in range(1000))
        e[q] = dict(with_T=corr(t, o["T"]), with_rest=corr(t, [y - x for x, y in pairs]), rest_ci=[bs[50], bs[949]])
    print(f"{j:25s} n {o['n']:3d}", *(f"| {q}%: {v['with_T']:+.2f}, {v['with_rest']:+.2f} ({v['rest_ci'][0]:+.2f} to {v['rest_ci'][1]:+.2f})" for q, v in e.items()))
json.dump(out, open(ROOT / "results/160_comparisons.json", "w"), indent=1)

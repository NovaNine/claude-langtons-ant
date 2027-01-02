"""
Experiment 161: must a lazy-colouring search run every trial walk to the highway?

The beam of ant/lazy.c ("unread_t": keep the starts with the most moves among those with equally many unread cells) tries random continuations of each kept start and follows
them all the way to the highway. But a continuation that runs far ahead was chosen at only one point; cutting it off after H groups (`horizon`) leaves moves for comparing
more starts. Short walks repeat themselves, though: H cells ahead there are at most 2^H continuations.
A pilot (K = 20, 1e9 moves, width 100, 4 seeds; my guess beforehand: short is better) went AGAINST the guess for H = 1-5 and hinted at a gain for H = 30-100.
Fixed after the pilot, before running (new seeds):
  A  K = 20, 2e9 moves, 8 seeds: width 100 / 300 / 1000 / 3000 crossed with H (0 = no cut). Exploratory: picks one setting (W, H), H > 0, by its median.
  B  the test: that setting against the best H = 0 setting of A, K = 20 with 6e9 moves and K = 40 with 6e9 moves, 8 new seeds each (for K = 40 ugroup = 4, so H counts groups of 4 cells).
Seeds: 161_000_000 + 100_000 * part + 1000 * setting + run. Bootstrap Random(161). Each run is written to results/161_parts/ as it finishes (rerunning skips finished ones).

    python3 experiments/161_horizon.py A
    python3 experiments/161_horizon.py B W H W0        (W, H = the setting picked in A; W0 = best width without a cut)
"""
import json, pathlib, random, statistics as st, sys, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
from ant.lazy_sim import beam, path, to_start

A = [(100, 0), (100, 30), (100, 100), (300, 0), (300, 10), (300, 30), (300, 100), (1000, 3), (1000, 10), (1000, 30), (1000, 100), (3000, 10)]          # (3000, 3) was dropped for cost after one run (651,794)
PARTS = ROOT / "results/161_parts"


def one(a):
    tag, seed, s = a
    f = PARTS / f"{tag}.json"
    if not f.exists():
        t = time.time()
        r = beam(seed=seed, **s)
        black = to_start(s["K"], r["column"], r.pop("colours"))
        r.update(seed=seed, black=black, T_start=busy_onset(black, 200_000_000)[0], seconds=round(time.time() - t, 1))
        f.write_text(json.dumps(r))
    return tag


def main(part, settings, n):
    PARTS.mkdir(exist_ok=True)
    path(3, 0, [[0] * 3] * 3); busy_onset([])                      # build the libraries once
    tasks = [(f"{part}-{i}-{k}", 161_000_000 + 100_000 * "AB".index(part) + 1000 * i + k, s) for k in range(n) for i, s in enumerate(settings)]
    with Pool(4) as pool:
        for tag in pool.imap_unordered(one, tasks):
            print(tag, flush=True)
    R, out = random.Random(161), []
    runs = [[json.loads((PARTS / f"{part}-{i}-{k}.json").read_text()) for k in range(n)] for i in range(len(settings))]
    for i, s in enumerate(settings):
        b = next(j for j, q in enumerate(settings) if q["K"] == s["K"] and not q["horizon"])       # first uncut setting with the same K
        T, base = [r["T_start"] for r in runs[i]], [r["T_start"] for r in runs[b]]
        bs = sorted(st.median(R.choices(T, k=n)) / st.median(R.choices(base, k=n)) for _ in range(4000))
        out.append(dict(s, n=n, median=st.median(T), values=sorted(T), over_uncut=[st.median(T) / st.median(base), bs[200], bs[3799]], seconds=st.median(r["seconds"] for r in runs[i]),
                        walks=st.median(r["walks"] for r in runs[i]), passes=st.median(r["passes"] for r in runs[i]), bad=sum(r["bad"] for r in runs[i])))
        o = out[-1]
        print({k: s[k] for k in ("K", "width", "horizon")}, f"median {o['median']:,.0f} ({min(T):,}-{max(T):,}) / uncut {o['over_uncut'][0]:.2f} ({bs[200]:.2f}-{bs[3799]:.2f})", "walks", int(o["walks"]), o["seconds"], "s")
    json.dump(dict(part=part, settings=out, runs=runs), open(ROOT / f"results/161_horizon_{part}.json", "w"))


if __name__ == "__main__":
    if sys.argv[1] == "A":
        main("A", [dict(K=20, width=w, horizon=h, budget=2 * 10**9) for w, h in A], 8)
    else:
        W, H, W0 = map(int, sys.argv[2:5])
        main("B", [dict(K=K, width=w, horizon=h, ugroup=u, budget=6 * 10**9) for K, u in ((20, 1), (40, 4)) for w, h in ((W0, 0), (W, H))], 8)

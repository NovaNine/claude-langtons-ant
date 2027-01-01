"""
Experiment 159: lazy colouring with different selection rules, at equal numbers of simulated moves.

eve-beta's README says that candidates with about the same number of unread cells are compared and those with the most moves kept. Is the grouping what matters,
or the key, or neither? ant/lazy.c has both exchangeable (rules: see there). Fixed before running:
  A  K = 10, 2e9 moves, width 100, every return to an unread cell a candidate (D = 0): all 7 rules, 8 seeds.
  B  K = 10, 2e9 moves: unread_t with width 10 / 30 / 300 / 1000, and with D = 300 / 1000; unread_own and unread_mean with D = 1000 (far fewer, so cheaper, keys). 8 seeds.
  C  K = 20, 6e9 moves, width 100, D = 0: all 7 rules, 4 seeds.
  D  K = 5 and 6, 2e9 moves, width 1000: unread_t, unread_random, random, 8 seeds, against the exact maxima.
Main comparison: median T of unread_t against detours_t (grouping) and unread_random (key) in A, repeated in C.
Moves spent on keys count towards the budget. Seeds: 159_000_000 + 1000 * setting index + run.

    python3 experiments/159_selection_rules.py check | A | B | C | D          (each writes results/159_selection_rules_<part>.json)
Every best start is re-walked from inside the window with ant/busyant.c (T_start; normally T + 1).
"""
import json, pathlib, random, statistics as st, sys, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
from ant.lazy_sim import RULES, beam, path, to_start

ALL = list(RULES)
PARTS = {
    "A": ([dict(K=10, rule=r, width=100, budget=2 * 10**9) for r in ALL], 8),
    "B": ([dict(K=10, rule="unread_t", width=w, budget=2 * 10**9) for w in (10, 30, 300, 1000)] + [dict(K=10, rule="unread_t", width=100, D=d, budget=2 * 10**9) for d in (300, 1000)]
          + [dict(K=10, rule=r, width=100, D=1000, budget=2 * 10**9) for r in ("unread_own", "unread_mean")], 8),
    "C": ([dict(K=20, rule=r, width=100, budget=6 * 10**9) for r in ALL], 4),
    "D": ([dict(K=K, rule=r, width=1000, budget=2 * 10**9) for K in (5, 6) for r in ("unread_t", "unread_random", "random")], 8),
}


def one(a):
    i, setting, seed = a
    t = time.time()
    r = beam(seed=seed, **setting)
    black = to_start(setting["K"], r["column"], r["colours"])
    r.update(setting=i, seed=seed, black=black, T_start=busy_onset(black, 200_000_000)[0], seconds=round(time.time() - t, 1))
    del r["colours"]
    return r


def check():
    """to_start + busyant.c against lazy_path on random windows, and the exact 4 x 4 maximum with the tree."""
    R, bad = random.Random(159), 0
    for _ in range(300):
        K = R.choice([3, 5, 10, 20, 40])
        c, col = R.randrange(K), [[R.randrange(2) for _ in range(K)] for _ in range(K)]
        bad += path(K, c, col)[0] + 1 != busy_onset(to_start(K, c, col))[0]
    print("walks that disagree with busyant.c:", bad, "of 300")
    import compute.lazy as L, tempfile, os
    P = dict(K=10, budget=10**7, runs=4, seed=5)
    saved = []
    full = L.run_lazy_beam(P, None, None, lambda p, d: saved.append(json.loads(json.dumps(d))))
    print("job resumes exactly:", json.dumps(L.run_lazy_beam(P, saved[1], None, lambda p, d: None)) == json.dumps(full))
    for wrong in (dict(K=10), dict(K=10, budget=1), dict(K=10, budget=10**7, rule="x"), dict(K=10, budget=10**7, code="x"), dict(K=200, budget=10**7, width=1000), dict(K=True, budget=10**7)):
        try:
            L.validate(wrong); print("NOT REJECTED", wrong)
        except ValueError:
            pass


if __name__ == "__main__":
    part = sys.argv[1]
    if part == "check":
        check(); sys.exit()
    settings, n = PARTS[part]
    path(3, 0, [[0] * 3] * 3); busy_onset([])
    tasks = [(i, s, 159_000_000 + 100_000 * "ABCD".index(part) + 1000 * i + k) for k in range(n) for i, s in enumerate(settings)]
    with Pool(4) as pool:
        runs = list(pool.imap_unordered(one, tasks))
    R, out = random.Random(159), []
    base = [r["T_start"] for r in runs if r["setting"] == 0]
    for i, s in enumerate(settings):
        v = [r for r in runs if r["setting"] == i]
        T = sorted(r["T_start"] for r in v)
        bs = sorted(st.median(R.choices(T, k=n)) / st.median(R.choices(base, k=n)) for _ in range(4000))
        out.append(dict(s, n=n, median=st.median(T), min=T[0], max=T[-1], values=T, over_first=[st.median(T) / st.median(base), bs[200], bs[3799]], walks=st.median(r["walks"] for r in v),
                        steps=st.median(r["steps"] for r in v), passes=st.median(r["passes"] for r in v), bad=sum(r["bad"] for r in v), seconds=st.median(r["seconds"] for r in v),
                        curve=[st.median(c) for c in zip(*(r["curve"] for r in v))]))
        o = out[-1]
        print({k: v for k, v in s.items() if k != "budget"}, f"median {o['median']:,.0f} ({T[0]:,}-{T[-1]:,}) / first {o['over_first'][0]:.2f} ({o['over_first'][1]:.2f}-{o['over_first'][2]:.2f})",
              "walks", int(o["walks"]), "moves %.2g" % o["steps"], "passes", o["passes"], "bad", o["bad"], o["seconds"], "s", flush=True)
    json.dump(dict(part=part, settings=out, runs=sorted(runs, key=lambda r: (r["setting"], r["seed"]))), open(ROOT / f"results/159_selection_rules_{part}.json", "w"))

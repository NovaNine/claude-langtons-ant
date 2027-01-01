"""
Experiment 159: lazy colouring with different selection rules, at equal numbers of simulated moves.

eve-beta's README says that candidates with about the same number of unread cells are compared and those with the most moves kept. Is the grouping what matters,
or the key, or neither? ant/lazy.c has both exchangeable (rules: see there). Fixed before running:
  A  K = 10, 2e9 moves, width 100, every return to an unread cell a candidate (D = 0): all 7 rules, 8 seeds.
  B  K = 10, 2e9 moves: unread_t with width 10 / 30 / 300 / 1000, and with D = 300 / 1000; unread_own and unread_mean with D = 1000 (far fewer, so cheaper, keys). 8 seeds.
  C  K = 20, 6e9 moves, width 100, D = 0: all 7 rules, 4 seeds.
  D  K = 5 and 6, 2e9 moves, width 1000: unread_t, unread_random, random, 8 seeds, against the exact maxima.
  E, F  (added after A-D; A's and C's rows for detours_t and time_unread are INVALID as tests of the grouping: with D = 0 detours_t has unread_t's own groups, and both rules
     ran out of budget before the late groups, which ant/lazy.c then hard-wired as 1/40 and 1/150 of the budget per group; rerunning A or C now uses levels = 300 for them).
     E: K = 10, 2e9 moves, 8 seeds: detours_t with D = 1000 (levels 50, 100, 200) and D = 300 (levels 100, 300), time_unread (levels 200, 400).
     F: K = 20, 6e9 moves, 4 seeds: unread_t and detours_t (levels 100, 300) with D = 1000, time_unread (levels 250).
Main comparison: median T of unread_t against detours_t (grouping) and unread_random (key) in A, repeated in C.
Moves spent on keys count towards the budget. Seeds: 159_000_000 + 1000 * setting index + run.

    python3 experiments/159_selection_rules.py check | A | B | C | D | E | F | tail        (each writes results/159_selection_rules_<part>.json)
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
    "E": ([dict(K=10, rule="detours_t", width=100, D=d, levels=l, budget=2 * 10**9) for d, l in ((1000, 50), (1000, 100), (1000, 200), (300, 100), (300, 300))]
          + [dict(K=10, rule="time_unread", width=100, levels=l, budget=2 * 10**9) for l in (200, 400)], 8),
    "F": ([dict(K=20, rule="unread_t", width=100, D=1000, budget=6 * 10**9)] + [dict(K=20, rule="detours_t", width=100, D=1000, levels=l, budget=6 * 10**9) for l in (100, 300)]
          + [dict(K=20, rule="time_unread", width=100, levels=250, budget=6 * 10**9)], 4),
}


def one(a):
    i, setting, seed = a
    t = time.time()
    r = beam(seed=seed, **setting)
    black = to_start(setting["K"], r["column"], r["colours"])
    r.update(setting=i, seed=seed, black=black, T_start=busy_onset(black, 200_000_000)[0], seconds=round(time.time() - t, 1))
    del r["colours"]
    return r


def tail(a):
    """Re-run one archived setting and seed, and read when its best start's cells are first read (share of T, by share of the window still unread)."""
    setting, seed = a
    r = beam(seed=seed, **setting)
    T, tr, _ = path(setting["K"], r["column"], r["colours"])
    N = setting["K"] ** 2
    return dict(setting, seed=seed, T=T, cells_read=len(tr), last_reading=tr[-1], t_when_unread={q: tr[min(int(N * (1 - q / 100)), len(tr) - 1)] for q in (50, 20, 10, 5)},
                moves_in_gaps_ge_1000=sum(b - a for a, b in zip(tr, tr[1:] + [T]) if b - a >= 1000))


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
    if part == "tail":                                            # best run of unread_t and of random in A and C
        tasks = []
        for p in "AC":
            runs = json.load(open(ROOT / f"results/159_selection_rules_{p}.json"))["runs"]
            for i in (0, 6):
                b = max((r for r in runs if r["setting"] == i), key=lambda r: r["T_start"])
                tasks.append((PARTS[p][0][i], b["seed"]))
        with Pool(4) as pool:
            out = pool.map(tail, tasks, chunksize=1)
        for o in out:
            print(o)
        json.dump(out, open(ROOT / "results/159_selection_rules_tail.json", "w"), indent=1)
        sys.exit()
    settings, n = PARTS[part]
    path(3, 0, [[0] * 3] * 3); busy_onset([])
    tasks = [(i, s, 159_000_000 + 100_000 * "ABCDEF".index(part) + 1000 * i + k) for k in range(n) for i, s in enumerate(settings)]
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

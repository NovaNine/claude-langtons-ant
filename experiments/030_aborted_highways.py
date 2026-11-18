"""
Experiment 030: does the ant start highways that crash into debris before onset?
(Phase 2, mechanism; follow-up to experiment 029.)

Experiment 029 found that in every case (64 records, 32 random patterns, the
empty grid) the final highway steps on previously visited cells only during its
first ~2 periods: a highway that survives runs on untouched ground. A highway
can only be broken by debris in its path (on all-white ground it is periodic
forever), so any highway-like stretch that starts and then breaks before onset T
is an attempt that crashed. Here ant.sim.periodic_runs finds every maximal run of
>= 3 periods of 104-periodic turning in the first T + 2000 steps for the same
cases as 029 (3000-gen job bests at K = 10, 40, 100, 200, 16 each; 8 random 50%
patterns per K from random.Random(29); empty grid), and reports per case:

  - number of aborted runs (>= 3, >= 5, >= 10 periods), the longest one,
    the total steps they cover, and their timing (t / T);
  - depth beyond the window edge where each run broke (negative = inside);
  - the final open run (should start ~T).

    python3 experiments/030_aborted_highways.py
Writes results/030_aborted_highways.json. Deterministic.
"""
import json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, periodic_runs, HIGHWAY_PERIOD as P
from compute.crossover import unpack

KS = (10, 40, 100, 200)
ARCHIVES = ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json",
            "023_worker_batches_019_021.json", "025_worker_batch_021_and_ceiling.json",
            "026_worker_batches_021_023_025.json")
SIZE, EXTRA = 8192, 2000


def analyse(args):
    label, K, pat, T = args
    if T is None:
        T = run_fast(pat, max_steps=20_000_000, size=SIZE).highway_onset
    r = periodic_runs(pat, T + EXTRA, K, min_periods=3, size=SIZE)
    runs = r["runs"]
    per = [(m + P) / P for (_, m, _) in runs]  # periods of repeated motion
    return dict(label=label, K=K, onset=T, open_run=r["open_run"],
                n_aborted_3=len(runs), n_aborted_5=sum(p >= 6 for p in per), n_aborted_10=sum(p >= 11 for p in per),
                longest_periods=round(max(per), 2) if per else 0,
                steps_in_aborted=sum(m + P for (_, m, _) in runs),
                t_over_T=[round(t0 / T, 4) for (t0, _, _) in runs],
                break_depths=[dd for (_, _, dd) in runs],
                runs=runs)


def main():
    arch = {}
    for name in ARCHIVES:
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            arch[e["job_id"]] = e
    tasks = []
    for K in KS:
        g = sorted((e for e in arch.values() if e["params"]["K"] == K and e["params"]["gens"] == 3000
                    and e["job_id"].startswith(("cw17-", "cw18-", "cw19-", "cw21-"))), key=lambda e: e["job_id"])[:16]
        tasks += [(f"record:{e['job_id']}", K, unpack(e["best_pattern_hex"], K), e["best"]) for e in g]
    rng = random.Random(29)  # same controls as experiment 029
    for K in KS:
        lo = -(K // 2)
        for i in range(8):
            pat = frozenset((x, y) for y in range(lo, lo + K) for x in range(lo, lo + K) if rng.random() < 0.5)
            tasks.append((f"random:K{K}:{i}", K, pat, None))
    tasks.append(("empty", 10, frozenset(), None))
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -(t[3] or 0)), chunksize=1)
    summary = {}
    for kind in ("record", "random", "empty"):
        for K in KS:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            if not g:
                continue
            deps = [dd for o in g for dd in o["break_depths"]]
            ts = [t for o in g for t in o["t_over_T"]]
            s = dict(n=len(g), median_onset=st.median(o["onset"] for o in g),
                     median_n_aborted_3=st.median(o["n_aborted_3"] for o in g),
                     median_n_aborted_5=st.median(o["n_aborted_5"] for o in g),
                     median_n_aborted_10=st.median(o["n_aborted_10"] for o in g),
                     max_longest_periods=max(o["longest_periods"] for o in g),
                     median_steps_in_aborted=st.median(o["steps_in_aborted"] for o in g),
                     median_aborted_per_100k_steps=round(st.median(1e5 * o["n_aborted_3"] / o["onset"] for o in g), 2),
                     all_breaks=len(deps), breaks_inside=sum(dd < 0 for dd in deps),
                     break_depth_quartiles=[sorted(deps)[len(deps) * q // 4] for q in (1, 2, 3)] if deps else None,
                     abort_time_share_by_half=[sum(t < 0.5 for t in ts), sum(t >= 0.5 for t in ts)],
                     open_run_start_minus_T=sorted(o["open_run"][0] - o["onset"] for o in g if o["open_run"]))
            summary[f"{kind}_K{K}"] = s
            print(kind, K, s)
    json.dump(dict(note="periodic_runs: maximal runs of turn[t]==turn[t-104] lasting >= 3*104 matched steps in the "
                        "first T+2000 steps; runs = (t_start, matched_steps, depth_at_break).",
                   summary=summary, cases=out), open(ROOT / "results/030_aborted_highways.json", "w"), indent=1)


if __name__ == "__main__":
    main()

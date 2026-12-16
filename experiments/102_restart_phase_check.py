"""
Experiment 102: how often does a snapshot restart of a record's own orbit report a
"highway" before the record's true onset? (Tooling check, prompted by 101.)

`run_fast` tests for a highway only when t % CHECK_EVERY == 0 (2000), requiring the last
WINDOW = 2080 moves to be 104-periodic, and then dates the onset back to the start of the
periodic run. So a young periodic run that lasts ~2.2k-4.2k moves and then breaks is
"detected" or not depending on the phase of the check grid. Restarting from a snapshot at
time t (`state_snapshots` + `run_fast`) shifts that phase by t mod 2000, so the restart
can stop at a young highway that the full run stepped over. 101 found flipped orbits whose
lifetime ended before the flip was even reached (life < tau), up to 1.28M moves early.

Here: for every record case of 101 (K = 200 std + mu 200, K = 20 std) and each of 101's NT = 40
times t_i = i T / 40, run the UNFLIPPED snapshot to its onset (run_fast, grid 4096, cap 8M)
and compare with T - t_i (an exact continuation must give T - t_i or, rarely, a periodic
run that the full run also contained but checked later; any value < T - t_i is an early stop).

Part B: the same question for whole orbits, phase-free. `ant.sim.periodic_runs` lists every
maximal 104-periodic stretch of >= MINP periods of matched steps before the onset; a stretch with
>= WINDOW - P = 1976 matched steps (>= 2080 periodic moves) can be caught by run_fast at SOME check
phase (always if >= 4184). Cases: 068's standard records (8 per K, K = 10-200), the 8 mu-200 K = 200
records, and 068's random patterns (4 per K) as the baseline rate per million moves.

    python3 experiments/102_restart_phase_check.py
Writes results/102_restart_phase_check.json. Deterministic (no randomness).
"""
import importlib.util, json, pathlib, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import periodic_runs, run_fast, state_snapshots

_spec = importlib.util.spec_from_file_location("e101", ROOT / "experiments/101_flip_distance_scan.py")
e101 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e101)
OUT = ROOT / "results/102_restart_phase_check.json"


def check(args):
    label, K, pat, best = args
    T = best
    ts = [i * T // e101.NT for i in range(e101.NT)]
    snaps = state_snapshots(pat, ts, size=e101.SNAP_SIZE)
    rows = []
    for i, t in enumerate(ts):
        r = run_fast(snaps[t][3], e101.CAP, size=e101.SIZE)
        rows.append([i, t, T - t, r.highway_onset])
    return dict(label=label, K=K, T=T, rows=rows)


MINP = 15
CATCH = 2080 - 104   # matched steps for a stretch run_fast can catch at some phase
ALWAYS = 4184 - 104  # ... at every phase


def whole(args):
    label, K, pat, T = args
    T = run_fast(pat, e101.CAP, size=e101.SNAP_SIZE).highway_onset if T is None else T
    r = periodic_runs(pat, T, K, min_periods=MINP)
    runs = [list(x) for x in r["runs"] if x[0] < T - 104]
    return dict(label=label, K=K, T=T, runs=runs, catchable=[x for x in runs if x[1] >= CATCH],
                always=[x for x in runs if x[1] >= ALWAYS])


def part_b():
    cs = [(f"std:{c[0]}", c[1], c[2], c[3]) for c in e101.e068.cases() if c[0].startswith("record")]
    cs += [c for c in e101.build_cases() if c[0].startswith("mu200")]
    cs += [c[:4] for c in e101.e068.cases() if c[0].startswith("random")]
    cs.sort(key=lambda c: -(c[3] or 0))
    with Pool(4) as pool:
        res = list(pool.imap_unordered(whole, cs, chunksize=1))
    res.sort(key=lambda r: (r["K"], r["label"]))
    summ = {}
    for r in res:
        g = r["label"].split(":")[0] + (":K200" if r["label"].startswith("mu200") else "")
        s = summ.setdefault(g, dict(cases=0, moves=0, runs15=0, catchable=0, always=0, cases_catchable=0, longest=0))
        s["cases"] += 1
        s["moves"] += r["T"]
        s["runs15"] += len(r["runs"])
        s["catchable"] += len(r["catchable"])
        s["always"] += len(r["always"])
        s["cases_catchable"] += bool(r["catchable"])
        s["longest"] = max([s["longest"]] + [x[1] for x in r["runs"]])
        if r["catchable"]:
            print(r["label"], r["T"], "catchable stretches (start, matched, depth):", r["catchable"])
    for g, s in summ.items():
        s["runs15_per_M"] = s["runs15"] / s["moves"] * 1e6
        s["catchable_per_M"] = s["catchable"] / s["moves"] * 1e6
    print(json.dumps(summ))
    return dict(MINP=MINP, CATCH=CATCH, ALWAYS=ALWAYS, summary=summ, cases=res)


def main():
    cs = [c for c in e101.build_cases() if not c[0].startswith("random")]
    cs.sort(key=lambda c: -c[3])
    with Pool(4) as pool:
        res = list(pool.imap_unordered(check, cs, chunksize=1))
    res.sort(key=lambda r: r["label"])
    summ = {}
    for r in res:
        early = [row for row in r["rows"] if row[3] is not None and row[3] < row[2]]
        g = e101.group(r["label"], r["K"])
        s = summ.setdefault(g, dict(cases=0, times=0, early=0, cases_with_early=0))
        s["cases"] += 1
        s["times"] += len(r["rows"])
        s["early"] += len(early)
        s["cases_with_early"] += bool(early)
        r["early"] = early
        if early:
            print(r["label"], "early stops:", [(i, rem, on) for i, _, rem, on in early])
    print(json.dumps(summ))
    json.dump(dict(summary=summ, cases=res, part_b=part_b()), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

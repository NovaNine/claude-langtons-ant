"""
Experiment 039: transplant test of the "barren ant" picture (Phase 2, mechanism;
Entry 035's next step, part 1).

Entry 035: at clean, open-corridor moments records put the ant at the mouth of an
open diagonal about as often as random patterns do, yet nucleate ~10x less often
per such step. Is the missing ingredient *local* (the debris under and behind the
ant) or in the surroundings further out?

Transplant: at sample times t, copy the black cells within Euclidean radius r of
the ant (r = 8, 16, 32, 64), rotated so the ant's heading is "up"
(ant.sim.local_snapshots / rotate_to_up; rotations preserve the rule), onto an
otherwise empty grid and run it. Compare, per case kind and K:

  - in place: does a >= 3-period 104-periodic run (a nucleation, 030's detector;
    aborted or final) start within H steps after t? (from results/030)
  - transplanted: the same question with ant.sim.periodic_runs on the transplant
    for H + 4P + 1 steps; plus the transplant's eventual highway onset (run_fast,
    up to 2M steps) and whether it is <= H.

If records' transplanted neighbourhoods stay barren where random ones nucleate,
the delay is carried by the local configuration (radius r); if both nucleate
alike, it lives beyond r.

Same 97 cases as 029-037 (16 3000-gen job bests at K = 10, 40, 100, 200; 8 random
50% patterns per K, random.Random(29); the empty grid). Per case, N = 400 sample
times drawn uniformly from [1, t_final) with random.Random("039:" + label) (t_final =
first step of the final highway, from 030). Each sample is labelled with 037's
measures (ant.sim.diagonal_corridors, M0 = 10, h = 8, cap 256, box 16):
clean = cleanest box-16 quadrant >= 75% pristine; open = some h=8 diagonal pristine
to 256. Identity check: for 3 samples per case the full grid (radius None) is
transplanted and must reproduce run_fast onset T - t exactly and 030's in-place
nucleations.

    python3 experiments/039_transplant.py
Writes results/039_transplant.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import diagonal_corridors, local_snapshots, periodic_runs, run_fast, HIGHWAY_PERIOD as P

_spec = importlib.util.spec_from_file_location("e032", ROOT / "experiments/032_nucleation_environment.py")
e032 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e032)

KS = e032.KS
N = 400
RADII = (8, 16, 32, 64)
HS = (500, 1000, 2000)
HMAX = max(HS)
NSTEPS = HMAX + 4 * P + 1          # long enough to see a run that starts at HMAX
ONSET_CAP = 2_000_000
CLEAN = int(0.75 * 16 * 16)
CAP, M0 = 256, 10
N_IDENTITY = 3
OUT = ROOT / "results/039_transplant.json"


def nuc_starts(runs, open_run):
    s = [r[0] for r in runs]
    if open_run:
        s.append(open_run[0])
    return sorted(s)


def first_nuc(cells, depthK, size=2048):
    """First start (relative to transplant time) of a >= 3-period run, or None."""
    r = periodic_runs(cells, NSTEPS, depthK, size=size)
    s = nuc_starts(r["runs"], r["open_run"])
    return s[0] if s else None


def analyse(args):
    label, K, pat, T, starts = args
    t_final = starts[-1]
    rng = random.Random("039:" + label)
    times = sorted(rng.sample(range(1, t_final), min(N, t_final - 1)))
    env = diagonal_corridors(pat, times, half_widths=(8,), m0=M0, cap=CAP, box=16)
    snaps = local_snapshots(pat, times, max(RADII))
    samples = []
    for t in times:
        x, y, best, cor = env[t]
        sx, sy, d, cells = snaps[t]
        assert (sx, sy) == (x, y)
        later = [s - t for s in starts if t < s <= t + HMAX]
        rec = dict(t=t, clean=best >= CLEAN, open=any(c[0] >= CAP for c in cor), d=d,
                   inplace_first=later[0] if later else None, tr={})
        for r in RADII:
            sub = [c for c in cells if c[0] * c[0] + c[1] * c[1] <= r * r]
            fn = first_nuc(sub, K)
            res = run_fast(sub, ONSET_CAP)
            rec["tr"][r] = dict(n_black=len(sub), first=fn, onset=res.highway_onset, left=res.left_grid)
        samples.append(rec)
    # identity check: transplant of the full grid reproduces the original run
    ident = []
    full = local_snapshots(pat, times[:: max(1, len(times) // N_IDENTITY)][:N_IDENTITY], None)
    for t, (_, _, _, cells) in sorted(full.items()):
        on = run_fast(cells, T - t + 10 ** 5, size=8192).highway_onset
        fn = first_nuc(cells, K, size=8192)
        later = [s - t for s in starts if t < s <= t + HMAX]
        ident.append(dict(t=t, onset=on, expected=T - t, first=fn, expected_first=later[0] if later else None,
                          ok=on == T - t and fn == (later[0] if later else None)))
    return dict(label=label, K=K, onset=T, samples=samples, identity=ident)


def rate(v, H):
    return round(sum(x is not None and x <= H for x in v) / len(v), 4) if v else None


def pool(g):
    out = {}
    for stratum, keep in (("all", lambda s: True), ("clean_open", lambda s: s["clean"] and s["open"]),
                          ("not_clean", lambda s: not s["clean"])):
        S = [s for c in g for s in c["samples"] if keep(s)]
        d = dict(n=len(S))
        if not S:
            out[stratum] = d
            continue
        for H in HS:
            d[f"inplace_H{H}"] = rate([s["inplace_first"] for s in S], H)
        for r in RADII:
            T_ = [s["tr"][r] for s in S]
            e = dict(mean_black=round(st.mean(x["n_black"] for x in T_), 1))
            for H in HS:
                e[f"nuc_H{H}"] = rate([x["first"] for x in T_], H)
            e[f"final_onset_le_{HMAX}"] = rate([x["onset"] for x in T_], HMAX)
            ons = sorted(x["onset"] if x["onset"] is not None else 10 ** 9 for x in T_)
            e["onset_q25_50_75"] = [ons[len(ons) // 4], ons[len(ons) // 2], ons[3 * len(ons) // 4]]
            e["unresolved_or_left"] = sum(x["onset"] is None for x in T_)
            d[f"r{r}"] = e
        out[stratum] = d
    return out


def main():
    r030 = {c["label"]: c for c in json.load(open(ROOT / "results/030_aborted_highways.json"))["cases"]}
    tasks = []
    for label, K, pat in e032.cases():
        c = r030[label]
        tasks.append((label, K, pat, c["onset"], nuc_starts(c["runs"], c["open_run"])))
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -t[3]), chunksize=1)
    bad = [(o["label"], i) for o in out for i in o["identity"] if not i["ok"]]
    print("identity checks:", sum(len(o["identity"]) for o in out), "failures:", bad)
    pooled = {}
    for kind in ("record", "random", "empty"):
        for K in KS:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            if g:
                pooled[f"{kind}_K{K}"] = pool(g)
                print(kind, K, json.dumps(pooled[f"{kind}_K{K}"]))
    json.dump(dict(params=dict(N=N, RADII=RADII, HS=HS, NSTEPS=NSTEPS, ONSET_CAP=ONSET_CAP, CLEAN=CLEAN, CAP=CAP, M0=M0),
                   identity_failures=bad, pooled=pooled,
                   cases=[dict(label=o["label"], K=o["K"], onset=o["onset"], identity=o["identity"],
                               samples=o["samples"]) for o in out]),
              open(OUT, "w"))


if __name__ == "__main__":
    main()

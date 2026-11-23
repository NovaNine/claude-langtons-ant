"""
Experiment 043: is a record's long delay stored in the *arrangement* of the outer
debris, or only in its presence? (Phase 2, mechanism; follow-up of 042.)

042: a record's transplant recovers its remaining delay only when it keeps nearly
all black cells (K=200: r = 192 keeps 88% of them and recovers a median 15%).
Here the disc of radius r_in around the ant is kept exactly and the outer debris
(everything beyond r_in) is either

  - "shuffle": redrawn uniformly inside width-4 shells of distance from the ant,
    count per shell kept (040's control, extended to the whole cloud), or
  - "rot90" / "rot180" / "rot270": rotated rigidly about the ant by a quarter turn
    multiple (lattice-exact; internal arrangement and radial profile kept, only its
    alignment with the inner disc changes),

and the transplant is run to its highway onset (run_fast, cap 8M, grid 8192).
recovered = onset / (T - t), as in 042. Baselines from 042: the disc alone
(outer debris deleted) and the full grid (recovered = 1 exactly).

Cases: the 16 K=100 and 16 K=200 records and the 3.94M record (042's cases, the
random controls left out: they recover at r = 64-128 already). Sample times: the
first 20 of 042's 40 per case. r_in = 96 and 128 at K=100, 128 and 192 at K=200.
Shuffle rng: random.Random(f"043:{label}:{t}:{r_in}").

    python3 experiments/043_rim_controls.py
Writes results/043_rim_controls.json. Deterministic.
"""
import json, math, pathlib, random, statistics as st, sys
from collections import defaultdict
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import local_snapshots, rotate_to_up, run_fast

import importlib.util
_spec = importlib.util.spec_from_file_location("e042", ROOT / "experiments/042_transplant_radius.py")
e042 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e042)

CAP, SIZE = e042.CAP, e042.SIZE
SHELL = 4
RMAX = 400
N_T = 20
R_IN = {100: (96, 128), 200: (128, 192)}
MODES = ("shuffle", "rot90", "rot180", "rot270")
OUT = ROOT / "results/043_rim_controls.json"

_SHELLS = None


def shells():
    """Lattice points within RMAX, bucketed by shell index floor(rho / SHELL)."""
    global _SHELLS
    if _SHELLS is None:
        b = defaultdict(list)
        for y in range(-RMAX, RMAX + 1):
            for x in range(-RMAX, RMAX + 1):
                rho = math.hypot(x, y)
                if rho <= RMAX:
                    b[int(rho // SHELL)].append((x, y))
        _SHELLS = b
    return _SHELLS


def split(cells, r_in):
    r2 = r_in * r_in
    inner = [c for c in cells if c[0] * c[0] + c[1] * c[1] <= r2]
    outer = [c for c in cells if c[0] * c[0] + c[1] * c[1] > r2]
    return inner, outer


def shuffled(cells, r_in, rng):
    inner, outer = split(cells, r_in)
    sh = shells()
    cnt = defaultdict(int)
    for x, y in outer:
        cnt[int(math.hypot(x, y) // SHELL)] += 1
    out = list(inner)
    r2 = r_in * r_in
    for k, n in sorted(cnt.items()):
        pts = [p for p in sh[k] if p[0] * p[0] + p[1] * p[1] > r2]  # shell k may straddle r_in
        out += rng.sample(pts, min(n, len(pts)))
    return out


def rotated(cells, r_in, q):
    inner, outer = split(cells, r_in)
    return inner + rotate_to_up(outer, q)


def analyse(args):
    label, K, pat, T, times = args
    snaps = local_snapshots(pat, times, None, size=SIZE)
    res = []
    for t in times:
        cells = snaps[t][3]
        rec = dict(t=t, remaining=T - t)
        for r_in in R_IN[K]:
            rng = random.Random(f"043:{label}:{t}:{r_in}")
            for mode in MODES:
                c = shuffled(cells, r_in, rng) if mode == "shuffle" else rotated(cells, r_in, int(mode[3:]) // 90)
                o = run_fast(c, CAP, size=SIZE)
                rec[f"{mode}_{r_in}"] = dict(onset=o.highway_onset, left=o.left_grid)
        res.append(rec)
    return dict(label=label, K=K, onset=T, samples=res)


def main():
    prev = {c["label"]: c for c in json.load(open(ROOT / "results/042_transplant_radius.json"))["cases"]}
    tasks = []
    for label, K, pat in e042.cases():
        if label.startswith("random"):
            continue
        c = prev[label]
        tasks.append((label, K, pat, c["onset"], [s["t"] for s in c["samples"][:N_T]]))
    shells()
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -t[3]), chunksize=1)
    groups = {}
    for name, keep in (("record_K100", lambda o: o["label"].startswith("record") and o["K"] == 100),
                       ("record_K200", lambda o: o["label"].startswith("record") and o["K"] == 200),
                       ("top_3.94M", lambda o: o["label"].startswith("top:"))):
        g = [o for o in out if keep(o)]
        K = g[0]["K"]
        base = {(o["label"], s["t"]): s for o in g for s in prev[o["label"]]["samples"]}
        d = dict(n_cases=len(g), n_samples=sum(len(o["samples"]) for o in g))
        for r_in in R_IN[K]:
            S = [(o, s) for o in g for s in o["samples"]]
            disc = [(base[(o["label"], s["t"])]["tr"][f"r{r_in}"]["onset"] or CAP) / s["remaining"] for o, s in S]
            e = dict(disc_only=[round(e042.q(disc, p), 3) for p in (0.25, 0.5, 0.75)])
            for mode in MODES:
                rec = [(s[f"{mode}_{r_in}"]["onset"] or CAP) / s["remaining"] for o, s in S]
                e[mode] = dict(recovered_q25_50_75=[round(e042.q(rec, p), 3) for p in (0.25, 0.5, 0.75)],
                               share_ge_0_5=round(sum(x >= 0.5 for x in rec) / len(rec), 3),
                               onset_median=st.median(s[f"{mode}_{r_in}"]["onset"] or CAP for o, s in S),
                               unresolved_or_left=sum(s[f"{mode}_{r_in}"]["onset"] is None for o, s in S))
            d[f"r_in{r_in}"] = e
        groups[name] = d
        print(name, json.dumps(d))
    json.dump(dict(params=dict(SHELL=SHELL, N_T=N_T, R_IN=R_IN, MODES=MODES, CAP=CAP, SIZE=SIZE),
                   groups=groups, cases=out), open(OUT, "w"))


if __name__ == "__main__":
    main()

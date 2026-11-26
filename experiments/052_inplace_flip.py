"""
Experiment 052: does one flipped cell in place destroy a record's whole remaining
delay? (Phase 2, mechanism; follow-up to 051.)

051: flipping only the ant's own cell in a transplanted r = 64 disc lifts records'
short-term nucleation rate to the generic level. Here the perturbation is made on
the *whole* grid in place (no truncation), and the outcome is the eventual highway:
recovered = onset_after_flip / (T - t), as in 042.

Cases: 042's cases (16 K=100 + 16 K=200 3000-gen records, 8 + 8 random 50% patterns at
those K, the 3.94M record). 20 sample times per case: every second one of 042's 40 sorted times
(random.Random("042:" + label)). Perturbations at each sample: flip the ant's own
cell (`ant`); flip one cell at distance rho in [3, 6) chosen uniformly among all cells
(visited or not) (`r3_6`); and the same at rho in [20, 30) (`r20_30`);
random.Random(f"052:{label}:{t}:{cond}"). Run with run_fast, cap 8M, grid 8192.

    python3 experiments/052_inplace_flip.py
Writes results/052_inplace_flip.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import local_snapshots, run_fast

_spec = importlib.util.spec_from_file_location("e042", ROOT / "experiments/042_transplant_radius.py")
e042 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e042)

N = 20
CAP = 8_000_000
SIZE = 8192
BANDS = {"ant": (0, 1), "r3_6": (3, 6), "r20_30": (20, 30)}
OUT = ROOT / "results/052_inplace_flip.json"


def analyse(args):
    label, K, pat = args
    T = run_fast(pat, CAP, size=SIZE).highway_onset
    rng = random.Random("042:" + label)
    times = sorted(rng.sample(range(1, T), 40))[::2]
    snaps = local_snapshots(pat, times, None, size=SIZE)
    samples = []
    for t in times:
        _, _, _, cells = snaps[t]
        S = set(cells)
        rec = dict(t=t, remaining=T - t, tr={})
        ident = run_fast(cells, CAP, size=SIZE).highway_onset
        rec["identity_ok"] = ident == T - t
        for cond, (lo, hi) in BANDS.items():
            r = random.Random(f"052:{label}:{t}:{cond}")
            cand = [(x, y) for x in range(-hi, hi + 1) for y in range(-hi, hi + 1) if lo * lo <= x * x + y * y < hi * hi]
            c = r.choice(cand)
            new = [b for b in cells if b != c] if c in S else cells + [c]
            res = run_fast(new, CAP, size=SIZE)
            rec["tr"][cond] = dict(cell=c, onset=res.highway_onset, left=res.left_grid)
        samples.append(rec)
    return dict(label=label, K=K, T=T, samples=samples)


def summ(g):
    S = [s for c in g for s in c["samples"]]
    d = dict(n=len(S), identity_ok=sum(s["identity_ok"] for s in S))
    for cond in BANDS:
        rec = sorted((s["tr"][cond]["onset"] if s["tr"][cond]["onset"] is not None else CAP) / s["remaining"] for s in S)
        on = sorted(s["tr"][cond]["onset"] if s["tr"][cond]["onset"] is not None else CAP for s in S)
        d[cond] = dict(recovered_q25_50_75=[round(rec[len(rec) // 4], 4), round(rec[len(rec) // 2], 4),
                                            round(rec[3 * len(rec) // 4], 4)],
                       share_recovered_ge_0_5=round(sum(x >= 0.5 for x in rec) / len(rec), 4),
                       onset_median=on[len(on) // 2],
                       unresolved_or_left=sum(s["tr"][cond]["onset"] is None or s["tr"][cond]["left"] for s in S))
    d["remaining_median"] = st.median(s["remaining"] for s in S)
    return d


def main():
    cs = e042.cases()
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    summary = {}
    for name, keep in (("record_K100", lambda o: o["label"].startswith("record") and o["K"] == 100),
                       ("record_K200", lambda o: o["label"].startswith("record") and o["K"] == 200),
                       ("top_3.94M", lambda o: o["label"].startswith("top")),
                       ("random_K100", lambda o: o["label"].startswith("random") and o["K"] == 100),
                       ("random_K200", lambda o: o["label"].startswith("random") and o["K"] == 200)):
        g = [o for o in out if keep(o)]
        summary[name] = summ(g)
        print(name, json.dumps(summary[name]))
    json.dump(dict(params=dict(N=N, CAP=CAP, SIZE=SIZE, BANDS=BANDS), summary=summary, cases=out), open(OUT, "w"))


if __name__ == "__main__":
    main()

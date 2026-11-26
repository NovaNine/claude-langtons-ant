"""
Experiment 051: how fine-tuned is a record's barren debris? Single-cell flips
(Phase 2, mechanism).

047/049/050: iid recolouring, block permutation at any scale 2-16, and even a rigid
one-cell shift of the colour field relative to the visited mask all raise records'
short-term nucleation rate from ~0.01-0.02 to the same "generic debris" rate
(~0.07-0.13). Is the barrenness so fragile that flipping ONE visited cell destroys it?

At 047's clean-open samples (same 97 cases), the r = 64 disc is transplanted exactly
(rotated frame, ant facing up at the origin) except that one visited cell, drawn
uniformly among visited cells at Euclidean distance rho in a band, has its colour
flipped. Bands (rho): [1,3), [3,6), [6,12), [12,24), [24,40), [40,64]; plus `ant`:
flip the ant's own cell (rho = 0). Samples without a visited cell in a band are
skipped for that band (n reported). random.Random(f"051:{label}:{t}:{cond}").
Each flipped transplant also records whether the ant ever stands on the flipped
cell within 2000 steps (`touched`).

Outcome as in 039/047 (>= 3-period 104-periodic run within 500/1000/2000 steps; 030's
detector); `exact` read from 047.

    python3 experiments/051_single_flip.py
Writes results/051_single_flip.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import local_mask_snapshots, trajectory


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


e032 = _load("e032", "032_nucleation_environment.py")
e047 = _load("e047", "047_recolour_transplant.py")

KS = e032.KS
R = 64
BANDS = {"ant": (0, 1), "r1_3": (1, 3), "r3_6": (3, 6), "r6_12": (6, 12), "r12_24": (12, 24), "r24_40": (24, 40),
         "r40_64": (40, 64.01)}
CONDS = tuple(BANDS)
HS = e047.HS
OUT = ROOT / "results/051_single_flip.json"


def visits(cells, target, n):
    """Does the ant (from the origin, facing up) stand on `target` within n steps?"""
    if target == (0, 0):
        return True
    xs, ys = trajectory(cells, n, size=2048)
    return any(p == target for p in zip(xs, ys))


def analyse(args):
    label, K, pat, samples047 = args
    times = sorted(samples047)
    snaps = local_mask_snapshots(pat, times, R)
    out = []
    for t in times:
        _, _, d, black, mask = snaps[t]
        B = set(black)
        rec = dict(t=t, exact_first=samples047[t]["tr"]["exact"]["first"], tr={})
        for cond, (lo, hi) in BANDS.items():
            cand = sorted(c for c in mask if lo * lo <= c[0] * c[0] + c[1] * c[1] < hi * hi)
            if not cand:
                continue
            c = random.Random(f"051:{label}:{t}:{cond}").choice(cand)
            cells = [b for b in black if b != c] if c in B else black + [c]
            f = e047.first_nuc(cells, K)
            rec["tr"][cond] = dict(first=f, cell=c, touched=visits(cells, c, 2000))
        out.append(rec)
    return dict(label=label, K=K, samples=out)


def rate(v, H):
    return round(sum(x is not None and x <= H for x in v) / len(v), 4) if v else None


def pool(g):
    S = [s for c in g for s in c["samples"]]
    d = dict(n=len(S), exact={H: rate([s["exact_first"] for s in S], H) for H in HS})
    for cond in CONDS:
        T_ = [s["tr"][cond] for s in S if cond in s["tr"]]
        tt = [x for x in T_ if x["touched"]]
        d[cond] = dict(n=len(T_), nuc={H: rate([x["first"] for x in T_], H) for H in HS},
                       touched_share=round(len(tt) / len(T_), 4) if T_ else None,
                       nuc2000_touched=rate([x["first"] for x in tt], 2000),
                       nuc2000_untouched=rate([x["first"] for x in T_ if not x["touched"]], 2000))
    return d


def main():
    r047 = json.load(open(ROOT / "results/047_recolour_transplant.json"))["cases"]
    s47 = {c["label"]: {s["t"]: s for s in c["samples"] if s["clean"] and s["open"]} for c in r047}
    tasks = [(label, K, pat, s47[label]) for label, K, pat in e032.cases()]
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -len(t[3])), chunksize=1)
    pooled = {}
    for kind in ("record", "random", "empty"):
        for K in KS:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            if g:
                pooled[f"{kind}_K{K}"] = d = pool(g)
                print(kind, K, "n", d["n"], "exact", d["exact"][2000],
                      {c: (d[c]["nuc"][2000], d[c]["touched_share"], d[c]["nuc2000_touched"], d[c]["nuc2000_untouched"])
                       for c in CONDS})
    json.dump(dict(params=dict(R=R, BANDS=BANDS, HS=HS, samples="047 clean-open samples"), pooled=pooled, cases=out),
              open(OUT, "w"))


if __name__ == "__main__":
    main()

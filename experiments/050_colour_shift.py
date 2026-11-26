"""
Experiment 050: is the barren colour arrangement tied to the ant's frame and mask,
or just to its own internal coherence? Rigid colour shifts (Phase 2, mechanism).

Experiment 049: permuting b x b blocks of a record's r = 64 debris (b = 2..16, each
block's internal arrangement kept, block shapes matched) makes it exactly as fertile
as iid recolouring. Two readings: (i) the barren structure is longer-range than 16
cells, or (ii) it is local but needs to be *coherent across* block seams. A rigid
shift of the whole colour field introduces no seams at all: every colour correlation
of the debris, at every range, is kept; only the alignment between the colours and
the (unchanged) visited mask and ant position changes.

At 047's clean-open samples (same 97 cases), each visited cell c of the r = 64 disc
(rotated frame, ant facing up at the origin) takes the colour that visited cell c + v
had, for v = (s, 0) "across" and (0, s) "along" the heading, s = 1, 2, 4, 8, 16,
plus v = -(0, 4) (behind). Visited cells whose source c + v is not visited (or
outside the disc) are recoloured iid at the disc's black share among visited cells.
Never-visited cells keep their colour. `cover` = share of visited cells with a
visited source. Random draws: random.Random(f"050:{label}:{t}:{cond}").

Outcome as in 039/047/049 (>= 3-period 104-periodic run within 500/1000/2000 steps;
eventual onset, cap 2M). `exact` and `recol` are read from 047.

    python3 experiments/050_colour_shift.py
Writes results/050_colour_shift.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import local_mask_snapshots, run_fast


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


e032 = _load("e032", "032_nucleation_environment.py")
e047 = _load("e047", "047_recolour_transplant.py")

KS = e032.KS
R = 64
SHIFTS = {**{f"x{s}": (s, 0) for s in (1, 2, 4, 8, 16)}, **{f"y{s}": (0, s) for s in (1, 2, 4, 8, 16)}, "y-4": (0, -4)}
CONDS = tuple(SHIFTS)
HS = e047.HS
ONSET_CAP = 2_000_000
OUT = ROOT / "results/050_colour_shift.json"


def colour_shift(black, mask, v, rng):
    M = set(mask)
    B = set(black)
    out = [c for c in black if c not in M]
    nb = sum(c in B for c in M)
    p = nb / len(M)
    hit = 0
    for (x, y) in sorted(M):
        src = (x + v[0], y + v[1])
        if src in M:
            hit += 1
            if src in B:
                out.append((x, y))
        elif rng.random() < p:
            out.append((x, y))
    return out, hit / len(M)


def analyse(args):
    label, K, pat, samples047 = args
    times = sorted(samples047)
    snaps = local_mask_snapshots(pat, times, R)
    out = []
    for t in times:
        _, _, d, black, mask = snaps[t]
        s47 = samples047[t]
        rec = dict(t=t, exact_first=s47["tr"]["exact"]["first"], recol_first=s47["tr"]["recol"]["first"], tr={})
        for cond in CONDS:
            cells, cover = colour_shift(black, mask, SHIFTS[cond], random.Random(f"050:{label}:{t}:{cond}"))
            res = run_fast(cells, ONSET_CAP)
            rec["tr"][cond] = dict(first=e047.first_nuc(cells, K), onset=res.highway_onset, left=res.left_grid,
                                   cover=round(cover, 4))
        out.append(rec)
    return dict(label=label, K=K, samples=out)


def rate(v, H):
    return round(sum(x is not None and x <= H for x in v) / len(v), 4) if v else None


def pool(g):
    S = [s for c in g for s in c["samples"]]
    d = dict(n=len(S), exact={H: rate([s["exact_first"] for s in S], H) for H in HS},
             recol={H: rate([s["recol_first"] for s in S], H) for H in HS})
    for cond in CONDS:
        T_ = [s["tr"][cond] for s in S]
        ons = sorted(x["onset"] if x["onset"] is not None else 10 ** 9 for x in T_)
        d[cond] = dict(nuc={H: rate([x["first"] for x in T_], H) for H in HS},
                       cover_median=st.median(x["cover"] for x in T_), onset_median=ons[len(ons) // 2],
                       unresolved_or_left=sum(x["onset"] is None or x["left"] for x in T_))
    d["per_case"] = {c["label"]: dict(n=len(c["samples"]), exact=rate([s["exact_first"] for s in c["samples"]], 2000),
                                      recol=rate([s["recol_first"] for s in c["samples"]], 2000),
                                      **{cond: rate([s["tr"][cond]["first"] for s in c["samples"]], 2000) for cond in CONDS})
                     for c in g if c["samples"]}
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
                print(kind, K, "n", d["n"], "exact", d["exact"][2000], "recol", d["recol"][2000],
                      {c: (d[c]["nuc"][2000], d[c]["cover_median"]) for c in CONDS})
    json.dump(dict(params=dict(R=R, SHIFTS=SHIFTS, HS=HS, ONSET_CAP=ONSET_CAP, samples="047 clean-open samples"),
                   pooled=pooled, cases=out), open(OUT, "w"))


if __name__ == "__main__":
    main()

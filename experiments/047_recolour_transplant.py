"""
Experiment 047: shape or colour? Recolouring transplants (Phase 2, mechanism;
Entry 040's next step, part 1).

Entry 039: the radius-64 disc around the ant carries the short-term barrenness of
records completely (its transplant onto an empty grid nucleates as rarely as in
place). Entry 045: the visited/pristine geometry along rays (distance to the
outside, open sky, fresh ground) does not explain it. Left: the debris *mask*
(which cells within 64 are non-pristine) and the *colours* (which of those are
black). This experiment separates the two.

At 039's sample times (same 97 cases, same 400 times per case, random.Random("039:" +
label)), the disc of radius 64 around the ant is transplanted (rotated so the ant
faces up) onto an empty grid in four ways:

  exact      the real black cells (= 039's r = 64 transplant; consistency check)
  recol      visited mask kept exactly, colours of visited cells redrawn iid: each
             visited cell black with probability p = (#black visited cells in the
             disc) / (#visited cells in the disc); never-visited cells (untouched
             initial pattern) keep their colour
  recol_in16 inner disc rho <= 16 exact, visited cells in 16 < rho <= 64 recoloured
             iid at that annulus's own black share among visited cells
  recol_in32 the same with the inner 32 exact

Random draws: random.Random(f"047:{label}:{t}:{condition}"). Outcome as in 039: does
a >= 3-period 104-periodic run (aborted or final; 030's detector) start within
H = 500 / 1000 / 2000 steps, plus the transplant's eventual highway onset (cap 2M).
The in-place outcome and the clean / open labels are read from results/039.

If recoloured record discs become fertile (approach random patterns' rates), the
barrenness lives in the colour arrangement inside the debris; if they stay barren,
in the mask's shape.

Also, per sample, cheap texture statistics inside the visited mask (rotated frame, disc 64):
black share p; neighbour correlation c = P(both black) / p^2 over horizontally and
vertically adjacent mask pairs; and the pooled 2x2-block histogram over blocks lying
fully inside the mask (bit order: (0,0), (1,0), (0,1), (1,1)).

    python3 experiments/047_recolour_transplant.py
Writes results/047_recolour_transplant.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import local_mask_snapshots, periodic_runs, run_fast, HIGHWAY_PERIOD as P

_spec = importlib.util.spec_from_file_location("e032", ROOT / "experiments/032_nucleation_environment.py")
e032 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e032)

KS = e032.KS
N = 400
R = 64
HS = (500, 1000, 2000)
HMAX = max(HS)
NSTEPS = HMAX + 4 * P + 1
ONSET_CAP = 2_000_000
CONDS = ("exact", "recol", "recol_in16", "recol_in32")
OUT = ROOT / "results/047_recolour_transplant.json"


def nuc_starts(runs, open_run):
    s = [r[0] for r in runs]
    if open_run:
        s.append(open_run[0])
    return sorted(s)


def first_nuc(cells, K):
    r = periodic_runs(cells, NSTEPS, K, size=2048)
    s = nuc_starts(r["runs"], r["open_run"])
    return s[0] if s else None


def recolour(black, mask, r_in, rng):
    """Redraw the colours of visited cells (mask) with rho > r_in iid at the black share
    among those cells; keep everything else exactly (black cells with rho <= r_in and
    never-visited black cells). r_in = 0 recolours every visited cell, the ant's own
    cell at the origin included."""
    q = r_in * r_in
    outer = [c for c in mask if c[0] * c[0] + c[1] * c[1] > q] if r_in else list(mask)
    O = set(outer)
    keep = [c for c in black if c not in O]
    p = (len(black) - len(keep)) / len(outer) if outer else 0.0
    return keep + [c for c in outer if rng.random() < p]


def texture(black, mask):
    M = set(mask)
    B = set(c for c in black if c in M)
    p = len(B) / len(M)
    pairs = bb = 0
    for (x, y) in M:
        for nb in ((x + 1, y), (x, y + 1)):
            if nb in M:
                pairs += 1
                bb += (x, y) in B and nb in B
    hist = [0] * 16
    for (x, y) in M:
        if (x + 1, y) in M and (x, y + 1) in M and (x + 1, y + 1) in M:
            hist[((x, y) in B) | (((x + 1, y) in B) << 1) | (((x, y + 1) in B) << 2) | (((x + 1, y + 1) in B) << 3)] += 1
    return dict(n_mask=len(M), n_black=len(B), n_black_unvisited=len(black) - len(B), p=round(p, 4),
                corr=round((bb / pairs) / (p * p), 4) if pairs and p else None, hist=hist)


def analyse(args):
    label, K, pat, labels039 = args
    times = sorted(int(t) for t in labels039)
    snaps = local_mask_snapshots(pat, times, R)
    samples = []
    for t in times:
        _, _, d, black, mask = snaps[t]
        lab = labels039[t]
        rec = dict(t=t, clean=lab["clean"], open=lab["open"], inplace_first=lab["inplace_first"],
                   first039=lab["first64"], tex=texture(black, mask), tr={})
        for cond in CONDS:
            if cond == "exact":
                cells = black
            else:
                r_in = {"recol": 0, "recol_in16": 16, "recol_in32": 32}[cond]
                cells = recolour(black, mask, r_in, random.Random(f"047:{label}:{t}:{cond}"))
            res = run_fast(cells, ONSET_CAP)
            rec["tr"][cond] = dict(n_black=len(cells), first=first_nuc(cells, K), onset=res.highway_onset,
                                   left=res.left_grid)
        samples.append(rec)
    return dict(label=label, K=K, samples=samples)


def rate(v, H):
    return round(sum(x is not None and x <= H for x in v) / len(v), 4) if v else None


def pool(g):
    out = {}
    for stratum, keep in (("all", lambda s: True), ("clean_open", lambda s: s["clean"] and s["open"])):
        S = [s for c in g for s in c["samples"] if keep(s)]
        d = dict(n=len(S))
        if not S:
            out[stratum] = d
            continue
        d["inplace"] = {H: rate([s["inplace_first"] for s in S], H) for H in HS}
        for cond in CONDS:
            T_ = [s["tr"][cond] for s in S]
            ons = sorted(x["onset"] if x["onset"] is not None else 10 ** 9 for x in T_)
            d[cond] = dict(nuc={H: rate([x["first"] for x in T_], H) for H in HS},
                           onset_q25_50_75=[ons[len(ons) // 4], ons[len(ons) // 2], ons[3 * len(ons) // 4]],
                           unresolved_or_left=sum(x["onset"] is None or x["left"] for x in T_),
                           mean_black=round(st.mean(x["n_black"] for x in T_), 1))
        d["exact_matches_039"] = sum(s["tr"]["exact"]["first"] == s["first039"] for s in S) / len(S)
        hist = [sum(s["tex"]["hist"][k] for s in S) for k in range(16)]
        tot = sum(hist) or 1
        d["texture"] = dict(p_median=st.median(s["tex"]["p"] for s in S),
                            corr_median=st.median(s["tex"]["corr"] for s in S if s["tex"]["corr"] is not None),
                            n_mask_median=st.median(s["tex"]["n_mask"] for s in S),
                            hist2x2_share=[round(h / tot, 4) for h in hist])
        out[stratum] = d
    return out


def main():
    r039 = json.load(open(ROOT / "results/039_transplant.json"))["cases"]
    lab = {c["label"]: {s["t"]: dict(clean=s["clean"], open=s["open"], inplace_first=s["inplace_first"],
                                     first64=s["tr"]["64"]["first"]) for s in c["samples"]} for c in r039}
    onset = {c["label"]: c["onset"] for c in r039}
    tasks = [(label, K, pat, lab[label]) for label, K, pat in e032.cases()]
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -onset[t[0]]), chunksize=1)
    pooled = {}
    for kind in ("record", "random", "empty"):
        for K in KS:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            if g:
                pooled[f"{kind}_K{K}"] = pool(g)
                co = pooled[f"{kind}_K{K}"]["clean_open"]
                print(kind, K, "n", co["n"], "inplace", co["inplace"][2000],
                      {c: co[c]["nuc"][2000] for c in CONDS}, "match039", round(co["exact_matches_039"], 3),
                      "p", co["texture"]["p_median"], "corr", co["texture"]["corr_median"])
    for o in out:  # per-sample 2x2 histograms are only needed for the pooled shares; keep the file small
        for s in o["samples"]:
            del s["tex"]["hist"]
    json.dump(dict(params=dict(N=N, R=R, HS=HS, NSTEPS=NSTEPS, ONSET_CAP=ONSET_CAP, CONDS=CONDS),
                   pooled=pooled,
                   cases=[dict(label=o["label"], K=o["K"], samples=o["samples"]) for o in out]), open(OUT, "w"))


if __name__ == "__main__":
    main()

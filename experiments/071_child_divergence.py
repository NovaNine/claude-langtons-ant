"""
Experiment 071: when do a record's children leave the parent's orbit, and are they
fresh lottery draws from that point? (Phase 2, mechanism; Entry 052's next step (1).)

Entry 052 (068) found that records at small K survive a smaller "lottery score"
L = n_nat * p (~5 at K = 10-20, ~10 at K >= 60) and guessed that small windows give the
optimiser fewer *effectively independent* tickets. A child that differs from its parent
in a set D of window cells follows the parent's orbit exactly until the ant first stands
on a cell of D, at

    t_div = min over c in D of first_arrival_parent(c)      (never-visited cells: inf).

So the parent's first-arrival map over the window says, without simulation, how much
of the parent's orbit a child inherits. In particular, no child can diverge after the
parent's window *cover time* t_cover (last first-arrival of a visited window cell): from
then on the parent's orbit is out of the optimiser's reach.

Per case (068's cases: 8 standard records per K in 10..200, first 8 job ids; plus 068's
4 random 50% patterns per K as controls):
  * window_visits(pattern, K, T) -> first arrival of every window cell; the deciles of
    first_arrival / T over visited cells, t_cover / T, and the share of never-visited cells;
  * N_CH children = the record with n flipped window cells, n drawn from
    make_child's flip counts given >= 1 flip ([1, 1, 2, 3]), cells uniform over the window,
    random.Random(f"071:{label}"); each run with run_fast to its onset (cap CAP, grid
    SIZE). Per child: t_div, onset, remaining = onset - t_div;
  * q_obs = share of children with onset > T (strict improvement) and >= T;
    q_pred = mean over children of exp(-p * (T - t_div) / s_nat), the improvement chance
    if after t_div a child were a fresh geometric draw with the parent cloud's p per
    visit at the parent's visit rate (p, s_nat from results/068). A ratio q_obs / q_pred
    near 1 means children behave as independent fresh draws from t_div on.
  * median child remaining vs 068's generic remaining (gen_onset_median).
Bootstrap over cases random.Random(7101).

    python3 experiments/071_child_divergence.py
Writes results/071_child_divergence.json. Deterministic.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, window_visits

_spec = importlib.util.spec_from_file_location("e068", ROOT / "experiments/068_lottery_across_K.py")
e068 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e068)

N_CH = 300
CAP = 12_000_000
SIZE = 8192
FLIPS = [1, 1, 2, 3]
OUT = ROOT / "results/071_child_divergence.json"


def quant(v, qs=(0.1, 0.25, 0.5, 0.75, 0.9)):
    v = sorted(v)
    return [v[min(len(v) - 1, int(q * len(v)))] for q in qs]


def analyse(args):
    label, K, pat, best = args
    T = run_fast(pat, max_steps=CAP, size=SIZE).highway_onset
    wv = window_visits(pat, K, T, size=SIZE)
    lo = -(K // 2)
    n = K * K
    start = (0 - lo) * K + (0 - lo)
    fa = [(wv["first"][j] if wv["visited"][j] else None) for j in range(n)]
    fa[start] = 0
    vis = [t for t in fa if t is not None]
    rng = random.Random(f"071:{label}")
    S = set(pat)
    ch = []
    for _ in range(N_CH):
        k = rng.choice(FLIPS)
        D = set()
        while len(D) < k:
            D.add(rng.randrange(n))
        ts = [fa[j] for j in D if fa[j] is not None]
        tdiv = min(ts) if ts else None
        cells = set(S)
        for j in D:
            cells ^= {(j % K + lo, j // K + lo)}
        r = run_fast(cells, max_steps=CAP, size=SIZE)
        ch.append(dict(k=k, tdiv=tdiv, onset=r.highway_onset, left=r.left_grid))
    return dict(label=label, K=K, T=T, n_cells=n, n_visited=len(vis), t_cover=max(vis),
                fa_over_T_q=[x / T for x in quant(vis)], children=ch)


def case_stats(c, ref):
    T = c["T"]
    ch = [x for x in c["children"] if x["onset"] is not None]
    div = [x for x in ch if x["tdiv"] is not None]
    same = [x for x in ch if x["tdiv"] is None]
    out = dict(label=c["label"], K=c["K"], T=T, t_cover_over_T=c["t_cover"] / T,
               unvisited_share=1 - c["n_visited"] / c["n_cells"], fa_over_T_q=c["fa_over_T_q"],
               n_children=len(c["children"]), n_unresolved=len(c["children"]) - len(ch),
               n_never_diverge=len(same), never_diverge_identical=all(x["onset"] == T for x in same),
               tdiv_over_T_q=quant([x["tdiv"] / T for x in div]) if div else None,
               share_tdiv_gt_10k=sum(x["tdiv"] > 10_000 for x in div) / max(1, len(div)),
               share_tdiv_gt_100k=sum(x["tdiv"] > 100_000 for x in div) / max(1, len(div)),
               q_gt=sum(x["onset"] > T for x in div) / max(1, len(div)),
               q_ge=sum(x["onset"] >= T for x in div) / max(1, len(div)),
               child_over_T_median=st.median(x["onset"] / T for x in div) if div else None,
               remaining_median=st.median(x["onset"] - x["tdiv"] for x in div) if div else None)
    if ref:
        p, s = ref["p"], ref["s_nat"]
        out["q_pred"] = sum(math.exp(-p * (T - x["tdiv"]) / s) for x in div) / max(1, len(div))
        out["gen_remaining_median"] = ref["gen_onset_median"]
        out["p"], out["s_nat"], out["L"] = p, s, ref["L"]
    return out


def boot(vals, rng, f=st.median, n=1000):
    vals = [v for v in vals if v is not None and math.isfinite(v)]
    if not vals:
        return None
    bs = sorted(f([rng.choice(vals) for _ in vals]) for _ in range(n))
    return [round(f(vals), 4), round(bs[int(0.05 * n)], 4), round(bs[int(0.95 * n)], 4)]


def main():
    cs = [(lab, K, pat, best) for lab, K, pat, best, _ in e068.cases()]
    cs.sort(key=lambda c: -(c[3] or 0))
    with Pool(4) as pool:
        raw = pool.map(analyse, cs, chunksize=1)
    ref = {c["label"]: c for c in json.load(open(ROOT / "results/068_lottery_across_K.json"))["cases"]}
    stats = [case_stats(c, ref.get(c["label"])) for c in raw]
    rng = random.Random(7101)
    table = {}
    for grp in ("record", "random"):
        for K in e068.KS:
            g = [s for s in stats if s["label"].startswith(grp) and s["K"] == K]
            if not g:
                continue
            row = dict(n=len(g), T_median=st.median(s["T"] for s in g),
                       t_cover_over_T=boot([s["t_cover_over_T"] for s in g], rng),
                       fa_median_over_T=boot([s["fa_over_T_q"][2] for s in g], rng),
                       fa_q90_over_T=boot([s["fa_over_T_q"][4] for s in g], rng),
                       unvisited_share=boot([s["unvisited_share"] for s in g], rng),
                       tdiv_median_over_T=boot([s["tdiv_over_T_q"][2] for s in g if s["tdiv_over_T_q"]], rng),
                       share_tdiv_gt_100k=boot([s["share_tdiv_gt_100k"] for s in g], rng),
                       q_gt=boot([s["q_gt"] for s in g], rng, f=st.mean),
                       q_ge=boot([s["q_ge"] for s in g], rng, f=st.mean),
                       child_over_T=boot([s["child_over_T_median"] for s in g], rng),
                       remaining_median=boot([s["remaining_median"] for s in g], rng),
                       never_diverge_identical=all(s["never_diverge_identical"] for s in g),
                       unresolved=sum(s["n_unresolved"] for s in g))
            if grp == "record":
                row["q_pred"] = boot([s["q_pred"] for s in g], rng, f=st.mean)
                row["gen_remaining_median"] = boot([s["gen_remaining_median"] for s in g], rng)
                row["L_median"] = st.median(s["L"] for s in g)
            table[f"{grp}_K{K}"] = row
            print(f"{grp}_K{K}", json.dumps(row))
    json.dump(dict(params=dict(N_CH=N_CH, CAP=CAP, SIZE=SIZE, FLIPS=FLIPS, seeds="Random('071:'+label), bootstrap Random(7101)"),
                   table=table, cases=stats, raw=raw), open(OUT, "w"))


if __name__ == "__main__":
    main()

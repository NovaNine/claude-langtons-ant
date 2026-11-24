"""
Experiment 045: is a record's delay the time for its ant to reach the *outside* of
its debris cloud? (Phase 2, mechanism; Entry 038's next step (1), with Entry 036's
"surrounded pocket" angular test (1a) folded in.)

Entry 038 (042/043): a record's long delay needs its whole debris cloud in place, and
any cut or rotation of the outer debris lets the ant find a highway within ~20-130k
steps. Hypothesis: a highway starts only where the ant is close to the outside of the
cloud with open ground ahead, and records rarely bring the ant there.

Measure: at experiment 039's 400 sample times per case (same 97 cases: 16 3000-gen
records at K = 10/40/100/200, 8 random 50% patterns per K, the empty grid), cast 72
rays from the ant (`ant.sim.ray_profile`, rmax 400) and record for each ray the
distance L of the farthest non-pristine (ever visited or black) cell on it. Derived:

    D    = min L        distance to the outside of the cloud along the best ray
    S16  = share of rays with L <= 16   open sky beyond 16 cells
    S64  = share of rays with L <= 64

and join with 039's per-sample in-place outcome: does a >= 3-period 104-periodic run
(aborted or final) start within 2000 steps (`inplace_first`), and 039's clean / open
labels. Questions: (a) how far from the outside are records' ants, against random
patterns'; (b) does D (or S16) predict nucleation within 2000 steps, in both kinds;
(c) standardisation: if records had random patterns' nucleation rate at each D bin,
what rate would their D distribution give, against what they actually show?
(d) Added after (a)-(c) came out negative: is the ant being kept off fresh ground?
`ant.sim.visited_counts` gives Fp = fresh cells claimed in the 2000 steps *before* t
(no circularity with a nucleation after t) and, for samples without a nucleation
within H, Ff = fresh cells claimed in the 500 steps after t. Same binning and
standardisation on Fp.

    python3 experiments/045_edge_distance.py
Writes results/045_edge_distance.json. Deterministic (sample times from 039).
"""
import importlib.util, json, pathlib, statistics as st, sys
from collections import defaultdict
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import ray_profile, visited_counts

_spec = importlib.util.spec_from_file_location("e032", ROOT / "experiments/032_nucleation_environment.py")
e032 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e032)

N_RAYS, RMAX = 72, 400
H = 2000
D_BINS = ((0, 2), (3, 5), (6, 10), (11, 20), (21, 40), (41, 80), (81, RMAX))
S_BINS = ((0.0, 0.0), (0.01, 0.10), (0.11, 0.25), (0.26, 0.50), (0.51, 1.0))
F_BINS = ((0, 0), (1, 5), (6, 20), (21, 50), (51, 100), (101, 200), (201, 2000))
F_PAST, F_FUT = 2000, 500
OUT = ROOT / "results/045_edge_distance.json"


def analyse(args):
    label, K, pat, samples039 = args
    times = [s["t"] for s in samples039]
    prof = ray_profile(pat, times, n_rays=N_RAYS, rmax=RMAX)
    V = visited_counts(pat, set(times) | {max(0, t - F_PAST) for t in times} | {t + F_FUT for t in times})
    out = []
    for s in samples039:
        x, y, d, L = prof[s["t"]]
        Ls = list(L)
        f = s["inplace_first"]
        out.append(dict(t=s["t"], clean=s["clean"], open=s["open"], nuc=f is not None and f <= H,
                        D=min(Ls), S16=round(sum(v <= 16 for v in Ls) / N_RAYS, 3),
                        S64=round(sum(v <= 64 for v in Ls) / N_RAYS, 3), sat=max(Ls) >= RMAX,
                        Fp=V[s["t"]] - V[max(0, s["t"] - F_PAST)],
                        Ff=None if (f is not None and f <= H) else V[s["t"] + F_FUT] - V[s["t"]]))
    return dict(label=label, K=K, samples=out)


def kind(label):
    return "empty" if label == "empty" else ("random" if label.startswith("rand") else "record")


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p * (len(v) - 1) + 0.5))] if v else None


def binned(S, key, bins):
    rows = []
    for lo, hi in bins:
        sub = [s for s in S if lo <= s[key] <= hi]
        rows.append(dict(bin=[lo, hi], n=len(sub), share=round(len(sub) / len(S), 4) if S else None,
                         nuc_rate=round(sum(s["nuc"] for s in sub) / len(sub), 4) if sub else None))
    return rows


def summary(S):
    if not S:
        return None
    Ds = [s["D"] for s in S]
    return dict(n=len(S), nuc_rate=round(sum(s["nuc"] for s in S) / len(S), 4),
                D_median=st.median(Ds), D_q10=q(Ds, 0.1), D_q90=q(Ds, 0.9),
                share_D_le_5=round(sum(v <= 5 for v in Ds) / len(S), 4),
                share_D_le_10=round(sum(v <= 10 for v in Ds) / len(S), 4),
                S16_median=st.median(s["S16"] for s in S), S64_median=st.median(s["S64"] for s in S),
                share_S16_zero=round(sum(s["S16"] == 0 for s in S) / len(S), 4),
                saturated=sum(s["sat"] for s in S),
                Fp_median=st.median(s["Fp"] for s in S), share_Fp_zero=round(sum(s["Fp"] == 0 for s in S) / len(S), 4),
                Ff_barren_median=st.median([s["Ff"] for s in S if s["Ff"] is not None] or [None]))


def standardise(rec, ref, key, bins):
    """Records' nucleation rate predicted from the reference kind's per-bin rates."""
    rb, fb = binned(rec, key, bins), binned(ref, key, bins)
    pred, cov = 0.0, 0.0
    for a, b in zip(rb, fb):
        if a["n"] and b["n"]:
            pred += a["share"] * b["nuc_rate"]
            cov += a["share"]
    actual = sum(s["nuc"] for s in rec) / len(rec)
    return dict(actual=round(actual, 4), predicted_from_ref=round(pred / cov, 4) if cov else None,
                covered_share=round(cov, 4), ref_overall=round(sum(s["nuc"] for s in ref) / len(ref), 4))


def main():
    d039 = {c["label"]: c for c in json.load(open(ROOT / "results/039_transplant.json"))["cases"]}
    jobs = [(lab, K, pat, d039[lab]["samples"]) for lab, K, pat in e032.cases()]
    with Pool(4) as p:
        res = p.map(analyse, jobs, chunksize=1)
    groups = defaultdict(list)
    for r in res:
        groups[(kind(r["label"]), r["K"])].extend(r["samples"])
    pooled = {}
    for (k, K), S in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1] or 0)):
        CO = [s for s in S if s["clean"] and s["open"]]
        pooled[f"{k}:K{K}"] = dict(all=summary(S), clean_open=summary(CO),
                                   by_D=binned(S, "D", D_BINS), by_S16=binned(S, "S16", S_BINS),
                                   by_Fp=binned(S, "Fp", F_BINS),
                                   edge_D_le_2=summary([s for s in S if s["D"] <= 2]))
        a, c = pooled[f"{k}:K{K}"]["all"], pooled[f"{k}:K{K}"]["clean_open"]
        print(f"{k:6s} K={K}: n={a['n']} nuc={a['nuc_rate']} D med={a['D_median']} q10={a['D_q10']} "
              f"D<=10 {a['share_D_le_10']} S16 med={a['S16_median']} S16=0 {a['share_S16_zero']} sat={a['saturated']} | "
              f"clean-open n={c and c['n']} D med={c and c['D_median']} nuc={c and c['nuc_rate']}")
        e = pooled[f"{k}:K{K}"]["edge_D_le_2"]
        print(f"        Fp med={a['Fp_median']} Fp=0 {a['share_Fp_zero']} Ff(barren) med={a['Ff_barren_median']} | "
              f"at D<=2: n={e and e['n']} nuc={e and e['nuc_rate']} Fp med={e and e['Fp_median']} "
              f"Ff(barren) med={e and e['Ff_barren_median']}")
    # pooled over K, records vs random, and standardisation
    rec = [s for (k, K), S in groups.items() if k == "record" for s in S]
    ran = [s for (k, K), S in groups.items() if k == "random" for s in S]
    comp = dict(record_by_D=binned(rec, "D", D_BINS), random_by_D=binned(ran, "D", D_BINS),
                record_by_S16=binned(rec, "S16", S_BINS), random_by_S16=binned(ran, "S16", S_BINS),
                record_by_Fp=binned(rec, "Fp", F_BINS), random_by_Fp=binned(ran, "Fp", F_BINS),
                std_D=standardise(rec, ran, "D", D_BINS), std_S16=standardise(rec, ran, "S16", S_BINS),
                std_Fp=standardise(rec, ran, "Fp", F_BINS))
    perK = {}
    for K in e032.KS:
        rK, aK = groups.get(("record", K), []), groups.get(("random", K), [])
        if rK and aK:
            perK[K] = dict(std_D=standardise(rK, aK, "D", D_BINS), std_S16=standardise(rK, aK, "S16", S_BINS),
                           std_Fp=standardise(rK, aK, "Fp", F_BINS))
    comp["per_K"] = perK
    for name in ("record_by_D", "random_by_D", "record_by_S16", "random_by_S16", "record_by_Fp", "random_by_Fp"):
        print(name, [(r["bin"], r["n"], r["share"], r["nuc_rate"]) for r in comp[name]])
    print("std_D", comp["std_D"], "\nstd_S16", comp["std_S16"], "\nstd_Fp", comp["std_Fp"])
    for K, v in perK.items():
        print("K", K, v)
    json.dump(dict(params=dict(N_RAYS=N_RAYS, RMAX=RMAX, H=H, D_BINS=D_BINS, S_BINS=S_BINS, F_BINS=F_BINS, F_PAST=F_PAST, F_FUT=F_FUT,
                               samples="039's 400 per case"),
                   pooled=pooled, records_vs_random=comp,
                   cases=[dict(label=r["label"], K=r["K"],
                               D=[s["D"] for s in r["samples"]], S16=[s["S16"] for s in r["samples"]],
                               nuc=[int(s["nuc"]) for s in r["samples"]], Fp=[s["Fp"] for s in r["samples"]]) for r in res]),
              open(OUT, "w"))


if __name__ == "__main__":
    main()

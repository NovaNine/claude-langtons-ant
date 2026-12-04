"""
Experiment 068: does the lottery picture explain how records' delays grow with K?
(Phase 2, mechanism; Entry 051's next step (1).)

Entry 051 (066): in a record's cloud, generic (one-flip) orbits make clean-open visits
that succeed ~independently with probability p ~ 1.3-1.6% each, and a record's natural
orbit survives n_nat visits with n_nat * p ~ 0.76 ln(M) (M = children evaluated). If
that "lottery score" L = n_nat * p is the same at every K, the delay decomposes as

    T  =  n_nat * s_nat  ~  L / p(K) * s_nat(K),      s = steps per visit,

and the K-scaling of records comes entirely from two cloud properties, p(K) and s(K).
066 only had K = 100 and 200. Here: 8 standard records (mu 40, lam 400, niche 5, 3000
gens; first 8 job ids per K) at each K in KS, plus 4 random 50% K x K patterns per K
(random.Random(68)) as unselected-cloud controls.

Per case: natural orbit to its onset T (run_fast, 8M cap, grid 8192); N_T sample times
(random.Random("068:" + label)); at each, three one-cell flips (as 052: the ant's cell,
a cell at distance [3, 6), a cell at [20, 30); random.Random(f"068:{label}:{t}:{cond}"))
give generic orbits, each run to its own onset (run_fast) and replayed with
`clean_open_timeline` from `state_snapshots` (visited mask kept), visits as 058/062
(maximal runs of open samples every 100 steps; open = clean box-16 quadrant and corridor
>= 128; 062's `visits`). Per case:
  p     = generic orbits that ended in a highway / their total visits (geometric MLE),
  s_gen = generic orbits' steps / visits,  s_nat = T / n_nat,
  L     = n_nat * p,  and T_pred = L_ref / p * s_nat with L_ref the pooled median L.
Bootstrap over cases random.Random(6801).

    python3 experiments/068_lottery_across_K.py
Writes results/068_lottery_across_K.json. Deterministic.
"""
import glob, importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import clean_open_timeline, run_fast, state_snapshots
from compute.crossover import unpack

_spec = importlib.util.spec_from_file_location("e062", ROOT / "experiments/062_success_visits.py")
e062 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e062)

KS = (10, 20, 40, 60, 100, 150, 200)
N_REC = 8
N_RAND = 4
N_T = 20
BANDS = {"ant": (0, 1), "r3_6": (3, 6), "r20_30": (20, 30)}
CAP = 8_000_000
SIZE = 8192
EVERY, OCAP, TAIL = e062.EVERY, e062.CAP, e062.TAIL
OUT = ROOT / "results/068_lottery_across_K.json"


def cases():
    arch = {}
    for f in sorted(glob.glob(str(ROOT / "results/*worker_batches*.json"))):
        for e in json.load(open(f)).get("runs", []):
            if "best_pattern_hex" in e:
                arch[e["job_id"]] = e
    out = []
    for K in KS:
        g = sorted((e for e in arch.values() if e["params"]["K"] == K and e["params"]["gens"] == 3000
                    and (e["params"]["mu"], e["params"]["lam"], e["params"]["niche"]) == (40, 400, 5)),
                   key=lambda e: e["job_id"])[:N_REC]
        out += [(f"record:{e['job_id']}", K, sorted(unpack(e["best_pattern_hex"], K)), e["best"],
                 e.get("evals") or e["params"]["pool"] + e["params"]["lam"] * e["params"]["gens"]) for e in g]
    rng = random.Random(68)
    for K in KS:
        lo = -(K // 2)
        for i in range(N_RAND):
            pat = sorted((x, y) for y in range(lo, lo + K) for x in range(lo, lo + K) if rng.random() < 0.5)
            out.append((f"random:K{K}:{i}", K, pat, None, None))
    return out


def nvis(vs):
    return len(vs), sum(v[0] for v in vs)


def analyse(args):
    label, K, pat, best, evals = args
    T = run_fast(pat, CAP, size=SIZE).highway_onset
    assert best is None or T == best, (label, T, best)
    tl = clean_open_timeline(pat, T + TAIL, EVERY, pos_times=(T,), cap=OCAP, size=SIZE, track_match=True, entry_cap=OCAP)
    nat = e062.visits(tl, T)
    times = sorted(random.Random("068:" + label).sample(range(1, T), N_T))
    snaps = state_snapshots(pat, times, size=SIZE)
    orbits, skipped = [], 0
    for t in times:
        _, _, _, cells, vis = snaps[t]
        S = set(cells)
        for cond, (lo, hi) in BANDS.items():
            r = random.Random(f"068:{label}:{t}:{cond}")
            cand = [(x, y) for x in range(-hi, hi + 1) for y in range(-hi, hi + 1) if lo * lo <= x * x + y * y < hi * hi]
            c = r.choice(cand)
            new = [b for b in cells if b != c] if c in S else cells + [c]
            res = run_fast(new, CAP, size=SIZE)
            on = res.highway_onset
            if on is None or res.left_grid or on < 1:
                skipped += 1
                continue
            tlp = clean_open_timeline(new, on + TAIL, EVERY, pos_times=(on,), visited=vis + [c], cap=OCAP, size=SIZE,
                                      track_match=True, entry_cap=OCAP)
            n, f = nvis(e062.visits(tlp, on))
            orbits.append((t, cond, on, n, f))
    n_nat, f_nat = nvis(nat)
    return dict(label=label, K=K, T=T, evals=evals, n_nat=n_nat, f_nat=f_nat, orbits=orbits, skipped=skipped)


def case_stats(c):
    O = c["orbits"]
    V = sum(o[3] for o in O)
    F = sum(o[4] for o in O)
    steps = sum(o[2] for o in O)
    p = F / V if V else float("nan")
    return dict(label=c["label"], K=c["K"], T=c["T"], n_nat=c["n_nat"], f_nat=c["f_nat"], orbits=len(O), skipped=c["skipped"],
                finals=F, visits=V, p=p, s_gen=steps / V if V else float("nan"),
                s_nat=c["T"] / c["n_nat"] if c["n_nat"] else float("nan"), L=c["n_nat"] * p,
                gen_onset_median=st.median(o[2] for o in O) if O else None,
                logP_survive=(c["n_nat"] - 1) * math.log10(1 - p) if 0 < p < 1 else None,
                L_over_lnM=(c["n_nat"] * p / math.log(c["evals"])) if c["evals"] else None)


def boot(cs, f, rng, n=1000):
    vals = []
    for _ in range(n):
        x = f([rng.choice(cs) for _ in cs])
        if x == x and math.isfinite(x):
            vals.append(x)
    vals.sort()
    return [round(vals[int(0.05 * len(vals))], 4), round(vals[int(0.95 * len(vals)) - 1], 4)] if vals else None


def pooled_p(cs):
    V = sum(c["visits"] for c in cs)
    return sum(c["finals"] for c in cs) / V if V else float("nan")


def ols(xs, ys):
    mx, my = st.mean(xs), st.mean(ys)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return b, my - b * mx


def main():
    cs = cases()
    cs.sort(key=lambda a: -(a[3] or 0))
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    S = [case_stats(c) for c in out]
    rng = random.Random(6801)
    rec = [s for s in S if s["label"].startswith("record")]
    L_ref = st.median(s["L"] for s in rec)
    table = {}
    for kind in ("record", "random"):
        for K in KS:
            g = [s for s in S if s["label"].startswith(kind) and s["K"] == K]
            row = dict(n=len(g), T_median=st.median(s["T"] for s in g), p_pooled=round(pooled_p(g), 5),
                       p_ci90=boot(g, pooled_p, rng),
                       s_gen=round(st.median(s["s_gen"] for s in g)), s_nat=round(st.median(s["s_nat"] for s in g)),
                       n_nat_median=st.median(s["n_nat"] for s in g),
                       gen_onset_median=st.median(s["gen_onset_median"] for s in g))
            if kind == "record":
                row.update(L_median=round(st.median(s["L"] for s in g), 2),
                           L_ci90=boot(g, lambda cs: st.median(s["L"] for s in cs), rng),
                           L_over_lnM_median=round(st.median(s["L_over_lnM"] for s in g), 3),
                           logP_median=round(st.median(s["logP_survive"] for s in g), 2),
                           T_pred_median=round(st.median(L_ref / s["p"] * s["s_nat"] for s in g)),
                           T_pred_gen_median=round(st.median(L_ref / s["p"] * s["s_gen"] for s in g)))
            table[f"{kind}_K{K}"] = row
            print(kind, K, json.dumps(row))
    # log-log slopes of the medians against K (records)
    lk = [math.log(K) for K in KS]
    slopes = {}
    for key in ("T_median", "p_pooled", "s_nat", "s_gen", "n_nat_median", "L_median", "T_pred_median", "T_pred_gen_median"):
        ys = [math.log(table[f"record_K{K}"][key]) for K in KS]
        slopes[key] = round(ols(lk, ys)[0], 3)
    for key in ("p_pooled", "s_gen", "T_median", "gen_onset_median"):
        ys = [math.log(table[f"random_K{K}"][key]) for K in KS]
        slopes["random_" + key] = round(ols(lk, ys)[0], 3)
    print("log-log slopes vs K:", json.dumps(slopes))
    # per-case decomposition of log T: log T = log n_nat + log s_nat; share of K-variance explained
    xs = [math.log(s["K"]) for s in rec]
    comp = {}
    for key, f in (("log_T", lambda s: math.log(s["T"])), ("log_n_nat", lambda s: math.log(s["n_nat"])),
                   ("log_s_nat", lambda s: math.log(s["s_nat"])), ("log_inv_p", lambda s: -math.log(s["p"])),
                   ("log_L", lambda s: math.log(s["L"])), ("log_s_gen", lambda s: math.log(s["s_gen"]))):
        comp[key] = round(ols(xs, [f(s) for s in rec])[0], 3)
    print("per-case slopes vs log K:", json.dumps(comp))
    json.dump(dict(params=dict(KS=KS, N_REC=N_REC, N_RAND=N_RAND, N_T=N_T, BANDS=BANDS, CAP=CAP, SIZE=SIZE, EVERY=EVERY,
                               OPEN_CAP=OCAP, TAIL=TAIL, L_ref=L_ref,
                               seeds="times Random('068:'+label); flips Random(f'068:{label}:{t}:{cond}'); random patterns "
                                     "Random(68); bootstrap Random(6801)",
                               orbit_tuple="(sample time, flip cond, generic onset, visits, finals)"),
                   table=table, slopes_of_medians=slopes, per_case_slopes=comp, cases=S,
                   raw=[dict(label=c["label"], natural_visits=c["n_nat"], orbits=c["orbits"]) for c in out]),
              open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

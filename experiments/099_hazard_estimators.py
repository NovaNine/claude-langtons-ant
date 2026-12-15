"""
Experiment 099: why does the slice-integrated lottery score L_int (072) exceed the
visit-based L (068) at K = 150-200? (Phase 2, mechanism; Entry 054 (2), deferred since.)

Both estimate the cumulative hazard that a "generic" orbit (the parent's exact state with
one cell flipped) meets along a record's own timeline [0, T]:

  068:  L     = n_nat * p,  p = successes / visits pooled over 60 generic orbits
                (= 1 / mean visits per orbit, the geometric MLE).
  072:  L_int = sum_i -ln S_i over 28 coarse slices, S_i = share of 42 one-flip orbits
                started at t_i with no highway within the slice length D_i.

They agree only if a generic orbit's lifetime is exponential (constant hazard) and the
hazard does not change along the parent's timeline. A pooled "1 / mean" estimator is
pulled down by any heterogeneity (Jensen: 1/E[1/h] <= E[h]), while -ln S over slices
shorter than a lifetime reads the mean hazard. So the gap could be an estimator
effect rather than a property of the records. Here, without visit counting, every
estimator is computed from ONE set of generic orbits per case, so they can be compared
like for like:

Per record (068's cases: 8 standard records per K, K = 10-200; plus the 4,058,600
record): NT = 40 uniform times t_i = i T / NT; at each, NF = 40 one-cell flips
(072's bands, but the ant's cell only once (j = 0), since that band has a single cell and
072's cycling repeated the identical flip 14 times per slice; j >= 1 alternate distance
[3, 6) and [20, 30); random.Random(f"099:{label}:{i}:{j}")), each run to its own highway onset
(run_fast, cap CAP, grid SIZE; censored runs reported). With D = T / NT:

  L_mean   = T / mean(lifetime)                 (068's estimator, in steps not visits)
  L_pslice = NT * -ln S_pool(D)                 (one pooled survival curve, sliced)
  L_tv     = sum_i D / mean_i(lifetime)         (exponential within each time, rate varies)
  L_slice  = sum_i -ln S_i(D)                   (072's estimator on fine uniform slices)
  L_hal    = L_slice with S_i = (s + 0.5) / (NF + 0.5)  (small-sample check)

L_mean -> L_pslice isolates the shape of the lifetime distribution (non-exponential age
dependence); L_pslice -> L_slice isolates variation of the hazard along the parent's
timeline. Also per case: lifetime CV (1 for an exponential) and the share of orbits that
die within D. Bootstrap over cases random.Random(99).

    python3 experiments/099_hazard_estimators.py [--check]
Writes results/099_hazard_estimators.json (per-case lifetimes in results/099_parts/).
Deterministic.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, state_snapshots
from compute.crossover import unpack

_spec = importlib.util.spec_from_file_location("e068", ROOT / "experiments/068_lottery_across_K.py")
e068 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e068)

NT = 40
NF = 40
BANDS = [(0, 1), (3, 6), (20, 30)]
CAP = 8_000_000
SIZE = 4096
SNAP_SIZE = 8192
RECORD_JOB = "cw82-0-K200-mu200-s05"   # 4,058,600 (Entry 063)
OUT = ROOT / "results/099_hazard_estimators.json"
PARTS = ROOT / "results/099_parts"


def extra_record():
    """The current overall record, not among 068's standard cases."""
    for f in sorted(ROOT.glob("results/*worker_batches*.json")):
        for e in json.load(open(f)).get("runs", []):
            if e.get("job_id") == RECORD_JOB and "best_pattern_hex" in e:
                K = e["params"]["K"]
                return ("record:" + RECORD_JOB, K, sorted(unpack(e["best_pattern_hex"], K)), e["best"],
                        e.get("evals") or e["params"]["pool"] + e["params"]["lam"] * e["params"]["gens"])
    raise SystemExit("record job not found in archives")


def analyse(args):
    label, K, pat, best, evals = args
    part = PARTS / (label.replace(":", "_") + ".json")
    if part.exists():
        return json.load(open(part))
    T = run_fast(pat, CAP, size=SNAP_SIZE).highway_onset
    ts = [i * T // NT for i in range(NT)]
    snaps = state_snapshots(pat, ts, size=SNAP_SIZE)
    life = []
    for i, t in enumerate(ts):
        cells = snaps[t][3]
        S = set(cells)
        row = []
        for j in range(NF):
            lo, hi = BANDS[0] if j == 0 else BANDS[1 + (j - 1) % 2]
            r = random.Random(f"099:{label}:{i}:{j}")
            cand = [(x, y) for x in range(-hi, hi + 1) for y in range(-hi, hi + 1) if lo * lo <= x * x + y * y < hi * hi]
            c = r.choice(cand)
            new = [b for b in cells if b != c] if c in S else cells + [c]
            res = run_fast(new, CAP, size=SIZE)
            row.append(res.highway_onset if res.highway_onset is not None else -1)   # -1 = censored / left grid
        life.append(row)
    out = dict(label=label, K=K, T=T, best=best, evals=evals, ts=ts, life=life)
    json.dump(out, open(part, "w"))
    return out


def estimators(c):
    T, life = c["T"], c["life"]
    D = T / NT
    cens = sum(v < 0 for row in life for v in row)
    L = lambda row: [v if v >= 0 else CAP for row_ in [row] for v in row_]
    allv = [v for row in life for v in L(row)]
    m = st.mean(allv)
    Lmean = T / m
    Sp = sum(v > D for v in allv) / len(allv)
    Lpslice = NT * -math.log(max(Sp, 0.5 / len(allv)))
    Ltv = sum(D / st.mean(L(row)) for row in life)
    Lslice = Lhal = 0.0
    zero = 0
    for row in life:
        s = sum(v > D for v in L(row))
        zero += s == 0
        Lslice += -math.log(max(s, 0.5) / NF)
        Lhal += -math.log((s + 0.5) / (NF + 0.5))
    cv = st.pstdev(allv) / m
    # age shape: pooled hazard in the first D vs over the mean life
    return dict(label=c["label"], K=c["K"], T=T, censored=cens, L_mean=Lmean, L_pslice=Lpslice, L_tv=Ltv,
                L_slice=Lslice, L_hal=Lhal, zero_slices=zero, cv=cv, die_within_D=1 - Sp, mean_life=m,
                median_life=st.median(allv), D=D,
                L_over_lnM=Lslice / math.log(c["evals"]) if c.get("evals") else None)


AGE_EDGES = [0, 0.05, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5]
PLATEAU = (0.5, 3)


def band_of(j):
    return 0 if j == 0 else 1 + (j - 1) % 2


def derived(c, r72_slices):
    """Second stage (no new simulation). Per case, from the same lifetimes:
    - band means: mean life of ant-cell / [3,6) / [20,30) flips over the case mean;
    - L_mean3: T / mean life with the three bands weighted 1/3 each (068's weighting);
    - L_tail: T x pooled hazard over ages PLATEAU (in mean lives) / mean life;
    - emulations of 072's estimator on 072's own slices (t, D) with pooled, time-homogeneous
      survival curves: 099 weights, equal thirds, and equal thirds with 072's repeated
      ant-cell flip (one Bernoulli outcome copied 14 times per slice)."""
    T, life = c["T"], c["life"]
    by = {0: [], 1: [], 2: []}
    for row in life:
        for j, x in enumerate(row):
            by[band_of(j)].append(x if x >= 0 else CAP)
    allv = [x for b in by.values() for x in b]
    m = st.mean(allv)
    m3 = st.mean(st.mean(by[b]) for b in by)
    u = [x / m for x in allv]
    a0, a1 = PLATEAU
    at = [x for x in u if x >= a0]
    ev, ex = sum(x < a1 for x in at), sum(min(x, a1) - a0 for x in at)
    table = []
    for a0, a1 in zip(AGE_EDGES[:-1], AGE_EDGES[1:]):
        at = [x for x in u if x >= a0]
        table.append([sum(x < a1 for x in at), sum(min(x, a1) - a0 for x in at)])
    S = lambda b, D: sum(x > D for x in by[b]) / len(by[b])
    e99 = e3 = elump = None
    if r72_slices:
        e99 = e3 = elump = 0.0
        fl = 1 / 84
        for t, D, _ in r72_slices:
            sa, s1, s2 = S(0, D), S(1, D), S(2, D)
            e99 += -math.log(max((sa + 19.5 * s1 + 19.5 * s2) / 40, fl))
            e3 += -math.log(max((sa + s1 + s2) / 3, fl))
            elump += sa * -math.log(max((1 + s1 + s2) / 3, fl)) + (1 - sa) * -math.log(max((s1 + s2) / 3, fl))
    return dict(band_mean_rel=[st.mean(by[b]) / m for b in (0, 1, 2)],
                band_die_within_D=[sum(x <= T / NT for x in by[b]) / len(by[b]) for b in (0, 1, 2)],
                L_mean3=T / m3, L_tail=T * (ev / ex) / m, plateau_hazard=ev / ex, age_table=table,
                emu072_w099=e99, emu072_thirds=e3, emu072_thirds_lumpy=elump)


def boot(vals, rng, n=2000):
    vals = [v for v in vals if v is not None and math.isfinite(v)]
    bs = [st.median([rng.choice(vals) for _ in vals]) for _ in range(n)]
    bs = sorted(b for b in bs if math.isfinite(b))
    return [round(st.median(vals), 3), round(bs[int(0.05 * len(bs))], 3), round(bs[int(0.95 * len(bs)) - 1], 3)]


def main():
    global NT, NF, PARTS
    cs = [c for c in e068.cases() if c[0].startswith("record")]
    cs.append(extra_record())
    if "--check" in sys.argv:   # timing / sanity on the record with a tiny design; writes nothing
        import tempfile, time
        NT, NF, PARTS = 2, 6, pathlib.Path(tempfile.mkdtemp())
        t0 = time.time()
        c = analyse(cs[-1])
        print(c["T"], c["best"], c["life"], estimators(c), "%.1f s" % (time.time() - t0))
        return
    PARTS.mkdir(exist_ok=True)
    cs.sort(key=lambda c: -(c[3] or 0))
    with Pool(4) as pool:
        raw = list(pool.imap_unordered(analyse, cs, chunksize=1))
    ref = {c["label"]: c for c in json.load(open(ROOT / "results/068_lottery_across_K.json"))["cases"]}
    r72 = {c["label"]: c for c in json.load(open(ROOT / "results/072_integrated_hazard.json"))["cases"]}
    stats = sorted((estimators(c) for c in raw), key=lambda s: (s["K"], s["label"]))
    r72raw = {c["label"]: c for c in json.load(open(ROOT / "results/072_integrated_hazard.json"))["raw"]}
    rawd = {c["label"]: c for c in raw}
    for s in stats:
        s["L_068"] = ref.get(s["label"], {}).get("L")
        s["L_int_072"] = r72.get(s["label"], {}).get("L_int")
        s.update(derived(rawd[s["label"]], r72raw.get(s["label"], {}).get("slices")))
    rng = random.Random(99)
    table = {}
    keys = ("L_068", "L_int_072", "L_mean", "L_pslice", "L_tv", "L_slice", "L_hal", "cv", "die_within_D", "L_mean3", "L_tail",
            "plateau_hazard", "emu072_w099", "emu072_thirds", "emu072_thirds_lumpy")
    for K in e068.KS:
        g = [s for s in stats if s["K"] == K and s["label"] != "record:" + RECORD_JOB]
        row = {k: boot([s[k] for s in g], rng) for k in keys}
        row["slice_over_mean"] = boot([s["L_slice"] / s["L_mean"] for s in g], rng)
        row["pslice_over_mean"] = boot([s["L_pslice"] / s["L_mean"] for s in g], rng)
        row["slice_over_pslice"] = boot([s["L_slice"] / s["L_pslice"] for s in g], rng)
        row["band_mean_rel"] = [round(st.median(s["band_mean_rel"][b] for s in g), 3) for b in range(3)]
        row["band_die_within_D"] = [round(st.median(s["band_die_within_D"][b] for s in g), 3) for b in range(3)]
        tab = [[sum(s["age_table"][i][0] for s in g), sum(s["age_table"][i][1] for s in g)] for i in range(len(AGE_EDGES) - 1)]
        row["age_hazard_per_mean_life"] = [round(e / x, 3) if x else None for e, x in tab]
        row["n"] = len(g)
        row["censored"] = sum(s["censored"] for s in g)
        table[f"K{K}"] = row
        print(f"K{K}", json.dumps(row))
    for s in stats:
        if s["label"] == "record:" + RECORD_JOB:
            print("record", json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in s.items()}))
    json.dump(dict(params=dict(NT=NT, NF=NF, BANDS=BANDS, CAP=CAP, SIZE=SIZE, SNAP_SIZE=SNAP_SIZE, extra=RECORD_JOB,
                               seeds="flips Random('099:label:i:j'); bootstrap Random(99)"),
                   AGE_EDGES=AGE_EDGES, PLATEAU=PLATEAU, table=table, cases=stats), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

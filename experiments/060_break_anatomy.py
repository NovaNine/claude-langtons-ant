"""
Experiment 060: anatomy of broken young highways. Where in the highway cycle does a
record's periodic motion fall apart, and what is the ant standing on when it does?
(Phase 2, mechanism; Entry 046's next step (1).)

058 found that records' clean-open visits start 104-periodic motion as often as generic
orbits in the same cloud (13-26 matched steps), but reach 52 and 104 matched steps ~3-4x
less often: the deficit builds up during the first period of locking. Hypothesis from
Entry 046: the break is caused by cells the ant laid down on its own recent trail.

For exactly 054/058's orbits (each case's natural orbit over [0, T); 052's perturbed
orbits, 20 sample times x 3 flipped cells, from the flip to their onset), replay with
`ant.sim.periodic_breaks` (min_match = 13) and, for every periodic stretch that breaks
before the orbit's onset, record:

  L        matched steps reached (bins 13-25, 26-51, 52-103, 104-311, >= 312),
  cell     the class of the cell under the ant at the failed step, by the time since
           it was last flipped: virgin (never flipped; white, or untouched initial black),
           self (flipped during this stretch, age <= L + 104), trail (age <= 1000),
           recent (<= 10k), old (> 10k);
  cell104  the same class for the cell the ant stood on one period earlier, at that time
           (self = age <= L), i.e. what the period "expected";
  phase    the failed step's position in the highway's 104-step turn word when the
           stretch was highway motion (its period word is a rotation of the highway
           word), else "non-highway".

Perturbed orbits restart from `periodic_breaks` snapshots of the natural replay (black
cells and last-flip times, in the ant's frame); the flipped cell gets the flip time.
Every restart is checked against the stored onset with run_fast. Ratios natural /
perturbed of class shares with 90% bootstrap CIs over cases (random.Random(60)).

    python3 experiments/060_break_anatomy.py
Writes results/060_break_anatomy.json. Deterministic.
"""
import importlib.util, json, pathlib, random, sys
from collections import Counter
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import periodic_breaks, run_fast

_spec = importlib.util.spec_from_file_location("e042", ROOT / "experiments/042_transplant_radius.py")
e042 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e042)

SIZE = 8192
MIN_MATCH = 13
CONDS = ("ant", "r3_6", "r20_30")
LBINS = ((13, 25), (26, 51), (52, 103), (104, 311), (312, 10 ** 9))
CLASSES = ("virgin", "self", "trail", "recent", "old")
OUT = ROOT / "results/060_break_anatomy.json"


def lbin(L):
    for a, b in LBINS:
        if a <= L <= b:
            return f"{a}-{b}" if b < 10 ** 9 else f">={a}"


def klass(age, selfmax):
    if age is None:
        return "virgin"
    if age <= selfmax:
        return "self"
    if age <= 1000:
        return "trail"
    if age <= 10000:
        return "recent"
    return "old"


def summarise(breaks, end, steps):
    """Counter over (lbin, field, value) for breaks with t <= end."""
    c = Counter()
    for (t, L, b, age, age104, init, phase) in breaks:
        if t > end:
            continue
        lb = lbin(L)
        c[(lb, "n", "")] += 1
        c[(lb, "cell", klass(age, L + 104))] += 1
        c[(lb, "cell104", klass(age104, L))] += 1
        c[(lb, "pair", klass(age, L + 104) + ">" + klass(age104, L))] += 1
        c[(lb, "colour", "black" if b else "white")] += 1
        c[(lb, "hw", "highway" if phase is not None else "non-highway")] += 1
        if phase is not None:
            c[(lb, "phase", str(phase))] += 1
    return dict(steps=steps, counts={"|".join(k): v for k, v in c.items()})


def analyse(args):
    label, K, pat, rec054, rec052 = args
    T = rec054["T"]
    times = [s["t"] for s in rec054["samples"]]
    nat = periodic_breaks(pat, T, min_match=MIN_MATCH, snap_times=times, size=SIZE)
    natural = summarise(nat["breaks"], T, T)
    pert, bad = {cond: [] for cond in CONDS}, 0
    for k, s in enumerate(rec054["samples"]):
        blk, lst = nat["snaps"][s["t"]]
        S = set(blk)
        for cond in CONDS:
            c = tuple(rec052["samples"][k]["tr"][cond]["cell"])
            on = s["pert"][cond]["onset"]
            new = [q for q in blk if q != c] if c in S else blk + [c]
            if run_fast(new, on + 5000, size=SIZE).highway_onset != on:
                bad += 1
            l2 = dict(lst)
            l2[c] = s["t"]
            r = periodic_breaks(new, on, min_match=MIN_MATCH, t0=s["t"], last=l2, size=SIZE)
            pert[cond].append(summarise(r["breaks"], s["t"] + on, on))
    return dict(label=label, K=K, T=T, natural=natural, pert=pert, restart_mismatch=bad)


def merge(items):
    c, steps = Counter(), 0
    for it in items:
        c.update(it["counts"])
        steps += it["steps"]
    return c, steps


def pert_items(o):
    return [v for cond in CONDS for v in o["pert"][cond]]


def table(c, steps):
    """Per L-bin: rate of breaks per 1M steps, and class shares for each field."""
    out = {}
    for a, b in LBINS:
        lb = f"{a}-{b}" if b < 10 ** 9 else f">={a}"
        n = c.get(f"{lb}|n|", 0)
        row = dict(n=n, per_1M=round(1e6 * n / steps, 2) if steps else None)
        for field, vals in (("cell", CLASSES), ("cell104", CLASSES), ("colour", ("black", "white")),
                            ("hw", ("highway", "non-highway"))):
            row[field] = {v: round(c.get(f"{lb}|{field}|{v}", 0) / n, 3) if n else None for v in vals}
        pairs = {k.split("|")[2]: v for k, v in c.items() if k.startswith(lb + "|pair|")}
        row["top_pairs"] = {k: round(v / n, 3) for k, v in sorted(pairs.items(), key=lambda kv: -kv[1])[:6]} if n else {}
        ph = Counter({int(k.split("|")[2]): v for k, v in c.items() if k.startswith(lb + "|phase|")})
        row["top_phases"] = ph.most_common(8)
        out[lb] = row
    return out


def share(c, lbs, field, val):
    n = sum(c.get(f"{lb}|n|", 0) for lb in lbs)
    return sum(c.get(f"{lb}|{field}|{val}", 0) for lb in lbs) / n if n else None


def boot(g, lbs, field, val, n=2000):
    """natural / perturbed ratio of a class share among breaks in L-bins lbs."""
    rng = random.Random(60)
    pairs = [(o["natural"], pert_items(o)) for o in g]

    def r(sample):
        N, _ = merge([a for a, _ in sample])
        Pc, _ = merge([x for _, b in sample for x in b])
        a, b = share(N, lbs, field, val), share(Pc, lbs, field, val)
        return a / b if a is not None and b else None

    pt = r(pairs)
    bs = sorted(v for v in (r([rng.choice(pairs) for _ in pairs]) for _ in range(n)) if v is not None)
    return dict(point=round(pt, 3) if pt is not None else None,
                ci90=[round(bs[int(0.05 * len(bs))], 3), round(bs[int(0.95 * len(bs)) - 1], 3)] if bs else None)


def phase_hist(c, lbs):
    h = [0] * 104
    for k, v in c.items():
        lb, f, val = k.split("|")
        if lb in lbs and f == "phase":
            h[int(val)] += v
    return h


def reread_058(n=2000):
    """Re-read of 058's per-visit depth shares with the final (highway-carrying) visit
    removed: share of *non-final* clean-open visits reaching >= L matched steps, natural
    vs perturbed, ratio with 90% bootstrap CI over cases (random.Random(60))."""
    d = json.load(open(ROOT / "results/058_open_visit_depth.json"))
    LV = d["params"]["LEVELS"]
    out = {}
    for name, keep in (("record_K100", lambda c: c["label"].startswith("record") and c["K"] == 100),
                       ("record_K200", lambda c: c["label"].startswith("record") and c["K"] == 200),
                       ("top_3.94M", lambda c: c["label"].startswith("top")),
                       ("random_K100", lambda c: c["label"].startswith("random") and c["K"] == 100),
                       ("random_K200", lambda c: c["label"].startswith("random") and c["K"] == 200)):
        g = [c for c in d["cases"] if keep(c)]

        def sh(sample, kind, q):
            V = sum(c[kind]["visits"] - c[kind]["final"] for c in sample)
            return sum(c[kind]["nonfinal_ge"][q] for c in sample) / V if V else None

        row = {}
        for q, L in enumerate(LV):
            a, b = sh(g, "natural", q), sh(g, "perturbed", q)
            rng = random.Random(60)
            bs = []
            for _ in range(n if len(g) > 1 else 0):
                smp = [rng.choice(g) for _ in g]
                x, y = sh(smp, "natural", q), sh(smp, "perturbed", q)
                if x is not None and y:
                    bs.append(x / y)
            bs.sort()
            row[str(L)] = dict(natural=round(a, 5), perturbed=round(b, 5), ratio=round(a / b, 3) if b else None,
                               ci90=[round(bs[int(0.05 * len(bs))], 3), round(bs[int(0.95 * len(bs)) - 1], 3)] if bs else None)
        V = {k: sum(c[k]["visits"] for c in g) for k in ("natural", "perturbed")}
        F = {k: sum(c[k]["final"] for c in g) for k in ("natural", "perturbed")}
        row["final_per_visit"] = {k: round(F[k] / V[k], 5) for k in V}
        out[name] = row
        print("058 re-read", name, json.dumps(row))
    return out


def main():
    r054 = {c["label"]: c for c in json.load(open(ROOT / "results/054_inplace_nucleations.json"))["cases"]}
    r052 = {c["label"]: c for c in json.load(open(ROOT / "results/052_inplace_flip.json"))["cases"]}
    cs = [(lab, K, pat, r054[lab], r052[lab]) for lab, K, pat in e042.cases()]
    cs.sort(key=lambda a: -a[3]["T"])
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    re058 = reread_058()
    print("restart mismatches:", sum(o["restart_mismatch"] for o in out))
    groups = (("record_K100", lambda o: o["label"].startswith("record") and o["K"] == 100),
              ("record_K200", lambda o: o["label"].startswith("record") and o["K"] == 200),
              ("records_all", lambda o: not o["label"].startswith("random")),
              ("top_3.94M", lambda o: o["label"].startswith("top")),
              ("random_K100", lambda o: o["label"].startswith("random") and o["K"] == 100),
              ("random_K200", lambda o: o["label"].startswith("random") and o["K"] == 200))
    early = ("26-51", "52-103")
    summary = {}
    for name, keep in groups:
        g = [o for o in out if keep(o)]
        N, ns = merge([o["natural"] for o in g])
        P, ps = merge([x for o in g for x in pert_items(o)])
        s = dict(n_cases=len(g), natural=table(N, ns), perturbed=table(P, ps),
                 phase_hist_26_103=dict(natural=phase_hist(N, early), perturbed=phase_hist(P, early)),
                 phase_hist_104up=dict(natural=phase_hist(N, ("104-311", ">=312")),
                                       perturbed=phase_hist(P, ("104-311", ">=312"))))
        if len(g) > 1:
            s["ratio_nat_over_pert_26_103"] = {f"{field}:{v}": boot(g, early, field, v)
                                               for field, vals in (("cell", CLASSES), ("cell104", CLASSES),
                                                                   ("hw", ("highway",)), ("colour", ("black",)))
                                               for v in vals}
        summary[name] = s
        print("\n==", name, len(g), "cases")
        for kind in ("natural", "perturbed"):
            for lb, row in s[kind].items():
                print(f"  {kind:9s} {lb:8s} n={row['n']:6d} per1M={row['per_1M']} cell={row['cell']} c104={row['cell104']}"
                      f" hw={row['hw']['highway']} black={row['colour']['black']}")
        if "ratio_nat_over_pert_26_103" in s:
            print("  ratios 26-103:", json.dumps(s["ratio_nat_over_pert_26_103"]))
    cases = [dict(label=o["label"], K=o["K"], T=o["T"], natural=o["natural"],
                  perturbed=dict(zip(("counts", "steps"), (lambda c, st: (dict(c), st))(*merge(pert_items(o))))))
             for o in out]
    json.dump(dict(params=dict(SIZE=SIZE, MIN_MATCH=MIN_MATCH, CONDS=CONDS, LBINS=[list(b) for b in LBINS], CLASSES=CLASSES,
                               source="054 cases/samples, 052 flipped cells"),
                   restart_mismatch=sum(o["restart_mismatch"] for o in out), reread_058=re058, summary=summary, cases=cases),
              open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

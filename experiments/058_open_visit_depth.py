"""
Experiment 058: inside the defective moments. When a record's ant stands at clean
ground with an open diagonal ahead and does *not* launch a highway, does highway-like
motion start and break (a defect in the building phase), or does it never start (a
defect in the entry state)? (Phase 2, mechanism; Entry 044's next step (1a).)

056 showed that a record's natural orbit and the generic orbits made by one flipped
cell (052) spend the same share of time clean-open (box-16 quadrant >= 75% pristine,
longest h = 8 / m0 = 10 diagonal corridor >= 128 cells), entering ~370-620 times per
1M steps for ~300 steps each, but the generic orbits launch a surviving highway ~10x
more often per open step.

Here, for exactly 056's orbits (each case's natural orbit over [0, T); each of 052's
perturbed orbits, 20 sample times x 3 flipped cells, from the flip to its own onset;
perturbed orbits restart from `state_snapshots` with the visited mask), we replay with
`clean_open_timeline(..., track_match=True)`, sampling every EVERY = 100 steps, and
for every clean-open *visit* (maximal run of consecutive open samples starting before
the orbit's onset) take the longest stretch of 104-periodic turning (turn[t] ==
turn[t-104], as in `periodic_runs`) reached from the visit's first open sample to the
first sample after it closes. 104 matched steps = the motion repeated over two
periods; 312 = 054's ">= 3 period" nucleation. The visit that contains the final
highway (still open at onset + TAIL) is flagged `final`; it is counted even if its first
open sample falls after the onset step (the highway's corridor can read open only once
the ant has moved a few cells onto pristine ground).

Per orbit kind we report the share of visits whose longest periodic stretch reaches
>= L matched steps (L in LEVELS), the conditional "conversion" shares P(>= L2 | >= L1),
and the success share (final visits / all visits). Ratios natural / perturbed with 90%
bootstrap CIs over cases (random.Random(58)). If records' visits reach 1-2 periods as
often as generic ones and then break, the defect is in the building phase; if they
reach them much less often, it is in the state the ant brings into the visit.

Cases: 054's (16 + 16 records at K = 100 / 200, 8 + 8 random 50% at K = 100 / 200, the
3.94M record). Grid 8192. Deterministic.

    python3 experiments/058_open_visit_depth.py
Writes results/058_open_visit_depth.json.
"""
import importlib.util, json, pathlib, random, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import clean_open_timeline, state_snapshots

_spec = importlib.util.spec_from_file_location("e042", ROOT / "experiments/042_transplant_radius.py")
e042 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e042)

SIZE = 8192
EVERY = 100
CAP = 128
TAIL = 1000
CONDS = ("ant", "r3_6", "r20_30")
LEVELS = (13, 26, 52, 104, 208, 312, 520)
OUT = ROOT / "results/058_open_visit_depth.json"


def visits(tl, end):
    """Clean-open visits of one orbit segment [0, end): returns counts of visits whose
    longest periodic stretch reaches >= L (per LEVELS), split by final flag."""
    t, c, m = tl["t"], tl["corridor"], tl["match"]
    n = len(t)
    op = [x >= CAP for x in c]
    out = dict(visits=0, final=0, nonfinal_ge=[0] * len(LEVELS), final_ge=[0] * len(LEVELS),
               final_maxmatch=[], open_samples=0, samples=sum(1 for x in t if x < end))
    i = 0
    while i < n:
        if not op[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and op[j + 1]:
            j += 1
        final = j == n - 1
        if t[i] >= end and not final:  # visits opening after the onset count only if they carry the highway
            i = j + 1
            continue
        mm = max(m[i + 1:j + 2]) if i + 1 < n else m[i]
        out["visits"] += 1
        out["open_samples"] += sum(1 for k in range(i, j + 1) if t[k] < end)
        key = "final_ge" if final else "nonfinal_ge"
        for q, L in enumerate(LEVELS):
            out[key][q] += mm >= L
        if final:
            out["final"] += 1
            out["final_maxmatch"].append(mm)
        i = j + 1
    return out


def analyse(args):
    label, K, pat, rec054, rec052 = args
    T = rec054["T"]
    tl = clean_open_timeline(pat, T + TAIL, EVERY, cap=CAP, size=SIZE, track_match=True)
    natural = visits(tl, T)
    times = [s["t"] for s in rec054["samples"]]
    snaps = state_snapshots(pat, times, size=SIZE)
    pert = {cond: [] for cond in CONDS}
    for k, s in enumerate(rec054["samples"]):
        _, _, _, cells, vis = snaps[s["t"]]
        S = set(cells)
        for cond in CONDS:
            c = tuple(rec052["samples"][k]["tr"][cond]["cell"])
            on = s["pert"][cond]["onset"]
            new = [b for b in cells if b != c] if c in S else cells + [c]
            tlp = clean_open_timeline(new, on + TAIL, EVERY, visited=vis + [c], cap=CAP, size=SIZE, track_match=True)
            pert[cond].append(visits(tlp, on))
    return dict(label=label, K=K, T=T, natural=natural, pert=pert)


def add(a, b):
    if not a:
        return dict(visits=b["visits"], final=b["final"], nonfinal_ge=list(b["nonfinal_ge"]), final_ge=list(b["final_ge"]),
                    open_samples=b["open_samples"], samples=b["samples"])
    return dict(visits=a["visits"] + b["visits"], final=a["final"] + b["final"],
                nonfinal_ge=[x + y for x, y in zip(a["nonfinal_ge"], b["nonfinal_ge"])],
                final_ge=[x + y for x, y in zip(a["final_ge"], b["final_ge"])],
                open_samples=a["open_samples"] + b["open_samples"], samples=a["samples"] + b["samples"])


def pert_total(c):
    tot = {}
    for cond in CONDS:
        for v in c["pert"][cond]:
            tot = add(tot, v)
    return tot


def shares(d):
    """Share of visits reaching >= L (all visits, final included) and conversions."""
    V = d["visits"]
    ge = [a + b for a, b in zip(d["nonfinal_ge"], d["final_ge"])]
    s = {f"ge{L}": round(g / V, 5) if V else None for L, g in zip(LEVELS, ge)}
    conv = {}
    for a, b in ((104, 208), (104, 312), (208, 312), (312, "final"), (104, "final")):
        ga = ge[LEVELS.index(a)]
        gb = d["final"] if b == "final" else ge[LEVELS.index(b)]
        conv[f"{b}_given_{a}"] = round(gb / ga, 4) if ga else None
    return dict(visits=V, final=d["final"], success_per_visit=round(d["final"] / V, 5) if V else None,
                visits_per_1M=round(1e6 * V / (d["samples"] * EVERY), 1) if d["samples"] else None,
                mean_visit_steps=round(EVERY * d["open_samples"] / V) if V else None,
                counts_ge=dict(zip(map(str, LEVELS), ge)), share_ge=s, conversion=conv)


def ratio_stat(N, P, key):
    """natural / perturbed ratio of a per-visit share."""
    def get(d):
        V = d["visits"]
        if not V:
            return None
        if key == "final":
            return d["final"] / V
        q = LEVELS.index(key)
        return (d["nonfinal_ge"][q] + d["final_ge"][q]) / V
    a, b = get(N), get(P)
    return a / b if a is not None and b else None


def boot(g, n=2000):
    rng = random.Random(58)
    tot = [(c["natural"], pert_total(c)) for c in g]

    def r(sample):
        N, Pt = {}, {}
        for a, b in sample:
            N, Pt = add(N, a), add(Pt, b)
        return {str(k): ratio_stat(N, Pt, k) for k in (26, 52, 104, 208, 312, "final")}

    pt = r(tot)
    bs = [r([rng.choice(tot) for _ in tot]) for _ in range(n)] if len(g) > 1 else []
    out = {}
    for k, v0 in pt.items():
        v = sorted(b[k] for b in bs if b[k] is not None)
        out[k] = dict(point=round(v0, 3) if v0 is not None else None,
                      ci90=[round(v[int(0.05 * len(v))], 3), round(v[int(0.95 * len(v)) - 1], 3)] if v else None)
    return out


def summ(g):
    N = {}
    for c in g:
        N = add(N, c["natural"])
    d = dict(n_cases=len(g), natural=shares(N))
    Pall = {}
    for cond in CONDS:
        P = {}
        for c in g:
            for v in c["pert"][cond]:
                P = add(P, v)
        d[cond] = shares(P)
        Pall = add(Pall, P)
    d["perturbed_pooled"] = shares(Pall)
    d["ratio_natural_over_perturbed"] = boot(g)
    d["natural_final_maxmatch"] = [c["natural"]["final_maxmatch"] for c in g]
    return d


def main():
    r054 = {c["label"]: c for c in json.load(open(ROOT / "results/054_inplace_nucleations.json"))["cases"]}
    r052 = {c["label"]: c for c in json.load(open(ROOT / "results/052_inplace_flip.json"))["cases"]}
    cs = [(lab, K, pat, r054[lab], r052[lab]) for lab, K, pat in e042.cases()]
    cs.sort(key=lambda a: -a[3]["T"])  # longest first for load balance
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    # sanity: every orbit should end in exactly one final visit (its highway runs on open ground)
    finals = [o["natural"]["final"] for o in out] + [v["final"] for o in out for cond in CONDS for v in o["pert"][cond]]
    print("orbits with exactly one final visit:", sum(f == 1 for f in finals), "/", len(finals))
    summary = {}
    for name, keep in (("record_K100", lambda o: o["label"].startswith("record") and o["K"] == 100),
                       ("record_K200", lambda o: o["label"].startswith("record") and o["K"] == 200),
                       ("top_3.94M", lambda o: o["label"].startswith("top")),
                       ("random_K100", lambda o: o["label"].startswith("random") and o["K"] == 100),
                       ("random_K200", lambda o: o["label"].startswith("random") and o["K"] == 200)):
        summary[name] = summ([o for o in out if keep(o)])
        s = summary[name]
        print(name, "nat", json.dumps(s["natural"]), "\n   pert", json.dumps(s["perturbed_pooled"]),
              "\n   ratio", json.dumps(s["ratio_natural_over_perturbed"]))
    cases = [dict(label=o["label"], K=o["K"], T=o["T"], natural=o["natural"], perturbed=pert_total(o)) for o in out]
    json.dump(dict(params=dict(SIZE=SIZE, EVERY=EVERY, CAP=CAP, TAIL=TAIL, CONDS=CONDS, LEVELS=LEVELS, h=8, m0=10, box=16,
                               clean_frac=0.75, source="054 cases/samples, 052 flipped cells"),
                   final_visit_check=[sum(f == 1 for f in finals), len(finals)], summary=summary, cases=cases),
              open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

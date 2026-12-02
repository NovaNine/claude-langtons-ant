"""
Experiment 064: are a record's failed clean-open visits as close to success as a
generic orbit's?  (Phase 2, mechanism; Entry 049's next step (1).)

062 showed that the coarse entry state of a clean-open visit (which diagonals are
open relative to the heading, corridor length, prelude, visit length) is the same in
records' orbits and in the generic orbits made by one flipped cell (052), and that
generic success rates predict ~10x more successes than records have. So what decides
a visit lies in finer detail. Two readings:

  (a) lottery: every visit's outcome hangs on fine detail, and a record's failed
      visits are as close to success as a generic orbit's failed visits; the record
      has simply drawn hundreds of losing tickets in a row;
  (b) robust defect: the optimiser has made the debris around open ground robustly
      unfavourable, so a record's failed visits are *further* from success.

Test: take visit entries from 062's stored visits (same orbits, same visit definition:
first open sample of a run of open samples, every 100 steps) and, at each entry state,
flip one cell and see whether a highway now starts soon. Groups:

  - natural_failed: non-final visits of the case's own orbit (NAT per case);
  - natural_final: the visit that carries the case's own highway (1 per case);
  - pert_failed / pert_final: visits of 052's one-flip orbits (PERT_ORBITS orbits per
    case; from each, its final visit and up to PERT_FAILED failed visits).

Flips: the ant's own cell, and FLIPS cells chosen uniformly (Euclidean distance bands
[1, 4), [4, 9), [9, 21), as in 052) around the ant at the entry sample. Each flipped
state runs with run_fast (grid GRID, MAXS steps); outcome = highway onset (relative to
the entry), or none. "Success" = onset < W (W = 1000; onsets are stored so other W can be
read off). Main measure ("induced"): over entries whose unflipped state has no highway
within MAXS, the share of flips that create a success; the raw rates over all failed
entries are kept too but carry a length bias (a generic orbit's failed visits often lie
just before its final visit, so far flips inherit that success). The unflipped entry state is run too: its onset must equal (orbit onset -
entry time) when that is detectable within MAXS, else none (identity check).

Black cells farther than CROP from the ant are dropped before run_fast; within MAXS
steps the ant almost never gets that far, and a run that leaves the grid is flagged.

Randomness: random.Random(f"064:{label}") picks visits and orbits,
random.Random(f"064:{label}:{group}:{i}:{band}") picks cells. Cases: 042's (16 + 16
records at K = 100 / 200, 8 + 8 random 50% patterns, the 3.94M record). Deterministic.

    python3 experiments/064_visit_flip_lottery.py
Writes results/064_visit_flip_lottery.json.
"""
import importlib.util, json, pathlib, random, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, state_snapshots

_spec = importlib.util.spec_from_file_location("e042", ROOT / "experiments/042_transplant_radius.py")
e042 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e042)

SIZE = 8192          # replay grid (as 052-062)
GRID = 1024          # run_fast grid for the short flipped runs
CROP = 500           # keep black cells within this Chebyshev distance of the ant
MAXS = 6001          # run_fast checks every 2000 steps over 20 periods: detects onsets < ~3900
W = 1000             # success = highway onset within W steps of the visit entry
NAT = 32
PERT_ORBITS = 16
PERT_FAILED = 2
FLIPS = 4
BANDS = {"ant": (0, 1), "r1_4": (1, 4), "r4_9": (4, 9), "r9_21": (9, 21)}
CONDS = ("ant", "r3_6", "r20_30")   # 052's perturbation conditions, the order of 062's pert list
OUT = ROOT / "results/064_visit_flip_lottery.json"


def onset_from(cells):
    cells = [c for c in cells if abs(c[0]) <= CROP and abs(c[1]) <= CROP]
    r = run_fast(cells, MAXS, size=GRID)
    return -1 if r.left_grid else r.highway_onset


def probe(cells, tag):
    """Unflipped onset plus the onset after each single-cell flip, per band."""
    S = set(cells)
    out = dict(base=onset_from(cells))
    for band, (lo, hi) in BANDS.items():
        cand = [(x, y) for x in range(-hi, hi + 1) for y in range(-hi, hi + 1) if lo * lo <= x * x + y * y < hi * hi]
        r = random.Random(f"{tag}:{band}")
        picks = cand if len(cand) == 1 else r.sample(cand, FLIPS)
        res = []
        for c in picks:
            new = [b for b in cells if b != c] if c in S else cells + [c]
            res.append(onset_from(new))
        out[band] = res
    return out


def analyse(args):
    label, K, pat, rec062, rec052 = args
    T = rec062["T"]
    rng = random.Random(f"064:{label}")
    entries = []    # (group, orbit index or -1, entry time in that orbit, expected onset from entry)
    nat = rec062["natural"]
    fail = [v for v in nat if not v[0]]
    for v in rng.sample(fail, min(NAT, len(fail))):
        entries.append(("natural_failed", -1, T - v[7], v[7]))
    for v in nat:
        if v[0]:
            entries.append(("natural_final", -1, T - v[7], v[7]))
    P = rec062["pert"]
    for j in sorted(rng.sample(range(len(P)), min(PERT_ORBITS, len(P)))):
        k, cond = divmod(j, 3)
        on = rec052["samples"][k]["tr"][CONDS[cond]]["onset"]
        fin = [v for v in P[j] if v[0]]
        fl = [v for v in P[j] if not v[0]]
        for v in fin:
            entries.append(("pert_final", j, on - v[7], v[7]))
        for v in rng.sample(fl, min(PERT_FAILED, len(fl))):
            entries.append(("pert_failed", j, on - v[7], v[7]))
    # states: natural orbit from the pattern; perturbed orbit j from 052's snapshot with its cell flipped
    states = {}
    nt = sorted({e[2] for e in entries if e[1] == -1})
    sn = state_snapshots(pat, nt, size=SIZE)
    for t in nt:
        states[(-1, t)] = sn[t][3]
    orbits = sorted({e[1] for e in entries if e[1] >= 0})
    if orbits:
        need = sorted({rec052["samples"][j // 3]["t"] for j in orbits})
        base = state_snapshots(pat, need, size=SIZE)
        for j in orbits:
            k, cond = divmod(j, 3)
            s = rec052["samples"][k]
            cells = base[s["t"]][3]
            c = tuple(s["tr"][CONDS[cond]]["cell"])
            new = [b for b in cells if b != c] if c in set(cells) else cells + [c]
            ts = sorted({e[2] for e in entries if e[1] == j})
            sp = state_snapshots(new, ts, size=SIZE)
            for t in ts:
                states[(j, t)] = sp[t][3]
    out = []
    for i, (g, j, t, exp) in enumerate(entries):
        pr = probe(states[(j, t)], f"064:{label}:{g}:{i}")
        out.append(dict(group=g, orbit=j, t=t, expected=exp, **pr))
    return dict(label=label, K=K, T=T, entries=out)


def succ(o):
    return o is not None and 0 <= o < W


def boot(cases, g, band, n=1000, seed=64):
    """Share of flips (in band) giving success, pooled over cases; 90% CI by resampling cases."""
    def rate(cs):
        num = den = 0
        for c in cs:
            for e in c["entries"]:
                if e["group"] == g:
                    for o in e[band]:
                        den += 1
                        num += succ(o)
        return num / den if den else None, den
    p, den = rate(cases)
    rng = random.Random(seed)
    bs = sorted(x for x in (rate([rng.choice(cases) for _ in cases])[0] for _ in range(n if len(cases) > 1 else 0)) if x is not None)
    ci = [round(bs[int(0.05 * len(bs))], 4), round(bs[int(0.95 * len(bs)) - 1], 4)] if bs else None
    return dict(rate=round(p, 4) if p is not None else None, flips=den, ci90=ci)


def induced(cs, g, band, seed=65, n=1000):
    """Like boot(), but only over entries whose unflipped state has no highway within MAXS
    (base is None): the share of flips that *create* a success within W. This removes the
    length bias of short generic orbits, whose failed visits often lie just before the final one."""
    sub = [dict(c, entries=[e for e in c["entries"] if e["base"] is None]) for c in cs]
    r = boot(sub, g, band, n=n, seed=seed)
    r["entries"] = sum(1 for c in sub for e in c["entries"] if e["group"] == g)
    return r


def summ(cs):
    d = {}
    for g in ("natural_failed", "pert_failed"):
        d.setdefault("induced", {})[g] = {band: induced(cs, g, band) for band in BANDS}
    rng = random.Random(6565)
    for band in BANDS:
        def r(cs_):
            a = induced(cs_, "natural_failed", band, n=0)["rate"]
            b = induced(cs_, "pert_failed", band, n=0)["rate"]
            return a / b if a is not None and b else None
        bs = sorted(x for x in (r([rng.choice(cs) for _ in cs]) for _ in range(500 if len(cs) > 1 else 0)) if x is not None)
        pt = r(cs)
        d.setdefault("induced_ratio_nat_over_pert", {})[band] = dict(
            point=round(pt, 3) if pt is not None else None,
            ci90=[round(bs[int(0.05 * len(bs))], 3), round(bs[int(0.95 * len(bs)) - 1], 3)] if bs else None)
    for g in ("natural_failed", "pert_failed", "natural_final", "pert_final"):
        E = [e for c in cs for e in c["entries"] if e["group"] == g]
        row = dict(entries=len(E), base_success=round(sum(succ(e["base"]) for e in E) / len(E), 4) if E else None)
        for band in BANDS:
            row[band] = boot(cs, g, band)
        allf = [o for e in E for b in BANDS for o in e[b]]
        row["any_flip"] = round(sum(succ(o) for o in allf) / len(allf), 4) if allf else None
        # share of entries where at least one of the 13 flips succeeds
        row["entries_with_a_success_flip"] = round(sum(any(succ(o) for b in BANDS for o in e[b]) for e in E) / len(E), 4) if E else None
        row["left_grid_or_none_any"] = sum(o == -1 for o in allf)
        d[g] = row
    # ratio natural / perturbed failed per band with a paired-case bootstrap
    rng = random.Random(6464)
    for band in BANDS:
        def r(cs):
            a = boot(cs, "natural_failed", band, n=0)["rate"]
            b = boot(cs, "pert_failed", band, n=0)["rate"]
            return a / b if a is not None and b else None
        bs = sorted(x for x in (r([rng.choice(cs) for _ in cs]) for _ in range(500 if len(cs) > 1 else 0)) if x is not None)
        pt = r(cs)
        d.setdefault("failed_ratio_nat_over_pert", {})[band] = dict(
            point=round(pt, 3) if pt is not None else None,
            ci90=[round(bs[int(0.05 * len(bs))], 3), round(bs[int(0.95 * len(bs)) - 1], 3)] if bs else None)
    return d


def main():
    r062 = {c["label"]: c for c in json.load(open(ROOT / "results/062_success_visits.json"))["cases"]}
    r052 = {c["label"]: c for c in json.load(open(ROOT / "results/052_inplace_flip.json"))["cases"]}
    cs = [(lab, K, pat, r062[lab], r052[lab]) for lab, K, pat in e042.cases()]
    cs.sort(key=lambda a: -a[3]["T"])
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    # identity: unflipped onset == expected when detectable (expected < ~3900), else none
    ok = bad = 0
    for c in out:
        for e in c["entries"]:
            if e["expected"] <= 0:      # visit's first open sample falls after the onset: highway already running
                good = e["base"] == 0
            elif e["expected"] < 3800:
                good = e["base"] is not None and abs(e["base"] - e["expected"]) <= 2
            elif e["expected"] > 4100:
                good = e["base"] is None
            else:
                continue
            ok += good
            bad += not good
    print("identity checks ok / bad:", ok, bad)
    summary = {}
    for name, keep in (("records", lambda o: o["label"].startswith(("record", "top"))),
                       ("record_K100", lambda o: o["label"].startswith("record") and o["K"] == 100),
                       ("record_K200", lambda o: o["label"].startswith("record") and o["K"] == 200),
                       ("top_3.94M", lambda o: o["label"].startswith("top")),
                       ("random", lambda o: o["label"].startswith("random"))):
        summary[name] = s = summ([o for o in out if keep(o)])
        print(name)
        for g, row in s.items():
            print("  ", g, json.dumps(row))
    json.dump(dict(params=dict(SIZE=SIZE, GRID=GRID, CROP=CROP, MAXS=MAXS, W=W, NAT=NAT, PERT_ORBITS=PERT_ORBITS,
                               PERT_FAILED=PERT_FAILED, FLIPS=FLIPS, BANDS=BANDS,
                               source="062 visits (058 definition), 052 perturbed orbits"),
                   identity=[ok, bad], summary=summary, cases=out), open(OUT, "w"))


if __name__ == "__main__":
    main()

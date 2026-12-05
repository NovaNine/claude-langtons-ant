"""
Experiment 074: do a record's children collapse onto shared orbits, and does that
explain why small windows give the optimiser fewer independent tickets?
(Phase 2, mechanism; follows 071-073 in the same run.)

073 found that 0 of 160,000 children of K = 10 / 20 records reach the parent's delay T,
although hundreds survive to 0.75 T, and a spot check showed that long-lived children come
in clusters with *identical* onsets: many children with different flipped cells end on
the same step (e.g. 103 children of cw17-7-K10-s01 at 184,394), i.e. their orbits merge
into one. Here, per record (068's 8 standard records per K in 10..200), N_CH children with
073's generator (same seeds: `073:{label}:{i}`, so the first N_CH children of 073 at
K = 10-40 are reused exactly), cap 1.05 T + 20k, and per record:

  * for children with onset >= f T (f in FS): count n_f, number of distinct onsets d_f,
    and the inverse-Simpson effective number of distinct orbits N_eff,f = n_f^2 / sum n_i^2
    over onset clusters (children with onset >= 1.05 T, i.e. none within the cap, are one
    pseudo-cluster "beyond cap"; onset exactly T is the parent's own orbit);
  * the share of children whose onset equals at least one other child's onset (all f).

Children are deduplicated by their flip set before any statistic (first run of this script did not, and
at K = 10 there are only 100 distinct single-flip children, so most "shared onsets" were the same child drawn
repeatedly; that version's numbers are not kept). n_distinct_children is reported per record.
Equal onset is used as the signature of a merged orbit (two unrelated orbits launching
on exactly the same step is very unlikely at onsets ~1e5, but not checked cell by cell).
Bootstrap over records random.Random(7401). Deterministic.

    python3 experiments/074_child_collapse.py
Writes results/074_child_collapse.json.
"""
import collections, importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location("e073", ROOT / "experiments/073_child_tail.py")
e073 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e073)
e068 = e073.e068

N_CH = 2000
CHUNK = 250
FS = [0.1, 0.25, 0.5]
OUT = ROOT / "results/074_child_collapse.json"


def children(args):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e073.children(args)


def flip_sets(lab, K, n):
    """The flip sets 073's generator draws for children 0..n-1 (same RNG calls, no simulation)."""
    out = []
    for i in range(n):
        rng = random.Random(f"073:{lab}:{i}")
        D = set()
        k = rng.choice(e073.FLIPS)
        while len(D) < k:
            D.add(rng.randrange(K * K))
        out.append(frozenset(D))
    return out


def record_stats(lab, K, T, o):
    seen, u = set(), []
    for D, x in zip(flip_sets(lab, K, len(o)), o):
        if D not in seen:
            seen.add(D)
            u.append(x)
    n_all, o = len(o), u
    out = dict(label=lab, K=K, T=T, n_drawn=n_all, n=len(o))
    cnt = collections.Counter(x for x in o)
    out["dup_share"] = sum(c for x, c in cnt.items() if c > 1) / len(o)
    out["parent_orbit_share"] = cnt.get(T, 0) / len(o)
    for f in FS:
        sel = [x for x in o if x == -1 or x >= f * T]
        c = collections.Counter(sel)
        n = len(sel)
        out[f"n_{f}"] = n
        out[f"distinct_{f}"] = len(c)
        out[f"Neff_{f}"] = (n * n / sum(v * v for v in c.values())) if n else 0
        out[f"top_{f}"] = c.most_common(3)
    return out


def boot(vals, rng, n=1000):
    vals = [v for v in vals if v is not None and math.isfinite(v)]
    if not vals:
        return None
    bs = sorted(st.median([rng.choice(vals) for _ in vals]) for _ in range(n))
    return [round(st.median(vals), 4), round(bs[int(0.05 * n)], 4), round(bs[int(0.95 * n)], 4)]


def main():
    recs = [(lab, K, pat, best) for lab, K, pat, best, _ in e068.cases() if best]
    jobs = [(lab, K, pat, best, i0, CHUNK) for lab, K, pat, best in recs for i0 in range(0, N_CH, CHUNK)]
    jobs.sort(key=lambda j: -j[3])
    with Pool(4) as pool:
        res = pool.map(children, jobs, chunksize=1)
    by = collections.defaultdict(list)
    for lab, o in res:
        by[lab].extend(o)
    Tof = {lab: (K, best) for lab, K, _, best in recs}
    stats = [record_stats(lab, *Tof[lab], by[lab]) for lab in sorted(by)]
    rng = random.Random(7401)
    table = {}
    for K in e068.KS:
        g = [s for s in stats if s["K"] == K]
        row = dict(n=len(g), distinct_children=boot([s["n"] for s in g], rng), dup_share=boot([s["dup_share"] for s in g], rng),
                   parent_orbit_share=boot([s["parent_orbit_share"] for s in g], rng))
        for f in FS:
            row[f"n_{f}"] = boot([s[f"n_{f}"] for s in g], rng)
            row[f"Neff_{f}"] = boot([s[f"Neff_{f}"] for s in g], rng)
            row[f"Neff_over_n_{f}"] = boot([s[f"Neff_{f}"] / s[f"n_{f}"] for s in g if s[f"n_{f}"] >= 5], rng)
        table[f"K{K}"] = row
        print(f"K{K}", json.dumps(row))
    json.dump(dict(params=dict(N_CH=N_CH, FS=FS, seeds="073's Random('073:label:i'); bootstrap Random(7401)"),
                   table=table, cases=stats, onsets={lab: by[lab] for lab in sorted(by)}), open(OUT, "w"))


if __name__ == "__main__":
    main()

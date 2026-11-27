"""
Experiment 054: do records' orbits avoid highways by *rarely nucleating* or by
having their nucleations *blocked*? (Phase 2, mechanism; Entry 042's next step (1).)

052 showed that one flipped cell under the ant sends a record onto a "generic"
orbit whose remaining delay is a median ~10% of the original. Here we count, in
place on the whole grid, every stretch of 104-periodic turning (030's detector,
`ant.sim.periodic_runs`) along

  * the natural orbit of each case from t = 0 to its onset T (+ 1000 steps), and
  * each perturbed orbit of 052 (the same 20 sample times per case and the same
    flipped cells: the ant's own cell `ant`, one cell at rho in [3, 6) `r3_6`,
    one at rho in [20, 30) `r20_30`), from the flip to its onset (+ 1000 steps).

For each orbit segment we report nucleations (runs with >= 3 periods matched,
i.e. 030's "nucleation"; and >= 2 periods as a looser count), how many aborted
(broke before the end) vs the final highway (still running at the end), the
hazard = nucleations per 1M steps, and the abort share. For the natural orbit
the same quantities are restricted to [t, T] for each sample time, so that
natural and perturbed hazards are compared over the same remaining stretch.

Cases: 052's (042's): 16 K=100 + 16 K=200 3000-gen records, 8 + 8 random 50%
patterns at those K, the 3.94M record. No randomness beyond 052's stored choices.
Grid 8192.

    python3 experiments/054_inplace_nucleations.py
Writes results/054_inplace_nucleations.json. Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import HIGHWAY_PERIOD as P, local_snapshots, periodic_runs

_spec = importlib.util.spec_from_file_location("e042", ROOT / "experiments/042_transplant_radius.py")
e042 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e042)

SIZE = 8192
TAIL = 1000
CONDS = ("ant", "r3_6", "r20_30")
OUT = ROOT / "results/054_inplace_nucleations.json"


def runs_of(cells, n):
    """All >= 2-period periodic runs of an orbit over n steps: list of
    (t_start, periods_matched, aborted)."""
    r = periodic_runs(cells, n, 0, min_periods=2, size=SIZE)
    out = [(t0, m / P, True) for (t0, m, _) in r["runs"]]
    if r["open_run"]:
        t0, m, _ = r["open_run"]
        out.append((t0, m / P, False))
    return out


def analyse(args):
    label, K, pat, rec052 = args
    T = rec052["T"]
    nat = runs_of(pat, T + TAIL)
    times = [s["t"] for s in rec052["samples"]]
    snaps = local_snapshots(pat, times, None, size=SIZE)
    samples = []
    for s in rec052["samples"]:
        t = s["t"]
        cells = snaps[t][3]
        S = set(cells)
        nat_seg = [(t0 - t, p, a) for (t0, p, a) in nat if t0 >= t]
        row = dict(t=t, remaining=T - t, natural=nat_seg, pert={})
        for cond in CONDS:
            c = tuple(s["tr"][cond]["cell"])
            on = s["tr"][cond]["onset"]
            new = [b for b in cells if b != c] if c in S else cells + [c]
            row["pert"][cond] = dict(onset=on, runs=runs_of(new, on + TAIL))
        samples.append(row)
    return dict(label=label, K=K, T=T, natural=nat, samples=samples)


def count(runs, minp):
    r = [x for x in runs if x[1] >= minp]
    return len(r), sum(1 for x in r if x[2])


def case_totals(c, minp=3):
    """Per case: (natural aborted, natural final, natural steps, perturbed aborted,
    perturbed final, perturbed steps), perturbed pooled over all conditions/samples."""
    k, a = count(c["natural"], minp)
    pa = pf = ps = 0
    for s in c["samples"]:
        for cond in CONDS:
            p = s["pert"][cond]
            kk, aa = count(p["runs"], minp)
            pa, pf, ps = pa + aa, pf + kk - aa, ps + p["onset"]
    return a, k - a, c["T"], pa, pf, ps


def boot_ratios(g, n=2000):
    """Perturbed / natural ratio of aborted-per-step and of final-per-step rates,
    with a 90% bootstrap CI resampling cases (random.Random(54))."""
    rng = random.Random(54)
    tot = [case_totals(c) for c in g]

    def ratios(sample):
        A = [sum(x[i] for x in sample) for i in range(6)]
        ab = (A[3] / A[5]) / (A[0] / A[2]) if A[0] else None
        fi = (A[4] / A[5]) / (A[1] / A[2]) if A[1] else None
        return ab, fi

    pt = ratios(tot)
    if len(g) < 2:
        return dict(aborted=round(pt[0], 3) if pt[0] else None, final=round(pt[1], 3) if pt[1] else None)
    bs = [ratios([rng.choice(tot) for _ in tot]) for _ in range(n)]
    out = {}
    for j, name in enumerate(("aborted", "final")):
        v = sorted(b[j] for b in bs if b[j] is not None)
        out[name] = dict(point=round(pt[j], 3) if pt[j] else None,
                         ci90=[round(v[int(0.05 * len(v))], 3), round(v[int(0.95 * len(v)) - 1], 3)] if v else None)
    return out


def summ(g):
    d = {}
    # natural orbit over the whole transient (each case once)
    for minp in (2, 3):
        n = ab = 0
        steps = 0
        for c in g:
            k, a = count(c["natural"], minp)
            n, ab, steps = n + k, ab + a, steps + c["T"]
        d[f"natural_whole_p{minp}"] = dict(nucl=n, aborted=ab, per_1M=round(1e6 * n / steps, 3),
                                           aborted_per_1M=round(1e6 * ab / steps, 3),
                                           abort_share=round(ab / n, 3) if n else None)
    # natural over [t, T] vs perturbed over [0, onset'] at the same samples (pooled)
    S = [s for c in g for s in c["samples"]]
    for minp in (2, 3):
        n = ab = steps = 0
        for s in S:
            k, a = count(s["natural"], minp)
            n, ab, steps = n + k, ab + a, steps + s["remaining"]
        d[f"natural_after_t_p{minp}"] = dict(nucl=n, aborted=ab, per_1M=round(1e6 * n / steps, 3),
                                             aborted_per_1M=round(1e6 * ab / steps, 3),
                                             abort_share=round(ab / n, 3) if n else None)
        for cond in CONDS:
            n = ab = steps = 0
            per = []
            for s in S:
                p = s["pert"][cond]
                k, a = count(p["runs"], minp)
                n, ab, steps = n + k, ab + a, steps + p["onset"]
                per.append(a)
            d[f"{cond}_p{minp}"] = dict(nucl=n, aborted=ab, per_1M=round(1e6 * n / steps, 3),
                                        aborted_per_1M=round(1e6 * ab / steps, 3),
                                        abort_share=round(ab / n, 3) if n else None,
                                        share_orbits_no_abort=round(sum(x == 0 for x in per) / len(per), 3),
                                        median_onset=st.median(s["pert"][cond]["onset"] for s in S))
    # lengths (periods) of aborted >= 3-period runs
    nat_len = [p for c in g for (_, p, a) in c["natural"] if a and p >= 3]
    pert_len = [p for s in S for cond in CONDS for (_, p, a) in s["pert"][cond]["runs"] if a and p >= 3]
    d["aborted_len_periods_median"] = dict(natural=round(st.median(nat_len), 1) if nat_len else None,
                                           perturbed=round(st.median(pert_len), 1) if pert_len else None,
                                           n_nat=len(nat_len), n_pert=len(pert_len))
    d["rate_ratios_p3"] = boot_ratios(g)
    d["n_cases"], d["n_samples"] = len(g), len(S)
    d["remaining_median"] = st.median(s["remaining"] for s in S)
    return d


def main():
    r052 = {c["label"]: c for c in json.load(open(ROOT / "results/052_inplace_flip.json"))["cases"]}
    cs = [(lab, K, pat, r052[lab]) for lab, K, pat in e042.cases()]
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    for o, (lab, K, pat, r) in zip(out, cs):
        assert any(not a for (_, _, a) in o["natural"]), lab   # final highway seen as an open run
    summary = {}
    for name, keep in (("record_K100", lambda o: o["label"].startswith("record") and o["K"] == 100),
                       ("record_K200", lambda o: o["label"].startswith("record") and o["K"] == 200),
                       ("top_3.94M", lambda o: o["label"].startswith("top")),
                       ("random_K100", lambda o: o["label"].startswith("random") and o["K"] == 100),
                       ("random_K200", lambda o: o["label"].startswith("random") and o["K"] == 200)):
        summary[name] = summ([o for o in out if keep(o)])
        print(name, json.dumps(summary[name]))
    json.dump(dict(params=dict(SIZE=SIZE, TAIL=TAIL, CONDS=CONDS, source="052 samples and flipped cells"),
                   summary=summary, cases=out), open(OUT, "w"))


if __name__ == "__main__":
    main()

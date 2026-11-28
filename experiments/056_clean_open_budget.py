"""
Experiment 056: is records' selected trait a *time budget* (the orbit rarely puts
the ant in clean ground with an open diagonal) or a *defect of the moment* (it gets
there as often, but does not start a highway)? (Phase 2, mechanism; Entry 043's
next step (1).)

054 showed that, in place in the same debris cloud, a record's natural orbit and
the generic orbits created by one flipped cell abort highway attempts at the same
rate, but the generic orbits launch *successful* highways ~10x more often (~6x
above the length-bias baseline). 037 showed that every surviving highway starts
with the ant clean (box-16 quadrant >= 75% pristine) facing an open diagonal.

Here, for the same orbits as 054 (each case's natural orbit over [0, T); each of
052's perturbed orbits, 20 sample times x 3 flipped cells, from the flip to its own
onset), we sample the ant's state every EVERY steps with
`ant.sim.clean_open_timeline` (clean as 035-037; corridor = longest diagonal strip
of half-width 8, m0 = 10, open if >= CAP cells) and at the first step of every
>= 3-period periodic run of 054 (nucleation). Perturbed orbits start from
`ant.sim.state_snapshots` with the visited mask passed through, so "pristine"
means the same as in the natural run (consistency checked below on the natural
orbit continued from each snapshot).

Per orbit kind we report: share of time clean, clean-open (time budget), and the
nucleation rate per 1M steps *of clean-open time*, split into successful (final
highway) and aborted runs, counting only nucleations whose start is clean-open.
Ratios perturbed / natural with 90% bootstrap CIs over cases (random.Random(56)).
Time accounting is clipped at each orbit's onset (practical lessons).

Cases: 054's (16 + 16 records at K = 100 / 200, 8 + 8 random 50% at K = 100 / 200,
the 3.94M record). Grid 8192. Deterministic.

    python3 experiments/056_clean_open_budget.py
Writes results/056_clean_open_budget.json.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import clean_open_timeline, state_snapshots, local_snapshots

_spec = importlib.util.spec_from_file_location("e042", ROOT / "experiments/042_transplant_radius.py")
e042 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e042)

SIZE = 8192
EVERY = 100
CAP = 128
TAIL = 1000
CONDS = ("ant", "r3_6", "r20_30")
OUT = ROOT / "results/056_clean_open_budget.json"


def tally(tl, runs, end):
    """Time budget and clean-open nucleations of one orbit segment [0, end).
    runs: 054's (t0, periods, aborted) relative to the segment start."""
    reg = [(t, c) for t, c in zip(tl["t"], tl["corridor"]) if t % EVERY == 0 and t < end]
    state = dict(zip(tl["t"], tl["corridor"]))
    nuc = [(t0, a) for (t0, p, a) in runs if p >= 3 and 0 <= t0 < end + TAIL]
    co = [state.get(max(t0, 0), -1) >= CAP for t0, a in nuc]
    op = [c >= CAP for _, c in reg]
    entries = sum(1 for i, o in enumerate(op) if o and (i == 0 or not op[i - 1]))  # clean-open episodes (sample resolution)
    return dict(n=len(reg), clean=sum(c >= 0 for _, c in reg), open=sum(op), entries=entries,
                nuc=len(nuc), nuc_final=sum(1 for (t0, a) in nuc if not a), nuc_aborted=sum(1 for (t0, a) in nuc if a),
                co_final=sum(1 for (x, a), o in zip(nuc, co) if o and not a),
                co_aborted=sum(1 for (x, a), o in zip(nuc, co) if o and a),
                final_clean_open=[o for (x, a), o in zip(nuc, co) if not a])


def analyse(args):
    label, K, pat, rec054, rec052 = args
    T = rec054["T"]
    nat_runs = [tuple(r) for r in rec054["natural"]]
    times = [s["t"] for s in rec054["samples"]]
    chk_times = [t + u for t in times[:2] for u in range(0, 3001, EVERY)]
    tl = clean_open_timeline(pat, T + TAIL, EVERY, extra_times=[max(r[0], 0) for r in nat_runs] + chk_times,
                             cap=CAP, size=SIZE)
    natural = tally(tl, nat_runs, T)
    snaps = state_snapshots(pat, times, size=SIZE)
    ref = local_snapshots(pat, times[:2], None, size=SIZE)
    for t in times[:2]:
        assert sorted(map(tuple, ref[t][3])) == sorted(map(tuple, snaps[t][3])), label
    state = dict(zip(tl["t"], tl["corridor"]))
    samples = []
    for k, s in enumerate(rec054["samples"]):
        t = s["t"]
        _, _, _, cells, vis = snaps[t]
        S = set(cells)
        row = dict(t=t, remaining=T - t, pert={})
        if k < 2:  # consistency: the unperturbed continuation from the snapshot measures what the whole run did
            chk = clean_open_timeline(cells, 3000, EVERY, visited=vis, cap=CAP, size=SIZE)
            row["check_ok"] = [state[t + u] for u in chk["t"]] == chk["corridor"]
        for cond in CONDS:
            c = tuple(s_c for s_c in rec052["samples"][k]["tr"][cond]["cell"])
            on = s["pert"][cond]["onset"]
            runs = [tuple(r) for r in s["pert"][cond]["runs"]]
            new = [b for b in cells if b != c] if c in S else cells + [c]
            tlp = clean_open_timeline(new, on + TAIL, EVERY, extra_times=[max(r[0], 0) for r in runs],
                                      visited=vis + [c], cap=CAP, size=SIZE)
            row["pert"][cond] = tally(tlp, runs, on)
        samples.append(row)
    return dict(label=label, K=K, T=T, natural=natural, samples=samples)


KEYS = ("n", "clean", "open", "entries", "nuc", "nuc_final", "nuc_aborted", "co_final", "co_aborted")


def add(a, b):
    return {k: a.get(k, 0) + b[k] for k in KEYS}


def pert_total(c):
    tot = {}
    for s in c["samples"]:
        for cond in CONDS:
            tot = add(tot, s["pert"][cond])
    return tot


def rates(d):
    steps, op = d["n"] * EVERY, d["open"] * EVERY
    return dict(steps=steps, clean_share=round(d["clean"] / d["n"], 4), open_share=round(d["open"] / d["n"], 4),
                open_steps_per_1M=round(1e6 * d["open"] / d["n"]),
                open_episodes_per_1M=round(1e6 * d["entries"] / steps, 1),
                mean_open_episode_steps=round(op / d["entries"]) if d["entries"] else None,
                final_per_1M=round(1e6 * d["nuc_final"] / steps, 3), aborted_per_1M=round(1e6 * d["nuc_aborted"] / steps, 3),
                co_final_per_1M_open=round(1e6 * d["co_final"] / op, 2) if op else None,
                co_aborted_per_1M_open=round(1e6 * d["co_aborted"] / op, 2) if op else None,
                share_final_starting_clean_open=round(d["co_final"] / d["nuc_final"], 3) if d["nuc_final"] else None,
                **{k: d[k] for k in KEYS})


def boot(g, n=2000):
    """Perturbed / natural ratios of open share and of clean-open final-nucleation
    rate per open step, bootstrap over cases (random.Random(56))."""
    rng = random.Random(56)
    tot = [(c["natural"], pert_total(c)) for c in g]

    def r(sample):
        N, Pt = {}, {}
        for a, b in sample:
            N, Pt = add(N, a), add(Pt, b)
        o = (Pt["open"] / Pt["n"]) / (N["open"] / N["n"]) if N["open"] else None
        f = (Pt["co_final"] / Pt["open"]) / (N["co_final"] / N["open"]) if N["co_final"] and Pt["open"] else None
        return o, f

    pt = r(tot)
    out = {}
    bs = [r([rng.choice(tot) for _ in tot]) for _ in range(n)] if len(g) > 1 else []
    for j, name in enumerate(("open_share", "final_per_open_step")):
        v = sorted(b[j] for b in bs if b[j] is not None)
        out[name] = dict(point=round(pt[j], 3) if pt[j] else None,
                         ci90=[round(v[int(0.05 * len(v))], 3), round(v[int(0.95 * len(v)) - 1], 3)] if v else None)
    return out


def summ(g):
    N = {}
    for c in g:
        N = add(N, c["natural"])
    d = dict(n_cases=len(g), natural=rates(N))
    Pall = {}
    for cond in CONDS:
        P = {}
        for c in g:
            for s in c["samples"]:
                P = add(P, s["pert"][cond])
        d[cond] = rates(P)
        Pall = add(Pall, P)
    d["perturbed_pooled"] = rates(Pall)
    d["ratios"] = boot(g)
    # per-case natural open share vs pooled perturbed open share
    d["per_case_open_share"] = [(c["label"], round(c["natural"]["open"] / c["natural"]["n"], 4),
                                 round(pert_total(c)["open"] / pert_total(c)["n"], 4)) for c in g]
    return d


def main():
    r054 = {c["label"]: c for c in json.load(open(ROOT / "results/054_inplace_nucleations.json"))["cases"]}
    r052 = {c["label"]: c for c in json.load(open(ROOT / "results/052_inplace_flip.json"))["cases"]}
    cs = [(lab, K, pat, r054[lab], r052[lab]) for lab, K, pat in e042.cases()]
    cs.sort(key=lambda a: -a[3]["T"])  # longest first for load balance
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    checks = [s["check_ok"] for o in out for s in o["samples"] if "check_ok" in s]
    print("consistency", sum(checks), "/", len(checks))
    summary = {}
    for name, keep in (("record_K100", lambda o: o["label"].startswith("record") and o["K"] == 100),
                       ("record_K200", lambda o: o["label"].startswith("record") and o["K"] == 200),
                       ("top_3.94M", lambda o: o["label"].startswith("top")),
                       ("random_K100", lambda o: o["label"].startswith("random") and o["K"] == 100),
                       ("random_K200", lambda o: o["label"].startswith("random") and o["K"] == 200)):
        summary[name] = summ([o for o in out if keep(o)])
        print(name, json.dumps({k: v for k, v in summary[name].items() if k != "per_case_open_share"}))
    json.dump(dict(params=dict(SIZE=SIZE, EVERY=EVERY, CAP=CAP, TAIL=TAIL, CONDS=CONDS, h=8, m0=10, box=16,
                               clean_frac=0.75, source="054 runs, 052 flipped cells"),
                   consistency=[sum(checks), len(checks)], summary=summary, cases=out), open(OUT, "w"))


if __name__ == "__main__":
    main()

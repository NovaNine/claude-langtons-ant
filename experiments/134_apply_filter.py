"""
Experiment 134: does the shortfall of 130 (C) appear when the optimiser's filter is applied to unselected patterns? (Follows 132.)

132's `random` parents (chosen for their own onset only) improve under late flips at ~0.85 of the predicted rate, finished records at ~0.1.
Here each random parent is filtered by hand: flip 1-3 cells its ant reaches after 0.3 of its onset (the first uniform among them, the others later);
if the child lives longer it replaces the parent; stop after F failures in a row. The survivors are then tested exactly as in 130 / 132,
with other random flips. F = 30 and 300 (both arms start from the same parents; the F = 300 climb continues the F = 30 one). If selection is
the cause, the ratio improved / expected should fall towards the records' 0.1 as F grows. The test draws use a different seed, but with few
late cells its single flips overlap those the climb tried; `new` therefore counts only 2- and 4-cell test flips never tried in the climb.

    python3 experiments/134_apply_filter.py
Writes results/134_apply_filter.json. Seeds: Random("134:climb:label"), 130's Random("130:fixed:" + label|F); bootstrap Random(134). Deterministic.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
_s = importlib.util.spec_from_file_location("e132", ROOT / "experiments/132_unselected_long_runs.py")
e132 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(e132)
e130 = e132.e130
STOPS = (30, 300)


def climb(par):
    _, label, K, T, h = par
    m, rng, tried, out = int(h, 16), random.Random("134:climb:" + label), set(), []
    fails = steps = evals = 0
    fa = e130.arrivals(m, K, T)
    for F in STOPS:
        while fails < F:
            cells = sorted(c for c, t in fa.items() if t >= .3 * T)
            if not cells:
                fails = F
                break
            c = rng.choice(cells)
            later = sorted(x for x, t in fa.items() if t > fa[c])
            S = [c] + rng.sample(later, min(rng.randint(0, 2), len(later)))
            child = e130.flip(m, S)
            O, evals = e130.onset(child, K), evals + 1
            tried.add(child)
            if O and O > T:
                m, T, fails, steps = child, O, 0, steps + 1
                fa = e130.arrivals(m, K, T)
            else:
                fails += 1
        lab = f"{label}|F{F}"
        d = e130.fixed((f"filtered F={F}", lab, K, T, format(m, "x")))
        d["rows"] = [r + (e130.flip(m, s) not in tried,) for r, s in zip(d["rows"], e132.draws(m, K, T, lab))]
        d.update(T0=par[3], steps=steps, evals=evals, hex=format(m, "x"))
        out.append(d)
    return out


def main():
    P = [tuple(p) for p in json.load(open(ROOT / "results/132_parents.json"))["parents"] if p[0] == "random"]
    e130.run_fast([]), e130.Tracer()
    with Pool(4) as pool:
        D = [d for r in pool.imap(climb, sorted(P, key=lambda p: -p[2]), chunksize=1) for d in r]
    rng, out = random.Random(134), {}
    for F in STOPS:
        for K in (40, 60, 100, None):
            G = [d for d in D if d["group"] == f"filtered F={F}" and K in (None, d["K"])]
            new = [dict(d, rows=[r for r in d["rows"] if r[0] == 0 or (r[1] > 1 and r[5])]) for d in G]
            r = out[f"F={F} K={K or 'all'}"] = dict(e132.measure(G, rng), T0_median=st.median(d["T0"] for d in G), climb_steps=st.median(d["steps"] for d in G), climb_evals=st.median(d["evals"] for d in G))
            q = r["new"] = e132.measure(new, rng)
            print(F, K, "T", r["T0_median"], "->", r["T_median"], "steps", r["climb_steps"], "evals", r["climb_evals"], "parents", r["parents"], "improved", r["improved"], "/", r["children"], "expected", round(r["expected"], 1),
                  "ratio", round(r["ratio"], 3), [round(x, 3) for x in r["ratio_ci90"]], "| new:", q["improved"], round(q["expected"], 1), round(q["ratio"], 3), [round(x, 3) for x in q["ratio_ci90"]], "with improver", r["parents_with_improver"])
    json.dump(dict(table=out, raw=D), open(ROOT / "results/134_apply_filter.json", "w"))


if __name__ == "__main__":
    main()

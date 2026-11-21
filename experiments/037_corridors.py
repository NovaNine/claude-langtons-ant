"""
Experiment 037: open diagonal corridors (Phase 2, mechanism; Entry 034's next
step, part 1).

Entry 034's hypothesis, "porous debris without open corridors": records give the
ant clean pockets as often as random patterns do, but a highway started in a
record's pocket runs into debris after ~10-30 cells. Test it with a direct
measure, ant.sim.diagonal_corridors: the distance m along each diagonal from the
ant (skipping the first M0 = 4 diagonal cells) to the first non-pristine cell
inside a strip |i - j| <= h (h = 4 and 8), capped at CAP = 256.

Same 97 cases as 029/030/032/035 (16 3000-gen job bests at K = 10, 40, 100, 200;
8 random 50% patterns per K, random.Random(29); the empty grid). Samples:
  - regular, every EVERY = 100 steps over [0, T) (T = onset);
  - at every nucleation found by 030 (aborted >= 3-period runs and the final
    highway): at its first step t0, at t0 + 3*104 (to get its direction from the
    displacement), and for aborted runs at the step it broke, tb = t0 + 104 +
    matched steps.

Questions: (a) at clean samples (cleanest box-16 quadrant >= 75% pristine, 032's
definition), are records' corridors shorter than random patterns', also at equal
depth? (b) do aborted runs break where their own corridor ends (travel along
their diagonal at tb vs corridor at t0)? (c) do final highways leave along an
open (capped) corridor?

    python3 experiments/037_corridors.py [M0]
Writes results/037_corridors.json (M0 = 4) or results/037_corridors_m0_<M0>.json.
Deterministic, ~30 s on 4 cores.
"""
import importlib.util, json, pathlib, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import diagonal_corridors, HIGHWAY_PERIOD as P

_spec = importlib.util.spec_from_file_location("e032", ROOT / "experiments/032_nucleation_environment.py")
e032 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e032)

EVERY = 100
HW = (4, 8)
M0 = int(sys.argv[1]) if len(sys.argv) > 1 else 4  # skip distance; 10 is the robustness re-run
CAP, BOX = 256, 16
OUT = ROOT / ("results/037_corridors.json" if M0 == 4 else f"results/037_corridors_m0_{M0}.json")
CLEAN = int(0.75 * BOX * BOX)
KS = e032.KS
QUADS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
DEPTH_BINS = ((-10 ** 9, 0), (0, 10), (10, 25), (25, 50), (50, 10 ** 9))


def depth(x, y, K):
    return e032.depth(x, y, K)


def analyse(args):
    label, K, pat, T, nucs = args
    reg = list(range(0, T, EVERY))
    times = set(reg)
    for t0, matched, brk in nucs:
        times.update((t0, t0 + 3 * P))
        if brk is not None:
            times.add(t0 + P + matched)
    env = diagonal_corridors(pat, sorted(times), half_widths=HW, m0=M0, cap=CAP, box=BOX)
    samples = []
    for t in reg:
        x, y, best, cor = env[t]
        samples.append((best >= CLEAN, depth(x, y, K), [max(c[k] for c in cor) for k in range(len(HW))],
                        [sum(c[k] >= CAP for c in cor) for k in range(len(HW))]))
    events = []
    for t0, matched, brk in nucs:
        x0, y0, best0, cor0 = env[t0]
        x1, y1, _, _ = env[t0 + 3 * P]
        sx, sy = (1 if x1 > x0 else -1), (1 if y1 > y0 else -1)
        q = QUADS.index((sx, sy))
        ev = dict(t0=t0, final=brk is None, periods=matched // P + 1, depth0=depth(x0, y0, K), clean0=best0 >= CLEAN,
                  own_corridor=cor0[q], own_corridor_3P=env[t0 + 3 * P][3][q], best_corridor=[max(c[k] for c in cor0) for k in range(len(HW))],
                  own_is_best_h8=cor0[q][-1] == max(c[-1] for c in cor0))
        if brk is not None:
            xb, yb, _, _ = env[t0 + P + matched]
            ev["travel_at_break"] = ((xb - x0) * sx + (yb - y0) * sy) / 2
        events.append(ev)
    return dict(label=label, K=K, onset=T, samples=samples, events=events)


def qs(v, ps=(0.25, 0.5, 0.75, 0.9)):
    v = sorted(v)
    return [v[min(len(v) - 1, int(p * len(v)))] for p in ps] if v else None


def pool(g):
    T = sum(c["onset"] for c in g)
    S = [s for c in g for s in c["samples"]]
    C = [s for s in S if s[0]]
    d = dict(n_cases=len(g), total_steps=T, n_samples=len(S), clean_share=round(len(C) / len(S), 4))
    for k, h in enumerate(HW):
        cv = [s[2][k] for s in C]
        d[f"h{h}_clean_corridor_q25_50_75_90"] = qs(cv)
        d[f"h{h}_clean_share_open"] = round(sum(v >= CAP for v in cv) / len(cv), 4) if cv else None
        d[f"h{h}_open_samples_per_1M_steps"] = round(1e6 * EVERY * sum(v >= CAP for v in cv) / T / EVERY, 2)
        d[f"h{h}_clean_open_quadrants_share_0_1_2_3_4"] = [round(sum(s[3][k] == n for s in C) / len(C), 4)
                                                            for n in range(5)] if C else None
        d[f"h{h}_clean_mean_open_quadrants"] = round(st.mean(s[3][k] for s in C), 3) if C else None
        d[f"h{h}_clean_share_ge32"] = round(sum(v >= 32 for v in cv) / len(cv), 4) if cv else None
        byd = {}
        for lo, hi in DEPTH_BINS:
            sel = [s[2][k] for s in C if lo <= s[1] < hi]
            byd[f"{lo if lo > -10 ** 9 else '-inf'}..{hi if hi < 10 ** 9 else 'inf'}"] = dict(
                n=len(sel), median=st.median(sel) if sel else None, q90=qs(sel, (0.9,))[0] if sel else None,
                share_open=round(sum(v >= CAP for v in sel) / len(sel), 4) if sel else None)
        d[f"h{h}_clean_corridor_by_depth"] = byd
    E = [e for c in g for e in c["events"]]
    fin = [e for e in E if e["final"]]
    ab = [e for e in E if not e["final"]]
    d["final_n"] = len(fin)
    for k, h in enumerate(HW):
        n_open = sum(s[2][k] >= CAP for s in C)
        d[f"h{h}_nucleations_per_1M_open_steps"] = round(1e6 * len(E) / (EVERY * n_open), 2) if n_open else None
        d[f"h{h}_finals_per_1M_open_steps"] = round(1e6 * len(fin) / (EVERY * n_open), 2) if n_open else None
        d[f"final_own3P_h{h}_q0_25_50"] = qs([e["own_corridor_3P"][k] for e in fin], (0, 0.25, 0.5))
        if ab:
            d[f"aborted_own3P_h{h}_q25_50_75"] = qs([e["own_corridor_3P"][k] for e in ab], (0.25, 0.5, 0.75))
    for k, h in enumerate(HW):
        d[f"final_own_h{h}_q0_25_50"] = qs([e["own_corridor"][k] for e in fin], (0, 0.25, 0.5))
        d[f"final_own_h{h}_open_share"] = round(sum(e["own_corridor"][k] >= CAP for e in fin) / len(fin), 4)
    d["aborted_n"] = len(ab)
    if ab:
        for k, h in enumerate(HW):
            d[f"aborted_own_h{h}_q25_50_75"] = qs([e["own_corridor"][k] for e in ab], (0.25, 0.5, 0.75))
            d[f"aborted_own_h{h}_open_share"] = round(sum(e["own_corridor"][k] >= CAP for e in ab) / len(ab), 4)
        d["aborted_travel_q25_50_75"] = qs([e["travel_at_break"] for e in ab], (0.25, 0.5, 0.75))
    return d


def break_vs_corridor(E):
    """Aborted runs: does the run break where its own corridor ends?"""
    ab = [e for e in E if not e["final"]]
    out = {}
    for k, h in enumerate(HW):
        pairs = [(e["own_corridor"][k], e["travel_at_break"]) for e in ab if e["own_corridor"][k] < CAP]
        diffs = [tr - c for c, tr in pairs]
        n = len(pairs)
        mx, my = st.mean(p[0] for p in pairs), st.mean(p[1] for p in pairs)
        cov = sum((a - mx) * (b - my) for a, b in pairs)
        r = cov / (sum((a - mx) ** 2 for a, _ in pairs) * sum((b - my) ** 2 for _, b in pairs)) ** 0.5
        far = [(c, tr) for c, tr in pairs if c > M0]
        out[f"h{h}_corridor_gt_m0"] = dict(n=len(far), share_within_pm3=round(sum(abs(tr - c) <= 3 for c, tr in far) / len(far), 3),
                                           travel_minus_corridor_q10_50_90=qs([tr - c for c, tr in far], (0.1, 0.5, 0.9)))
        out[f"h{h}"] = dict(n_finite=n, n_open=len(ab) - n, pearson_r=round(r, 3),
                            travel_minus_corridor_q10_25_50_75_90=qs(diffs, (0.1, 0.25, 0.5, 0.75, 0.9)),
                            share_within_pm5=round(sum(abs(x) <= 5 for x in diffs) / n, 3),
                            pairs=sorted(pairs))
    return out


def main():
    r030 = {c["label"]: c for c in json.load(open(ROOT / "results/030_aborted_highways.json"))["cases"]}
    tasks = []
    for label, K, pat in e032.cases():
        c = r030[label]
        nucs = [tuple(r) for r in c["runs"]] + [(c["open_run"][0], c["open_run"][1], None)]
        tasks.append((label, K, pat, c["onset"], nucs))
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -t[3]), chunksize=1)
    pooled = {}
    for kind in ("record", "random", "empty"):
        for K in KS:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            if g:
                pooled[f"{kind}_K{K}"] = pool(g)
                print(kind, K, json.dumps(pooled[f"{kind}_K{K}"]))
    allE = [e for o in out for e in o["events"]]
    bvc = break_vs_corridor(allE)
    print("break vs corridor", json.dumps({h: {k: v for k, v in d.items() if k != "pairs"} for h, d in bvc.items()}))
    json.dump(dict(params=dict(EVERY=EVERY, HW=HW, M0=M0, CAP=CAP, BOX=BOX, CLEAN=CLEAN),
                   pooled=pooled, aborted_break_vs_corridor=bvc,
                   cases=[dict(label=o["label"], K=o["K"], onset=o["onset"], events=o["events"]) for o in out]),
              open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

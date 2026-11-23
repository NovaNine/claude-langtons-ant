"""
Experiment 042: at what radius does a transplanted neighbourhood recover a record's
remaining delay? (Phase 2, mechanism; Entry 036's next step, part 1b.)

Entry 036 (039): the black cells within radius 64 of the ant reproduce a record's
*short-term* barrenness (no nucleation within 2000 steps), but a record's r = 64
transplant still finds its highway within ~20-30k steps, against ~1-2M steps left in
place. So the long delay is stored further out. Here: for sample times t, keep the
black cells within Euclidean radius r of the ant (r = 64, 96, 128, 160, 192, 256, and
all), rotate so the ant faces up (rotations preserve the rule) and run the transplant
with run_fast to its highway onset (cap 8M steps, grid 8192). Compare with the
remaining in-place delay T - t:

    recovered(r) = onset_transplant(r) / (T - t).

Also recorded per sample: total black cells, share of them within r, ant distance
from the window centre, and the cloud radius (q90 / max distance of black cells
from the ant).

Cases: the 16 3000-gen records at K = 100 and K = 200 and the 8 random 50% patterns
per K (experiment 032's cases(), same as 029-039), plus the 3.94M record
(cw31-0-K200-mu80-s02, from results/036). Per case N = 40 sample times drawn
uniformly from [1, T) with random.Random("042:" + label). Identity: the "all" transplant
must give exactly T - t (checked for every sample).

    python3 experiments/042_transplant_radius.py
Writes results/042_transplant_radius.json. Deterministic.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import local_snapshots, run_fast
from compute.crossover import unpack

_spec = importlib.util.spec_from_file_location("e032", ROOT / "experiments/032_nucleation_environment.py")
e032 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e032)

N = 40
RADII = (64, 96, 128, 160, 192, 256, None)  # None = all black cells
CAP = 8_000_000
SIZE = 8192
KS_USED = (100, 200)
RECORD_ID = "cw31-0-K200-mu80-s02"
OUT = ROOT / "results/042_transplant_radius.json"


def cases():
    out = [(lab, K, pat) for lab, K, pat in e032.cases() if K in KS_USED and lab != "empty"]
    for e in json.load(open(ROOT / "results/036_worker_batches_031_034.json"))["runs"]:
        if e["job_id"] == RECORD_ID:
            out.append((f"top:{RECORD_ID}", 200, unpack(e["best_pattern_hex"], 200)))
    return out


def rkey(r):
    return "all" if r is None else f"r{r}"


def analyse(args):
    label, K, pat = args
    T = run_fast(pat, CAP, size=SIZE).highway_onset
    rng = random.Random("042:" + label)
    times = sorted(rng.sample(range(1, T), N))
    snaps = local_snapshots(pat, times, None, size=SIZE)
    samples = []
    for t in times:
        x, y, d, cells = snaps[t]
        dist = sorted(math.hypot(cx, cy) for cx, cy in cells)
        rec = dict(t=t, remaining=T - t, ant_from_centre=round(math.hypot(x, y), 1), n_black=len(cells),
                   cloud_q90=round(dist[int(0.9 * (len(dist) - 1))], 1) if dist else 0,
                   cloud_max=round(dist[-1], 1) if dist else 0, tr={})
        for r in RADII:
            sub = cells if r is None else [c for c in cells if c[0] * c[0] + c[1] * c[1] <= r * r]
            res = run_fast(sub, CAP, size=SIZE)
            rec["tr"][rkey(r)] = dict(n_black=len(sub), onset=res.highway_onset, left=res.left_grid)
        rec["identity_ok"] = rec["tr"]["all"]["onset"] == T - t
        samples.append(rec)
    return dict(label=label, K=K, onset=T, samples=samples)


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p * len(v)))]


def summarise(g):
    S = [s for c in g for s in c["samples"]]
    out = dict(n_cases=len(g), n_samples=len(S), median_remaining=st.median(s["remaining"] for s in S),
               median_cloud_q90=st.median(s["cloud_q90"] for s in S), median_cloud_max=st.median(s["cloud_max"] for s in S))
    for r in RADII:
        k = rkey(r)
        on = [s["tr"][k]["onset"] for s in S]
        rec = [(o if o is not None else CAP) / s["remaining"] for o, s in zip(on, S)]
        out[k] = dict(share_black_within=round(st.median(s["tr"][k]["n_black"] / max(1, s["n_black"]) for s in S), 3),
                      onset_median=st.median(o if o is not None else CAP for o in on),
                      recovered_q25_50_75=[round(q(rec, p), 3) for p in (0.25, 0.5, 0.75)],
                      share_recovered_ge_0_5=round(sum(x >= 0.5 for x in rec) / len(rec), 3),
                      share_exact=round(sum(o == s["remaining"] for o, s in zip(on, S)) / len(S), 3),
                      unresolved_or_left=sum(o is None for o in on))
    # by time: early vs late half of the transient
    for half, keep in (("early", lambda s, c: s["t"] < c["onset"] / 2), ("late", lambda s, c: s["t"] >= c["onset"] / 2)):
        SS = [s for c in g for s in c["samples"] if keep(s, c)]
        out[half] = {rkey(r): round(st.median((s["tr"][rkey(r)]["onset"] or CAP) / s["remaining"] for s in SS), 3)
                     for r in RADII if r is not None}
        out[half]["n"] = len(SS)
        out[half]["cloud_q90"] = st.median(s["cloud_q90"] for s in SS)
    return out


def main():
    tasks = cases()
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -len(t[2])), chunksize=1)
    bad = [(o["label"], s["t"]) for o in out for s in o["samples"] if not s["identity_ok"]]
    print("identity checks:", sum(len(o["samples"]) for o in out), "failures:", bad)
    groups = {}
    for kind in ("record", "random"):
        for K in KS_USED:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            groups[f"{kind}_K{K}"] = summarise(g)
    groups["top_3.94M"] = summarise([o for o in out if o["label"].startswith("top:")])
    for k, v in groups.items():
        print(k, json.dumps(v))
    json.dump(dict(params=dict(N=N, RADII=[rkey(r) for r in RADII], CAP=CAP, SIZE=SIZE, record=RECORD_ID),
                   identity_failures=bad, groups=groups, cases=out), open(OUT, "w"))


if __name__ == "__main__":
    main()

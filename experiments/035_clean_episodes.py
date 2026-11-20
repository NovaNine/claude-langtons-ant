"""
Experiment 035: time-resolved clean episodes (Phase 2, mechanism; Entry 033's
next step, part 2).

Entry 033 found that every highway nucleation (final or aborted) happens with
clean diagonal ground ahead of the ant, but that a record's clean time is ~10x
less productive than a random pattern's. Question: are records' clean episodes
cut short (the ant is pulled back into debris before a highway can organise),
or are they as long as random ones but still barren?

Same 97 cases as 029/030/032 (16 3000-gen job bests at K = 10, 40, 100, 200;
8 random 50% patterns per K, random.Random(29); the empty grid), replayed with
ant.sim.clean_timeline every EVERY = 10 steps to T + TAIL (T = onset). A sample
is *clean* if the cleanest box-16 diagonal quadrant ahead of the ant is >= 75%
pristine (same definition as 032). An *episode* is a maximal run of consecutive
clean samples. Per episode: start t0, length (samples x EVERY), depth beyond the
window edge at the start, the farthest L-inf distance from the start position
reached during the episode, the share of samples on ground first visited during the episode (fresh),
the change in depth from start to end (ddepth), and the nucleations of 030
whose first step lies in [t0 - EVERY, t0 + length]. Pooled: barren-episode
length distribution, and a conversion table: of the episodes that reach
length L, what fraction contain the final highway.

    python3 experiments/035_clean_episodes.py
Writes results/035_clean_episodes.json. Deterministic, ~2-4 min on 4 cores.
"""
import importlib.util, json, pathlib, statistics as st, sys
from bisect import bisect_left
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import clean_timeline

_spec = importlib.util.spec_from_file_location("e032", ROOT / "experiments/032_nucleation_environment.py")
e032 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e032)

EVERY = 10
BOX = 16
CLEAN = int(0.75 * BOX * BOX)
TAIL = 3000
KS = e032.KS
LEN_BINS = (10, 50, 200, 500, 1000, 3000, 10 ** 9)


def depth(x, y, K):
    return e032.depth(x, y, K)


def analyse(args):
    label, K, pat, T, nucs = args
    tl = clean_timeline(pat, T + TAIL, every=EVERY, box=BOX)
    xs, ys, best, fv = tl["x"], tl["y"], tl["best"], tl["fv"]
    n = len(best)
    clean = [b >= CLEAN for b in best]
    nuc_t = sorted((t0, brk is None) for t0, _, brk in nucs)
    starts = [t for t, _ in nuc_t]
    eps = []
    s = 0
    while s < n:
        if not clean[s]:
            s += 1
            continue
        e = s
        while e + 1 < n and clean[e + 1]:
            e += 1
        eps.append([s, e])
        s = e + 1
    out = []
    for s, e in eps:
        t0 = s * EVERY
        L = (e - s + 1) * EVERY
        fresh = sum(fv[j] >= t0 for j in range(s, e + 1)) / (e - s + 1)
        reach = max(max(abs(xs[j] - xs[s]), abs(ys[j] - ys[s])) for j in range(s, e + 1))
        i0 = bisect_left(starts, t0 - EVERY)
        hit = [nuc_t[i] for i in range(i0, len(nuc_t)) if nuc_t[i][0] <= t0 + L]
        out.append(dict(t0=t0, length=L, length_to_T=max(0, min(L, T - t0)), before_T=t0 < T,
                        depth0=depth(xs[s], ys[s], K), ddepth=depth(xs[e], ys[e], K) - depth(xs[s], ys[s], K),
                        reach=reach, fresh=round(fresh, 3), truncated=e == n - 1, n_nuc=len(hit),
                        final=any(f for _, f in hit)))
    # nucleations not inside any clean episode (sample resolution)
    covered = sum(o["n_nuc"] for o in out)
    return dict(label=label, K=K, onset=T, n_samples=n, clean_samples_before_T=sum(clean[:T // EVERY]),
                n_nuc=len(nuc_t), n_nuc_in_episodes=covered, episodes=out)


def qs(v, ps=(0.25, 0.5, 0.75, 0.9, 0.99)):
    v = sorted(v)
    return [v[min(len(v) - 1, int(p * len(v)))] for p in ps] if v else None


def pool_kind(g, min_len=0):
    """Pool the episodes of a group of cases. Barren = no final highway in the
    episode (aborted nucleations allowed); time accounting clips episodes at T.
    With min_len > 0 only episodes of at least that length are present (the
    compact per-case lists), so only the L >= min_len rows are meaningful."""
    A = [e for c in g for e in c["episodes"]]
    T = sum(c["onset"] for c in g)
    barren = [e for e in A if e["before_T"] and not e["final"]]
    lens = [e["length"] for e in barren]
    d = dict(n_cases=len(g), total_steps=T, clean_share=round(sum(e["length_to_T"] for e in A) / T, 4)
             if not min_len else None,
             barren_episodes_per_1M=round(1e6 * len(barren) / T, 1),
             barren_length_q50_90_99=qs(lens, (0.5, 0.9, 0.99)),
             n_final=sum(e["final"] for e in A), n_nuc=sum(c["n_nuc"] for c in g),
             n_nuc_in_episodes=sum(e["n_nuc"] for e in A),
             barren_reach_q50_90=qs([e["reach"] for e in barren], (0.5, 0.9)),
             barren_fresh_median=st.median(e["fresh"] for e in barren) if barren else None,
             barren_ddepth_median=st.median(e["ddepth"] for e in barren) if barren else None,
             depth0_median=st.median(e["depth0"] for e in barren) if barren else None)
    conv = {}
    for L in (100, 200, 312, 500, 700, 1000, 1500, 2000, 3000):
        reach = [e for e in A if e["length"] >= L]
        fin = sum(e["final"] for e in reach)
        nb = sum(not e["final"] for e in reach)
        conv[L] = dict(reach=len(reach), barren_reach_per_1M=round(1e6 * nb / T, 2), final=fin,
                       p_final_given_reach=round(fin / len(reach), 4) if reach else None,
                       with_aborted=sum(e["n_nuc"] > 0 and not e["final"] for e in reach))
    d["conversion"] = conv
    byL = {}
    for lo, hi in zip(LEN_BINS, LEN_BINS[1:]):
        if lo < min_len:
            continue
        sel = [e for e in A if lo <= e["length"] < hi]
        byL[f"{lo}-{hi if hi < 10 ** 9 else 'inf'}"] = dict(n=len(sel), with_nuc=sum(e["n_nuc"] > 0 for e in sel),
                                                            final=sum(e["final"] for e in sel))
    d["nucleation_by_length"] = byL
    nl = sorted(e["length"] for e in A if e["n_nuc"] > 0 and not e["final"])
    d["aborted_episode_lengths_min_q50"] = [nl[0], st.median(nl)] if nl else None
    d["final_episode_lengths_min"] = min((e["length"] for e in A if e["final"]), default=None)
    return d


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
                pooled[f"{kind}_K{K}"] = pool_kind(g)
                print(kind, K, json.dumps(pooled[f"{kind}_K{K}"]))
    # keep per-case episodes compact: only episodes >= 100 steps or with a nucleation
    for o in out:
        o["n_episodes"] = len(o["episodes"])
        o["barren_lengths_hist_lt100"] = {L: sum(e["length"] == L and not e["final"] for e in o["episodes"])
                                          for L in range(EVERY, 100, EVERY)}
    for o in out:
        o["episodes"] = [e for e in o["episodes"] if e["length"] >= 100 or e["n_nuc"]]
    json.dump(dict(note=f"clean_timeline every {EVERY} steps, box {BOX}, clean = cleanest quadrant pristine >= {CLEAN}/"
                        f"{BOX * BOX}; replay to T + {TAIL}. Barren = no final highway inside; time clipped at T. "
                        f"conversion[L]: episodes reaching length L, how many contain the final highway. Per-case lists keep episodes >= 100 steps or with a nucleation.",
                   pooled=pooled, cases=out), open(ROOT / "results/035_clean_episodes.json", "w"), indent=1)


if __name__ == "__main__":
    main()

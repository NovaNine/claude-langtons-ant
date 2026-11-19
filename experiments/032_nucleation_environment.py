"""
Experiment 032: is highway nucleation gated by clean ground ahead of the ant?
(Phase 2, mechanism; tests the hypothesis of Entry 032.)

Hypothesis (Entry 032): a highway can only start where the ant has a clean,
mostly white diagonal ahead of it; records keep the ant in dense debris and
rarely give it one, random patterns give it one often.

Same cases as experiments 029/030: the 3000-gen job bests at K = 10, 40, 100,
200 (16 each), 8 random 50% patterns per K (random.Random(29)), the empty grid.
For each case, ant.sim.ant_environment samples the ground diagonally ahead of
the ant (four diagonal quadrants, boxes of side 8 / 16 / 32; "pristine" = never
visited and white):

  - regularly, every SAMPLE steps over [0, T): the distribution of the best
    quadrant's pristine fraction ("cleanest diagonal"), and how often it is
    >= 0.9 / 0.75 / 0.5;
  - at every nucleation of 030 (each >= 3-period 104-periodic run, aborted or
    final; t_start from results/030), with the highway's own quadrant taken from
    the displacement between t_start and t_start + 3*104: pristine fraction in
    that quadrant, its percentile among the case's regular samples, and depth.

Then pooled per kind and K: nucleations per 1M steps spent in a clean state
(cleanest box-16 quadrant >= CLEAN) versus not.

    python3 experiments/032_nucleation_environment.py
Writes results/032_nucleation_environment.json. Deterministic.
"""
import json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import ant_environment, HIGHWAY_PERIOD as P
from compute.crossover import unpack

KS = (10, 40, 100, 200)
ARCHIVES = ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json",
            "023_worker_batches_019_021.json", "025_worker_batch_021_and_ceiling.json",
            "026_worker_batches_021_023_025.json")
SAMPLE = 500
BOXES = (8, 16, 32)
CLEAN = 0.75
QUADS = ((1, 1), (1, -1), (-1, 1), (-1, -1))


def depth(x, y, K):
    lo = -(K // 2)
    hi = lo + K - 1
    if lo <= x <= hi and lo <= y <= hi:
        return -min(x - lo, hi - x, y - lo, hi - y) - 1
    return max(x - hi, lo - x, y - hi, lo - y)


def sgn(v):
    return 1 if v > 0 else -1


def analyse(args):
    label, K, pat, T, nucs = args
    reg = list(range(0, T, SAMPLE))
    times = set(reg)
    for t0, _, _ in nucs:
        times.update((t0, t0 + 3 * P))
    env = ant_environment(pat, sorted(times), boxes=BOXES)
    regular = {b: [max(q[0] for q in env[t][3][b]) for t in reg] for b in BOXES}
    reg_depth = [depth(env[t][0], env[t][1], K) for t in reg]
    # surroundings: mean pristine fraction over all four quadrants (box 32)
    reg_around = [sum(q[0] for q in env[t][3][32]) / 4 for t in reg]
    events = []
    for t0, m, brk in nucs:
        x0, y0, _, e0 = env[t0]
        x1, y1, _, _ = env[t0 + 3 * P]
        qi = QUADS.index((sgn(x1 - x0), sgn(y1 - y0)))
        ev = dict(t_start=t0, periods=round((m + P) / P, 2), final=brk is None, depth=depth(x0, y0, K),
                  quadrant=qi, disp_3P=(x1 - x0, y1 - y0))
        for b in BOXES:
            own = e0[b][qi][0]
            ev[f"own_pristine_b{b}"] = round(own, 4)
            ev[f"own_black_b{b}"] = round(e0[b][qi][1], 4)
            ev[f"best_pristine_b{b}"] = round(max(q[0] for q in e0[b]), 4)
            ev[f"own_pct_b{b}"] = round(sum(v < own for v in regular[b]) / len(regular[b]), 4)
        ev["around_pristine_b32"] = round(sum(q[0] for q in e0[32]) / 4, 4)
        events.append(ev)
    summ = dict(label=label, K=K, onset=T, n_samples=len(reg))
    for b in BOXES:
        v = sorted(regular[b])
        summ[f"b{b}_cleanest_quartiles"] = [round(v[len(v) * q // 4], 4) for q in (1, 2, 3)]
        for thr in (0.5, 0.75, 0.9):
            summ[f"b{b}_frac_ge_{thr}"] = round(sum(x >= thr for x in v) / len(v), 5)
    clean16 = [x >= CLEAN for x in regular[16]]
    summ["clean_steps"] = SAMPLE * sum(clean16)
    summ["clean_around_b32_median"] = st.median([a for a, c in zip(reg_around, clean16) if c]) if any(clean16) else None
    eps, cur = [], 0  # clean episodes: maximal runs of consecutive clean samples
    for c in clean16 + [False]:
        if c:
            cur += 1
        elif cur:
            eps.append(cur)
            cur = 0
    summ["clean_episodes"] = len(eps)
    summ["clean_episode_samples_median"] = st.median(eps) if eps else None
    summ["clean_share_in_episodes_ge5"] = round(sum(e for e in eps if e >= 5) / sum(eps), 4) if eps else None
    summ["clean_episodes_per_1M"] = round(1e6 * len(eps) / T, 2)
    summ["clean_depth_median"] = st.median([d for d, c in zip(reg_depth, clean16) if c]) if any(clean16) else None
    summ["depth_median"] = st.median(reg_depth)
    return dict(summary=summ, events=events)


def cases():
    arch = {}
    for name in ARCHIVES:
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            arch[e["job_id"]] = e
    out = []
    for K in KS:
        g = sorted((e for e in arch.values() if e["params"]["K"] == K and e["params"]["gens"] == 3000
                    and e["job_id"].startswith(("cw17-", "cw18-", "cw19-", "cw21-"))), key=lambda e: e["job_id"])[:16]
        out += [(f"record:{e['job_id']}", K, unpack(e["best_pattern_hex"], K)) for e in g]
    rng = random.Random(29)  # same controls as experiments 029/030
    for K in KS:
        lo = -(K // 2)
        for i in range(8):
            pat = frozenset((x, y) for y in range(lo, lo + K) for x in range(lo, lo + K) if rng.random() < 0.5)
            out.append((f"random:K{K}:{i}", K, pat))
    out.append(("empty", 10, frozenset()))
    return out


def main():
    r030 = {c["label"]: c for c in json.load(open(ROOT / "results/030_aborted_highways.json"))["cases"]}
    tasks = []
    for label, K, pat in cases():
        c = r030[label]
        assert c["K"] == K
        nucs = [tuple(r) for r in c["runs"]] + [(c["open_run"][0], c["open_run"][1], None)]
        tasks.append((label, K, pat, c["onset"], nucs))
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -t[3]), chunksize=1)
    pooled = {}
    for kind in ("record", "random", "empty"):
        for K in KS:
            g = [o for o in out if o["summary"]["label"].startswith(kind) and o["summary"]["K"] == K]
            if not g:
                continue
            S = [o["summary"] for o in g]
            ev = [e for o in g for e in o["events"]]
            fin = [e for e in ev if e["final"]]
            ab = [e for e in ev if not e["final"]]
            clean_steps = sum(s["clean_steps"] for s in S)
            dirty_steps = sum(s["onset"] for s in S) - clean_steps
            n_clean = sum(e["best_pristine_b16"] >= CLEAN for e in ev)
            d = dict(n=len(g), total_steps=sum(s["onset"] for s in S),
                     median_frac_clean_b16={thr: st.median(s[f"b16_frac_ge_{thr}"] for s in S) for thr in (0.5, 0.75, 0.9)},
                     median_cleanest_b16=st.median(s["b16_cleanest_quartiles"][1] for s in S),
                     median_frac_clean_b32_075=st.median(s["b32_frac_ge_0.75"] for s in S),
                     median_frac_clean_b8_075=st.median(s["b8_frac_ge_0.75"] for s in S),
                     n_final=len(fin), n_aborted=len(ab),
                     clean_episodes_per_1M_median=st.median(s["clean_episodes_per_1M"] for s in S),
                     clean_episode_steps_median=SAMPLE * st.median(s["clean_episode_samples_median"] for s in S
                                                                   if s["clean_episode_samples_median"]),
                     clean_share_in_episodes_ge5_median=st.median(s["clean_share_in_episodes_ge5"] for s in S
                                                                  if s["clean_share_in_episodes_ge5"] is not None),
                     nucleations_per_clean_episode=round(len(ev) / sum(s["clean_episodes"] for s in S), 4),
                     clean_depth_median=st.median(s["clean_depth_median"] for s in S if s["clean_depth_median"] is not None),
                     depth_median=st.median(s["depth_median"] for s in S),
                     clean_around_b32_median=st.median(s["clean_around_b32_median"] for s in S
                                                       if s["clean_around_b32_median"] is not None),
                     nucleation_around_b32_median=st.median(e["around_pristine_b32"] for e in ev))
            for name, E in (("final", fin), ("aborted", ab)):
                if E:
                    for b in BOXES:
                        d[f"{name}_own_pristine_b{b}_median"] = st.median(e[f"own_pristine_b{b}"] for e in E)
                        d[f"{name}_own_pct_b{b}_median"] = st.median(e[f"own_pct_b{b}"] for e in E)
                    d[f"{name}_own_b16_min"] = min(e["own_pristine_b16"] for e in E)
                    d[f"{name}_own_black_b16_median"] = st.median(e["own_black_b16"] for e in E)
                    d[f"{name}_depth_median"] = st.median(e["depth"] for e in E)
            d["nucleations_clean_state"] = n_clean
            d["rate_per_1M_clean"] = round(1e6 * n_clean / clean_steps, 2) if clean_steps else None
            d["rate_per_1M_not_clean"] = round(1e6 * (len(ev) - n_clean) / dirty_steps, 3) if dirty_steps else None
            d["clean_share_of_time"] = round(clean_steps / (clean_steps + dirty_steps), 5)
            pooled[f"{kind}_K{K}"] = d
            print(kind, K, json.dumps(d))
    json.dump(dict(note=f"ant_environment: quadrant boxes b x b diagonally ahead; pristine = never visited and white. "
                        f"Regular samples every {SAMPLE} steps over [0, T). Nucleations = 030's >= 3-period periodic runs "
                        f"(aborted) and final open run; own quadrant from displacement over 3 periods. "
                        f"Clean state: cleanest box-16 quadrant pristine >= {CLEAN}.",
                   pooled=pooled, cases=out), open(ROOT / "results/032_nucleation_environment.json", "w"), indent=1)


if __name__ == "__main__":
    main()

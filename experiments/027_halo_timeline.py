"""
Experiment 027: what happens in the halo (outside-window) phase? (Phase 2, mechanism)

Entry 029 found that within a K the onset variance of records is carried almost
entirely by steps the ant spends *outside* the K x K window (corr >= 0.9 at every
K; inside-window share of variance 0-1% at K <= 80). Here every job-best pattern
of the 3000-gen sweep at K = 10, 40, 60, 100, 150, 200 (16 each, archived in
results/019..026) is replayed to its onset T with ant.sim.window_excursions, which
splits the outside time into excursions (leave window -> re-enter). Per record:

  - n excursions, outside steps O, O/T;
  - when: share of O falling in each tenth of T;
  - how lumpy: longest excursion L1, share of O in the longest 1 / 10 excursions,
    median excursion length; the final excursion (last exit -> T) separately;
  - how far: max depth beyond the window edge, depth of the longest excursion;
  - fresh vs trodden ground: fraction of outside steps on cells never visited
    before (overall and per tenth of T), total halo area (outside cells visited),
    black cells left outside at T.

Controls: 8 random 50%-density patterns per K (random.Random(27), drawn in order of
K then i), and the empty grid (K=10 window). Within each K: Spearman correlation of
O with L1, with n excursions, and with the final excursion length.

    python3 experiments/027_halo_timeline.py
Writes results/027_halo_timeline.json. Deterministic, ~25 s on 4 cores.
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast, window_excursions
from compute.crossover import unpack

spec = importlib.util.spec_from_file_location("e024", ROOT / "experiments/024_scramble_front.py")
e024 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e024)

KS = (10, 40, 60, 100, 150, 200)
ARCHIVES = ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json",
            "023_worker_batches_019_021.json", "025_worker_batch_021_and_ceiling.json",
            "026_worker_batches_021_023_025.json")
SIZE = 8192


def analyse(args):
    label, K, pat, T = args
    if T is None:
        res = run_fast(pat, max_steps=20_000_000, size=SIZE)
        if res.highway_onset is None:
            return dict(label=label, K=K, onset=None, left_grid=res.left_grid)
        T = res.highway_onset
    w = window_excursions(pat, K, T, size=SIZE)
    exc = w["excursions"]
    O = sum(e[1] for e in exc)
    lens = sorted((e[1] for e in exc), reverse=True)
    dec = [0] * 10
    dec_new = [0] * 10
    for (t0, L, dep, new, side) in exc:
        # attribute each excursion's steps to tenths of T (split across boundaries)
        a, b = t0, t0 + L
        for k in range(int(10 * a / (T + 1)), min(9, int(10 * (b - 1) / (T + 1))) + 1):
            lo_t, hi_t = k * (T + 1) / 10, (k + 1) * (T + 1) / 10
            dec[k] += max(0, min(b, hi_t) - max(a, lo_t))
        dec_new[min(9, int(10 * t0 / (T + 1)))] += new  # new cells credited at excursion start
    dec_steps_by_start = [0] * 10
    for (t0, L, *_r) in exc:
        dec_steps_by_start[min(9, int(10 * t0 / (T + 1)))] += L
    longest = max(exc, key=lambda e: e[1]) if exc else None
    final = exc[-1] if exc and exc[-1][0] + exc[-1][1] >= T + 1 else None
    return dict(label=label, K=K, onset=T, n_exc=len(exc), outside=O, frac_outside=O / T,
                outside_share_by_tenth=[round(v / O, 4) for v in dec] if O else None,
                L1=lens[0] if lens else 0, L1_t_over_T=round(longest[0] / T, 4) if longest else None,
                share_top1=round(lens[0] / O, 4) if O else None,
                share_top10=round(sum(lens[:10]) / O, 4) if O else None,
                median_len=st.median(lens) if lens else 0,
                final_len=final[1] if final else 0, final_depth=final[2] if final else None,
                max_depth=max((e[2] for e in exc), default=0), L1_depth=longest[2] if longest else None,
                fresh_frac=round(sum(e[3] for e in exc) / O, 4) if O else None,
                fresh_frac_by_tenth=[round(n / s, 4) if s else None for n, s in zip(dec_new, dec_steps_by_start)],
                halo_area=sum(e[3] for e in exc), black_outside=w["black_outside"],
                top10=[e for e in sorted(exc, key=lambda e: -e[1])[:10]])


def main():
    runs = {}
    for name in ARCHIVES:
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            runs[e["job_id"]] = e
    tasks = []
    for K in KS:
        g = sorted((e for e in runs.values() if e["params"]["K"] == K and e["params"]["gens"] == 3000
                    and e["job_id"].startswith(("cw17-", "cw18-", "cw19-", "cw21-"))), key=lambda e: e["job_id"])
        assert len(g) == 16, (K, len(g))
        tasks += [(f"record:{e['job_id']}", K, unpack(e["best_pattern_hex"], K), e["best"]) for e in g]
    rng = random.Random(27)
    for K in KS:
        for i in range(8):
            pat = frozenset((x, y) for y in range(-(K // 2), -(K // 2) + K)
                            for x in range(-(K // 2), -(K // 2) + K) if rng.random() < 0.5)
            tasks.append((f"random:K{K}:{i}", K, pat, None))
    tasks.append(("empty", 10, frozenset(), None))
    tasks.sort(key=lambda t: -(t[3] or 0))
    with Pool(4) as p:
        rows = p.map(analyse, tasks, chunksize=1)
    summ = {}
    for kind in ("record", "random"):
        for K in KS:
            g = [r for r in rows if r["label"].startswith(kind) and r["K"] == K and r["onset"]]
            if not g:
                continue
            med = lambda k: st.median(r[k] for r in g)
            s = dict(n=len(g), onset=med("onset"), outside=med("outside"), frac_outside=round(med("frac_outside"), 3),
                     n_exc=med("n_exc"), median_len=med("median_len"), L1=med("L1"),
                     share_top1=med("share_top1"), share_top10=med("share_top10"),
                     final_len=med("final_len"), max_depth=med("max_depth"), fresh_frac=med("fresh_frac"),
                     halo_area=med("halo_area"), black_outside=med("black_outside"),
                     L1_t_over_T=med("L1_t_over_T"),
                     outside_share_by_tenth=[round(st.median(r["outside_share_by_tenth"][k] for r in g), 3)
                                             for k in range(10)],
                     fresh_by_tenth=[round(st.median(r["fresh_frac_by_tenth"][k] for r in g
                                                     if r["fresh_frac_by_tenth"][k] is not None), 3)
                                     if any(r["fresh_frac_by_tenth"][k] is not None for r in g) else None
                                     for k in range(10)])
            if kind == "record":
                O = [r["outside"] for r in g]
                s["spearman_O_vs"] = {k: round(e024.spearman(O, [r[k] for r in g]), 3)
                                      for k in ("L1", "n_exc", "final_len", "halo_area", "median_len", "share_top10")}
            summ[f"{kind}_K{K}"] = s
            print(kind, K, s)
    print("empty", [r for r in rows if r["label"] == "empty"][0])
    json.dump(dict(note="top10 = (t_start, length, depth, new_cells, side) of the 10 longest excursions",
                   summary=summ, rows=rows), open(ROOT / "results/027_halo_timeline.json", "w"), indent=1)


if __name__ == "__main__":
    main()

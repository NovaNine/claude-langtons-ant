"""
Experiment 025: archive the finished `cw21-*` results (K=200 6000-gen, K=175
3000-gen, K=20 6000-gen) and test Entry 028's empirical decomposition
    T ~ 40 K^2 + 0.6M     (arrivals per window cell ~40, ~0.6M steps outside)
in two ways:

  (a) K=175: does the median onset follow it (~1.83M predicted), and are
      arrivals/cell and outside time at K=175 like the other Ks?
  (b) optimiser ceiling vs intrinsic: replay the 6000-gen job bests (K = 30..200,
      different lineages from the 3000-gen bests) with the same analysis and
      compare arrivals/cell and outside steps with the 3000-gen records
      (results/024 for K = 10, 40, 100, 150, 200; replayed here for 30, 60, 80).
      If doubling the search budget raises onset by growing *one* of the two
      terms, that term is the one the optimiser is still buying.

Archive protocol as in experiments 021/023 (bit-packed best, best every 10
gens, best at selected gens, every best >= 1.5M re-verified at 20M / 8192).
Fit: same strict/pooled log-log slopes with bootstrap random.Random(25), 2000
resamples, plus a least-squares fit of the median onset to a + b K^2 over the
Ks with >= 16 seeds (and K=175 pooled, whatever n it has).

    python3 experiments/025_collect_021_K175_ceiling.py ../queue

Writes results/025_worker_batch_021_and_ceiling.json. Deterministic.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from collections import defaultdict
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import pack, unpack

spec = importlib.util.spec_from_file_location("e024", ROOT / "experiments/024_scramble_front.py")
e024 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e024)

VERIFY_AT = 1_500_000
GENS_KEPT = (100, 300, 1000, 1500, 2000, 3000, 4000, 5000, 6000)
ARCHIVES = ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json",
            "023_worker_batches_019_021.json")


def load_archive(name):
    out = {}
    for e in json.load(open(ROOT / "results" / name))["runs"]:
        e["best_at_gen"] = {int(k): v for k, v in e["best_at_gen"].items()}
        out[e["job_id"]] = e
    return out


def replay(args):
    """Module-level wrapper so multiprocessing can pickle it (e024 is loaded by path)."""
    return e024.analyse(args)


def loglog_slope(xs, ys):
    lx, ly = [math.log(x) for x in xs], [math.log(y) for y in ys]
    mx, my = st.mean(lx), st.mean(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)


def fit_a_bK2(Ks, ys):
    """Least squares y = a + b K^2."""
    xs = [K * K for K in Ks]
    mx, my = st.mean(xs), st.mean(ys)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return my - b * mx, b


def collect(queue, prev):
    runs, retired = [], []
    for f in sorted((queue / "results").glob("cw21-*.json")):
        d = json.load(open(f))
        if d["job_id"] in prev:
            continue
        if d["status"] != "ok":
            retired.append(dict(job_id=d["job_id"], status=d["status"], detail=d.get("detail")))
            continue
        r = d["result"]
        h, K = r["best_history"], r["params"]["K"]
        t = r["top"][0]
        pat = unpack(t["pattern_hex"], K) if "pattern_hex" in t else frozenset(tuple(c) for c in t["pattern"])
        e = dict(job_id=d["job_id"], worker=d["worker"], hours_last_segment=round(d["seconds"] / 3600, 3),
                 params=r["params"], evals=r["evals"], non_ok=r["non_ok"], best=r["best"],
                 black_cells=len(pat), best_at_gen={g: h[g - 1] for g in GENS_KEPT if g <= len(h)},
                 gen_final_best_reached=h.index(h[-1]) + 1, history_every10=h[9::10],
                 best_pattern_hex=pack(pat, K))
        runs.append(e)
    return runs, retired


def verify(e):
    pat = unpack(e["best_pattern_hex"], e["params"]["K"])
    res = run_fast(pat, max_steps=20_000_000, size=8192)
    return e["job_id"], dict(onset=res.highway_onset, steps_run=res.steps_run, left_grid=res.left_grid)


def main():
    queue = pathlib.Path(sys.argv[1])
    prev = {}
    for name in ARCHIVES:
        prev.update(load_archive(name))
    runs, retired = collect(queue, prev)
    with Pool(4) as p:
        ver = dict(p.map(verify, [e for e in runs if e["best"] >= VERIFY_AT], chunksize=1))
    for e in runs:
        if e["job_id"] in ver:
            e["verify_20M_8192"] = ver[e["job_id"]]
            print(e["job_id"], "claimed", e["best"], "verify", ver[e["job_id"]])
    print(len(runs), "new runs archived; retired:", retired)

    allruns = list(prev.values()) + [dict(e) for e in runs]
    groups = defaultdict(list)
    for e in allruns:
        if e["job_id"].startswith(("cw17-", "cw18-", "cw19-", "cw21-")):
            groups[(e["params"]["K"], e["params"]["gens"])].append(e)
    summary = {}
    for (K, G) in sorted(groups):
        v = sorted(e["best"] for e in groups[(K, G)])
        summary[f"K{K}_g{G}"] = dict(K=K, gens=G, n=len(v), median=st.median(v), min=v[0], max=v[-1],
                                     q25_q75=[v[len(v) // 4], v[(3 * len(v)) // 4]] if len(v) >= 4 else None,
                                     non_ok_total=sum(e["non_ok"] for e in groups[(K, G)]))
        print(f"K={K} g={G}", summary[f"K{K}_g{G}"])

    strict = {K: [e["best"] for e in groups[(K, 3000)]] for (K, G) in groups
              if G == 3000 and len(groups[(K, G)]) >= 16}
    at3000 = defaultdict(list)
    for (K, G), g in groups.items():
        for e in g:
            at3000[K].append(e["best"] if G == 3000 else e["best_at_gen"][3000])
    pooled = {K: v for K, v in at3000.items() if len(v) >= 8}
    rng = random.Random(25)
    fits = {}
    for setname, data in (("strict16", strict), ("pooled", pooled)):
        for label, kmin, kmax in (("10-200", 0, 999), ("60-200", 60, 999), ("100-200", 100, 999),
                                  ("150-200", 150, 999)):
            Ks = sorted(K for K in data if kmin <= K <= kmax)
            if len(Ks) < 2:
                continue
            pt = loglog_slope(Ks, [st.median(data[K]) for K in Ks])
            boots = sorted(loglog_slope(Ks, [st.median([rng.choice(data[K]) for _ in data[K]]) for K in Ks])
                           for _ in range(2000))
            fits[f"{setname}_{label}_median"] = dict(Ks=Ks, n=[len(data[K]) for K in Ks], slope=round(pt, 3),
                                                     ci90=[round(boots[100], 3), round(boots[1899], 3)])
            print(setname, label, fits[f"{setname}_{label}_median"])
    # a + b K^2 fits (K >= 40, where the outside term is ~constant per Entry 028)
    quad = {}
    for setname, data in (("strict16", strict), ("pooled", pooled)):
        Ks = sorted(K for K in data if K >= 40)
        a, b = fit_a_bK2(Ks, [st.median(data[K]) for K in Ks])
        quad[setname] = dict(Ks=Ks, a=round(a), b=round(b, 2),
                             pred_vs_obs={K: [round(a + b * K * K), st.median(data[K])] for K in Ks},
                             pred_K250=round(a + b * 250 ** 2))
        print("a+bK^2", setname, quad[setname])
    doubling = {}
    for (K, G), g in sorted(groups.items()):
        if G == 6000:
            gains = sorted(e["best"] / e["best_at_gen"][3000] for e in g)
            doubling[f"K{K}"] = dict(n=len(g), median_gain=round(st.median(gains), 4),
                                     gains=[round(x, 4) for x in gains])
            print("doubling", K, doubling[f"K{K}"])

    # (b) mechanism replay: K=175 bests, 6000-gen bests, 3000-gen bests for Ks not in 024
    tasks = []
    for (K, G), g in sorted(groups.items()):
        if (G == 3000 and K in (30, 60, 80, 175)) or (G == 6000 and K >= 30):
            tasks += [(f"g{G}:{e['job_id']}", K, unpack(e["best_pattern_hex"], K), e["best"])
                      for e in sorted(g, key=lambda e: e["job_id"])]
    tasks.sort(key=lambda t: -t[3])
    print(len(tasks), "replays")
    with Pool(4) as p:
        rows = p.map(replay, tasks, chunksize=1)
    r024 = json.load(open(ROOT / "results/024_scramble_front.json"))["rows"]
    rows += [dict(r, label="g3000:" + r["label"].split(":", 1)[1]) for r in r024 if r["label"].startswith("record")]
    mech = {}
    for r in rows:
        r["outside_steps"] = round(r["onset"] * (1 - r["frac_steps_in_window"]))
    for key in sorted({(int(r["label"][1:5]), r["K"]) for r in rows}, key=lambda t: (t[1], t[0])):
        G, K = key
        g = [r for r in rows if r["label"].startswith(f"g{G}:") and r["K"] == K]
        mech[f"K{K}_g{G}"] = dict(n=len(g), onset=st.median(r["onset"] for r in g),
                                  arrivals_per_cell=st.median(r["arrivals_per_cell"] for r in g),
                                  outside_steps=st.median(r["outside_steps"] for r in g),
                                  frac_visited=st.median(r["frac_visited"] for r in g),
                                  n_full=sum(r["t_full_over_T"] is not None for r in g))
        print("mech", G, K, mech[f"K{K}_g{G}"])
    slim = [{k: r[k] for k in ("label", "K", "onset", "black_cells", "frac_visited", "t_full_over_T",
                               "arrivals_per_cell", "frac_steps_in_window", "outside_steps", "rho_first",
                               "rho_last")} for r in rows]
    json.dump(dict(source="compute branch results/cw21-* at collection 2026-11-16 ~04:40 UTC; earlier "
                          "archives 019/021/023 (summary/fits use all); g3000 rows for K=10,40,100,150,200 "
                          "copied from results/024",
                   note="best_pattern_hex: compute.crossover.pack/unpack with the job's K. outside_steps = "
                        "onset - arrivals in window.",
                   summary=summary, fits=fits, quad_fit=quad, doubling=doubling, mechanism=mech,
                   retired=retired, runs=runs, replay_rows=slim),
              open(ROOT / "results/025_worker_batch_021_and_ceiling.json", "w"), indent=1)


if __name__ == "__main__":
    main()

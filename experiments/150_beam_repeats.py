"""
Experiment 150: how much of the chain beam's spread is luck? (Entry 087; suggested by Bartosz Naskrecki, Entry 086's next step)

At K = 200 six settings of the staged beam (145, job kind busy_beam) gave 3.1M to 5.9M, one run each, so a good setting cannot be told from a lucky run.
compute/busy_beam.py now takes `seed` (ties broken at random) and `drop_pct` (each scored child is thrown away with that probability): repeat runs of
one setting. Arms:
  tie     seed s, drop_pct 0    only the order of equal T is random
  drop10  seed s, drop_pct 10   a random tenth of the children is lost as well
  drop30  the same with 30%     does the size of the loss matter?
  from    no seed, from_pct = s instead of 70 (which late squares are tried): spread without any new worker code
Everything else as 145: patience 3, up to 80 squares, from the empty grid. W = 12, PER = 3 (its narrow setting) unless stated. Fixed before running: K = 100 with
W = 12, PER = 3 and 5, W = 60, PER = 5, and K = 200 with W = 12, PER = 3. Added after seeing that PER = 5 did worse than 3 at W = 12: PER = 1 and 2 at K = 100 (W = 12, 60)
and 40 more seeds for W = 12, PER = 3 (for experiment 151).

    python3 experiments/150_beam_repeats.py check              seed = 0 equals the old results; resume with a seed; validation
    python3 experiments/150_beam_repeats.py run K W PER ARM FIRST LAST     one run per seed FIRST..LAST, 4 at a time -> results/150_parts/
    python3 experiments/150_beam_repeats.py summary            -> results/150_beam_repeats.json (bootstrap Random(150); independent check of each run group's best)
"""
import collections, importlib.util, json, math, pathlib, random, statistics as st, sys, tempfile, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
from compute import busy_beam as bb
from compute.runner import write_json_atomic
PARTS, ARMS = ROOT / "results/150_parts", dict(tie=0, drop10=10, drop30=30)


def one(task):
    K, W, per, arm, seed = task
    out, t0 = PARTS / f"K{K}_W{W}_P{per}_{arm}_s{seed}.json", time.time()
    if not out.exists():
        with tempfile.TemporaryDirectory() as d:
            r = bb.run_busy_beam(dict(n=80, K=K, width=W, per=per, patience=3, **(dict(from_pct=seed) if arm == "from" else dict(seed=seed, drop_pct=ARMS[arm]))), None, pathlib.Path(d) / "c.json", write_json_atomic)
        b = max(r["levels"], key=lambda l: l["best"])
        write_json_atomic(out, dict(K=K, W=W, per=per, arm=arm, seed=seed, best=b["best"], squares=b["n"], black=b["top"][0]["black"], evals=r["evals"], undecided=r["undecided"],
                                    edge=r["edge"], seconds=round(time.time() - t0), curve=[l["best"] for l in r["levels"]], tops=[l["top"][0]["black"] for l in r["levels"]]))
    r = json.load(open(out))
    return out.stem, r["best"], r["squares"], r["evals"], r["seconds"]


def run(K, W, per, arm, first, last):
    PARTS.mkdir(exist_ok=True)
    with Pool(4) as pool:
        for r in pool.imap_unordered(one, [(K, W, per, arm, s) for s in range(first, last + 1)], chunksize=1):
            print(*r, flush=True)


def check():
    p = pathlib.Path(tempfile.mkdtemp()) / "c.json"
    for K in (40, 60):
        ref = json.load(open(ROOT / f"results/145_chains_K{K}_W12.json"))["levels"]
        new = bb.run_busy_beam(dict(n=80, K=K, width=12, per=3, patience=3), None, p, write_json_atomic)["levels"]
        assert [(l["best"], l["worst"], l["evals_total"]) for l in new] == [(l["best"], l["worst"], l["evals_total"]) for l in ref]
    P = dict(n=6, K=40, width=8, per=2, seed=5, drop_pct=30)
    full = bb.run_busy_beam(P, None, p, write_json_atomic)
    saved = []
    bb.run_busy_beam(P, None, p, lambda path, d: saved.append(json.dumps(d)))
    for c in saved[::7]:
        assert bb.run_busy_beam(P, json.loads(c), p, write_json_atomic) == full
    n = sum(bb.dropped((i,), 5, 30) for i in range(100_000))
    assert abs(n - 30_000) < 600, n
    for bad in (dict(seed=-1), dict(seed=True), dict(seed=2**31), dict(drop_pct=10), dict(seed=1, drop_pct=91), dict(seed="1")):
        try:
            bb.validate(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
    print("seed 0 = old results (K = 40, 60); resume with a seed at", len(saved[::7]), "points; drop rate", n / 100_000, "; validation ok")


def boot(v, f, rng, B=4000):
    x = sorted(f(rng.choices(v, k=len(v))) for _ in range(B))
    return x[B // 20], x[-B // 20]


def best_of(v, m):
    """Exact mean of the best of m values drawn from v without replacement."""
    v, n = sorted(v), len(v)
    m = min(m, n)
    return sum(x * math.comb(i, m - 1) for i, x in enumerate(v)) / math.comb(n, m)


def summary():
    s = importlib.util.spec_from_file_location("e140", ROOT / "experiments/140_verify_staged.py")
    e140 = sys.modules["e140"] = importlib.util.module_from_spec(s)
    s.loader.exec_module(e140)
    rng, groups, out = random.Random(150), collections.defaultdict(list), []
    for f in sorted(PARTS.glob("K*.json")):
        r = json.load(open(f))
        groups[r["K"], r["W"], r["per"], r["arm"]].append(r)
    for (K, W, per, arm), g in sorted(groups.items()):
        v = sorted(r["best"] for r in g)
        top = max(g, key=lambda r: r["best"])
        c = e140.check((top["black"], top["best"]))
        assert c["ok"], c
        out.append(dict(K=K, W=W, per=per, arm=arm, n=len(v), distinct=len(set(v)), values=v, median=st.median(v), median_ci90=boot(v, st.median, rng), min=v[0], max=v[-1],
                        cv=st.stdev(v) / st.mean(v) if len(v) > 1 else None, evals_median=st.median(r["evals"] for r in g), core_seconds_median=st.median(r["seconds"] for r in g),
                        squares=[r["squares"] for r in sorted(g, key=lambda r: r["best"])], undecided=sum(r["undecided"] for r in g), best_black=top["black"], check=c))
        print({k: x for k, x in out[-1].items() if k not in ("best_black", "check")})
    for a in out:                                                 # equal effort: m narrow runs against one wide run
        for b in out:
            m = round(b["evals_median"] / a["evals_median"])
            if a["K"] == b["K"] and a["arm"] == b["arm"] == "drop10" and a["W"] < b["W"] and 2 <= m <= a["n"]:
                f = lambda _: best_of(rng.choices(a["values"], k=a["n"]), m) / st.mean(rng.choices(b["values"], k=b["n"]))
                x = sorted(map(f, range(4000)))
                a.setdefault("equal_effort", []).append(dict(against=dict(W=b["W"], per=b["per"]), m=m, best_of_m=best_of(a["values"], m), one_wide=st.mean(b["values"]), ratio_ci90=(x[200], x[-200])))
                print("K", a["K"], "best of", m, "runs at W", a["W"], "P", a["per"], round(best_of(a["values"], m)), "vs one at W", b["W"], round(st.mean(b["values"])), a["equal_effort"][-1]["ratio_ci90"])
    json.dump(out, open(ROOT / "results/150_beam_repeats.json", "w"), indent=1)


if __name__ == "__main__":
    busy_onset([])
    a = sys.argv[2:]
    dict(check=check, summary=summary)[sys.argv[1]]() if not a else run(*map(int, a[:3]), a[3], int(a[4]), int(a[5]))

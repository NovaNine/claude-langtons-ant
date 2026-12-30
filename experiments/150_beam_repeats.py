"""
Experiment 150: how much of the chain beam's spread is luck? (Entry 087; suggested by Bartosz Naskrecki, Entry 086's next step)

At K = 200 six settings of the staged beam (145, job kind busy_beam) gave 3.1M to 5.9M, one run each, so a good setting cannot be told from a lucky run.
compute/busy_beam.py now takes `seed` (ties broken at random) and `drop_pct` (each scored child is thrown away with that probability): repeat runs of
one setting. Arms:
  tie     seed s, drop_pct 0    only the order of equal T is random
  drop10  seed s, drop_pct 10   a random tenth of the children is lost as well
  drop30  the same with 30%     does the size of the loss matter?
  from    no seed, from_pct = s instead of 70 (which late squares are tried): spread without any new worker code
Everything else is 145's narrow setting: W = 12, PER = 3, patience 3, up to 80 squares, from the empty grid.

    python3 experiments/150_beam_repeats.py check              seed = 0 equals the old results; resume with a seed; validation
    python3 experiments/150_beam_repeats.py run K W PER ARM FIRST LAST     one run per seed FIRST..LAST, 4 at a time -> results/150_parts/
    python3 experiments/150_beam_repeats.py summary            -> results/150_beam_repeats.json (bootstrap Random(150); independent check of each run group's best)
"""
import collections, importlib.util, json, pathlib, random, statistics as st, sys, tempfile, time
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
                                    edge=r["edge"], seconds=round(time.time() - t0), curve=[l["best"] for l in r["levels"]], first_squares=[l["top"][0]["black"] for l in r["levels"][:4]]))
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
    json.dump(out, open(ROOT / "results/150_beam_repeats.json", "w"), indent=1)


if __name__ == "__main__":
    busy_onset([])
    a = sys.argv[2:]
    dict(check=check, summary=summary)[sys.argv[1]]() if not a else run(*map(int, a[:3]), a[3], int(a[4]), int(a[5]))

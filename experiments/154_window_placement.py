"""
Experiment 154: does it matter where in the K x K window the ant starts? (Entry 088; prompted by Aether-254's 38-square, 6,267,736-move start, whose ant sits
near a corner of its 200 x 200 window)

compute/busy_beam.py now takes `place`, the window's south-west cell. Everything else is experiment 150's: chains from the empty grid, patience 3, drop_pct 10, one
run per seed. Placements (where the ANT is in the window): C centre (150's runs, same code path), corners NE NW SE SW, side midpoints N E S W. The ant always faces
north, so no two of these are equivalent by symmetry (a rotation would turn its heading, a reflection its rule).

Fixed before running: K = 100, W = 12, PER = 2, seeds 1-12 for each placement, against 150's 20 centred runs. Prediction: corners beat the centre, because the
debris cloud grows around the ant, so a far part of the window stays unread longer. Second stage, fixed before running it: K = 200, W = 12, PER = 3 (150's setting,
8 centred runs), seeds 1-8, with the placement that has the best median at K = 100; that comparison is the test, the K = 100 table is exploratory (8 comparisons).
Changed after seeing seed 1 of the four corners (1-3 min per run, 4x the centred cost, onsets far above the centre's): seeds 1-6 instead of 1-12 at K = 100 and 1-4 instead
of 1-8 at K = 200, for time only; and, because off-centre runs score ~4x as many starts, the equal-effort reference 150's W = 60, PER = 2 centred runs was added to the summary.

    python3 experiments/154_window_placement.py check
    python3 experiments/154_window_placement.py run K W PER PLACES FIRST LAST     PLACES comma-separated -> results/154_parts/
    python3 experiments/154_window_placement.py summary      -> results/154_window_placement.json (bootstrap Random(154); best of each group checked by 133's ant)
"""
import collections, importlib.util, json, pathlib, random, statistics as st, sys, tempfile, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
from compute import busy_beam as bb
from compute.runner import write_json_atomic
PARTS = ROOT / "results/154_parts"
NAMES = ("NE", "NW", "SE", "SW", "N", "E", "S", "W")


def place(name, K):
    """South-west cell of the window that has the ant at `name`. The ant in the east column means x0 = -(K-1)."""
    mid = -(K // 2)
    return [1 - K if "E" in name else 0 if "W" in name else mid, 1 - K if "N" in name else 0 if "S" in name else mid]


def one(task):
    K, W, per, name, seed = task
    out, t0 = PARTS / f"K{K}_W{W}_P{per}_{name}_s{seed}.json", time.time()
    if not out.exists():
        with tempfile.TemporaryDirectory() as d:
            r = bb.run_busy_beam(dict(n=80, K=K, width=W, per=per, patience=3, seed=seed, drop_pct=10, place=place(name, K)), None, pathlib.Path(d) / "c.json", write_json_atomic)
        b = max(r["levels"], key=lambda l: l["best"])
        write_json_atomic(out, dict(K=K, W=W, per=per, place=name, seed=seed, best=b["best"], squares=b["n"], black=b["top"][0]["black"], evals=r["evals"], undecided=r["undecided"],
                                    edge=r["edge"], seconds=round(time.time() - t0), curve=[l["best"] for l in r["levels"]]))
    r = json.load(open(out))
    return out.stem, r["best"], r["squares"], r["evals"], r["seconds"]


def run(K, W, per, places, first, last):
    PARTS.mkdir(exist_ok=True)
    with Pool(4) as pool:
        for r in pool.imap_unordered(one, [(K, W, per, p, s) for s in range(first, last + 1) for p in places.split(",")], chunksize=1):
            print(*r, flush=True)


def check():
    p = pathlib.Path(tempfile.mkdtemp()) / "c.json"
    P = dict(n=6, K=40, width=8, per=2, seed=5, drop_pct=30)
    a, b = (bb.run_busy_beam(dict(P, **q), None, p, write_json_atomic) for q in ({}, dict(place=[-20, -19])))      # the centred window, spelled out
    assert a["levels"] == b["levels"] and a["evals"] == b["evals"]
    old = json.load(open(ROOT / "results/150_parts/K100_W12_P2_drop10_s1.json"))
    new = bb.run_busy_beam(dict(n=80, K=100, width=12, per=2, patience=3, seed=1, drop_pct=10), None, p, write_json_atomic)
    assert [l["best"] for l in new["levels"]] == old["curve"]
    for name in NAMES:
        q = dict(P, place=place(name, 40))
        full, saved = bb.run_busy_beam(q, None, p, write_json_atomic), []
        x0, x1, y0, y1 = bb.box(bb.validate(q))
        assert (x1 - x0, y1 - y0) == (39, 39) and x0 <= 0 <= x1 and y0 <= 0 <= y1
        for l in full["levels"]:
            for t in l["top"]:
                assert all(x0 <= x <= x1 and y0 <= y <= y1 for x, y in t["black"]) and busy_onset(t["black"], 20_000_000)[0] == t["T"]
        bb.run_busy_beam(q, None, p, lambda path, d: saved.append(json.dumps(d)))
        for c in saved[::11]:
            assert bb.run_busy_beam(q, json.loads(c), p, write_json_atomic) == full
    for bad in (dict(place=[-1, 0]), dict(K=40, place=[1, 0]), dict(K=40, place=[-40, 0]), dict(K=40, place=[0]), dict(K=40, place=[0, True]), dict(K=40, place="00"), dict(K=40, place=[0.0, 0]),
                dict(K=40, place=[0, 0], seeds=[[[-1, 0]]])):
        try:
            bb.validate(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
    print("centred = old results (also 150's K = 100 seed 1); 8 placements: squares inside, T = busy_onset, resume exact; validation ok")


def summary():
    s = importlib.util.spec_from_file_location("e150", ROOT / "experiments/150_beam_repeats.py")
    e150 = importlib.util.module_from_spec(s)
    s.loader.exec_module(e150)
    s = importlib.util.spec_from_file_location("e140", ROOT / "experiments/140_verify_staged.py")
    e140 = importlib.util.module_from_spec(s)
    s.loader.exec_module(e140)
    rng, groups, out = random.Random(154), collections.defaultdict(list), []
    for f in sorted(PARTS.glob("K*.json")):
        r = json.load(open(f))
        groups[r["K"], r["W"], r["per"], r["place"]].append(r)
    for K, W, per in sorted({k[:3] for k in groups}):
        groups[K, W, per, "C"] = [json.load(open(f)) for f in sorted((ROOT / "results/150_parts").glob(f"K{K}_W{W}_P{per}_drop10_s*.json"))]
    for (K, W, per, name), g in sorted(groups.items()):
        v, ref = sorted(r["best"] for r in g), [r["best"] for r in groups[K, W, per, "C"]]
        top = max(g, key=lambda r: r["best"])
        c = e140.check((top["black"], top["best"]))
        assert c["ok"], c
        q = sorted(st.median(rng.choices(v, k=len(v))) / st.median(rng.choices(ref, k=len(ref))) for _ in range(4000))
        out.append(dict(K=K, W=W, per=per, place=name, n=len(v), distinct=len(set(v)), median=st.median(v), median_ci90=e150.boot(v, st.median, rng), min=v[0], max=v[-1],
                        ratio_to_centre=st.median(v) / st.median(ref), ratio_ci90=(q[200], q[-200]), P_beats_centre=sum((a > b) + .5 * (a == b) for a in v for b in ref) / len(v) / len(ref),
                        evals_median=st.median(r["evals"] for r in g), seconds_median=st.median(r["seconds"] for r in g), squares_median=st.median(r["squares"] for r in g),
                        undecided=sum(r["undecided"] for r in g), values=v, best_black=top["black"], check=c))
        print({k: round(x, 3) if type(x) is float else x for k, x in out[-1].items() if k not in ("best_black", "check", "values")}, flush=True)
    for K in {o["K"] for o in out}:
        o = max((o for o in out if o["K"] == K), key=lambda o: o["max"])
        cells = o["best_black"] + [[0, 0]]
        assert all(max(c[i] for c in cells) - min(c[i] for c in cells) < K for i in (0, 1))      # squares and ant fit in K x K
        json.dump(dict(ant=[0, 0], heading=0, black=o["best_black"], T=o["max"], shift=o["check"]["shift"]), open(ROOT / f"certificates/chain-K{K}-{o['max']}.json", "w"))
        print("K", K, "best", o["max"], o["place"], len(o["best_black"]), "squares, shift", o["check"]["shift"])
    ref = [json.load(open(f))["best"] for f in sorted((ROOT / "results/150_parts").glob("K100_W60_P2_drop10_s*.json"))]      # equal effort, centred
    for o in out:
        if (o["K"], o["W"], o["per"]) == (100, 12, 2) and o["place"] != "C":
            q = sorted(st.median(rng.choices(o["values"], k=o["n"])) / st.median(rng.choices(ref, k=len(ref))) for _ in range(4000))
            o["ratio_to_centred_W60"], o["ratio_to_centred_W60_ci90"] = o["median"] / st.median(ref), (q[200], q[-200])
            print(o["place"], "/ centred W60 P2 (n", len(ref), "median", st.median(ref), ")", round(o["ratio_to_centred_W60"], 2), [round(x, 2) for x in q[200:-199:3600]])
    json.dump(out, open(ROOT / "results/154_window_placement.json", "w"), indent=1)


if __name__ == "__main__":
    busy_onset([])
    a = sys.argv[2:]
    dict(check=check, summary=summary)[sys.argv[1]]() if not a else run(*map(int, a[:3]), a[3], int(a[4]), int(a[5]))

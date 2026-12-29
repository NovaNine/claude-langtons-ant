"""
Experiment 143: the staged beam (139) at R = 200, seeded at every level (Entry 083, next step 1).

Same idea as 139, with three changes: children are forked off the parent's walk (ant.busy_sim.extend, ~12x faster than re-running them), every level also gets
all starts of that size known to us (142.known_starts), and the diversity rule is compute.busy_beam.select's. This is exactly job kind
"busy_beam", spread over 4 cores.

    python3 experiments/143_beam_R200.py check                       extend() against busy_onset; pool version and interrupted job against plain job
    python3 experiments/143_beam_R200.py run R W PER scratch|known   writes results/143_beam_R<R>_W<W>_<mode>.json after every level
Fixed before running: from_pct = 70 (as 139), W = 12, PER = 3. No randomness in `run`; `check` uses Random(143).
"""
import importlib.util, json, pathlib, random, sys, tempfile, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset, extend
from compute import busy_beam as bb
from compute.runner import write_json_atomic
_s = importlib.util.spec_from_file_location("e142", ROOT / "experiments/142_collect_busy.py")
e142 = sys.modules["e142"] = importlib.util.module_from_spec(_s)      # registered, so Pool can pickle its functions
_s.loader.exec_module(e142)
CHUNKS = 12


def work(task):
    i, s, a, b, P = task
    return i, bb.children(s, a, b, P)


def run(R, W, per, seeds, n=9, out=None, log=True):
    P = bb.validate(dict(n=n, R=R, width=W, per=per, seeds=[]))
    t0, total, levels, undecided = time.time(), 0, [], []
    beam = [(busy_onset(())[0], ())]
    with Pool(4) as pool:
        for k in range(1, n + 1):
            tasks = []
            for i, (T, s) in enumerate(beam):
                a, b = bb.read_range(T, P)
                cut = [a + (b - a) * j // CHUNKS for j in range(CHUNKS + 1)]
                tasks += [(i, s, u, v, P) for u, v in zip(cut, cut[1:])]
            kids = [[] for _ in beam]
            for i, c in pool.imap_unordered(work, tasks, chunksize=1):
                kids[i] += c
            pool_k = {}
            for c in kids:
                undecided += [s for T, s in c if T is None or T < 0]
                pool_k.update((s, T) for T, s in sorted((x for x in c if x[0] and x[0] > 0), key=lambda x: (-x[0], x[1]))[:3 * per])
            own = max(pool_k.values())
            pool_k.update((s, T) for s, T in seeds.items() if len(s) == k)
            total += sum(map(len, kids))
            beam = bb.select(pool_k, W, per)
            levels.append(dict(n=k, best=beam[0][0], best_child=own, best_seed=max((T for s, T in seeds.items() if len(s) == k), default=None), evals_total=total, beam=beam, from_seeds=sum(s in seeds for _, s in beam),
                               seconds=round(time.time() - t0)))
            if log:
                L = levels[-1]
                print(f"R {R} n {k} best {L['best']} (child {own}, seed {L['best_seed']}) worst {beam[-1][0]} seeds in beam {L['from_seeds']} evals {total} undecided {len(undecided)} {L['seconds']} s |", " ".join(f"{x},{y}" for x, y in beam[0][1]), flush=True)
            if out:
                json.dump(dict(R=R, W=W, per=per, from_pct=70, levels=levels, undecided=undecided), open(out, "w"), indent=1)
    return levels


def check():
    rng = random.Random(143)
    n = 0
    for R, k in ((5, 3), (20, 5), (50, 6)):
        for _ in range(4):
            s = bb.norm({(rng.randint(-R, R), rng.randint(-R, R)) for _ in range(k)})
            T = busy_onset(s)[0]
            r = extend(s, T // 2, T + 104 * R, (-R, R, -R, R))
            for c, _, u in rng.sample(r, min(60, len(r))):
                assert busy_onset(set(s) ^ {c}, 20_000_000)[0] == u
                n += 1
    print("extend == busy_onset on", n, "children")
    params = dict(n=4, R=20, width=5, per=2, seeds=[[[3, 4], [-7, 2]], [[1, 1], [2, -9], [5, 5]]])
    p = pathlib.Path(tempfile.mkdtemp()) / "c.json"
    full = bb.run_busy_beam(params, None, p, write_json_atomic)

    class Stop(Exception):
        pass
    for stop in (1, 4, 9, 13):
        left = [stop]
        def w(path, d):
            write_json_atomic(path, d)
            left[0] -= 1
            if not left[0]:
                raise Stop
        try:
            bb.run_busy_beam(params, None, p, w)
        except Stop:
            pass
        assert bb.run_busy_beam(params, json.load(open(p)), p, write_json_atomic) == full
    seeds = {bb.norm(s): busy_onset(bb.norm(s))[0] for s in params["seeds"]}
    L = run(20, 5, 2, seeds, n=4, log=False)
    assert [(l["best"], l["evals_total"]) for l in L] == [(l["best"], l["evals_total"]) for l in full["levels"]]
    ref = json.load(open(ROOT / "results/145_chains_K40_W12.json"))["levels"]          # the K x K window option against experiment 145
    win = bb.run_busy_beam(dict(n=80, K=40, width=12, per=3, patience=3), None, p, write_json_atomic)
    assert [(l["best"], l["worst"], l["evals_total"]) for l in win["levels"]] == [(l["best"], l["worst"], l["evals_total"]) for l in ref]
    for bad in (dict(K=1), dict(K=201), dict(n=20), dict(n=20, K=40, seeds=[[[20, 0]]]), dict(seeds=[[[0, True]]]), dict(n=10), dict(R=0), dict(width=True), dict(cmd="x"), dict(seeds=[[[99, 0]]], R=20), dict(grid=4096.0), dict(seeds="x")):
        try:
            bb.validate(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
    print("resume, pool version and validation ok;", [l["best"] for l in full["levels"]])


if __name__ == "__main__":
    busy_onset([])
    if sys.argv[1] == "check":
        check()
    else:
        R, W, per, mode = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
        seeds = {s: T for s, T in e142.known_starts().items() if max(abs(v) for c in s for v in c) <= R} if mode == "known" else {}
        print(len(seeds), "seeds")
        run(R, W, per, seeds, out=ROOT / f"results/143_beam_R{R}_W{W}_{mode}.json")

"""
Experiment 145: can chains of single squares, built one square at a time, beat our dense K x K records in the same window? (Entry 084)

143: nine squares in the R = 100 box already delay the highway to 2.59M, above the median mu-40 record of the K = 200 window (the same box minus
one row and column). The busy ant stops at nine squares; our own question (longest delay from any pattern in a K x K window) has no such limit. So run the
staged beam in the K x K window of compute/crossover.py and simply keep adding squares: every white cell the ant first reads at
t >= 0.7 T (up to 52 K moves into the highway) is tried, the best W (at most PER sharing all but one square) go on.

Fixed before running: W = 12, PER = 3 (139's settings), start = the empty grid (no known starts used), stop after PATIENCE = 3 levels without a new best or at
MAXN = 80 squares. (Wider beams and `known` runs were added after reading the first results.) Compared with the archived crossover runs at the same K (3000 generations; mu 40: ~1.2M evaluations, mu 200: ~6M).

    python3 experiments/145_chains_in_window.py run K [W PER [1]]   writes results/145_chains_K<K>_W<W>[_known].json after every level (last 1: with `seeds`)
    python3 experiments/145_chains_in_window.py summary         comparison table + independent checks -> results/145_chains_in_window.json
No randomness. Patterns are stored in ant/sim.py's convention (y down). T is busy_onset's; run_fast's onset is T - 1.
"""
import importlib.util, json, pathlib, statistics as st, sys, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset, extend
from ant.sim import run_fast
from compute.busy_beam import norm, select
FROM_PCT, PATIENCE, MAXN, MAX, CHUNKS = 70, 3, 80, 20_000_000, 12


def box(K):
    """The window [-(K//2), K - K//2 - 1]^2 of compute/crossover.py, turned to y up."""
    lo = -(K // 2)
    return lo, lo + K - 1, -(lo + K - 1), -lo


def down(s):
    return norm((x, -y) for x, y in s)


def work(task):
    i, s, a, b, K = task
    have = set(s)
    return i, [(T, norm(s + (c,))) for c, _, T in extend(s, a, b, box(K), MAX) if c not in have]


def seeds(K):
    """Added after the first runs: {start: T} of all busy-ant starts in 143's beams (n <= 9, built from table starts and our own) that fit the window."""
    x0, x1, y0, y1 = box(K)
    out = {}
    for f in (ROOT / "results").glob("143_beam_R*.json"):
        for L in json.load(open(f))["levels"]:
            out.update((norm(s), T) for T, s in L["beam"] if all(x0 <= x <= x1 and y0 <= y <= y1 for x, y in s))
    return out


def run(K, W=12, PER=3, known=0):
    S, tag = (seeds(K), "_known") if known else ({}, "")
    t0, total, best, stale, odd = time.time(), 0, 0, 0, []
    beam, levels = [(busy_onset(())[0], ())], []
    with Pool(4) as pool:
        while len(levels) < MAXN and stale < PATIENCE and beam:
            tasks = []
            for i, (T, s) in enumerate(beam):
                a, b = T * FROM_PCT // 100, T + 52 * K
                cut = [a + (b - a) * j // CHUNKS for j in range(CHUNKS + 1)]
                tasks += [(i, s, u, v, K) for u, v in zip(cut, cut[1:])]
            kids = [[] for _ in beam]
            for i, c in pool.imap_unordered(work, tasks, chunksize=1):
                kids[i] += c
            P = {}
            for c in kids:
                odd += [(T, down(s)) for T, s in c if T is None or T < 0]
                P.update((s, T) for T, s in sorted((x for x in c if x[0] and x[0] > 0), key=lambda x: (-x[0], x[1]))[:3 * PER])
            P.update((s, T) for s, T in S.items() if len(s) == len(levels) + 1)
            n = sum(map(len, kids))
            total += n
            beam = select(P, W, PER)
            if not beam:
                break
            stale = 0 if beam[0][0] > best else stale + 1
            best = max(best, beam[0][0])
            levels.append(dict(n=len(levels) + 1, best=beam[0][0], worst=beam[-1][0], evals=n, evals_total=total, seconds=round(time.time() - t0), pattern=down(beam[0][1])))
            json.dump(dict(K=K, W=W, PER=PER, FROM_PCT=FROM_PCT, levels=levels, undecided=odd), open(ROOT / f"results/145_chains_K{K}_W{W}{tag}.json", "w"))
            print("K", K, "W", W, tag, "n", len(levels), "best", beam[0][0], "worst", beam[-1][0], "evals", n, "total", total, "undecided", len(odd), round(time.time() - t0), "s", flush=True)


def archive():
    """{(K, mu): [bests]} of all archived standard 3000-generation runs, and the best onset known per K over all archives."""
    by, top, seen = {}, {}, set()
    for f in sorted((ROOT / "results").glob("*worker_batches*.json")):
        for e in json.load(open(f)).get("runs", []):
            p = e["params"]
            if e["job_id"] in seen:
                continue
            seen.add(e["job_id"])
            top[p["K"]] = max(top.get(p["K"], 0), e["best"])
            if p["gens"] == 3000 and p.get("niche", 5) == 5:
                by.setdefault((p["K"], p.get("mu", 40)), []).append(e["best"])
    return by, top


def verify(task):
    s, T = task
    s = [tuple(c) for c in s]
    sp = importlib.util.spec_from_file_location("e133", ROOT / "experiments/133_verify_busy_start.py")
    e133 = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(e133)
    c = e133.check(down(s), T + e133.EXTRA)
    f = busy_onset(down(s), 20_000_000, 8192)[0]
    return dict(c, fast_8192=f, run_fast=run_fast(s, max_steps=20_000_000, size=8192).highway_onset, ok=c["T"] == T == f and c["clear_of_everything_before_T"])


def summary():
    by, top = archive()
    out = []
    for f in sorted((ROOT / "results").glob("145_chains_K*_W*.json"), key=lambda f: json.load(open(f))["K"]):
        d = json.load(open(f))
        K, L = d["K"], d["levels"]
        b = max(L, key=lambda l: l["best"])
        out.append(dict(K=K, known="known" in f.stem, W=d["W"], PER=d["PER"], best=b["best"], squares=b["n"], evals=L[-1]["evals_total"], seconds=L[-1]["seconds"], undecided=len(d["undecided"]), pattern=b["pattern"],
                        archive_best=top.get(K), median_mu40=st.median(by[K, 40]) if (K, 40) in by else None, median_mu200=st.median(by[K, 200]) if (K, 200) in by else None,
                        first_n_above_mu200_median=next((l["n"] for l in L if (K, 200) in by and l["best"] > st.median(by[K, 200])), None)))
    with Pool(4) as pool:
        for r, c in zip(out, pool.map(verify, [(r["pattern"], r["best"]) for r in out], chunksize=1)):
            r["check"] = c
            print({k: v for k, v in r.items() if k not in ("pattern", "check")}, "x archive best %.2f" % (r["best"] / r["archive_best"]) if r["archive_best"] else "", "OK" if c["ok"] else "MISMATCH", "run_fast", c["run_fast"])
    json.dump(out, open(ROOT / "results/145_chains_in_window.json", "w"), indent=1)


if __name__ == "__main__":
    busy_onset([]), run_fast([])
    run(*map(int, sys.argv[2:])) if sys.argv[1] == "run" else summary()

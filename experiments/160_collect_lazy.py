"""
Experiment 160: archive finished lazy_beam worker jobs, and ask of every run's best start WHEN its last undecided window cell is read.

T = t_last + tail: up to t_last the search can still choose; afterwards the ant wanders with everything decided (a lottery over what has been chosen).
Written down before looking at any tail:
  P1  for rule unread_t the median tail is about the same at every K >= 10 (within a factor 2), and t_last carries the growth with K;
  P2  for independent random colourings t_last / T stays below 10% at every K;
  P3  for unread_t t_last / T rises with K.
Every start is rebuilt from the worker's line, its T re-walked with ant/lazy.c (path) and ant/busyant.c (T_start), both on a 4096 grid. Deterministic; bootstrap Random(160).

    python3 experiments/160_collect_lazy.py ../queue [OUT]           (default OUT: 160_lazy_jobs.json)
"""
import json, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
from ant.lazy_sim import path, to_start

SHARES = (90, 75, 50, 25, 10)


def exit_colours(K, c, black):
    """Inverse of lazy_sim.to_start: window colours (rows) at the first exit above column c, for an ordinary start (ant at (0, 0) facing north). Tries both possible last moves."""
    want = sorted(map(tuple, black))
    for d in (1, 3):
        cells = set()
        for x, y in want:
            for _ in range(d):
                x, y = y, -x
            cells.add((x + c, y + K - 1))
        cells ^= {(c, K - 1)}
        if all(0 <= x < K and 0 <= y < K for x, y in cells):
            col = [[int((x, y) in cells) for x in range(K)] for y in range(K)]
            if to_start(K, c, col) == want:
                yield col


def anatomy(a):
    K, r = a
    black = [tuple(map(int, p.split(","))) for p in r["line"].split(": ")[1].split()]
    for col in exit_colours(K, r["column"], black):
        T, tr, _ = path(K, r["column"], col)
        if T == r["T"]:
            break
    else:
        return None
    N = K * K
    ok = busy_onset(black, 200_000_000)[0] == r["T_start"]
    return dict(T_start=r["T_start"], ok=ok, read=len(tr), t_last=tr[-1], tail=T - tr[-1], t_when_unread={q: tr[min(int(N * (100 - q) / 100), len(tr) - 1)] for q in SHARES})


if __name__ == "__main__":
    path(3, 0, [[0] * 3] * 3); busy_onset([])
    R, out = random.Random(160), []
    files = sorted((pathlib.Path(sys.argv[1]) / "results").glob("*.json"))
    with Pool(4) as pool:
        for f in files:
            d = json.load(open(f))
            if d["kind"] != "lazy_beam":
                continue
            assert d["status"] == "ok", f
            P, runs = d["result"]["params"], d["result"]["runs"]
            A = pool.map(anatomy, [(P["K"], r) for r in runs])
            T = [r["T_start"] for r in runs]
            b = runs[max(range(len(T)), key=T.__getitem__)]
            good = [a for a in A if a]
            bs = sorted(st.median(R.choices(T, k=len(T))) for _ in range(2000))
            o = dict(job=d["job_id"], worker=d["worker"], seconds=d["seconds"], params=P, n=len(T), T=T, median=st.median(T), ci=[bs[100], bs[1899]], best=max(T), best_line=b["line"],
                     curve=[st.median(c) for c in zip(*(r["curve"] for r in runs))], passes=st.median(r["passes"] for r in runs), bad=sum(r["bad"] for r in runs), steps=sum(r["steps"] for r in runs),
                     unmatched=len(A) - len(good), mismatched=sum(not a["ok"] for a in good), t_last=[a["t_last"] for a in good], tail=[a["tail"] for a in good], cells_read=st.median(a["read"] for a in good),
                     share_last=st.median(a["t_last"] / a["T_start"] for a in good), t_when_unread={q: st.median(a["t_when_unread"][q] / a["T_start"] for a in good) for q in SHARES},
                     t_unread_runs={q: [a["t_when_unread"][q] for a in good] for q in SHARES})
            out.append(o)
            print(f"{o['job']:28s} n {o['n']:3d} median {o['median']:>11,.0f} ({bs[100]:,.0f}-{bs[1899]:,.0f}) best {o['best']:>10,} | t_last {st.median(o['t_last']):>10,.0f} share {o['share_last']:.2f} tail {st.median(o['tail']):>9,.0f}",
                  f"read {o['cells_read'] / P['K'] ** 2:.3f} | unread 50/25/10% at", *(f"{o['t_when_unread'][q]:.2f}" for q in (50, 25, 10)), "| bad", o["bad"], "unmatched", o["unmatched"], "mismatch", o["mismatched"], flush=True)
    json.dump(out, open(ROOT / "results" / (sys.argv[2] if len(sys.argv) > 2 else "160_lazy_jobs.json"), "w"))
    print(len(out), "jobs archived of", len(files), "result files")

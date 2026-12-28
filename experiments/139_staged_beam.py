"""
Experiment 139: build busy-ant starts one square at a time (follows 138).

138: a square changes nothing until the ant reads it, and in the best starts most squares are read close to the onset the walk would have had without them.
So instead of an evolutionary search, extend a start by *every* square that can matter late: all cells of the box the ant first reads at
t >= FROM * T, up to T + 104 R (the highway crosses the box in at most that many moves). Keep the best W starts (at most PER per parent) and repeat.

    python3 experiments/139_staged_beam.py scratch R      from the empty start, no outside knowledge, n = 1..9
    python3 experiments/139_staged_beam.py known R N      from the best starts with exactly N squares in the box known after batches busy-1/2 (results/136)
Fixed before running: FROM = 0.7, W = 12, PER = 3. Compared with the worker jobs at the same n and R (2.7-2.9M evaluations each).
Added after reading the first runs: `wide R W PER`, scratch with another beam width (exploratory).
Writes results/139_staged_beam_<mode>_R<R>.json (wide: ..._W<W>.json) after every level. No randomness.
"""
import json, pathlib, sys, time
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
FROM, W, PER, MAX = 0.7, 12, 3, 20_000_000
MOVES = ((0, 1), (1, 0), (0, -1), (-1, 0))


def candidates(task):
    """Cells of the box first read at t >= FROM * T, up to 104 R moves into the highway."""
    start, T, R = task
    black, seen, x, y, h, lo, out = set(start), set(), 0, 0, 0, FROM * T, []
    for t in range(T + 104 * R):
        c = (x, y)
        if c not in seen:
            seen.add(c)
            if t >= lo and -R <= x <= R and -R <= y <= R and c not in start:
                out.append(c)
        if c in black:
            h = (h + 3) & 3
            black.discard(c)
        else:
            h = (h + 1) & 3
            black.add(c)
        x, y = x + MOVES[h][0], y + MOVES[h][1]
    return out


def score(start):
    T, steps, edge = busy_onset(start, MAX)
    return T, steps, edge


def main(mode, R, N=0, per_parent=PER):
    W = N if mode == "wide" else globals()["W"]
    PER = per_parent
    tag = f"_W{W}" if mode == "wide" else ""
    t0 = time.time()
    score([])
    if mode in ("scratch", "wide"):
        beam = [(score([])[0], ())]
    else:
        known = {}
        for j in json.load(open(ROOT / "results/136_busy_batches_1_2.json")):
            for s, T in [(t["black"], t["T"]) for t in j["top"]] + ([(j["best_seed"], j["best_seed_T"])] if j["best_seed"] else []):
                if len(s) == N and max(abs(v) for c in s for v in c) <= R:
                    known[tuple(sorted(map(tuple, s)))] = T
        beam = sorted(((T, s) for s, T in known.items()), reverse=True)[:W]
    out = dict(mode=mode, R=R, FROM=FROM, W=W, PER=PER, levels=[dict(n=len(beam[0][1]), beam=beam, evals=0)], undecided=[])
    total = 0
    with Pool(4) as pool:
        for n in range(len(beam[0][1]) + 1, 10):
            C = pool.map(candidates, [(s, T, R) for T, s in beam], chunksize=1)
            jobs, seen = [], set()
            for i, (cs, (T, s)) in enumerate(zip(C, beam)):
                for c in cs:
                    k = tuple(sorted(s + (c,)))
                    if k not in seen:
                        seen.add(k)
                        jobs.append((i, k))
            res = pool.map(score, [k for _, k in jobs], chunksize=20)
            out["undecided"] += [dict(black=k, steps=r[1], edge=r[2]) for (_, k), r in zip(jobs, res) if r[0] is None]
            total += len(jobs)
            ranked = sorted(((r[0], k, i) for (i, k), r in zip(jobs, res) if r[0]), key=lambda v: (-v[0], v[1]))
            new, per = [], {}
            for T, k, i in ranked:
                if per.get(i, 0) < PER and len(new) < W:
                    per[i] = per.get(i, 0) + 1
                    new.append((T, k))
            longer = sum(T > beam[i][0] for T, k, i in ranked) / len(ranked)
            beam = new
            out["levels"].append(dict(n=n, beam=beam, evals=len(jobs), evals_total=total, share_longer_than_parent=longer, seconds=round(time.time() - t0)))
            json.dump(out, open(ROOT / f"results/139_staged_beam_{mode}_R{R}{tag}.json", "w"), indent=1)
            print(mode, R, "n", n, "best", beam[0][0], "worst kept", beam[-1][0], "evals", len(jobs), "total", total, "longer", round(longer, 3), "undecided", len(out["undecided"]), round(time.time() - t0), "s |",
                  f"{n}: " + " ".join(f"{a},{b}" for a, b in beam[0][1]), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), *map(int, sys.argv[3:]))

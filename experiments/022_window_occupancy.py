"""
Experiment 022: where does the ant spend its transient? (Phase 2, mechanism)

Entry 026 found the 3000-gen median onset grows roughly linearly in K at large
K (local log-log slope ~1.0-1.1 over K = 100..200). As a first look at why,
replay each job-best pattern of the 3000-gen sweep (16 seeds per K, for
K = 10, 40, 100, 200) up to its highway onset and measure, relative to the hard
K x K window the search was confined to:

  - first_exit: first step the ant is outside the window;
  - frac_inside: fraction of the transient spent inside the window;
  - n_exits: number of times the ant leaves the window;
  - last_inside: last step inside the window (onset - last_inside = how long the
    ant was outside when the highway started);
  - max_out: largest L-inf distance beyond the window edge before onset;
  - frac_window_visited: fraction of window cells the ant visited;
  - frac_window_original: fraction of window cells whose colour at onset equals
    the initial colour (1 - erosion).

Deterministic, no randomness. Patterns from results/019 (cw17 K=10/40/100) and
results/021 (K=200: cw18-0 and cw19-1 retries).
    python3 experiments/022_window_occupancy.py
Writes results/022_window_occupancy.json.
"""
import json, pathlib, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import DX, DY, run_fast
from compute.crossover import unpack

SIZE = 8192


def occupancy(args):
    job_id, K, hexpat, onset = args
    pat = unpack(hexpat, K)
    assert run_fast(pat, max_steps=onset + 200_000, size=SIZE).highway_onset == onset
    lo = -(K // 2)
    hi = lo + K - 1
    half = SIZE // 2
    grid = bytearray(SIZE * SIZE)
    for (x, y) in pat:
        grid[(y + half) * SIZE + (x + half)] = 1
    init = bytes(grid)  # copy for the erosion measure
    visited = bytearray(K * K)
    x = y = 0
    d = 0
    inside = True
    first_exit = None
    n_exits = 0
    steps_inside = 0
    last_inside = 0
    max_out = 0
    for t in range(1, onset + 1):
        i = (y + half) * SIZE + (x + half)
        if inside:
            visited[(y - lo) * K + (x - lo)] = 1
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        now_in = lo <= x <= hi and lo <= y <= hi
        if now_in:
            steps_inside += 1
            last_inside = t
        else:
            out = max(lo - x, x - hi, lo - y, y - hi)
            if out > max_out:
                max_out = out
            if inside:
                n_exits += 1
                if first_exit is None:
                    first_exit = t
        inside = now_in
    same = 0
    for yy in range(lo, hi + 1):
        row = (yy + half) * SIZE + half
        for xx in range(lo, hi + 1):
            same += grid[row + xx] == init[row + xx]
    return dict(job_id=job_id, K=K, onset=onset, black_cells=len(pat),
                first_exit=first_exit, frac_inside=round(steps_inside / onset, 4),
                n_exits=n_exits, last_inside=last_inside,
                outside_at_onset=onset - last_inside, max_out=max_out,
                frac_window_visited=round(sum(visited) / (K * K), 4),
                frac_window_original=round(same / (K * K), 4))


def main():
    tasks = []
    r19 = json.load(open(ROOT / "results/019_worker_batches_017_018.json"))["runs"]
    for e in r19:
        K = e["params"]["K"]
        if e["job_id"].startswith("cw17-") and K in (10, 40, 100) and e["params"]["gens"] == 3000:
            tasks.append((e["job_id"], K, e["best_pattern_hex"], e["best"]))
    r21 = json.load(open(ROOT / "results/021_worker_batches_018_019.json"))["runs"]
    for e in r21:
        if e["params"]["K"] == 200 and e["params"]["gens"] == 3000:
            tasks.append((e["job_id"], 200, e["best_pattern_hex"], e["best"]))
    tasks.sort(key=lambda t: -t[3])  # longest first for load balance
    with Pool(4) as p:
        rows = p.map(occupancy, tasks, chunksize=1)
    rows.sort(key=lambda r: (r["K"], r["job_id"]))
    summary = {}
    for K in sorted({r["K"] for r in rows}):
        g = [r for r in rows if r["K"] == K]
        summary[f"K{K}"] = {k: st.median(r[k] for r in g) for k in
                            ("onset", "first_exit", "frac_inside", "n_exits", "outside_at_onset",
                             "max_out", "frac_window_visited", "frac_window_original")}
        summary[f"K{K}"]["n"] = len(g)
        summary[f"K{K}"]["onset_per_K"] = round(summary[f"K{K}"]["onset"] / K)
        print(K, summary[f"K{K}"])
    json.dump(dict(summary=summary, rows=rows), open(ROOT / "results/022_window_occupancy.json", "w"),
              indent=1)


if __name__ == "__main__":
    main()

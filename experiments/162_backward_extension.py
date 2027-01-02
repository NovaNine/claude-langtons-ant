"""
Experiment 162: make a window start longer by walking the ant BACKWARDS from it for as long as the ant stays inside the K x K window (every cell it flips is then a window cell, so
each earlier state is a start of the same family). Idea: Uriel (Calibrated Ghosts), as described in eve-beta's README. Applied to the best K = 7 and K = 10 starts of
results/160_lazy_jobs.json. Checked with 133's dictionary ant and ant/busyant.c; writes certificates/lazy-K<K>-<T>.json and results/162_backward_extension.json. Deterministic.

    python3 experiments/162_backward_extension.py
"""
import importlib.util, json, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
s = importlib.util.spec_from_file_location("e133", ROOT / "experiments/133_verify_busy_start.py")
e133 = importlib.util.module_from_spec(s); s.loader.exec_module(e133)


def backward(black, K, x0, y0):
    """Longest run backwards with the ant inside [x0, x0+K) x [y0, y0+K). Returns (steps, black cells re-based so that the ant is at (0, 0) facing north)."""
    b, x, y, h, n = set(map(tuple, black)), 0, 0, 0, 0
    while True:
        px, py = x - e133.MOVES[h][0], y - e133.MOVES[h][1]
        if not (x0 <= px < x0 + K and y0 <= py < y0 + K):
            break
        was_black = (px, py) not in b                        # the move flipped it
        (b.add if was_black else b.discard)((px, py))
        x, y, h, n = px, py, (h + (1 if was_black else 3)) & 3, n + 1        # undo: black had turned left, white right
    out = []
    for cx, cy in b:
        cx, cy = cx - x, cy - y
        for _ in range(h):
            cx, cy = -cy, cx                                 # undo h clockwise quarter turns
        out.append([cx, cy])
    return n, sorted(out)


if __name__ == "__main__":
    J, res = {j["job"]: j for j in json.load(open(ROOT / "results/160_lazy_jobs.json"))}, []
    for K in (7, 10):
        j = J[f"lazy-1-0-K{K}-unread_t"]
        black = [list(map(int, p.split(","))) for p in j["best_line"].split(": ")[1].split()]
        xs, ys = [p[0] for p in black] + [0], [p[1] for p in black] + [0]
        best = (0, black)
        for x0 in range(max(xs) - K + 1, min(xs) + 1):       # every placement of the window
            for y0 in range(max(ys) - K + 1, min(ys) + 1):
                best = max(best, backward(black, K, x0, y0))
        n, b = best
        T = j["best"] + n
        xs, ys = [p[0] for p in b] + [0], [p[1] for p in b] + [0]
        c = e133.check(b, T + e133.EXTRA)
        o = dict(K=K, T_before=j["best"], backward_steps=n, T=T, squares=len(b), box_with_ant=[max(xs) - min(xs) + 1, max(ys) - min(ys) + 1], check=c, busyant=busy_onset([tuple(p) for p in b], 20_000_000, 8192)[0], black=b)
        assert c["T"] == T == o["busyant"] and c["clear_of_everything_before_T"] and max(o["box_with_ant"]) <= K, o
        json.dump(dict(ant=[0, 0], heading=0, black=b, T=T, shift=c["shift"]), open(ROOT / f"certificates/lazy-K{K}-{T}.json", "w"))
        res.append(o)
        print({k: v for k, v in o.items() if k != "black"}, f"{len(b)}: " + " ".join(f"{x},{y}" for x, y in b))
    json.dump(res, open(ROOT / "results/162_backward_extension.json", "w"), indent=1)

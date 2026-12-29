"""
Experiment 147: read the best K = 200 chain of 145 square by square (138's reading), and how much of its run is young highway.

    python3 experiments/147_chain_anatomy.py
For the squares in the order the ant first reads them: the move of that first reading, T of the start made of the squares read so far, and whether the square was
read on a highway already under way. "Young highway" = stretches of >= 4 x 104 moves whose turns repeat with period 104, before T. Also the share of time and the extent
(largest |x|, |y|) of the walk. Same for the dense 4,500,813 record. Writes results/147_chain_anatomy.json. Deterministic.
"""
import json, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset

MOVES = ((0, 1), (1, 0), (0, -1), (-1, 0))


def walk(start, n):
    """First reading time of every start square, the turn word, extent and number of distinct squares read."""
    black, todo, first = set(start), set(start), {}
    x = y = h = ext = 0
    turns, seen = bytearray(n), set()
    for t in range(n):
        c = (x, y)
        seen.add(c)
        if c in todo:
            todo.discard(c)
            first[c] = t
        if c in black:
            black.discard(c); turns[t] = 1; h = (h + 3) & 3
        else:
            black.add(c); h = (h + 1) & 3
        x, y = x + MOVES[h][0], y + MOVES[h][1]
        ext = max(ext, x, -x, y, -y)
    return first, turns, ext, len(seen)


def young(turns, periods=4):
    """[(start, length)] of period-104 stretches of at least `periods` periods."""
    out, run = [], 0
    for t in range(104, len(turns)):
        if turns[t] == turns[t - 104]:
            run += 1
        else:
            if run >= periods * 104:
                out.append((t - run - 104, run + 104))
            run = 0
    return out


if __name__ == "__main__":
    out = {}
    chain = json.load(open(ROOT / "results/145_chains_K200_W60.json"))
    b = max(chain["levels"], key=lambda l: l["best"])
    dense = json.load(open(ROOT / "certificates/record-4500813.json"))
    for name, start, T in (("chain", [(x, -y) for x, y in b["pattern"]], b["best"]), ("dense", [tuple(c) for c in dense["black"]], dense["T"])):
        first, turns, ext, cells = walk(start, T)
        Y = young(turns)
        r = out[name] = dict(T=T, squares=len(start), squares_read=len(first), extent=ext, distinct_cells_read=cells, moves_per_cell=round(T / cells, 1), young_highways=len(Y), young_share=round(sum(l for _, l in Y) / T, 4), longest_young=max((l for _, l in Y), default=0))
        print(name, r)
        if name == "chain":
            order, prev = sorted(first, key=first.get), busy_onset([])[0]
            r["stages"] = []
            for i, c in enumerate(order):
                T1 = busy_onset(order[:i + 1], 20_000_000)[0]
                r["stages"].append(dict(square=c, first_read=first[c], T_before=prev, T_after=T1, on_highway=first[c] >= prev))
                print(i + 1, c, first[c], prev, "->", T1, "gain", T1 - prev, "read at %.3f of T before" % (first[c] / prev))
                prev = T1
    json.dump(out, open(ROOT / "results/147_chain_anatomy.json", "w"), indent=1)

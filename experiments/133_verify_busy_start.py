"""
Experiment 133: independent check of a busy-ant start (Entry 082) with a plain dictionary ant, no shared code with ant/busyant.c.

Table conventions (y north, ant at (0,0) facing north, black = turn left). T = least move from which the colours read repeat every 104
moves. Permanence: from T on the ant repeats a 104-move cycle shifted by (sx, sy) each time, so it is enough that (a) the cycle reads the
same colours for enough periods to leave every square visited or black before T behind along the shift, which is checked directly
by running EXTRA moves and testing that every square then lies more than MARGIN behind the ant along the shift direction.

    python3 experiments/133_verify_busy_start.py
Writes results/133_busy_n5_R100.json. Deterministic.
"""
import json, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
START = [[-92, 25], [-85, -14], [-61, -42], [-46, -36], [63, 13]]       # found by job busy-1-n5-R100-seeded (gen 63)
SEED = [[-61, -42], [-46, -36], [-85, -14], [-96, 21], [67, 6]]         # its best seed, from the busy-ant table
MOVES = ((0, 1), (1, 0), (0, -1), (-1, 0))
EXTRA, MARGIN = 200_000, 12


def check(start, limit):
    black, x, y, h, turns, pos = {tuple(c) for c in start}, 0, 0, 0, bytearray(), []
    for _ in range(limit):
        b = (x, y) in black
        turns.append(b)
        pos.append((x, y))
        h = (h + (3 if b else 1)) & 3
        (black.discard if b else black.add)((x, y))
        x, y = x + MOVES[h][0], y + MOVES[h][1]
    t = limit - 104
    while t and turns[t - 1] == turns[t + 103]:
        t -= 1
    s = (pos[t + 104][0] - pos[t][0], pos[t + 104][1] - pos[t][1])
    along = lambda c: c[0] * s[0] + c[1] * s[1]
    front = max(map(along, set(pos[:t]) | {tuple(c) for c in start}))
    tail = min(map(along, pos[-208:]))
    return dict(T=t, shift=s, moves_run=limit, clear_of_everything_before_T=tail > front + MARGIN * (abs(s[0]) + abs(s[1])),
                periodic_moves_checked=limit - t)


if __name__ == "__main__":
    out = dict(n=5, R=100, black=START, line="5: " + " ".join(f"{a},{b}" for a, b in START), found_by="busy-1-n5-R100-seeded, generation 63",
               check=check(START, 879_816 + EXTRA), seed_black=SEED, seed_check=check(SEED, 798_042 + EXTRA))
    print(json.dumps(out, indent=1))
    json.dump(out, open(ROOT / "results/133_busy_n5_R100.json", "w"), indent=1)

"""
Experiment 004: anatomy of record patterns (Phase 2 start).

For the top-N patterns of results/002_hillclimb_5x5.json (and the empty grid
as reference), run the ant to its highway onset and measure: onset, black
cells at onset, bounding box of the visited region, max distance from origin
before onset, and number of times the ant returns within radius 3 of the
origin after step 1000. Deterministic (no randomness). Writes
results/004_record_anatomy.json
"""
import json, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from ant.sim import run_fast, DX, DY

ROOT = pathlib.Path(__file__).resolve().parents[1]
N = int(sys.argv[1]) if len(sys.argv) > 1 else 10


def anatomy(pat):
    onset = run_fast(pat, max_steps=3_000_000).highway_onset
    grid, x, y, d = {tuple(c): 1 for c in pat}, 0, 0, 0
    xs, ys, returns, far, inside = [0], [0], 0, 0, False
    for t in range(onset):
        v = grid.get((x, y), 0)
        d = (d - 1) & 3 if v else (d + 1) & 3
        grid[(x, y)] = v ^ 1
        x += DX[d]; y += DY[d]
        xs.append(x); ys.append(y)
        far = max(far, abs(x) + abs(y))
        near = abs(x) <= 3 and abs(y) <= 3
        if near and not inside and t > 1000:
            returns += 1
        inside = near
    black = sum(grid.values())
    return dict(onset=onset, black_at_onset=black, bbox=[min(xs), max(xs), min(ys), max(ys)],
                max_l1=far, returns_to_origin_after_1000=returns)


if __name__ == "__main__":
    recs = json.loads((ROOT / "results/002_hillclimb_5x5.json").read_text())["results"][:N]
    out = [dict(label="empty", **anatomy([]))]
    out += [dict(label=f"rec{i}", pattern=r["pattern"], **anatomy(r["pattern"])) for i, r in enumerate(recs)]
    (ROOT / "results/004_record_anatomy.json").write_text(json.dumps(out))
    for o in out:
        print(o["label"], o["onset"], o["black_at_onset"], o["bbox"], o["max_l1"], o["returns_to_origin_after_1000"])

"""
Experiment 016a: re-verify the 1,096,328 record (015, K=100 seed 2) at
max_steps 20M, grid 8192 (deterministic; no seed).
  python3 experiments/016_verify_record.py
Writes results/016_verify_record.json
"""
import json, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
d = json.load(open(ROOT / "results" / "015_scaling_extend.json"))
runs = [r for r in d["runs"] if r["top"][0]["onset"] >= 1_000_000]
out = []
for r in runs:
    pat = [tuple(c) for c in r["top"][0]["pattern"]]
    res = run_fast(pat, max_steps=20_000_000, size=8192)
    out.append(dict(name=r["name"], recorded=r["top"][0]["onset"],
                    onset_20M_8192=res.highway_onset, steps_run=res.steps_run,
                    left_grid=res.left_grid, black_cells=len(pat)))
    print(out[-1])
json.dump(out, open(ROOT / "results" / "016_verify_record.json", "w"), indent=1)

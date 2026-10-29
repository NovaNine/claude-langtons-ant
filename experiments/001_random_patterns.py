"""
Experiment 001: random finite starting patterns.

Reproduces the first chat experiment (2026-10-29): 40 random patterns at
each of 5x5, 10x10, 20x20, density 0.5. Writes results/001_random_patterns.json.
"""

import json, random, statistics, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from ant.sim import run


def random_pattern(size, density, rng):
    lo = -(size // 2)
    return {(x, y) for x in range(lo, lo + size)
                   for y in range(lo, lo + size) if rng.random() < density}


def main():
    rng = random.Random(1)
    out = {}
    for size in (5, 10, 20):
        onsets, unresolved = [], 0
        for _ in range(40):
            r = run(random_pattern(size, 0.5, rng))
            if r.highway_onset is None:
                unresolved += 1
            else:
                onsets.append(r.highway_onset)
        out[f"{size}x{size}"] = {
            "n": 40, "unresolved": unresolved,
            "median": statistics.median(onsets),
            "min": min(onsets), "max": max(onsets),
        }
        print(size, out[f"{size}x{size}"])
    path = pathlib.Path(__file__).resolve().parents[1] / "results/001_random_patterns.json"
    path.write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

"""
Experiment 006: time profile of the ant's visited region (Phase 2).

For each pattern, replay up to its highway onset and sample every SAMPLE
steps: L-inf radius R of ever-visited cells, number of black cells, and the
ant's current L-inf distance from origin. Summarise as: step at which R
reaches 50/90/100% of its onset-time value, and the longest stretch
(in steps) where R did not grow ("quiet" stretch) -- to see whether records
are one long chaotic phase or have separate quiet/active phases.
Deterministic. Patterns: empty grid, top-10 5x5 records of 002, and the
best pattern per K from 003 and (if present) 005.
Writes results/006_radius_profile.json
"""
import json, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from ant.sim import run_fast

ROOT = pathlib.Path(__file__).resolve().parents[1]
SAMPLE = 500
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)


def profile(pat, onset, size=4096):
    half = size // 2
    g = bytearray(size * size)
    for x, y in pat:
        g[(y + half) * size + x + half] = 1
    nblack = len(pat)
    x = y = half; d = 0; R = 0
    series = []
    for t in range(onset):
        i = y * size + x
        if g[i]: d = (d - 1) & 3; nblack -= 1
        else: d = (d + 1) & 3; nblack += 1
        g[i] ^= 1
        x += DX[d]; y += DY[d]
        r = max(abs(x - half), abs(y - half))
        if r > R: R = r
        if t % SAMPLE == 0:
            series.append((t, R, nblack))
    return series


def summarise(series, onset):
    Rend = series[-1][1]
    def reach(f):
        return next(t for t, R, _ in series if R >= f * Rend)
    longest, last_t, last_R = 0, 0, -1
    start = 0
    for t, R, _ in series:
        if R > last_R:
            longest = max(longest, t - start); start = t; last_R = R
    longest = max(longest, series[-1][0] - start)
    return dict(onset=onset, R_end=Rend, t50=reach(.5), t90=reach(.9),
                longest_no_growth=longest, black_max=max(b for _, _, b in series))


def collect():
    pats = [("empty", [])]
    r2 = json.load(open(ROOT / "results/002_hillclimb_5x5.json"))
    rows = sorted((r for r in r2["results"] if r["status"] == "ok"), key=lambda r: -r["onset"])[:10]
    for i, r in enumerate(rows):
        pats.append((f"002_5x5_top{i}", r["pattern"]))
    for fn in ("003_anneal_vs_climb", "005_sa_long_budget"):
        p = ROOT / f"results/{fn}.json"
        if p.exists():
            best = {}
            for r in json.load(open(p))["results"]:
                k = (r["K"], r.get("method", "sa"))
                if k not in best or r["best"] > best[k]["best"]:
                    best[k] = r
            for (K, m), r in sorted(best.items()):
                pats.append((f"{fn[:3]}_{m}_K{K}_best", r["pattern"]))
    return pats


if __name__ == "__main__":
    out = []
    for name, pat in collect():
        pat = [tuple(c) for c in pat]
        r = run_fast(pat, max_steps=3_000_000)
        s = summarise(profile(pat, r.highway_onset), r.highway_onset)
        s["name"] = name
        out.append(s)
        print(name, s)
    (ROOT / "results/006_radius_profile.json").write_text(json.dumps(out, indent=1))

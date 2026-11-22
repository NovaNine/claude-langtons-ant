"""
Experiment 040: what in the 16-64-cell ring makes records' neighbourhoods barren?
(Phase 2, mechanism; follow-up control to experiment 039.)

039 found: transplanted with radius r <= 16, records' and random patterns'
neighbourhoods nucleate highways alike; at r = 64 records are ~10x more barren,
as in place, with the same number of black cells. So the difference sits in the
ring 16 < rho <= 64, and it is not the black-cell count. Is it the ring's radial
density profile, or its arrangement?

Control: same cases and the same sample times as 039 (random.Random("039:" +
label), N = 400), radius-64 transplants with the inner disc rho <= R0 kept exact
(R0 = 16, 32) and the annulus R0 < rho <= 64 *shell-shuffled*: per shell of width
4 (R0 + 4k < rho <= R0 + 4(k + 1)) the black cells are redrawn uniformly among the
shell's cells, keeping their number, with random.Random("040:" + label + ":" + t
+ ":" + R0). This keeps the radial density profile and destroys angular and fine
structure. If records' shuffled transplants nucleate like random ones, the
barrenness is in the arrangement; if they stay barren, it is the radial profile.
Random patterns are shuffled the same way, as the control of the control.

Measure: share of samples with a >= 3-period 104-periodic run starting within
H = 500 / 1000 / 2000 steps (039's detector), all samples and clean-open ones;
plus 039's unshuffled r = 64 and r = R0 numbers alongside.

    python3 experiments/040_transplant_shuffle.py
Writes results/040_transplant_shuffle.json. Deterministic, ~2 min on 4 cores.
"""
import importlib.util, json, pathlib, random, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import local_snapshots

_spec = importlib.util.spec_from_file_location("e039", ROOT / "experiments/039_transplant.py")
e039 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e039)

R = 64
R0S = (16, 32)
SHELL = 4
HS = e039.HS
OUT = ROOT / "results/040_transplant_shuffle.json"


def shells(r0):
    """Cells of each width-SHELL shell of the annulus r0 < rho <= R."""
    out = []
    for k in range((R - r0) // SHELL):
        a, b = (r0 + SHELL * k) ** 2, (r0 + SHELL * (k + 1)) ** 2
        out.append([(x, y) for y in range(-R, R + 1) for x in range(-R, R + 1) if a < x * x + y * y <= b])
    return out


SHELLS = {r0: shells(r0) for r0 in R0S}


def shuffled(cells, r0, rng):
    inner = [c for c in cells if c[0] ** 2 + c[1] ** 2 <= r0 * r0]
    out = list(inner)
    for sh in SHELLS[r0]:
        sset = set(sh)
        n = sum(c in sset for c in cells)
        out += rng.sample(sh, n)
    return out


def analyse(args):
    label, K, pat, T, starts, prev = args
    times = [s["t"] for s in prev]
    snaps = local_snapshots(pat, times, R)
    res = []
    for s in prev:
        cells = snaps[s["t"]][3]
        rec = dict(t=s["t"], clean=s["clean"], open=s["open"])
        for r0 in R0S:
            rng = random.Random(f"040:{label}:{s['t']}:{r0}")
            rec[f"shuf{r0}"] = e039.first_nuc(shuffled(cells, r0, rng), K)
        res.append(rec)
    return dict(label=label, K=K, samples=res)


def main():
    r030 = {c["label"]: c for c in json.load(open(ROOT / "results/030_aborted_highways.json"))["cases"]}
    r039 = {c["label"]: c for c in json.load(open(ROOT / "results/039_transplant.json"))["cases"]}
    tasks = []
    for label, K, pat in e039.e032.cases():
        c = r030[label]
        tasks.append((label, K, pat, c["onset"], e039.nuc_starts(c["runs"], c["open_run"]), r039[label]["samples"]))
    with Pool(4) as p:
        out = p.map(analyse, sorted(tasks, key=lambda t: -t[3]), chunksize=1)
    pooled = {}
    for kind in ("record", "random", "empty"):
        for K in e039.KS:
            g = [o for o in out if o["label"].startswith(kind) and o["K"] == K]
            if not g:
                continue
            prev = {(s["t"], o["label"]): s for o in g for s in r039[o["label"]]["samples"]}
            d = {}
            for stratum, keep in (("all", lambda s: True), ("clean_open", lambda s: s["clean"] and s["open"])):
                S = [(s, prev[(s["t"], o["label"])]) for o in g for s in o["samples"] if keep(s)]
                e = dict(n=len(S))
                for H in HS:
                    e[f"inplace_H{H}"] = e039.rate([p["inplace_first"] for _, p in S], H)
                    e[f"r{R}_H{H}"] = e039.rate([p["tr"][str(R)]["first"] for _, p in S], H)
                    for r0 in R0S:
                        e[f"r{r0}_H{H}"] = e039.rate([p["tr"][str(r0)]["first"] for _, p in S], H)
                        e[f"shuf{r0}_H{H}"] = e039.rate([s[f"shuf{r0}"] for s, _ in S], H)
                d[stratum] = e
            pooled[f"{kind}_K{K}"] = d
            print(kind, K, json.dumps(d))
    json.dump(dict(params=dict(R=R, R0S=R0S, SHELL=SHELL, HS=HS), pooled=pooled,
                   cases=[dict(label=o["label"], K=o["K"], samples=o["samples"]) for o in out]), open(OUT, "w"))


if __name__ == "__main__":
    main()

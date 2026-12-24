"""
Experiment 124: how much does the chance of an improvement depend on *when* a child parts from its parent?

Follow-up to 122: improvers part from a parent's path at a median ~33% of its run at K >= 40, ordinary
children at ~1%. For 121's rows: parting time tau = first move at which the child differs from the parent it
follows longer, over that parent's onset. Improvement rate per tau bin = (improvers in the bin) / (ordinary
children in the bin / PS), all improvers and all sampled children used. Also the median onset gain by bin.
A child that never parts before the parent's onset counts as tau = 1.

    python3 experiments/124_late_parting.py
Writes results/124_late_parting.json. Bootstrap over (job, 20-generation block) Random(124).
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import Tracer
from compute.crossover import unpack

_spec = importlib.util.spec_from_file_location("e122", ROOT / "experiments/122_path_inheritance.py")
e122 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e122)
PS = 0.01                                  # 121's sampling probability
EDGES = (.001, .01, .1, .3, .6, .9)
OUT = ROOT / "results/124_late_parting.json"


def chunk(args):
    job, K, rows = args
    cache, out = {}, []

    def turns(h, O):
        if h not in cache:
            if len(cache) > 60:
                cache.pop(next(iter(cache)))
            cache[h] = Tracer(unpack(h, K)).step(O)[0]
        return cache[h]
    for r in rows:
        c, best = turns(r["m"], r["O"]), (0, 1)
        for q in "ab":
            p = turns(r[q], r["O" + q])
            n = min(len(p), len(c))
            x = c[:n] != p[:n]
            best = max(best, (int(np.argmax(x)) if x.any() else n, r["O" + q]))
        out.append(dict(job=job, K=K, gen=r["gen"], tau=best[0] / best[1], win=r["win"], samp=r["samp"], gain=r["O"] / max(r["Oa"], r["Ob"])))
    return out


def main():
    tasks = []
    for p in sorted(e122.PARTS.glob("cw*.json")):
        d = json.load(open(p))
        R = sorted((r for r in d["rows"] if r["O"]), key=lambda r: (r["gen"], r["a"]))
        tasks += [(d["job"], d["K"], R[i:i + 60]) for i in range(0, len(R), 60)]
    with Pool(4) as pool:
        rows = [r for x in pool.imap_unordered(chunk, tasks) for r in x]
    rows.sort(key=lambda r: (r["job"], r["gen"], r["tau"], r["gain"]))
    rng, out = random.Random(124), {}
    for lab, sel in [(f"K={K}", lambda r, K=K: r["K"] == K) for K in (20, 40, 60, 100)] + [("K>=40", lambda r: r["K"] >= 40), ("K>=40 late (gen > 150)", lambda r: r["K"] >= 40 and r["gen"] > 150)]:
        q = [r for r in rows if sel(r)]
        out[lab] = {}
        for lo, hi in zip((0,) + EDGES, EDGES + (9,)):
            z = [r for r in q if lo <= r["tau"] < hi]
            w = [r for r in z if r["win"]]
            c = out[lab][f"{lo}-{hi if hi < 9 else 1}"] = dict(ordinary=sum(r["samp"] for r in z), improvers=len(w), rate=e122.ratio_ci(z, lambda r: r["win"], lambda r: r["samp"] / PS, rng) if any(r["samp"] for r in z) else None,
                                                              gain=st.median(r["gain"] for r in w) if w else None)
            print(lab, f"{lo}-{hi}", c["ordinary"], c["improvers"], "rate", e122.fm(c["rate"]), "gain", c["gain"] and round(c["gain"], 3))
    json.dump(dict(EDGES=EDGES, PS=PS, table=out), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

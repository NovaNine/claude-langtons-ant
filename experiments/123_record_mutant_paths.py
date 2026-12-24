"""
Experiment 123: 122's path measures for mutants of the *final* records, K = 10-200.

122 covers optimiser children of the first few hundred generations at K = 20-100. Here: 068's 56 standard
records (8 per K) and the first NCH of 071's children of each (1-3 flipped window cells, same seeds; onsets
must match 071's), so the K-trend can be read up to K = 200 with the mutation held fixed. The stretch before
the ant first stands on a flipped cell is the parent's path trivially, so shares and launch hazards are
given from there on.

    python3 experiments/123_record_mutant_paths.py
Writes results/123_record_mutant_paths.json. Seeds: Random("071:label"); bootstrap over records Random(123).
"""
import importlib.util, json, pathlib, random, statistics as st, sys
from multiprocessing import Pool
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import Tracer


def _load(name, file):
    s = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


e122, e071 = _load("e122", "122_path_inheritance.py"), _load("e071", "071_child_divergence.py")
e119, STEP, NCH = e122.e119, e122.STEP, 120
OUT = ROOT / "results/123_record_mutant_paths.json"


def path(pat, O):
    o = Tracer(pat)
    s = tuple(int(v) for v in o.st)
    t, _ = o.step(O)
    return e119.Path(t, o.states(s, t))


def analyse(args):
    label, K, pat, T, ref = args
    rng, lo, n = random.Random(f"071:{label}"), -(K // 2), K * K
    par = path(pat, T)
    ix = {L: par.index(L) for L in e122.LS}
    rows = []
    for c in range(NCH):
        k, D = rng.choice(e071.FLIPS), set()
        while len(D) < k:
            D.add(rng.randrange(n))
        cells = set(pat)
        for j in D:
            cells ^= {(j % K + lo, j // K + lo)}
        r = ref[c]
        O, td = r["onset"], r["tdiv"]
        assert r["k"] == k
        if td is None or not O:
            continue
        ch = path(cells, O)
        assert np.array_equal(ch.turns[:td], par.turns[:td])
        m = {L: e119.on_path(ch, par, ix[L], L)[0] for L in e122.LS}
        cs = np.concatenate([[0], np.cumsum(m[100])])
        rows.append(dict(job=label, K=K, gen=0, O=O, Tp=T, win=O > T, samp=True, d=k, td=td, pre=td, on100=int(m[100][td:].sum()), on1000=int(m[1000][td:].sum()),
                         haz=[[int(m[100][t]), int(O <= t + STEP), int(cs[t] > 0)] for t in range(STEP, O, STEP)]))
    return rows


def main():
    ref = {c["label"]: c for c in json.load(open(e071.OUT))["raw"]}
    cs = [c for c in e071.e068.cases() if c[0].startswith("record")]
    cs = [(c[0], c[1], c[2], ref[c[0]]["T"], ref[c[0]]["children"]) for c in cs]
    cs.sort(key=lambda c: -c[3])
    with Pool(4) as pool:
        rows = [r for x in pool.imap_unordered(analyse, cs, chunksize=1) for r in x]
    rows.sort(key=lambda r: (r["job"], r["td"], r["O"]))
    rng, out = random.Random(123), {}
    for K in sorted({r["K"] for r in rows}):
        q = [r for r in rows if r["K"] == K]
        post = lambda r: r["O"] - r["td"]
        haz = lambda on: e122.ratio_ci(q, lambda r: sum(x[2] for x in e122.windows(r, True) if x[1] == on), lambda r: sum(x[1] == on for x in e122.windows(r, True)), rng)
        s = out[K] = dict(n=len(q), on100=e122.ratio_ci(q, lambda r: r["on100"], post, rng), on1000=e122.ratio_ci(q, lambda r: r["on1000"], post, rng),
                          median_share=st.median(r["on100"] / max(1, post(r)) for r in q), haz_on=haz(1), haz_off=haz(0), mh=e122.mh_ratio(q, rng, parted=True), beat=sum(r["win"] for r in q))
        print(K, s["n"], "on100", e122.fm(s["on100"]), "on1000", e122.fm(s["on1000"]), "median", round(s["median_share"], 3), "| launch per 5k on", e122.fm(s["haz_on"]), "off", e122.fm(s["haz_off"]), "MH", e122.fm(s["mh"]), "beat", s["beat"])
    json.dump(dict(NCH=NCH, STEP=STEP, summary=out), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

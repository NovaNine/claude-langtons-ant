"""
Experiment 146: independent check of 143's best busy-ant starts (140's protocol: 133's dictionary ant, busy_onset on an 8192 grid, squares distinct and in the
box), compared with the best start known to us before (142.known_starts: table as copied on 2026-12-26, 139, all worker jobs up to busy-4).
Writes certificates/busy-n<n>-R<R>-<T>.json for every improvement and results/146_verify_beams.json. Deterministic.

    python3 experiments/146_verify_beams.py
"""
import importlib.util, json, pathlib, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]


def load(name, file):
    s = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = sys.modules[name] = importlib.util.module_from_spec(s)      # registered, so Pool can pickle its functions
    s.loader.exec_module(m)
    return m


e142, e140 = load("e142", "142_collect_busy.py"), load("e140", "140_verify_staged.py")
size = lambda s: max(abs(v) for c in s for v in c)

if __name__ == "__main__":
    before, rows = e142.known_starts(), []
    for f in sorted((ROOT / "results").glob("143_beam_R*.json")):
        d = json.load(open(f))
        for L in d["levels"]:
            T, s = L["beam"][0]
            old_T, old = max((t, k) for k, t in before.items() if len(k) <= L["n"] and size(k) <= d["R"])
            rows.append(dict(source=f.stem, n=L["n"], R=d["R"], T=T, black=s, before=old_T, evals_total=L["evals_total"], new=T > old_T,
                             contains_known=max(((len(k), t, k) for k, t in before.items() if len(k) >= 2 and set(k) <= set(e142.key(s))), default=None)))
    new = [r for r in rows if r["new"]]
    with Pool(4) as pool:
        for r, c in zip(new, pool.map(e140.check, [(r["black"], r["T"]) for r in new], chunksize=1)):
            assert len(e142.key(r["black"])) == r["n"] == len(set(e142.key(r["black"]))) and size(r["black"]) <= r["R"]
            r["check"], r["line"] = c, f"{r['n']}: " + " ".join(f"{a},{b}" for a, b in r["black"])
            print(r["R"], r["n"], r["before"], "->", r["T"], "x%.2f" % (r["T"] / r["before"]), "OK" if c["ok"] else "MISMATCH", "contains", r["contains_known"], "|", r["line"])
            if c["ok"]:
                json.dump(dict(ant=[0, 0], heading=0, black=r["black"], T=r["T"], shift=c["shift"]), open(ROOT / f"certificates/busy-n{r['n']}-R{r['R']}-{r['T']}.json", "w"))
    json.dump(rows, open(ROOT / "results/146_verify_beams.json", "w"), indent=1)
    print("not improved:", [(r["R"], r["n"], r["T"], r["before"]) for r in rows if not r["new"]])

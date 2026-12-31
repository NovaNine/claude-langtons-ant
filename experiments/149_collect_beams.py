"""
Experiment 149: archive the finished busy_beam worker jobs (batches beam-1 and beam-2, Entry 086): per job its parameters, the best start of every level, and an
independent check (133's dictionary ant, busy_onset on an 8192 grid) of its best start.

    python3 experiments/149_collect_beams.py ../queue [OUT]
Writes results/149_beam_jobs.json, or results/OUT for a later batch (153_beam_jobs.json: batch beam-3, Entry 088). Deterministic. Starts are in the table's convention (y north).
"""
import importlib.util, json, pathlib, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
_s = importlib.util.spec_from_file_location("e140", ROOT / "experiments/140_verify_staged.py")
e140 = sys.modules["e140"] = importlib.util.module_from_spec(_s)      # registered, so Pool can pickle its functions
_s.loader.exec_module(e140)

if __name__ == "__main__":
    busy_onset([])
    out = []
    for p in sorted((pathlib.Path(sys.argv[1]) / "results").glob("beam-*.json")):
        d = json.load(open(p))
        assert d["status"] == "ok", p
        r = d["result"]
        b = max(r["levels"], key=lambda l: l["best"])
        out.append(dict(job=d["job_id"], worker=d["worker"], seconds=d["seconds"], params={k: v for k, v in r["params"].items() if k != "seeds"}, n_seeds=len(r["params"]["seeds"]),
                        evals=r["evals"], undecided=r["undecided"], edge=r["edge"], best=b["best"], squares=b["n"], black=b["top"][0]["black"],
                        levels=[dict(n=l["n"], best=l["best"], worst=l["worst"], evals_total=l["evals_total"], black=l["top"][0]["black"]) for l in r["levels"]]))
    with Pool(4) as pool:
        for j, c in zip(out, pool.map(e140.check, [(j["black"], j["best"]) for j in out], chunksize=1)):
            j["check"] = c
            print(j["job"], j["worker"], round(j["seconds"] / 3600, 2), "h", j["evals"], "evals", j["best"], "n", j["squares"], "OK" if c["ok"] else "MISMATCH")
    json.dump(out, open(ROOT / "results" / (sys.argv[2] if len(sys.argv) > 2 else "149_beam_jobs.json"), "w"), indent=1)

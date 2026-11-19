"""
Experiment 033: do records from a different optimiser setting keep the same
per-cell anatomy? (Entry 032's next step: are "~40 arrivals per window cell"
and the outside-window phase artefacts of one optimiser setting?)

Replays, with ant.sim.window_visits, every job best of the optimiser-variant
groups archived in results/031 (so far: K=100 mu 80 / lam 800) and, for
comparison, the standard 3000-gen job bests (mu 40 / lam 400 / niche 5) and the
standard 6000-gen job bests at the same K. Per record: onset T, arrivals per
window cell (= steps inside the window / K^2), steps outside the window.

    python3 experiments/033_variant_anatomy.py
Writes results/033_variant_anatomy.json. Deterministic.
"""
import json, pathlib, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import window_visits
from compute.crossover import unpack

ARCHIVES = ("019_worker_batches_017_018.json", "021_worker_batches_018_019.json",
            "023_worker_batches_019_021.json", "025_worker_batch_021_and_ceiling.json",
            "026_worker_batches_021_023_025.json", "028_worker_batches_025_026.json",
            "031_worker_batches_026_028.json")
PREFIXES = ("cw17-", "cw18-", "cw19-", "cw21-", "cw23-", "cw25-", "cw26-", "cw28-")


def variant(p):
    return f"mu{p['mu']}_lam{p['lam']}_niche{p['niche']}_g{p['gens']}"


def anatomy(args):
    job_id, K, hexpat, T = args
    w = window_visits(unpack(hexpat, K), K, T)
    inside = sum(w["count"])
    return dict(job_id=job_id, K=K, onset=T, arrivals_per_cell=round(inside / (K * K), 2), outside=T - inside)


def main():
    runs = {}
    for name in ARCHIVES:
        for e in json.load(open(ROOT / "results" / name))["runs"]:
            if e["job_id"].startswith(PREFIXES):
                runs[e["job_id"]] = e
    var_Ks = {e["params"]["K"] for e in runs.values() if variant(e["params"]).split("_g")[0] != "mu40_lam400_niche5"}
    groups = {}
    for e in runs.values():
        K = e["params"]["K"]
        if K in var_Ks and e["params"]["gens"] in (3000, 6000):
            groups.setdefault((K, variant(e["params"])), []).append(e)
    tasks = [(e["job_id"], K, e["best_pattern_hex"], e["best"]) for (K, v), g in groups.items() for e in g]
    with Pool(4) as p:
        out = p.map(anatomy, sorted(tasks, key=lambda t: -t[3]), chunksize=1)
    by = {o["job_id"]: o for o in out}
    summary = {}
    for (K, v), g in sorted(groups.items()):
        o = [by[e["job_id"]] for e in g]
        summary[f"K{K}_{v}"] = dict(n=len(o), median_onset=st.median(x["onset"] for x in o),
                                    median_arrivals_per_cell=st.median(x["arrivals_per_cell"] for x in o),
                                    median_outside=st.median(x["outside"] for x in o),
                                    median_inside=st.median(x["onset"] - x["outside"] for x in o))
        print(K, v, summary[f"K{K}_{v}"])
    json.dump(dict(summary=summary, cases=out), open(ROOT / "results/033_variant_anatomy.json", "w"), indent=1)


if __name__ == "__main__":
    main()

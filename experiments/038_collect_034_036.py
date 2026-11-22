"""
Experiment 038: archive the rest of `cw34-*` (mu 80 / lam 800 at K = 200 / 100 /
60 / 80 / 40) and the first `cw36-*` (K=120 mu 80), with experiment 036's
protocol unchanged (re-verify every best >= 1.5M at 20M steps / 8192 grid;
summaries per (K, gens, variant); variant vs standard; mu-80 delay-vs-K curve
with bootstrap CI of the slope), but bootstrap seed random.Random(38).

    python3 experiments/038_collect_034_036.py ../queue

Writes results/038_worker_batches_034_036.json. Deterministic.
"""
import importlib.util, json, pathlib, random, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location("e036", ROOT / "experiments/036_collect_031_034.py")
e036 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e036)

# Re-point 036's module globals at this collection; its functions read them at call time.
e036.ARCHIVES = e036.ARCHIVES + ("036_worker_batches_031_034.json",)
e036.NEW_PREFIXES = ("cw34-", "cw36-")
e036.PREFIXES = tuple(dict.fromkeys(e036.PREFIXES + e036.NEW_PREFIXES))
e036.OUT = ROOT / "results/038_worker_batches_034_036.json"
_Random = random.Random
e036.random = type("R", (), {"Random": staticmethod(lambda seed: _Random(38))})  # seed 38 instead of 36


def verify(e):
    """Module-level wrapper: Pool cannot pickle functions of importlib-loaded modules."""
    return e036.e031.verify(e)


e036.verify = verify

if __name__ == "__main__":
    e036.main()
    d = json.load(open(e036.OUT))
    d["source"] = "compute branch results/cw34-*, cw36-* at collection 2026-11-22 ~05:00 UTC; earlier archives 019-036"
    json.dump(d, open(e036.OUT, "w"), indent=1)

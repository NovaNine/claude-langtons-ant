"""
Job runner: executes ONE job described by a JSON file.

This is the only entry point workers ever run. It is baked into the worker
image at build time; jobs supply parameters only, never code.

Contract (see COMPUTE.md):
    python -m compute.runner --job JOB.json --checkpoint CKPT.json --out OUT.json

- Read the job spec from --job. Reject unknown kinds or invalid params.
- If --checkpoint exists, resume from it. Rewrite it periodically
  (atomically: write a temp file, then rename) so another worker can resume.
- On success, write the result JSON to --out and exit 0.
- Never use the network. Be deterministic given the job's seed.

Job kinds live in KINDS below. "selftest" exists to test the cluster;
research kinds are added by the nightly runs.
"""

import argparse
import json
import os
import time


def write_json_atomic(path, data):
    tmp = f"{path}.tmp"
    with open(tmp, "w") as f:
        json.dump(data, f, indent=2)
    os.replace(tmp, path)


def kind_selftest(params, checkpoint, ckpt_path):
    """Count to params['seconds'], checkpointing each second."""
    seconds = int(params.get("seconds", 10))
    if not 1 <= seconds <= 3600:
        raise ValueError("selftest: seconds must be 1..3600")
    done = checkpoint.get("done", 0) if checkpoint else 0
    while done < seconds:
        time.sleep(1)
        done += 1
        write_json_atomic(ckpt_path, {"done": done})
    return {"counted": done, "resumed_from": checkpoint.get("done") if checkpoint else 0}


def kind_crossover_window(params, checkpoint, ckpt_path):
    from compute.crossover import run_crossover_window
    return run_crossover_window(params, checkpoint, ckpt_path, write_json_atomic)


def kind_busy_search(params, checkpoint, ckpt_path):
    from compute.busy import run_busy_search
    return run_busy_search(params, checkpoint, ckpt_path, write_json_atomic)


def kind_busy_beam(params, checkpoint, ckpt_path):
    from compute.busy_beam import run_busy_beam
    return run_busy_beam(params, checkpoint, ckpt_path, write_json_atomic)


def kind_lazy_beam(params, checkpoint, ckpt_path):
    from compute.lazy import run_lazy_beam
    return run_lazy_beam(params, checkpoint, ckpt_path, write_json_atomic)


KINDS = {
    "selftest": kind_selftest,
    "crossover_window": kind_crossover_window,
    "busy_search": kind_busy_search,
    "busy_beam": kind_busy_beam,
    "lazy_beam": kind_lazy_beam,
    # More research kinds are registered here.
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--job", required=True)
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    with open(a.job) as f:
        job = json.load(f)
    kind = job.get("kind")
    if kind not in KINDS:
        raise SystemExit(f"unknown job kind: {kind!r}")

    checkpoint = None
    if os.path.exists(a.checkpoint):
        with open(a.checkpoint) as f:
            checkpoint = json.load(f)

    started = time.time()
    result = KINDS[kind](job.get("params", {}), checkpoint, a.checkpoint)
    write_json_atomic(a.out, {
        "job_id": job["id"], "kind": kind, "status": "ok",
        "seconds": round(time.time() - started, 1), "result": result,
    })


if __name__ == "__main__":
    main()

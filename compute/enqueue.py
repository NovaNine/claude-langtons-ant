"""
Helper for nightly runs: write job files into a checkout of the compute branch.

    python -m compute.enqueue QUEUE_DIR jobs.json

jobs.json is a list of {"id", "kind", "params"} objects. Existing ids are
skipped, so re-running is safe. Commit and push QUEUE_DIR afterwards.
"""

import json, pathlib, re, sys, datetime

ID_RE = re.compile(r"^[A-Za-z0-9_.-]{1,80}$")


def main():
    queue, spec = pathlib.Path(sys.argv[1]), json.loads(pathlib.Path(sys.argv[2]).read_text())
    (queue / "jobs").mkdir(parents=True, exist_ok=True)
    added = 0
    for job in spec:
        if not ID_RE.match(job["id"]):
            raise SystemExit(f"bad job id: {job['id']!r}")
        path = queue / "jobs" / f"{job['id']}.json"
        if path.exists():
            continue
        job["created"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        path.write_text(json.dumps(job, indent=2))
        added += 1
    print(f"added {added} job(s)")


if __name__ == "__main__":
    main()

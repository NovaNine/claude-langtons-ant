"""
Ant compute worker.

Pulls jobs from the `compute` branch of the research repo, runs them with the
runner baked into this image, and pushes results back. Git is the queue:
a push is an atomic compare-and-swap, so two workers can't both claim a job.

Branch layout:
    jobs/<id>.json         job spec (written by nightly runs)
    claims/<id>.json       who is running it + last heartbeat
    checkpoints/<id>.json  latest progress, so another worker can resume
    results/<id>.json      final output; its presence means "done"
    failures/<id>.<worker>.<n>.json   error reports

Failure model: machines may freeze or reboot at any time. A claim whose
heartbeat is older than LEASE_SECONDS is considered abandoned, and any worker
may take the job over, resuming from its last pushed checkpoint.
"""

import datetime, json, logging, os, pathlib, shutil, signal, subprocess, sys, threading, time

WORKER_ID = os.environ.get("WORKER_ID", "worker")
REPO_URL = os.environ["REPO_URL"]                     # git@github.com:you/repo.git
BRANCH = os.environ.get("QUEUE_BRANCH", "compute")
SLOTS = int(os.environ.get("SLOTS", "2"))             # jobs run in parallel
LEASE_SECONDS = int(os.environ.get("LEASE_SECONDS", "3600"))
HEARTBEAT_SECONDS = int(os.environ.get("HEARTBEAT_SECONDS", "600"))
POLL_SECONDS = int(os.environ.get("POLL_SECONDS", "300"))
MAX_JOB_SECONDS = int(os.environ.get("MAX_JOB_SECONDS", str(7 * 86400)))  # runaway guard only
MAX_FAILURES = 3
CODE_DIR = pathlib.Path(os.environ.get("CODE_DIR", "/app"))
DATA = pathlib.Path(os.environ.get("DATA_DIR", "/data"))
QUEUE = DATA / "queue"
WORK = DATA / "work"

log = logging.getLogger("worker")
git_lock = threading.Lock()      # one git operation at a time
stop = threading.Event()


def now():
    return datetime.datetime.now(datetime.timezone.utc)


def git(*args, check=True):
    r = subprocess.run(["git", "-C", str(QUEUE), *args], capture_output=True, text=True)
    if check and r.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)}: {r.stderr.strip()}")
    return r


def setup_ssh():
    """Copy the deploy key somewhere private with 0600 permissions.

    The mounted key may be unreadable-by-ssh as mounted (e.g. 0777 on a
    Windows bind mount), and the root filesystem may be read-only, so the
    usable copy lives in the data volume.
    """
    src = pathlib.Path(os.environ.get("KEY_FILE", "/secrets/deploy_key"))
    ssh_dir = DATA / ".ssh"
    ssh_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
    key = ssh_dir / "deploy_key"
    key.write_bytes(src.read_bytes())
    key.chmod(0o600)
    (DATA / "tmp").mkdir(exist_ok=True)
    os.environ["GIT_SSH_COMMAND"] = (
        f"ssh -i {key} -o IdentitiesOnly=yes -o StrictHostKeyChecking=accept-new "
        f"-o UserKnownHostsFile={ssh_dir / 'known_hosts'}")


def setup_queue():
    if not (QUEUE / ".git").exists():
        QUEUE.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "clone", "--branch", BRANCH, "--single-branch",
                        REPO_URL, str(QUEUE)], check=True)
    git("config", "user.name", f"ant-worker-{WORKER_ID}")
    git("config", "user.email", f"{WORKER_ID}@ant-worker.invalid")


def transact(message, mutate, attempts=8):
    """Sync to the remote, apply mutate(), commit, push; retry on conflict.

    mutate() runs against fresh state on every attempt and returns False to
    abort (e.g. the job was claimed by someone else in the meantime).
    """
    with git_lock:
        for attempt in range(attempts):
            git("fetch", "origin", BRANCH)
            git("reset", "--hard", f"origin/{BRANCH}")
            if mutate() is False:
                return False
            git("add", "-A")
            if not git("status", "--porcelain").stdout.strip():
                return True
            git("commit", "-m", message)
            if git("push", "origin", f"HEAD:{BRANCH}", check=False).returncode == 0:
                return True
            time.sleep(2 + attempt * 3)      # someone else pushed; retry
        raise RuntimeError(f"gave up pushing: {message}")


def read_json(path):
    try:
        return json.loads(path.read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return None


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2))


def is_available(job_id):
    """A job is available if not done and not held by a live claim."""
    if (QUEUE / "results" / f"{job_id}.json").exists():
        return False
    claim = read_json(QUEUE / "claims" / f"{job_id}.json")
    if claim is None:
        return True
    if claim.get("worker") == WORKER_ID:      # our own claim from before a restart
        return True
    beat = datetime.datetime.fromisoformat(claim["heartbeat"])
    return (now() - beat).total_seconds() > LEASE_SECONDS


def try_claim(running):
    """Claim the oldest available job. Returns its id, or None."""
    chosen = {}

    def mutate():
        for path in sorted((QUEUE / "jobs").glob("*.json")):
            job_id = path.stem
            if job_id in running or not is_available(job_id):
                continue
            write_json(QUEUE / "claims" / f"{job_id}.json",
                       {"worker": WORKER_ID, "claimed": now().isoformat(),
                        "heartbeat": now().isoformat()})
            chosen["id"] = job_id
            return True
        return False

    return chosen.get("id") if transact(f"{WORKER_ID}: claim", mutate) else None


def run_job_safely(job_id):
    """Thread entry point: an unexpected error must not orphan the job."""
    try:
        run_job(job_id)
    except Exception as e:
        log.exception("worker error on %s", job_id)
        try:
            record_failure(job_id, "worker-error", repr(e))
        except Exception:
            log.exception("could not record failure for %s", job_id)


def run_job(job_id):
    """Run one job to completion, heartbeating and pushing checkpoints."""
    work = WORK / job_id
    work.mkdir(parents=True, exist_ok=True)
    job_path, ckpt, out = work / "job.json", work / "checkpoint.json", work / "result.json"

    with git_lock:   # snapshot inputs from the queue checkout
        shutil.copy(QUEUE / "jobs" / f"{job_id}.json", job_path)
        remote_ckpt = QUEUE / "checkpoints" / f"{job_id}.json"
        if remote_ckpt.exists() and not ckpt.exists():
            shutil.copy(remote_ckpt, ckpt)
    out.unlink(missing_ok=True)

    cmd = [sys.executable, "-m", "compute.runner",
           "--job", str(job_path), "--checkpoint", str(ckpt), "--out", str(out)]
    logf = open(work / "runner.log", "w")    # file, not a pipe: can't fill up and block
    proc = subprocess.Popen(cmd, cwd=CODE_DIR, stdout=logf, stderr=subprocess.STDOUT,
                            preexec_fn=lambda: os.nice(19))
    started = last_beat = time.time()
    timed_out = False
    while proc.poll() is None:
        if stop.wait(5):
            proc.terminate()                  # shutting down; lease will expire
            return
        if time.time() - started > MAX_JOB_SECONDS and not timed_out:
            proc.kill()
            timed_out = True
        if time.time() - last_beat > HEARTBEAT_SECONDS:
            heartbeat(job_id, ckpt)
            last_beat = time.time()
    logf.close()
    output = (work / "runner.log").read_text()[-4000:]

    if proc.returncode == 0 and out.exists():
        result = read_json(out)
        result["worker"] = WORKER_ID

        def finish():
            if (QUEUE / "results" / f"{job_id}.json").exists():
                return False                  # another worker finished it first
            write_json(QUEUE / "results" / f"{job_id}.json", result)
            (QUEUE / "claims" / f"{job_id}.json").unlink(missing_ok=True)
            (QUEUE / "checkpoints" / f"{job_id}.json").unlink(missing_ok=True)
        transact(f"{WORKER_ID}: result {job_id}", finish)
        shutil.rmtree(work, ignore_errors=True)
        log.info("done %s", job_id)
    elif proc.returncode == -signal.SIGTERM and not timed_out:
        # Stopped by a shutdown or reboot, not a fault in the job: no strike.
        # The claim stays ours, so this worker resumes the job when it's back.
        log.info("interrupted %s (SIGTERM); will resume from checkpoint", job_id)
    else:
        code = "timeout" if timed_out else proc.returncode
        record_failure(job_id, code, output, ckpt)


def heartbeat(job_id, ckpt):
    def mutate():
        claim = read_json(QUEUE / "claims" / f"{job_id}.json")
        if not claim or claim.get("worker") != WORKER_ID:
            return False                      # lost the claim; keep running anyway
        claim["heartbeat"] = now().isoformat()
        write_json(QUEUE / "claims" / f"{job_id}.json", claim)
        if ckpt.exists():
            dst = QUEUE / "checkpoints" / f"{job_id}.json"
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(ckpt, dst)
    try:
        transact(f"{WORKER_ID}: heartbeat {job_id}", mutate)
    except Exception as e:                    # never let a heartbeat kill a job
        log.warning("heartbeat failed for %s: %s", job_id, e)


def record_failure(job_id, code, output, ckpt=None):
    log.error("job %s failed (exit %s)", job_id, code)

    def mutate():
        fails = list((QUEUE / "failures").glob(f"{job_id}.*.json"))
        write_json(QUEUE / "failures" / f"{job_id}.{WORKER_ID}.{len(fails)}.json",
                   {"exit_code": code, "time": now().isoformat(), "output_tail": output})
        (QUEUE / "claims" / f"{job_id}.json").unlink(missing_ok=True)
        # Push the latest progress, so a retry on any worker resumes.
        if ckpt is not None and ckpt.exists():
            dst = QUEUE / "checkpoints" / f"{job_id}.json"
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(ckpt, dst)
        if len(fails) + 1 >= MAX_FAILURES:    # stop retrying; keep for review
            write_json(QUEUE / "results" / f"{job_id}.json",
                       {"job_id": job_id, "status": "quarantined",
                        "detail": f"failed {MAX_FAILURES} times; job, checkpoint and "
                                  "failures/ kept for review. To retry: delete this "
                                  "file and failures/" + job_id + ".*"})
    transact(f"{WORKER_ID}: failure {job_id}", mutate)


def main():
    # On shutdown, stop claiming new work and let running jobs be interrupted.
    signal.signal(signal.SIGTERM, lambda *_: stop.set())
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    setup_ssh()
    setup_queue()
    running = {}
    log.info("worker %s up, %d slot(s)", WORKER_ID, SLOTS)
    while not stop.is_set():
        for job_id, t in list(running.items()):
            if not t.is_alive():
                del running[job_id]
        claimed = False
        if len(running) < SLOTS:
            try:
                job_id = try_claim(running)
            except RuntimeError as e:
                log.warning("claim failed: %s", e)
                job_id = None
            if job_id:
                log.info("claimed %s", job_id)
                t = threading.Thread(target=run_job_safely, args=(job_id,), daemon=True)
                t.start()
                running[job_id] = t
                claimed = True
        if len(running) >= SLOTS:
            stop.wait(10)                     # all slots busy: just watch threads
        elif not claimed:
            stop.wait(POLL_SECONDS)           # queue empty: check again later


if __name__ == "__main__":
    main()

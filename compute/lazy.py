"""
Job kind "lazy_beam" (Entry 090): repeat runs of one setting of the lazy-colouring beam search (ant/lazy.c: a window cell's colour is decided when the ant first
reads it). Made for comparing selection rules at equal numbers of simulated moves.

Params (all validated; JSON only): K (3..200), rule (see ant.lazy_sim.RULES), width (1..5000), D (0..10^6, least detour in moves), m (1..64, completions per key for rule
unread_mean), ugroup (1..2000, unread counts per group), levels (1..2000, rules detours_t and time_unread: share of the budget per group = 1/levels), horizon (0..2000, added in Entry 092, rules unread_* only: cut trial walks off after that many groups; 0 = run them to the highway), budget (10^6..10^11 moves per run; ~10^8 moves/s), runs (1..200), seed (1..2^31-1; run i uses seed + i).
Memory is bounded by MAX_BYTES in validate (worst case: every group full). One checkpoint per finished run, so keep budget <= ~5*10^10 (~10 min). Deterministic.
"""
from ant.lazy_sim import RULES, beam, to_start
from ant.busy_sim import busy_onset

LIMITS = dict(K=(3, 200), width=(1, 5000), D=(0, 10**6), m=(1, 64), ugroup=(1, 2000), levels=(1, 2000), horizon=(0, 2000), budget=(10**6, 10**11), runs=(1, 200), seed=(1, 2**31 - 1))
MAX_BYTES = 10**9


def validate(params):
    p = dict(rule="unread_t", width=100, D=0, m=4, ugroup=1, levels=300, horizon=0, runs=8, seed=1)
    unknown = set(params) - set(p) - {"K", "budget"}
    if unknown:
        raise ValueError(f"unknown params: {sorted(unknown)}")
    p.update(params)
    for k, (lo, hi) in LIMITS.items():
        if type(p.get(k)) is not int or not lo <= p[k] <= hi:
            raise ValueError(f"{k} must be an int in [{lo},{hi}]")
    if type(p["rule"]) is not str or p["rule"] not in RULES:
        raise ValueError(f"rule must be one of {sorted(RULES)}")
    if p["rule"] == "detours_t" and p["D"] == 0:
        raise ValueError("detours_t needs D > 0 (with D = 0 it has unread_t's groups)")
    if p["horizon"] and not p["rule"].startswith("unread_"):
        raise ValueError("horizon needs one of the unread_* rules")
    K = p["K"]
    groups = 300 if p["rule"] == "time_unread" else K * K if p["rule"] == "detours_t" else K * K // p["ugroup"] + 2
    if p["horizon"]:
        groups = min(groups, p["horizon"] + 1)                     # no walk gets further ahead, and finished groups are freed
    if p["rule"] != "random" and p["width"] * groups * ((K + 250) ** 2 // 8 + K * K + 2300) > MAX_BYTES:
        raise ValueError("too much memory: lower width or raise ugroup")
    return p


def run_lazy_beam(params, checkpoint, ckpt_path, write_json_atomic):
    P = validate(params)
    runs = checkpoint["runs"] if checkpoint else []
    while len(runs) < P["runs"]:
        r = beam(P["K"], P["rule"], P["width"], P["D"], P["m"], P["ugroup"], P["budget"], P["seed"] + len(runs), levels=P["levels"], horizon=P["horizon"])
        black = to_start(P["K"], r["column"], r.pop("colours"))
        r["T_start"] = busy_onset(black, 200_000_000)[0]         # independent simulator, ant inside the window (normally T + 1)
        r["line"] = f"{len(black)}: " + " ".join(f"{x},{y}" for x, y in black)
        runs.append(r)
        write_json_atomic(ckpt_path, dict(runs=runs))
    return dict(params=P, best=max(r["T_start"] or -1 for r in runs), runs=runs)

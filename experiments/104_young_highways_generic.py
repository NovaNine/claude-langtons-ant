"""
Experiment 104: do records contain more "young highways" (periodic stretches that later
break) than generic orbits in the same clouds? (Entry 066's next step (1).)

Entry 066 (102 B) found that `run_fast`, which checks for a highway only every 2000 steps,
can miss a young highway of ~2.1k-4.2k moves that later breaks, and that 5 of 64 records
contain such a missed stretch. If the optimiser *exploits* the check grid, records should
hold more catchable-but-missed stretches per million moves than a generic orbit of the same
cloud. If not, the detector is irrelevant to selection.

Generic orbits: for each record (068's standard records, 8 per K = 10-200, and the 8 mu-200
K = 200 records via 101's case builder), at NT uniform times t_i = i T / NT of its own run,
flip the cell under the ant (101's d0 band: the orbit diverges at once) and follow the
flipped orbit from the snapshot to its own `run_fast` onset O (grid SIZE, cap CAP; censored
orbits are counted and skipped). Then `periodic_runs` over O + TAIL moves lists every
104-periodic stretch of >= MINP periods (phase-free):
  - stretches starting before O - 104 are young highways the check grid MISSED;
  - the stretch containing O is either still running at O + TAIL (a final highway, at least
    TAIL moves old) or broke before O + TAIL: a young highway the check grid CAUGHT, which
    ended the orbit early. A record cannot contain a caught one (records re-verify at 20M).
Rates are per million moves of the orbits (moves before O for "missed"; all orbit moves
for the total). The records' own rates come from results/102_restart_phase_check.json
(part B, same MINP and CATCH thresholds).

Added after the first pass: (a) generic stretches mostly have exactly the length of one of the
record's own stretches (the perturbed orbit re-launches the record's young highway at the same
debris site), so each generic stretch is also labelled inherited (same length +-2 as a record
stretch of the same case) or novel; (b) the mu-200 case builder now finds 11 records, of which only
102's 8 enter the summaries; (c) a phase-luck check: expected catches for a uniform check phase,
p_catch(m) = (m + 104 - 2080) / 2000 clipped to [0, 1], against observed catches in generic
orbits, and each record's chance of missing all of its own catchable stretches.

The snapshot pattern is in the ant's frame, so `periodic_runs`' depth column is meaningless
here and is ignored.

    python3 experiments/104_young_highways_generic.py
Writes results/104_young_highways_generic.json (per-case parts in results/104_parts/).
Deterministic (no randomness).
"""
import importlib.util, json, pathlib, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import periodic_runs, run_fast, state_snapshots

_spec = importlib.util.spec_from_file_location("e101", ROOT / "experiments/101_flip_distance_scan.py")
e101 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e101)

NT = 80
CAP = 8_000_000
SIZE = 4096
TAIL = 20_000
MINP = 15
P = 104
CATCH = 2080 - P    # matched steps a stretch needs to be catchable at some check phase
ALWAYS = 4184 - P   # ... at every phase
TOL = 300           # |stretch start - O| tolerance when matching the onset stretch
OUT = ROOT / "results/104_young_highways_generic.json"
PARTS = ROOT / "results/104_parts"


def cases():
    cs = [(f"std:{c[0]}", c[1], c[2], c[3]) for c in e101.e068.cases() if c[0].startswith("record")]
    cs += [c for c in e101.build_cases() if c[0].startswith("mu200")]
    return cs


def group(label, K):
    return "mu200:K200" if label.startswith("mu200") else f"std:K{K}"


def analyse(args):
    label, K, pat, T = args
    part = PARTS / (label.replace(":", "_") + ".json")
    if part.exists():
        return json.load(open(part))
    T = run_fast(pat, CAP, size=e101.SNAP_SIZE).highway_onset if T is None else T
    ts = [i * T // NT for i in range(NT)]
    snaps = state_snapshots(pat, ts, size=e101.SNAP_SIZE)
    rows = []
    for i, t in enumerate(ts):
        cells = snaps[t][3]
        new = [p for p in cells if p != (0, 0)] if (0, 0) in set(cells) else cells + [(0, 0)]
        O = run_fast(new, CAP, size=SIZE).highway_onset
        if O is None:
            rows.append(dict(i=i, t=t, O=None))
            continue
        r = periodic_runs(new, O + TAIL, K, min_periods=MINP)
        missed = [list(x[:2]) for x in r["runs"] if x[0] < O - P - TOL]
        onset_closed = [list(x[:2]) for x in r["runs"] if abs(x[0] - O) <= TOL]
        op = r["open_run"]
        final_open = op is not None and abs(op[0] - O) <= TOL
        rows.append(dict(i=i, t=t, O=O, missed=missed, caught=onset_closed, final_open=final_open))
    out = dict(label=label, K=K, T=T, group=group(label, K), rows=rows)
    PARTS.mkdir(exist_ok=True)
    json.dump(out, open(part, "w"))
    return out


def inherited(m, rec_runs):
    """A generic stretch 'inherited' from the record: same matched length (+-2) as one of the
    record's own >= MINP stretches. Young-highway length is set by where it starts relative to the
    debris, so the same length means the perturbed orbit re-launched the record's young highway
    (checked by eye in the first pass: starts within ~1-200k moves of the record's)."""
    return any(abs(m[1] - x[1]) <= 2 for x in rec_runs)


def summarise(res, rec):
    summ = {}
    recruns = {c["label"]: c["runs"] for c in rec["cases"]}
    res = [r for r in res if r["label"] in recruns]   # 102's case set only (8 mu-200 records)
    for r in res:
        for g in (r["group"], "std:all" if r["group"].startswith("std") else None):
            if g is None:
                continue
            s = summ.setdefault(g, dict(orbits=0, censored=0, moves=0, missed15=0, missed_catchable=0,
                                        missed_always=0, caught=0, caught_lengths=[], unmatched_onset=0,
                                        novel15=0, novel_catchable=0, novel_caught=0, novel_sites=[]))
            for row in r["rows"]:
                s["orbits"] += 1
                if row["O"] is None:
                    s["censored"] += 1
                    continue
                s["moves"] += row["O"]
                s["missed15"] += len(row["missed"])
                s["missed_catchable"] += sum(m[1] >= CATCH for m in row["missed"])
                s["missed_always"] += sum(m[1] >= ALWAYS for m in row["missed"])
                s["caught"] += len(row["caught"])
                s["caught_lengths"] += [c[1] for c in row["caught"]]
                s["unmatched_onset"] += (not row["caught"]) and (not row["final_open"])
                rr = recruns[r["label"]]
                nov = [m for m in row["missed"] if not inherited(m, rr)]
                s["novel15"] += len(nov)
                s["novel_catchable"] += sum(m[1] >= CATCH for m in nov)
                s["novel_caught"] += sum(not inherited(c, rr) for c in row["caught"])
                for m in nov + [c for c in row["caught"] if not inherited(c, rr)]:
                    site = [r["label"], m[1]]
                    if site not in s["novel_sites"]:
                        s["novel_sites"].append(site)
    for g, s in summ.items():
        M = s["moves"] / 1e6
        s["missed15_per_M"] = s["missed15"] / M
        s["missed_catchable_per_M"] = s["missed_catchable"] / M
        s["caught_per_M"] = s["caught"] / M
        s["catchable_total_per_M"] = (s["missed_catchable"] + s["caught"]) / M
        s["share_caught"] = s["caught"] / max(1, s["caught"] + s["missed_catchable"])
        s["mean_orbit"] = s["moves"] / max(1, s["orbits"] - s["censored"])
        s["novel15_per_M"] = s["novel15"] / M
        s["novel_catchable_total_per_M"] = (s["novel_catchable"] + s["novel_caught"]) / M
    # records' own rates (102 part B), split the same way
    rs = {}
    for c in rec["cases"]:
        if c["label"].startswith("random"):
            continue
        g = "mu200:K200" if c["label"].startswith("mu200") else f"std:K{c['K']}"
        for gg in (g, "std:all" if g.startswith("std") else None):
            if gg is None:
                continue
            s = rs.setdefault(gg, dict(cases=0, moves=0, missed15=0, missed_catchable=0))
            s["cases"] += 1
            s["moves"] += c["T"]
            s["missed15"] += len(c["runs"])
            s["missed_catchable"] += len(c["catchable"])
    for g, s in rs.items():
        s["missed15_per_M"] = s["missed15"] / (s["moves"] / 1e6)
        s["missed_catchable_per_M"] = s["missed_catchable"] / (s["moves"] / 1e6)
        gen = summ.get(g)
        if gen:
            # expected count in the records' exposure at the generic rate of ALL catchable stretches
            # (caught + missed): what an unselected orbit of the records' length would contain
            s["expected_catchable_at_generic_total_rate"] = gen["catchable_total_per_M"] * s["moves"] / 1e6
            s["expected_missed15_at_generic_rate"] = gen["missed15_per_M"] * s["moves"] / 1e6
            s["expected_15_at_generic_novel_rate"] = gen["novel15_per_M"] * s["moves"] / 1e6
            s["expected_catchable_at_generic_novel_rate"] = gen["novel_catchable_total_per_M"] * s["moves"] / 1e6
    return summ, rs


def p_catch(m):
    """Chance that run_fast's grid (a check every 2000 moves, needing the last 2080 moves
    periodic) catches a stretch of m matched steps (m + P periodic moves), for a uniform phase."""
    return min(1.0, max(0.0, (m + P - 2080) / 2000))


def phase_luck(res, rec):
    """Phase-luck check: are the generic orbits' catches what a uniform check phase predicts, and
    how unlikely is it that each record missed all of its own catchable stretches?"""
    labels = {c["label"] for c in rec["cases"]}
    enc = [m[1] for r in res if r["label"] in labels for row in r["rows"] if row["O"]
           for m in row["missed"] + row["caught"] if m[1] >= CATCH]
    caught = sum(len(row["caught"]) for r in res if r["label"] in labels for row in r["rows"] if row["O"])
    miss = {}
    for c in rec["cases"]:
        if c["catchable"]:
            pr = 1.0
            for x in c["catchable"]:
                pr *= 1 - p_catch(x[1])
            miss[c["label"]] = dict(lengths=[x[1] for x in c["catchable"]], p_all_missed=pr)
    return dict(generic_catchable_encounters=len(enc), generic_caught=caught,
                generic_expected_caught=sum(p_catch(m) for m in enc), records_p_all_missed=miss)


def main():
    cs = cases()
    cs.sort(key=lambda c: -(c[3] or 0))
    with Pool(4) as pool:
        res = list(pool.imap_unordered(analyse, cs, chunksize=1))
    res.sort(key=lambda r: (r["K"], r["label"]))
    rec = json.load(open(ROOT / "results/102_restart_phase_check.json"))["part_b"]
    assert rec["MINP"] == MINP and rec["CATCH"] == CATCH
    summ, rs = summarise(res, rec)
    for g in summ:
        print(g, "generic:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in summ[g].items() if k not in ("caught_lengths", "novel_sites")})
        print(g, "records:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in rs.get(g, {}).items()})
    pl = phase_luck(res, rec)
    print("phase luck", json.dumps(pl))
    json.dump(dict(phase_luck=pl, NT=NT, CAP=CAP, SIZE=SIZE, TAIL=TAIL, MINP=MINP, CATCH=CATCH, ALWAYS=ALWAYS, TOL=TOL,
                   generic=summ, records=rs, cases=res), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

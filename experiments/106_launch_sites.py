"""
Experiment 106: are highway launch sites durable features of a record's debris cloud?
(Entry 067's next step (1).)

Entry 067 (experiment 104) found that one-cell-flip ("generic") orbits of a record re-launch
young highways of *exactly* the record's own lengths in 30 of 39 cases, and read this as "the
place where a highway can start, and the debris that stops it, outlast a perturbation of the
trajectory". That was inferred from equal lengths only. Here we check it by position, and extend
it to the final (successful) highways.

Cases and generic orbits are exactly 104's: 068's 56 standard records (K = 10-200) and 102's 8
mu-200 K = 200 records; at NT = 80 uniform times t_i = i T / NT of each record's run, the cell
under the ant is flipped and the flipped orbit followed to its `run_fast` onset O (taken from
104's per-case parts, which are deterministic), then replayed with `periodic_runs(...,
positions=True)` over O + TAIL moves. Positions come back in the snapshot's ant frame and are
mapped to the record's absolute frame with the ant's (x, y, d) at t_i (inverse of `rotate_to_up`).
The record's own orbit is replayed the same way over T + TAIL.

Per stretch (>= MINP periods) we keep: start step, matched steps, the ant's (x, y, d) after the
first matched step ("start") and its (x, y) after the breaking step ("end"; for the final
highway, after O + TAIL).

(A) Young highways, position check. A generic young highway (before O, or caught at O and broken)
   with the same length (+-2) as a record stretch is "same site" if its start is within R_START
   cells (Chebyshev) of that record stretch's start with the same heading, and "same break" if its
   end cell is identical. Novel stretches get the distance to the nearest record start.
(B) Final highways. A highway moves diagonally; its *line* is fixed by its direction (sx, sy) and
   the invariant c = sy * x - sx * y of the cells it passes. Two final highways share a launch
   site if they run in the same direction on lines within R_LINE of each other and start within
   R_START cells (Chebyshev). Per record: the number of distinct final-highway sites among its 80
   generic orbits (single-linkage clusters), the largest cluster's share, whether the record's own
   final highway site is among them, and whether any final site coincides with one of the record's
   own young-highway sites (a site where the record's launch broke, later hosting a permanent one).
   Null for "distinct sites": if each generic orbit launched at a site unrelated to the others,
   clusters would be ~singletons; the share of orbits sharing a site with at least one other orbit
   at a *different* flip time (|i - j| >= 2, so not the same stretch of the record's run) is reported.

(C) Added after the first reading of (B): is sharing above chance, and does it fade with the time
   between flips? Pair match rate P(same_site) within a case, by |i - j| (flip-time separation in
   units of T / NT), against a geometric null: pairs of final highways from *different* records of the
   same group (same K window, clouds of similar extent around the origin, so any match is coincidence).

    python3 experiments/106_launch_sites.py
Writes results/106_launch_sites.json (per-case parts in results/106_parts/). Deterministic.
"""
import importlib.util, json, pathlib, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import periodic_runs, state_snapshots, DX, DY

_spec = importlib.util.spec_from_file_location("e104", ROOT / "experiments/104_young_highways_generic.py")
e104 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e104)

NT, TAIL, MINP, P, TOL = e104.NT, e104.TAIL, e104.MINP, e104.P, e104.TOL
CATCH = e104.CATCH
R_START = 4     # Chebyshev tolerance between stretch starts (the match can begin a few steps early by chance)
R_LINE = 2      # tolerance on a highway's diagonal line invariant
OUT = ROOT / "results/106_launch_sites.json"
PARTS = ROOT / "results/106_parts"


def to_abs(pos, ax, ay, ad):
    """Map (u, v[, h]) from a snapshot's ant frame (rotate_to_up by ad, ant at origin) back to
    absolute coordinates; headings: snapshot h -> absolute (h + ad) & 3."""
    u, v = pos[0], pos[1]
    for _ in range(ad):
        u, v = -v, u          # inverse of the CCW turn (x, y) -> (y, -x)
    out = [u + ax, v + ay]
    if len(pos) > 2:
        out.append((pos[2] + ad) & 3)
    return out


def stretch(r, frame=None):
    """(start_step, matched, start_xyd, end_xy) in absolute coordinates."""
    s, e = list(r[3]), list(r[4])
    if frame is not None:
        s, e = to_abs(s, *frame), to_abs(e, *frame)
    return [r[0], r[1], s, e]


def analyse(args):
    label, K, pat, T = args
    part = PARTS / (label.replace(":", "_") + ".json")
    if part.exists():
        return json.load(open(part))
    p104 = json.load(open(e104.PARTS / (label.replace(":", "_") + ".json")))
    T = p104["T"]
    own = periodic_runs(pat, T + TAIL, K, min_periods=MINP, positions=True)
    rec_runs = [stretch(r) for r in own["runs"]]
    rec_final = stretch(own["open_run"]) if own["open_run"] else None
    ts = [row["t"] for row in p104["rows"]]
    snaps = state_snapshots(pat, ts, size=e104.e101.SNAP_SIZE)
    rows = []
    for row in p104["rows"]:
        t, O = row["t"], row["O"]
        if O is None:
            rows.append(dict(i=row["i"], t=t, O=None))
            continue
        ax, ay, ad, cells = snaps[t][0], snaps[t][1], snaps[t][2], snaps[t][3]
        new = [p for p in cells if p != (0, 0)] if (0, 0) in set(cells) else cells + [(0, 0)]
        r = periodic_runs(new, O + TAIL, K, min_periods=MINP, positions=True)
        fr = (ax, ay, ad)
        young = [stretch(x, fr) for x in r["runs"] if x[0] < O - P - TOL]
        caught = [stretch(x, fr) for x in r["runs"] if abs(x[0] - O) <= TOL]
        op = r["open_run"]
        final = stretch(op, fr) if (op is not None and abs(op[0] - O) <= TOL) else None
        # consistency with 104 (same stretches, same lengths)
        assert [y[1] for y in young] == [m[1] for m in row["missed"]], (label, row["i"])
        rows.append(dict(i=row["i"], t=t, O=O, young=young, caught=caught, final=final))
    out = dict(label=label, K=K, T=T, group=p104["group"], rec_runs=rec_runs, rec_final=rec_final, rows=rows)
    PARTS.mkdir(exist_ok=True)
    json.dump(out, open(part, "w"))
    return out


def cheb(a, b):
    return max(abs(a[0] - b[0]), abs(a[1] - b[1]))


def direction(s):
    """Diagonal direction (sx, sy) of a highway from its start and end cells."""
    dx, dy = s[3][0] - s[2][0], s[3][1] - s[2][1]
    return ((dx > 0) - (dx < 0), (dy > 0) - (dy < 0))


def same_site(a, b):
    """Two stretches launched at the same site: same direction, same diagonal line (+-R_LINE),
    starts within R_START (Chebyshev)."""
    da, db = direction(a), direction(b)
    if da != db or 0 in da:
        return False
    sx, sy = da
    ca = sy * a[2][0] - sx * a[2][1]
    cb = sy * b[2][0] - sx * b[2][1]
    return abs(ca - cb) <= R_LINE and cheb(a[2], b[2]) <= R_START


def young_check(res):
    """(A): inherited-length generic young highways vs the record's own, by position."""
    tot = dict(inherited=0, same_start=0, same_heading=0, same_end=0, novel=0, novel_dist=[], inh_dist=[])
    examples = []
    for c in res:
        for row in c["rows"]:
            if row["O"] is None:
                continue
            for g in row["young"] + [x for x in row["caught"]]:
                if g[1] < 0:
                    continue
                cand = [r for r in c["rec_runs"] if abs(r[1] - g[1]) <= 2]
                if cand:
                    tot["inherited"] += 1
                    r = min(cand, key=lambda r: cheb(r[2], g[2]))
                    dist = cheb(r[2], g[2])
                    tot["inh_dist"].append(dist)
                    tot["same_start"] += dist <= R_START
                    tot["same_heading"] += dist <= R_START and r[2][2] == g[2][2]
                    tot["same_end"] += list(r[3]) == list(g[3])
                    if len(examples) < 12:
                        examples.append(dict(label=c["label"], i=row["i"], generic=g, record=r))
                else:
                    tot["novel"] += 1
                    if c["rec_runs"]:
                        tot["novel_dist"].append(min(cheb(r[2], g[2]) for r in c["rec_runs"]))
    tot["inh_dist_median"] = st.median(tot["inh_dist"]) if tot["inh_dist"] else None
    tot["novel_dist_sorted"] = sorted(tot.pop("novel_dist"))
    tot["inh_dist"] = sorted(tot["inh_dist"])
    return tot, examples


def clusters(items):
    """Single-linkage clusters of final-highway stretches under same_site."""
    n = len(items)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a in range(n):
        for b in range(a + 1, n):
            if same_site(items[a][1], items[b][1]):
                parent[find(a)] = find(b)
    groups = {}
    for a in range(n):
        groups.setdefault(find(a), []).append(a)
    return list(groups.values())


def final_check(c):
    """(B) for one case."""
    fin = [(row["i"], row["final"]) for row in c["rows"] if row["O"] is not None and row["final"]]
    n = len(fin)
    cl = clusters(fin)
    sizes = sorted((len(g) for g in cl), reverse=True)
    # orbits sharing a site with an orbit flipped at a non-adjacent time
    shared_far = 0
    for g in cl:
        idx = [fin[a][0] for a in g]
        for a in idx:
            shared_far += any(abs(a - b) >= 2 for b in idx)
    own = c["rec_final"]
    own_hits = sum(same_site(own, f) for _, f in fin) if own else 0
    young_hosts = sum(any(same_site(r, f) for r in c["rec_runs"] if 0 not in direction(r)) for _, f in fin)
    # where the record's own final site sits in time: flip times whose orbit launched there
    own_is = sorted(i for i, f in fin if own and same_site(own, f))
    # time between flip and launch for orbits at the largest site
    big = max(cl, key=len) if cl else []
    return dict(label=c["label"], K=c["K"], group=c["group"], T=c["T"], n_final=n, n_sites=len(cl),
                sizes=sizes, largest_share=(sizes[0] / n if n else None),
                shared_far=shared_far, share_shared_far=(shared_far / n if n else None),
                own_site_hits=own_hits, own_site_flip_indices=own_is, young_site_hosts=young_hosts,
                largest_flip_indices=sorted(fin[a][0] for a in big))


def pair_rates(res):
    """(C): within-case same-site pair rate by flip-time separation, and the cross-record null."""
    bins = ((1, 1), (2, 5), (6, 20), (21, 40), (41, 79))
    out = {}
    groups = {}
    for c in res:
        g = "mu200:K200" if c["group"].startswith("mu200") else f"std:K{c['K']}"
        fin = [(row["i"], row["final"]) for row in c["rows"] if row["O"] is not None and row["final"]]
        groups.setdefault(g, []).append(fin)
        own = c["rec_final"]
        for a in range(len(fin)):
            for b in range(a + 1, len(fin)):
                di = abs(fin[a][0] - fin[b][0])
                gk = "small:K<=30" if c["K"] <= 30 else "large:K>=40"
                for lo, hi in bins:
                    if lo <= di <= hi:
                        for k in (f"{lo}-{hi}", f"{gk}:{lo}-{hi}"):
                            o = out.setdefault(k, dict(pairs=0, same=0, same_not_own=0))
                            o["pairs"] += 1
                            if same_site(fin[a][1], fin[b][1]):
                                o["same"] += 1
                                o["same_not_own"] += not (own and same_site(own, fin[a][1]))
    for o in out.values():
        o["rate"] = o["same"] / o["pairs"]
        o["rate_not_own"] = o["same_not_own"] / o["pairs"]
    null = dict(pairs=0, same=0)
    for g, cases in groups.items():
        for x in range(len(cases)):
            for y in range(x + 1, len(cases)):
                for _, fa in cases[x]:
                    for _, fb in cases[y]:
                        null["pairs"] += 1
                        null["same"] += same_site(fa, fb)
    null["rate"] = null["same"] / null["pairs"]
    return dict(by_separation=out, cross_record_null=null)


def main():
    cs = e104.cases()
    rec = json.load(open(ROOT / "results/102_restart_phase_check.json"))["part_b"]
    keep = {c["label"] for c in rec["cases"]}
    cs = [c for c in cs if c[0] in keep]
    cs.sort(key=lambda c: -(c[3] or 0))
    with Pool(4) as pool:
        res = list(pool.imap_unordered(analyse, cs, chunksize=1))
    res.sort(key=lambda r: (r["K"], r["label"]))
    A, ex = young_check(res)
    print("A", json.dumps({k: v for k, v in A.items() if k not in ("inh_dist",)}))
    B = [final_check(c) for c in res]
    for b in B:
        print("B", b["label"], "n", b["n_final"], "sites", b["n_sites"], "sizes", b["sizes"][:6],
              "share_far %.2f" % b["share_shared_far"], "own", b["own_site_hits"], b["own_site_flip_indices"][:10],
              "young_hosts", b["young_site_hosts"])
    by = {}
    for b in B:
        g = "mu200:K200" if b["group"].startswith("mu200") else ("std:K<=30" if b["K"] <= 30 else "std:K>=40")
        by.setdefault(g, []).append(b)
    summ = {}
    for g, v in sorted(by.items()):
        summ[g] = dict(cases=len(v), median_sites=st.median(x["n_sites"] for x in v),
                       median_final=st.median(x["n_final"] for x in v),
                       median_largest_share=st.median(x["largest_share"] for x in v),
                       median_share_far=st.median(x["share_shared_far"] for x in v),
                       own_site_hits_total=sum(x["own_site_hits"] for x in v),
                       cases_with_own_site_hit=sum(x["own_site_hits"] > 0 for x in v),
                       young_site_hosts_total=sum(x["young_site_hosts"] for x in v),
                       finals_total=sum(x["n_final"] for x in v))
        print("summary", g, json.dumps(summ[g]))
    C = pair_rates(res)
    print("C", json.dumps(C))
    json.dump(dict(NT=NT, TAIL=TAIL, MINP=MINP, R_START=R_START, R_LINE=R_LINE, young=A, young_examples=ex,
                   final_by_case=B, final_summary=summ, pair_rates=C), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

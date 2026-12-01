"""
Experiment 062: what is different about the clean-open visits that *succeed*?
(Phase 2, mechanism; Entry 048's next step (1).)

Entry 048 (re-reading 058, plus 060) found that a record's failed clean-open visits
look exactly like a generic orbit's failed visits (same depth of periodic motion,
same breaks). What the record lacks is the generic orbit's extra *successful* visits:
~1.5% of a generic orbit's visits carry the final highway, ~0.15% of a record's.

Here we look at the entry state of every visit. Same orbits as 058 (054's cases;
natural orbit over [0, T); 052's perturbed orbits, 20 sample times x 3 flipped cells,
each to its own onset, restarted from `state_snapshots` with the visited mask), same
visit definition (maximal runs of open samples every EVERY = 100 steps, open =
clean box-16 quadrant and a corridor >= 128). New: `clean_open_timeline(...,
entry_cap=512)` measures, at each visit's first open sample, the four diagonal
corridors separately up to 512 cells, and the ant's heading. Per visit we keep:

- the open set: which of the four diagonals, *relative to the ant's heading* (FR =
  forward-right, FL, BL, BR), have a corridor >= 128;
- the longest corridor at entry (128-255, 256-511, >= 512);
- the prelude: the longest 104-periodic match in the 100 steps before entry;
- for the final (highway-carrying) visit: which diagonal the highway left by (sign
  of the displacement from the entry point to the end of the replay), and that
  diagonal's corridor at entry.

Analysis: (a) feature distributions of success visits (perturbed finals) vs the same
orbits' failed visits vs natural (record) visits; (b) a "feature-explained" test:
estimate P(success | feature bin) from the perturbed orbits and compute how many
successes the natural orbits *should* have had given their visits' bins. If the
record's orbit avoids success-type entry states, expected natural successes fall
toward the observed (few); if its visits have the same entry states, expected
successes stay at the perturbed rate and the features do not explain the selection.
Ratios observed / expected with 90% bootstrap CIs over cases (random.Random(62)).

Cases: 054's (16 + 16 records at K = 100 / 200, 8 + 8 random 50% at K = 100 / 200, the
3.94M record). Grid 8192. Deterministic.

    python3 experiments/062_success_visits.py
Writes results/062_success_visits.json.
"""
import importlib.util, json, pathlib, random, sys
from collections import Counter
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import DX, DY, clean_open_timeline, state_snapshots

_spec = importlib.util.spec_from_file_location("e042", ROOT / "experiments/042_transplant_radius.py")
e042 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e042)

SIZE = 8192
EVERY = 100
CAP = 128
ENTRY_CAP = 512
TAIL = 1000
CONDS = ("ant", "r3_6", "r20_30")
QUADS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
REL = ("FR", "FL", "BL", "BR")
OUT = ROOT / "results/062_success_visits.json"


def rel_index(q, d):
    """Index into REL of diagonal quadrant QUADS[q] relative to heading d."""
    sx, sy = QUADS[q]
    f = sx * DX[d] + sy * DY[d]
    r = sx * DX[(d + 1) & 3] + sy * DY[(d + 1) & 3]
    return {(1, 1): 0, (1, -1): 1, (-1, -1): 2, (-1, 1): 3}[(f, r)]


def visits(tl, end):
    """Per-visit records of one orbit segment [0, end) (end = the orbit's onset):
    (final, open_mask_rel, longest, prelude_match, max_match, hw_rel, hw_corr, onset - entry time,
    open steps before the onset (EVERY x open samples with t < onset)).
    open_mask_rel: bit k set if REL[k] has corridor >= CAP at entry; hw_* = -1 unless final.
    The highway's diagonal is the sign of the displacement from the onset to the end of
    the replay (TAIL steps of pure highway, ~19 cells along both axes)."""
    t, c, m, E = tl["t"], tl["corridor"], tl["match"], tl["entries"]
    ex, ey, _ = tl["end"]
    ox, oy, _ = tl["pos"][end]
    n = len(t)
    op = [x >= CAP for x in c]
    out = []
    i = 0
    while i < n:
        if not op[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and op[j + 1]:
            j += 1
        final = j == n - 1
        if t[i] >= end and not final:
            i = j + 1
            continue
        x, y, d, cor = E[t[i]]
        mask = 0
        for q in range(4):
            if cor[q] >= CAP:
                mask |= 1 << rel_index(q, d)
        mm = max(m[i + 1:j + 2]) if i + 1 < n else m[i]
        hw_rel = hw_corr = -1
        if final:
            assert ex != ox and ey != oy
            q = QUADS.index((1 if ex > ox else -1, 1 if ey > oy else -1))
            hw_rel, hw_corr = rel_index(q, d), cor[q]
        dur = EVERY * sum(1 for k in range(i, j + 1) if t[k] < end)
        out.append((int(final), mask, max(cor), m[i], mm, hw_rel, hw_corr, end - t[i], dur))
        i = j + 1
    return out


def analyse(args):
    label, K, pat, rec054, rec052 = args
    T = rec054["T"]
    tl = clean_open_timeline(pat, T + TAIL, EVERY, pos_times=(T,), cap=CAP, size=SIZE, track_match=True,
                             entry_cap=ENTRY_CAP)
    natural = visits(tl, T)
    times = [s["t"] for s in rec054["samples"]]
    snaps = state_snapshots(pat, times, size=SIZE)
    pert = []
    for k, s in enumerate(rec054["samples"]):
        _, _, _, cells, vis = snaps[s["t"]]
        S = set(cells)
        for cond in CONDS:
            c = tuple(rec052["samples"][k]["tr"][cond]["cell"])
            on = s["pert"][cond]["onset"]
            new = [b for b in cells if b != c] if c in S else cells + [c]
            tlp = clean_open_timeline(new, on + TAIL, EVERY, pos_times=(on,), visited=vis + [c], cap=CAP, size=SIZE,
                                      track_match=True, entry_cap=ENTRY_CAP)
            pert.append(visits(tlp, on))
    return dict(label=label, K=K, T=T, natural=natural, pert=pert)


def lbin(L):
    return 0 if L < 256 else 1 if L < 512 else 2


def pbin(m):
    return 0 if m < 13 else 1 if m < 26 else 2


def dbin(s):
    return 0 if s <= 100 else 1 if s <= 300 else 2 if s <= 1000 else 3 if s <= 3000 else 4


def nopen(mask):
    return bin(mask).count("1")


FEATURES = {
    "open_set": lambda v: v[1],
    "n_open": lambda v: nopen(v[1]),
    "longest": lambda v: lbin(v[2]),
    "prelude": lambda v: pbin(v[3]),
    "duration": lambda v: dbin(v[8]),
    "open_set_x_longest": lambda v: (v[1], lbin(v[2])),
    "all": lambda v: (v[1], lbin(v[2]), pbin(v[3])),
}


def dist(vs, f):
    c = Counter(f(v) for v in vs)
    n = len(vs)
    return {str(k): round(c[k] / n, 4) for k in sorted(c)} if n else {}


def expected_ratio(cases, f):
    """Observed natural successes / successes expected from perturbed P(final | bin)."""
    num, den = Counter(), Counter()
    for c in cases:
        for o in c["pert"]:
            for v in o:
                k = f(v)
                den[k] += 1
                num[k] += v[0]
    p = {k: num[k] / den[k] for k in den}
    pall = sum(num.values()) / max(1, sum(den.values()))
    obs = exp = nv = 0
    for c in cases:
        for v in c["natural"]:
            nv += 1
            obs += v[0]
            exp += p.get(f(v), pall)
    return obs, exp, nv, pall


def boot_ratio(cases, f, n=500):
    rng = random.Random(62)
    o, e, nv, pall = expected_ratio(cases, f)
    bs = []
    for _ in range(n if len(cases) > 1 else 0):
        s = [rng.choice(cases) for _ in cases]
        oo, ee, nn, pp = expected_ratio(s, f)
        if ee and pp:
            bs.append(((oo / ee), (ee / nn) / pp))
    def ci(k):
        v = sorted(b[k] for b in bs)
        return [round(v[int(0.05 * len(v))], 3), round(v[int(0.95 * len(v)) - 1], 3)] if v else None
    return dict(natural_visits=nv, observed=o, expected=round(e, 2),
                obs_over_exp=round(o / e, 3) if e else None, obs_over_exp_ci90=ci(0),
                expected_rate_over_pert_rate=round((e / nv) / pall, 3) if nv and pall else None,
                expected_rate_over_pert_rate_ci90=ci(1))


def summ(g):
    nat_fail = [v for c in g for v in c["natural"] if not v[0]]
    nat_fin = [v for c in g for v in c["natural"] if v[0]]
    pert_fail = [v for c in g for o in c["pert"] for v in o if not v[0]]
    pert_fin = [v for c in g for o in c["pert"] for v in o if v[0]]
    groups = dict(natural_failed=nat_fail, natural_final=nat_fin, pert_failed=pert_fail, pert_final=pert_fin)
    d = dict(n_cases=len(g), counts={k: len(v) for k, v in groups.items()})
    d["distributions"] = {fn: {k: dist(v, f) for k, v in groups.items()} for fn, f in FEATURES.items()
                          if fn in ("n_open", "longest", "prelude", "open_set", "duration")}
    for k in ("natural_final", "pert_final"):
        fin = groups[k]
        d[k + "_highway_rel"] = dict(Counter(REL[v[5]] for v in fin))
        d[k + "_highway_corridor_bins"] = dict(Counter(str(lbin(v[6])) if v[6] >= CAP else "<128" for v in fin))
        d[k + "_highway_was_longest"] = round(sum(v[6] == v[2] for v in fin) / len(fin), 3) if fin else None
        d[k + "_highway_open_at_entry"] = round(sum(v[6] >= CAP for v in fin) / len(fin), 3) if fin else None
        lag = sorted(v[7] for v in fin)
        d[k + "_onset_minus_entry_q25_50_75"] = [lag[len(lag) // 4], lag[len(lag) // 2], lag[3 * len(lag) // 4]] if lag else None
    # success per visit by bin, perturbed orbits (only bins with >= 200 visits)
    for fn in ("n_open", "longest", "prelude", "open_set", "duration"):
        f = FEATURES[fn]
        num, den = Counter(), Counter()
        for v in pert_fail + pert_fin:
            den[f(v)] += 1
            num[f(v)] += v[0]
        d.setdefault("pert_success_by_bin", {})[fn] = {str(k): [den[k], round(num[k] / den[k], 4)] for k in sorted(den) if den[k] >= 200}
        num, den = Counter(), Counter()
        for v in nat_fail + nat_fin:
            den[f(v)] += 1
            num[f(v)] += v[0]
        d.setdefault("nat_success_by_bin", {})[fn] = {str(k): [den[k], round(num[k] / den[k], 4)] for k in sorted(den) if den[k] >= 200}
    d["feature_explained"] = {fn: boot_ratio(g, f) for fn, f in FEATURES.items()}
    return d


def main():
    r054 = {c["label"]: c for c in json.load(open(ROOT / "results/054_inplace_nucleations.json"))["cases"]}
    r052 = {c["label"]: c for c in json.load(open(ROOT / "results/052_inplace_flip.json"))["cases"]}
    cs = [(lab, K, pat, r054[lab], r052[lab]) for lab, K, pat in e042.cases()]
    cs.sort(key=lambda a: -a[3]["T"])
    with Pool(4) as p:
        out = p.map(analyse, cs, chunksize=1)
    finals = [sum(v[0] for v in o["natural"]) for o in out] + [sum(v[0] for v in pv) for o in out for pv in o["pert"]]
    print("orbits with exactly one final visit:", sum(f == 1 for f in finals), "/", len(finals))
    summary = {}
    for name, keep in (("records", lambda o: o["label"].startswith(("record", "top"))),
                       ("record_K100", lambda o: o["label"].startswith("record") and o["K"] == 100),
                       ("record_K200", lambda o: o["label"].startswith("record") and o["K"] == 200),
                       ("random", lambda o: o["label"].startswith("random"))):
        summary[name] = s = summ([o for o in out if keep(o)])
        print(name, json.dumps(s["counts"]))
        for fn in ("n_open", "longest", "prelude", "duration"):
            print("  ", fn, json.dumps(s["distributions"][fn]))
        print("   pert success by bin", json.dumps(s["pert_success_by_bin"]))
        print("   highway rel (pert finals)", s["pert_final_highway_rel"], s["pert_final_highway_corridor_bins"],
              "longest:", s["pert_final_highway_was_longest"], "open:", s["pert_final_highway_open_at_entry"],
              "lag:", s["pert_final_onset_minus_entry_q25_50_75"])
        for fn, r in s["feature_explained"].items():
            print("   explained", fn, json.dumps(r))
    json.dump(dict(params=dict(SIZE=SIZE, EVERY=EVERY, CAP=CAP, ENTRY_CAP=ENTRY_CAP, TAIL=TAIL, CONDS=CONDS, REL=REL,
                               visit_tuple="(final, open_mask_rel bits FR/FL/BL/BR, longest corridor at entry, prelude match, "
                                           "max match in visit, highway rel index, highway corridor at entry, onset - entry time, open steps before onset)",
                               source="054 cases/samples, 052 flipped cells; visit definition as 058"),
                   final_visit_check=[sum(f == 1 for f in finals), len(finals)], summary=summary,
                   cases=[dict(label=o["label"], K=o["K"], T=o["T"], natural=o["natural"], pert=o["pert"]) for o in out]),
              open(OUT, "w"))


if __name__ == "__main__":
    main()

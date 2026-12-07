"""
Experiment 079: is there a heritable "pattern quality" hidden under single-run lottery noise?
(Phase 2, mechanism; Entry 055's next step (1).)

Entry 055 (077) found that at K = 10-20 a crossover child's onset is unrelated to its parents'
onsets (parent-offspring slope b ~ 0), while at K >= 40 b ~ 0.5-1.1 early in a run. But one onset
is a single lottery draw. If each pattern had a stable underlying quality (e.g. "grows a cloud
with low success chance per visit"), single draws could hide it.

Quality proxy Q(pattern) = mean log onset of R single-flip mutants of the pattern (one uniformly
chosen window cell flipped). Mutants leave the parent's orbit almost at once (Entry 054), so Q
averages over R nearly independent lottery draws in the pattern's neighbourhood.

Method, per K (one archived standard job per K, the same as 077):
  1. Exact replay (bitmask score cache, as 075/077) of the first GC = 25 generations; the
     population after gen 25 is the parent pool. At gen 26 log the lam children the job draws:
     child mask and both parents' masks. Keep the first N = 150 distinct children that are not
     copies of a parent and have onset > 0.
  2. For every child and every parent involved, R = 24 single-flip mutants, seeds
     random.Random(f"079:{job}:{mask_hex}"), scored with the job's max_steps / grid.
  3. Statistics:
     - reliability: correlation across individuals of the mean log onset of mutants 1-12 vs
       13-24 (split-half r; Spearman-Brown R-mutant reliability 2r/(1+r)). If ~0, a pattern
       has no repeatable quality beyond its own single draw.
     - b_Q: regression of Q(child) on mid-parent Q (mean of the parents' Q); r_Q.
     - b_1: regression of the child's own log onset on mid-parent Q (does parental quality
       predict the optimiser's single draws?), and 077-style b of child log onset on mid-parent
       log onset in this sample.
     - corr(Q, own log onset) across individuals.
     Bootstrap over children (families), seed Random(7901), 1000 resamples.

    python3 experiments/079_averaged_heritability.py
Writes results/079_averaged_heritability.json (and per-K parts results/079_parts/*.json while running).
Deterministic.
"""
import json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast
from compute.crossover import make_child, select, to_mask, unpack, validate

import importlib.util
_spec = importlib.util.spec_from_file_location("e077", ROOT / "experiments/077_heritability.py")
e077 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e077)

JOBS = e077.JOBS
GC = 25
N = 150
R = 24
OUT = ROOT / "results/079_averaged_heritability.json"
PARTS = ROOT / "results/079_parts"


def replay_pool(args):
    """Replay GC gens exactly, then log gen GC+1's children. Returns child/parent records."""
    job_id, params, hist10 = args
    P = validate(params)
    K = P["K"]
    lo = -(K // 2)
    cache = {}

    def score(pat, m):
        if m not in cache:
            cache[m] = run_fast(pat, max_steps=P["max_steps"], size=P["grid"]).highway_onset
        return cache[m]

    rng = random.Random(P["seed"])
    cells = [(x, y) for x in range(lo, lo + K) for y in range(lo, lo + K)]
    cands, seen = {}, set()
    for _ in range(P["pool"]):
        pat = [c for c in cells if rng.random() < 0.5]
        m = to_mask(pat, K)
        if m in seen:
            continue
        seen.add(m)
        v = score(pat, m)
        if v:
            cands[m] = v
    pop = select(cands, P["mu"], P["niche"], K)
    sets, hist = {}, []
    children = []
    for gen in range(1, GC + 2):
        cands = dict(pop)
        parents = {m for m, _ in pop}
        logged = set()
        for _ in range(P["lam"]):
            a, b = rng.sample(pop, 2)
            for m in (a[0], b[0]):
                if m not in sets:
                    sets[m] = unpack(format(m, "x"), K)
            k = make_child(sets[a[0]], sets[b[0]], rng, K)
            m = to_mask(k, K)
            s = score(k, m)
            if gen == GC + 1 and m not in parents and m not in logged and s and len(children) < N:
                logged.add(m)
                children.append(dict(child=format(m, "x"), onset=s, pa=format(a[0], "x"), pb=format(b[0], "x"),
                                     sa=a[1], sb=b[1], da=(m ^ a[0]).bit_count(), db=(m ^ b[0]).bit_count()))
            if s:
                cands[m] = s
        pop = select(cands, P["mu"], P["niche"], K)
        keep = {m for m, _ in pop}
        sets = {m: v for m, v in sets.items() if m in keep}
        hist.append(pop[0][1])
    check = hist[9:GC:10] == hist10[:len(hist[9:GC:10])]
    return dict(job_id=job_id, K=K, max_steps=P["max_steps"], grid=P["grid"], children=children,
                history_matches_archive=check)


def mutants(task):
    """R single-flip mutants of one pattern; returns list of onsets (None -> max_steps)."""
    job_id, K, hexmask, max_steps, grid = task
    pat = set(unpack(hexmask, K))
    lo = -(K // 2)
    rng = random.Random(f"079:{job_id}:{hexmask}")
    out = []
    for _ in range(R):
        c = (lo + rng.randrange(K), lo + rng.randrange(K))
        q = pat ^ {c}
        o = run_fast(q, max_steps=max_steps, size=grid).highway_onset
        out.append(max_steps if o is None else o)
    return hexmask, out


def ols(xs, ys):
    return e077.ols(xs, ys)


def lg(v):
    return math.log(max(v, 1))


def fam_stats(fams, Q, Qa, Qb):
    """fams: child records. Q[hex] = mean log mutant onset; Qa/Qb split halves."""
    ind = sorted({f["child"] for f in fams} | {f["pa"] for f in fams} | {f["pb"] for f in fams})
    own = {}
    for f in fams:
        own[f["child"]] = f["onset"]; own[f["pa"]] = f["sa"]; own[f["pb"]] = f["sb"]
    rel, _ = None, None
    _, r_split = ols([Qa[h] for h in ind], [Qb[h] for h in ind])
    midQ = [(Q[f["pa"]] + Q[f["pb"]]) / 2 for f in fams]
    cQ = [Q[f["child"]] for f in fams]
    c1 = [lg(f["onset"]) for f in fams]
    mid1 = [(lg(f["sa"]) + lg(f["sb"])) / 2 for f in fams]
    bQ, rQ = ols(midQ, cQ)
    b1, r1 = ols(midQ, c1)
    bo, ro = ols(mid1, c1)
    bm, rm = ols(mid1, cQ)
    _, r_own = ols([Q[h] for h in ind], [lg(own[h]) for h in ind])
    return dict(n_children=len(fams), n_individuals=len(ind), split_half_r=r_split,
                spearman_brown=(2 * r_split / (1 + r_split)) if r_split == r_split and r_split > -1 else None,
                bQ=bQ, rQ=rQ, b_childonset_on_midQ=b1, r_childonset_on_midQ=r1,
                b_onset_on_midonset=bo, r_onset_on_midonset=ro, b_Q_on_midonset=bm, r_Q_on_midonset=rm,
                r_Q_own=r_own, sd_Q=st.pstdev([Q[h] for h in ind]), sd_midQ=st.pstdev(midQ),
                mean_Q_children=st.mean(cQ), mean_midQ=st.mean(midQ),
                sd_mutant_within=st.mean(MSD[h] for h in ind))


MSD = {}


def analyse(rep, mut):
    global MSD
    Q, Qa, Qb = {}, {}, {}
    MSD = {}
    for h, v in mut.items():
        l = [lg(x) for x in v]
        Q[h] = st.mean(l); Qa[h] = st.mean(l[:R // 2]); Qb[h] = st.mean(l[R // 2:])
        MSD[h] = st.pstdev(l)
    fams = rep["children"]
    out = dict(job_id=rep["job_id"], K=rep["K"], history_matches_archive=rep["history_matches_archive"],
               median_parent_distance=st.median((f["da"] + f["db"]) / 2 for f in fams) / rep["K"] ** 2,
               near_share=sum(min(f["da"], f["db"]) <= 3 for f in fams) / len(fams))
    out["point"] = fam_stats(fams, Q, Qa, Qb)
    rng = random.Random(7901)
    keys = ("split_half_r", "bQ", "rQ", "b_childonset_on_midQ", "b_onset_on_midonset", "r_Q_own")
    bs = {k: [] for k in keys}
    for _ in range(1000):
        samp = [rng.choice(fams) for _ in fams]
        s = fam_stats(samp, Q, Qa, Qb)
        for k in keys:
            if s[k] == s[k] and math.isfinite(s[k]):
                bs[k].append(s[k])
    out["ci90"] = {k: [sorted(v)[int(0.05 * len(v))], sorted(v)[int(0.95 * len(v)) - 1]] if v else None for k, v in bs.items()}
    return out


def main():
    PARTS.mkdir(exist_ok=True)
    arch = e077.archived()
    args = [(j, arch[j]["params"], arch[j]["history_every10"]) for j in JOBS]
    args.sort(key=lambda a: -a[1]["K"])
    with Pool(4) as pool:
        reps = {}
        for r in pool.imap_unordered(replay_pool, args):
            reps[r["job_id"]] = r
            print("replayed", r["job_id"], len(r["children"]), r["history_matches_archive"], flush=True)
        tasks = []
        for r in reps.values():
            hexes = sorted({h for f in r["children"] for h in (f["child"], f["pa"], f["pb"])})
            tasks += [(r["job_id"], r["K"], h, r["max_steps"], r["grid"]) for h in hexes]
        tasks.sort(key=lambda t: -t[1])
        job_of = {}
        mut = {j: {} for j in reps}
        for (job, K, h, *_r) in tasks:
            job_of[(K, h)] = job
        for t, (h, v) in zip(tasks, pool.imap(mutants, tasks, chunksize=4)):
            mut[t[0]][h] = v
    summ = []
    for j in JOBS:
        s = analyse(reps[j], mut[j])
        summ.append(s)
        json.dump(dict(summary=s, children=reps[j]["children"], mutants=mut[j]), open(PARTS / f"{j}.json", "w"))
        print(json.dumps(s), flush=True)
    json.dump(dict(params=dict(JOBS=JOBS, GC=GC, N=N, R=R, boot_seed=7901), summary=summ), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

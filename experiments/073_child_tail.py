"""
Experiment 073: how rare is a record among its own children? (Phase 2, mechanism;
follows 071/072 in the same run.)

068's lottery score L = n_nat * p measures how improbable a record's orbit is for a
generic orbit *in the record's own grown cloud*. 072 confirmed that number by an
independent slice-survival method. But 071 showed that the optimiser's actual draws,
the record's children, leave the parent orbit within ~0.1-3% of T, i.e. before the
cloud has grown, and at K = 10-20 die 3-4x faster than L's rate. The improbability that
matters for selection is P(child onset >= T). Here we estimate it directly with many
children per record:

  N_CH[K] children per record (068's 8 standard records at K = 10, 20, 40), each = the
  record with n window cells flipped, n from [1, 1, 2, 3] (make_child's flip counts given
  >= 1 flip), cells uniform over the K x K window, random.Random(f"073:{label}:{i}");
  run_fast to onset (cap 1.05 T + 20k: only "reaches T or not" and the survival curve up
  to T are needed; grid 8192).
  For comparison the same survival fractions for N_RAND random 50% K x K patterns per K
  (random.Random(f"073:random:{K}:{i}"), cap = the K's median record T).

Reports per K: S_child(f T) for f in FRACS (pooled over the 8 records, as a share of all
children), the number of children with onset >= T, L_child = -ln P(child >= T) (with a
0.5-count floor when none do), and the random patterns' S(t) at the same absolute times
(median record T per K). Deterministic.

    python3 experiments/073_child_tail.py
Writes results/073_child_tail.json.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys
from multiprocessing import Pool

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.sim import run_fast

_spec = importlib.util.spec_from_file_location("e068", ROOT / "experiments/068_lottery_across_K.py")
e068 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e068)

N_CH = {10: 20000, 20: 20000, 40: 5000}
N_RAND = 100000
CHUNK = 1000
FLIPS = [1, 1, 2, 3]
FRACS = [0.01, 0.03, 0.1, 0.25, 0.5, 0.75, 1.0]
SIZE = 8192
OUT = ROOT / "results/073_child_tail.json"


def children(args):
    label, K, pat, T, i0, n = args
    lo, nn = -(K // 2), K * K
    S = set(pat)
    out = []
    for i in range(i0, i0 + n):
        rng = random.Random(f"073:{label}:{i}")
        D = set()
        k = rng.choice(FLIPS)
        while len(D) < k:
            D.add(rng.randrange(nn))
        cells = set(S)
        for j in D:
            cells ^= {(j % K + lo, j // K + lo)}
        r = run_fast(cells, max_steps=int(1.05 * T) + 20_000, size=SIZE)
        out.append(r.highway_onset if r.highway_onset is not None else -1)   # -1: none within cap (>= 1.05 T)
    return label, out


def randoms(args):
    K, cap, i0, n = args
    lo = -(K // 2)
    out = []
    for i in range(i0, i0 + n):
        rng = random.Random(f"073:random:{K}:{i}")
        pat = [(x, y) for y in range(lo, lo + K) for x in range(lo, lo + K) if rng.random() < 0.5]
        r = run_fast(pat, max_steps=cap + 20_000, size=SIZE)
        out.append(r.highway_onset if r.highway_onset is not None else -1)
    return K, out


def surv(ons, t):
    return sum(o == -1 or o >= t for o in ons) / len(ons)


def main():
    recs = [(lab, K, pat, best) for lab, K, pat, best, _ in e068.cases() if best and K in N_CH]
    Tmed = {K: st.median(b for _, k, _, b in recs if k == K) for K in N_CH}
    jobs = [(lab, K, pat, best, i0, CHUNK) for lab, K, pat, best in recs for i0 in range(0, N_CH[K], CHUNK)]
    jobs.sort(key=lambda j: -j[3])
    rjobs = [(K, int(Tmed[K]), i0, CHUNK) for K in N_CH for i0 in range(0, N_RAND, CHUNK)]
    with Pool(4) as pool:
        cres = pool.map(children, jobs, chunksize=1)
        rres = pool.map(randoms, rjobs, chunksize=1)
    by = {}
    for lab, o in cres:
        by.setdefault(lab, []).extend(o)
    rby = {}
    for K, o in rres:
        rby.setdefault(K, []).extend(o)
    T = {lab: best for lab, _, _, best in recs}
    table, cases = {}, []
    for K in N_CH:
        labs = [lab for lab, k, _, _ in recs if k == K]
        per = []
        for lab in labs:
            o = by[lab]
            n_ge = sum(x == -1 or x >= T[lab] for x in o)
            per.append(dict(label=lab, K=K, T=T[lab], n=len(o), n_ge_T=n_ge,
                            S=[surv(o, f * T[lab]) for f in FRACS],
                            child_median_over_T=st.median((x if x != -1 else 2 * T[lab]) for x in o) / T[lab]))
        cases += per
        n_all = sum(c["n"] for c in per)
        n_ge = sum(c["n_ge_T"] for c in per)
        row = dict(n_records=len(per), n_children=n_all, n_ge_T=n_ge,
                   P_child_ge_T=n_ge / n_all, L_child=-math.log(max(n_ge, 0.5) / n_all),
                   S_child_pooled=[round(sum(c["S"][i] * c["n"] for c in per) / n_all, 6) for i in range(len(FRACS))],
                   per_record_n_ge_T=[c["n_ge_T"] for c in per],
                   T_median=Tmed[K],
                   S_random_at_fT=[round(surv(rby[K], f * Tmed[K]), 6) for f in FRACS],
                   n_random=len(rby[K]), random_ge_T=sum(x == -1 or x >= Tmed[K] for x in rby[K]))
        table[f"K{K}"] = row
        print(f"K{K}", json.dumps(row))
    json.dump(dict(params=dict(N_CH=N_CH, N_RAND=N_RAND, FLIPS=FLIPS, FRACS=FRACS, SIZE=SIZE,
                               seeds="Random('073:label:i'), Random('073:random:K:i')"),
                   table=table, cases=cases), open(OUT, "w"))


if __name__ == "__main__":
    main()

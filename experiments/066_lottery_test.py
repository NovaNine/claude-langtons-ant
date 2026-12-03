"""
Experiment 066: a quantitative test of the "lottery" reading (Entry 050's next step (1a, c)).

Entry 050 argued that each clean-open visit of the ant is a fine-grained lottery that
launches a highway with a small probability p (~1.2-1.6% in generic orbits), and that a
record is a long run of losing draws found by selection. Two cheap consequences, both
tested on stored data only (no new simulation):

(A) Visits to success are geometric. In generic orbits (052's one-flip orbits in each
    record's own cloud: 20 sample times x 3 flipped cells, visits as in 058/062), the
    number N of clean-open visits up to and including the one that carries the highway
    should be Geometric(p) per case if draws are independent with a constant p:
    - dispersion D = var(N) / (mean(N)^2 (1 - p)) ~ 1 (D >> 1: hot/cold orbits or a p
      that varies within a case; D < 1: an ageing / build-up effect);
    - randomized PIT u = P(X > N) + V P(X = N) uniform on [0, 1] (KS distance);
    - hazard by visit index (1, 2-5, 6-20, 21-60, 61-150, > 150) / p ~ 1 (memoryless);
    - early vs late sample times (first 10 vs last 10 of the 20): per-visit p ratio
      (does the cloud become more or less favourable along the record's transient?);
    - lag-1 correlation of "deep" failed visits (longest periodic match >= 26 / >= 13)
      within orbits, against a within-orbit shuffle (independence of consecutive visits).
    And for the natural (record) orbit: log10 of the chance that a Geometric(p_case) orbit
    survives its n_nat - 1 failed visits, i.e. how many independent generic orbits one
    would need to see one this long, against the number of children the optimiser
    evaluated in the job that found the record.

(B) The optimiser's best delay grows like log(effort). If children were independent
    draws, the best of M would last ~ ln(M) / p visits, i.e. linear in ln(evals). From the
    archived `best_at_gen` trajectories (595 jobs; evals(g) = pool + lam * g), per (K, mu)
    group fit the median trajectory over g = 100..3000 with (i) best = a + b ln(evals) and
    (ii) best = c evals^s, and predict the 6000- and 12000-gen runs' medians at g = 4000..
    12000 out of sample (same K and mu, different seeds). This tests the *shape* of the
    effort curve only; children are not independent, so neither fit is a model of the
    search.

(C) No build-up of protection along a record's orbit (Entry 050's (1b)). From 064's stored
    flip probes at the natural orbit's failed visit entries (only entries with no highway in
    sight unflipped, 064's "induced" measure), the induced success rate (highway within
    W = 1000 steps) in the first / middle / last third of the transient (by t / T), for the
    flip under the ant and for all 13 flips pooled; late / early ratio with a CI over cases.

Bootstrap CIs over cases, random.Random(66); PIT jitter random.Random(6606); shuffles
random.Random(6607). Deterministic, seconds.

    python3 experiments/066_lottery_test.py
Writes results/066_lottery_test.json.
"""
import importlib.util, json, math, pathlib, random, statistics as st, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

OUT = ROOT / "results/066_lottery_test.json"
HAZ_BINS = ((1, 1), (2, 5), (6, 20), (21, 60), (61, 150), (151, 10 ** 9))
NB = 2000


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def ci(vals, rng, stat=st.mean):
    n = len(vals)
    bs = sorted(stat([vals[rng.randrange(n)] for _ in range(n)]) for _ in range(NB))
    return [round(stat(vals), 4), round(bs[int(0.05 * NB)], 4), round(bs[int(0.95 * NB)], 4)]


def ratio_ci(cases, num, den, rng):
    """Ratio of sums over cases, bootstrap over cases. num/den: functions case -> number."""
    def r(cs):
        d = sum(den(c) for c in cs)
        return sum(num(c) for c in cs) / d if d else float("nan")
    bs = sorted(r([cases[rng.randrange(len(cases))] for _ in cases]) for _ in range(NB))
    return [round(r(cases), 4), round(bs[int(0.05 * NB)], 4), round(bs[int(0.95 * NB)], 4)]


# ---------------------------------------------------------------- part A

def case_stats(c, jit):
    orbits = c["pert"]
    for o in orbits:
        assert sum(v[0] for v in o) == 1 and o[-1][0] == 1, "final visit must be last"
    assert sum(v[0] for v in c["natural"]) == 1 and c["natural"][-1][0] == 1
    N = [len(o) for o in orbits]
    p = len(N) / sum(N)
    m = st.mean(N)
    D = st.pvariance(N) / (m * m * (1 - p))
    pit = []
    for n in N:
        hi, lo = (1 - p) ** (n - 1), (1 - p) ** n
        pit.append(lo + jit.random() * (hi - lo))
    # hazard by visit index
    haz = []
    for a, b in HAZ_BINS:
        risk = sum(max(0, min(n, b) - a + 1) for n in N)
        succ = sum(1 for n in N if a <= n <= b)
        haz.append((succ, risk))
    # early / late sample times (pert index = 3 * sample + cond)
    early = [N[i] for i in range(len(N)) if i // 3 < 10]
    late = [N[i] for i in range(len(N)) if i // 3 >= 10]
    # lag-1 correlation of deep failed visits, natural and pert
    lag = {}
    for name, seqs in (("natural", [c["natural"]]), ("pert", orbits)):
        for L in (13, 26):
            pairs = []
            for o in seqs:
                x = [1 if v[4] >= L else 0 for v in o if not v[0]]
                pairs += list(zip(x, x[1:]))
            lag[f"{name}_ge{L}"] = pairs
    n_nat = len(c["natural"])
    return dict(label=c["label"], K=c["K"], T=c["T"], N=N, p=p, D=D, pit=pit, haz=haz,
                early=(len(early), sum(early)), late=(len(late), sum(late)), lag=lag, n_nat=n_nat,
                log10_survive=(n_nat - 1) * math.log10(1 - p), mean_N=m)


def phi(pairs):
    n = len(pairs)
    if n < 2:
        return float("nan")
    a = sum(x for x, _ in pairs) / n
    b = sum(y for _, y in pairs) / n
    cov = sum(x * y for x, y in pairs) / n - a * b
    va, vb = a * (1 - a), b * (1 - b)
    return cov / math.sqrt(va * vb) if va > 0 and vb > 0 else float("nan")


def ks_uniform(u):
    u = sorted(u)
    n = len(u)
    return max(max((i + 1) / n - x, x - i / n) for i, x in enumerate(u))


def part_a(cases, job_params):
    rng = random.Random(66)
    jit = random.Random(6606)
    shuf = random.Random(6607)
    S = [case_stats(c, jit) for c in cases]
    by_label = {c["label"]: c for c in cases}
    groups = {
        "records": [s for s in S if not s["label"].startswith("random")],
        "records_K100": [s for s in S if not s["label"].startswith("random") and s["K"] == 100],
        "records_K200": [s for s in S if not s["label"].startswith("random") and s["K"] == 200],
        "random": [s for s in S if s["label"].startswith("random")],
    }
    out = {}
    for g, ss in groups.items():
        if not ss:
            continue
        pit = [u for s in ss for u in s["pit"]]
        dec = [0] * 10
        for u in pit:
            dec[min(9, int(u * 10))] += 1
        haz = []
        for k, (a, b) in enumerate(HAZ_BINS):
            haz.append(dict(bin=[a, b if b < 10 ** 8 else None],
                            succ=sum(s["haz"][k][0] for s in ss), risk=sum(s["haz"][k][1] for s in ss),
                            obs_over_exp=ratio_ci(ss, lambda s, k=k: s["haz"][k][0],
                                                  lambda s, k=k: s["p"] * s["haz"][k][1], rng)))
        lag = {}
        for key in ss[0]["lag"]:
            pairs = [pr for s in ss for pr in s["lag"][key]]
            # within-orbit shuffle baseline (keeps each orbit's deep-visit count)
            base = []
            for _ in range(200):
                sp = []
                for s in ss:
                    cs = by_label[s["label"]]
                    seqs = [cs["natural"]] if key.startswith("natural") else cs["pert"]
                    L = int(key.split("ge")[1])
                    for o in seqs:
                        x = [1 if v[4] >= L else 0 for v in o if not v[0]]
                        shuf.shuffle(x)
                        sp += list(zip(x, x[1:]))
                base.append(phi(sp))
            base.sort()
            lag[key] = dict(pairs=len(pairs), deep_share=round(sum(x for x, _ in pairs) / max(1, len(pairs)), 4),
                            phi=round(phi(pairs), 4), shuffle_phi_mean=round(st.mean(base), 4),
                            shuffle_90=[round(base[10], 4), round(base[189], 4)])
        surv = [s["log10_survive"] for s in ss]
        evals = []
        for s in ss:
            jid = s["label"].split(":", 1)[1]
            pp = job_params.get(jid)
            if pp:
                ev = pp.get("pool", 1000) + pp["lam"] * pp["gens"]
                evals.append(dict(label=s["label"], evals=ev, n_nat=s["n_nat"], p=round(s["p"], 5),
                                  log10_survive=round(s["log10_survive"], 2),
                                  n_over_lnM_over_p=round(s["n_nat"] * s["p"] / math.log(ev), 3)))
        out[g] = dict(
            n_cases=len(ss), n_orbits=sum(len(s["N"]) for s in ss),
            p_case=ci([s["p"] for s in ss], rng, st.median),
            mean_N=ci([s["mean_N"] for s in ss], rng, st.median),
            dispersion_D=ci([s["D"] for s in ss], rng),
            dispersion_D_median=ci([s["D"] for s in ss], rng, st.median),
            pit_ks=round(ks_uniform(pit), 4), pit_n=len(pit), pit_ks_crit95=round(1.36 / math.sqrt(len(pit)), 4),
            pit_deciles=[round(x / len(pit), 4) for x in dec],
            hazard=haz,
            p_late_over_early=ratio_ci(ss, lambda s: s["late"][0] / s["late"][1] * s["early"][1],
                                       lambda s: s["early"][0], rng),
            lag1=lag,
            n_nat=ci([s["n_nat"] for s in ss], rng, st.median),
            log10_survive=dict(median=round(st.median(surv), 2), min=round(min(surv), 2), max=round(max(surv), 2)),
            by_job=evals,
            n_over_lnM_over_p=(ci([e["n_over_lnM_over_p"] for e in evals], rng, st.median) if evals else None),
        )
    return out, S


# ---------------------------------------------------------------- part B

def part_b(runs):
    groups = {}
    for r in runs.values():
        p = r["params"]
        groups.setdefault((p["K"], p["mu"], p["lam"], p.get("pool", 1000)), []).append(r)
    res = {}
    for (K, mu, lam, pool), rs in sorted(groups.items()):
        G = (100, 300, 1000, 1500, 2000, 3000)
        med = [st.median(r["best_at_gen"][g] for r in rs) for g in G]
        x = [math.log(pool + lam * g) for g in G]
        # (i) best = a + b ln(evals), least squares
        mx, my = st.mean(x), st.mean(med)
        b = sum((xi - mx) * (yi - my) for xi, yi in zip(x, med)) / sum((xi - mx) ** 2 for xi in x)
        a = my - b * mx
        # (ii) log best = log c + s ln(evals)
        ly = [math.log(y) for y in med]
        mly = st.mean(ly)
        s = sum((xi - mx) * (yi - mly) for xi, yi in zip(x, ly)) / sum((xi - mx) ** 2 for xi in x)
        lc = mly - s * mx
        rms_log = math.sqrt(st.mean(((a + b * xi) / yi - 1) ** 2 for xi, yi in zip(x, med)))
        rms_pow = math.sqrt(st.mean((math.exp(lc + s * xi) / yi - 1) ** 2 for xi, yi in zip(x, med)))
        row = dict(n=len(rs), gens=sorted({r["params"]["gens"] for r in rs}), medians=dict(zip(G, med)),
                   log_fit=dict(a=round(a), b_per_e=round(b), rms_rel=round(rms_log, 4)),
                   pow_fit=dict(s=round(s, 4), rms_rel=round(rms_pow, 4)),
                   gain_per_doubling_log=round(b * math.log(2)))
        long = [r for r in rs if r["params"]["gens"] > 3000]
        if long:
            pred = {}
            for g in (4000, 5000, 6000, 8000, 10000, 12000):
                v = [r["best_at_gen"][g] for r in long if g in r["best_at_gen"]]
                if not v:
                    continue
                xg = math.log(pool + lam * g)
                # out of sample: observed long-run median at g / its own g=3000 median, vs model ratios to g=3000
                m3 = st.median(r["best_at_gen"][3000] for r in long if g in r["best_at_gen"])
                obs = st.median(v)
                pred[g] = dict(n=len(v), obs=obs, obs_over_3000=round(obs / m3, 4),
                               log_pred_over_3000=round((m3 + b * (xg - math.log(pool + lam * 3000))) / m3, 4),
                               pow_pred_over_3000=round(math.exp(s * (xg - math.log(pool + lam * 3000))), 4))
            row["long_runs_out_of_sample"] = pred
        res[f"K{K}_mu{mu}"] = row
    return res


# ---------------------------------------------------------------- part C

def part_c(d064):
    W = d064["params"]["W"]
    bands = list(d064["params"]["BANDS"])
    succ = lambda o: o is not None and 0 <= o < W
    rng = random.Random(6608)
    out = {}
    for gname, pred in (("records", lambda c: not c["label"].startswith("random")),
                        ("random", lambda c: c["label"].startswith("random"))):
        cs = []
        for c in d064["cases"]:
            if not pred(c):
                continue
            row = {}
            for e in c["entries"]:
                if e["group"] != "natural_failed" or e["base"] is not None:
                    continue
                third = min(2, int(3 * e["t"] / c["T"]))
                r = row.setdefault(third, dict(n=0, ant=0, all=0, all_n=0))
                r["n"] += 1
                r["ant"] += sum(succ(o) for o in e["ant"])
                for b in bands:
                    r["all"] += sum(succ(o) for o in e[b])
                    r["all_n"] += len(e[b])
            cs.append(row)
        g = dict(n_cases=len(cs))
        for th in range(3):
            g[f"third{th}"] = dict(entries=sum(r.get(th, {}).get("n", 0) for r in cs),
                                   ant=ratio_ci(cs, lambda r, th=th: r.get(th, {}).get("ant", 0),
                                                lambda r, th=th: r.get(th, {}).get("n", 0), rng),
                                   all13=ratio_ci(cs, lambda r, th=th: r.get(th, {}).get("all", 0),
                                                  lambda r, th=th: r.get(th, {}).get("all_n", 0), rng))
        def late_early(cs_, key, nkey):
            a = sum(r.get(2, {}).get(key, 0) for r in cs_) / max(1, sum(r.get(2, {}).get(nkey, 0) for r in cs_))
            b = sum(r.get(0, {}).get(key, 0) for r in cs_) / max(1, sum(r.get(0, {}).get(nkey, 0) for r in cs_))
            return a / b if b else float("inf")
        for key, nkey in (("ant", "n"), ("all", "all_n")):
            bs = [late_early([cs[rng.randrange(len(cs))] for _ in cs], key, nkey) for _ in range(NB)]
            bs = sorted(x for x in bs if math.isfinite(x))  # drop resamples with no early success (ratio undefined)
            g[f"late_over_early_{key}"] = [round(late_early(cs, key, nkey), 3), round(bs[int(0.05 * len(bs))], 3),
                                           round(bs[int(0.95 * len(bs)) - 1], 3)]
        out[gname] = g
    return out


def main():
    e065 = _load("e065", "065_collect_059_063.py")
    e036 = e065.e036
    e036.ARCHIVES = e036.ARCHIVES + ("065_worker_batches_059_063.json",)
    runs = e036.load_archives()
    job_params = {k: v["params"] for k, v in runs.items()}
    d062 = json.load(open(ROOT / "results/062_success_visits.json"))
    A, S = part_a(d062["cases"], job_params)
    for g, r in A.items():
        print("==", g, {k: r[k] for k in ("n_cases", "n_orbits", "p_case", "mean_N", "dispersion_D",
                                           "dispersion_D_median", "pit_ks", "pit_ks_crit95", "p_late_over_early",
                                           "n_nat", "log10_survive", "n_over_lnM_over_p")})
        print("   pit deciles", r["pit_deciles"])
        print("   hazard", [(h["bin"], h["succ"], h["risk"], h["obs_over_exp"]) for h in r["hazard"]])
        print("   lag1", json.dumps(r["lag1"]))
    B = part_b(runs)
    for k, r in B.items():
        print(k, r["n"], r["gens"], "log", r["log_fit"], "pow", r["pow_fit"], "gain/doubling", r["gain_per_doubling_log"])
        if "long_runs_out_of_sample" in r:
            for g, q in r["long_runs_out_of_sample"].items():
                print("     g=%d n=%d obs/3000 %.3f  log %.3f  pow %.3f" % (g, q["n"], q["obs_over_3000"],
                                                                         q["log_pred_over_3000"], q["pow_pred_over_3000"]))
    C = part_c(json.load(open(ROOT / "results/064_visit_flip_lottery.json")))
    print("part C", json.dumps(C))
    json.dump(dict(params=dict(HAZ_BINS=HAZ_BINS, NB=NB, seeds=dict(bootstrap=66, pit=6606, shuffle=6607, part_c=6608),
                               source="062 cases (054/052 orbits, 058 visits); best_at_gen of archives 019-065"),
                   part_a=A, per_case=[{k: s[k] for k in ("label", "K", "T", "N", "p", "D", "n_nat", "log10_survive")}
                                       for s in S],
                   part_b=B, part_c=C), open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()

"""
Experiment 138: check the improved busy-ant starts of batches busy-1 / busy-2, and read how such starts work.

(A) The three starts that beat every start their job was seeded with, re-run with 133's plain dictionary ant (no code shared with ant/busyant.c).
(B) Stages. Order a start's squares by when the ant first stands on them. Up to that move a square changes nothing, so the start with
    only the first k squares makes the same walk until square k+1 is reached. With T_k = onset with the first k squares and a_{k+1} = arrival at the next,
    a_{k+1} > T_k means the square stops a highway already under way; otherwise it bends the walk before its highway starts.
    Done for the top 10 of every finished busy job (duplicates counted once), found with or without seeds.

    python3 experiments/138_busy_stages.py
Writes results/138_busy_stages.json. Deterministic.
"""
import importlib.util, json, pathlib, statistics as st, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ant.busy_sim import busy_onset
_s = importlib.util.spec_from_file_location("e133", ROOT / "experiments/133_verify_busy_start.py")
e133 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(e133)


def arrivals(start, n):
    """First move that reads each square of the start, among n moves."""
    black, left, x, y, h, out = set(start), set(start), 0, 0, 0, {}
    for t in range(n):
        c = (x, y)
        if c in left:
            left.discard(c)
            out[c] = t
            if not left:
                break
        if c in black:
            h = (h + 3) & 3
            black.discard(c)
        else:
            h = (h + 1) & 3
            black.add(c)
        x, y = x + e133.MOVES[h][0], y + e133.MOVES[h][1]
    return out


def stages(start, T):
    a = arrivals(start, T)
    order = sorted(a, key=a.get)
    Tk = [busy_onset(order[:k], 20_000_000)[0] for k in range(len(order) + 1)]
    return dict(T=T, unreached=len(start) - len(order), order=order, arrival=[a[c] for c in order], prefix_T=Tk)


if __name__ == "__main__":
    J = json.load(open(ROOT / "results/136_busy_batches_1_2.json"))
    out = dict(verified=[], stages={})
    done = set()
    for j in J:
        if j["best_seed_T"] and j["best"] > j["best_seed_T"] and j["best"] not in done | {879_816}:
            done.add(j["best"])
            s = j["top"][0]["black"]
            c = e133.check(s, j["best"] + e133.EXTRA)
            out["verified"].append(dict(job=j["job"], line=j["top"][0]["line"], best_seed_T=j["best_seed_T"], best_seed=j["best_seed"], check=c))
            print(j["job"], j["top"][0]["line"], j["best_seed_T"], "->", j["best"], c, "OK" if c["T"] == j["best"] and c["clear_of_everything_before_T"] else "MISMATCH")
    seen = set()
    for j in J:
        for t in j["top"]:
            k = tuple(sorted(map(tuple, t["black"])))
            if k not in seen:
                seen.add(k)
                out["stages"].setdefault("seeded" if j["n_seeds"] else "fresh", []).append(dict(job=j["job"], n=j["params"]["n"], R=j["params"]["R"], **stages(k, t["T"])))
    for g, L in out["stages"].items():
        hit = [a > T for d in L for a, T in zip(d["arrival"], d["prefix_T"])]
        gain = [(b - a) for d in L for a, b in zip(d["prefix_T"], d["prefix_T"][1:])]
        stop = [b - a for d in L for a, b, x in zip(d["prefix_T"], d["prefix_T"][1:], d["arrival"]) if x > a]
        r = dict(starts=len(L), squares=len(hit), stop_a_highway=sum(hit), bend_before=len(hit) - sum(hit), unreached=sum(d["unreached"] for d in L),
                 gain_median=st.median(gain), gain_negative=sum(x < 0 for x in gain), gain_median_highway_stoppers=st.median(stop))
        out[g + "_summary"] = r
        print(g, r)
    for v in out["verified"]:
        s = tuple(sorted(tuple(c) for c in json.loads("[" + ",".join("[" + p + "]" for p in v["line"].split(": ")[1].split()) + "]")))
        d = stages(s, v["check"]["T"])
        print(v["line"], [(o, a, "highway since %d" % T if a > T else "chaos", "->", T2) for o, a, T, T2 in zip(d["order"], d["arrival"], d["prefix_T"], d["prefix_T"][1:])])
    json.dump(out, open(ROOT / "results/138_busy_stages.json", "w"), indent=1)

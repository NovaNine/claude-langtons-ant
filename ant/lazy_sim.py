"""
Python wrapper for ant/lazy.c: searches that decide a window cell's colour only when the ant first reads it ("lazy colouring", Entry 090).

Starts are FIRST EXITS: ant just above column c of the window [0, K)^2, facing north (y north). `to_start` turns one into an ordinary start with the
ant inside the window and facing north at (0, 0), the convention of ant/busy_sim.py, which is one move longer.
"""
import ctypes, os, pathlib, subprocess

_lib = None
C_LONG, C_INT, PTR = ctypes.c_int64, ctypes.c_int, ctypes.c_void_p
SIZE = 1024
RULES = {"unread_t": 0, "unread_random": 1, "detours_t": 2, "time_unread": 3, "unread_own": 4, "unread_mean": 5, "random": 6}


def _load():
    global _lib
    if _lib is None:
        here = pathlib.Path(__file__).resolve().parent
        so = here / "_lazy.so"
        if not so.exists() or so.stat().st_mtime < (here / "lazy.c").stat().st_mtime:
            tmp = here / f"_lazy.{os.getpid()}.so"                  # build aside, then rename: safe while another process uses or builds it
            subprocess.check_call(["gcc", "-O3", "-shared", "-fPIC", "-o", str(tmp), str(here / "lazy.c")])
            os.replace(tmp, so)
        _lib = ctypes.CDLL(str(so))
        _lib.lazy_path.restype = C_LONG
        _lib.lazy_path.argtypes = [C_INT, C_INT, PTR, C_INT, C_LONG, PTR, PTR, PTR]
        _lib.lazy_tree.argtypes = [C_INT, C_INT, PTR] + [C_INT] * 4 + [ctypes.c_uint64, C_INT, C_LONG] + [PTR] * 5 + [C_LONG, PTR]
        _lib.lazy_beam.restype = C_LONG
        _lib.lazy_beam.argtypes = [C_INT, C_INT, C_INT, C_LONG, C_INT, C_INT, C_INT, C_INT, C_LONG, ctypes.c_uint64, C_INT, C_LONG, PTR, PTR, C_INT, PTR]
    return _lib


def path(K, c, colours, size=4096, max_t=200_000_000):
    """Walk a fully coloured window (rows [y][x] of 0/1, or flat) from the exit above column c. Returns (T, t of each first reading, cell index y*K+x of
    each). T < 0: undecided or grid edge."""
    flat = [int(v) for r in colours for v in (r if hasattr(r, "__len__") else (r,))]
    col, tr, ce, n = (ctypes.c_uint8 * (K * K))(*flat), (C_LONG * (K * K))(), (ctypes.c_int32 * (K * K))(), ctypes.c_int32()
    T = _load().lazy_path(K, c, col, size, max_t, tr, ce, ctypes.byref(n))
    return T, list(tr[:n.value]), list(ce[:n.value])


def tree(K, c, prefix=(), nrec=-1, nfull=10**6, nmax=10**6, seed=1, ct=None, cown=None, cmean=None, caprows=0, size=SIZE, max_t=50_000_000):
    """Walk ALL colourings of one subtree (see lazy.c). Returns dict(stats [7 x (K*K+1)], rows [depth n, t, own delay, subtree mean, subtree best] for depths <= nrec, ...)."""
    import numpy as np                                      # analysis only: the worker image has no numpy
    _p = lambda a: None if a is None else a.ctypes.data_as(PTR)
    pre = np.array(list(prefix) or [0], np.uint8)
    st, rows, out = np.zeros((7, K * K + 1)), np.zeros((max(caprows, 1), 5), np.float32), np.zeros(8)
    full = lambda a, ty: None if a is None else np.array(list(a) + [2**60] * (K * K + 1 - len(a)), ty)
    a, b, m = full(ct, np.int64), full(cown, np.int64), full(cmean, np.float64)
    assert _load().lazy_tree(K, c, _p(pre), len(prefix), nrec, nfull, nmax, seed, size, max_t, _p(a), _p(b), _p(m), _p(st), _p(rows), caprows, _p(out)) == 0
    return dict(stats=st, rows=rows[:int(out[4])], best=int(out[0]), bad=int(out[1]), leaves=out[2], steps=out[3], V=int(out[5]), own=int(out[6]), mean=out[7])


def beam(K, rule="unread_t", width=100, D=0, m=4, ugroup=1, budget=10**9, seed=1, levels=300, size=SIZE, max_t=100_000_000, ncurve=10, horizon=0):
    """Beam search (rules: see lazy.c; `ugroup` = how many unread counts share a group; `levels`: rules detours_t and
    time_unread only; `horizon`: cut walks off after that many groups, 0 = run them to the highway; see lazy.c). Returns dict(T, colours [K][K], column, curve, steps, bad, passes, walks). T is re-walked with `path` on a 4096 grid."""
    init, out, cur = (ctypes.c_uint8 * (K * K))(*[2] * (K * K)), (C_LONG * 4)(), (C_LONG * ncurve)()
    T = _load().lazy_beam(K, RULES[rule], width, D, m, ugroup, levels, horizon, budget, seed, size, max_t, init, out, ncurve, cur)
    if T < 0:
        raise RuntimeError(f"lazy_beam returned {T}")
    col = [list(init[y * K:(y + 1) * K]) for y in range(K)]
    hits = [c for c in range(K) if path(K, c, col)[0] == T]
    assert hits, ("best start does not reproduce", K, rule, seed, T)
    return dict(T=int(T), colours=col, column=hits[0], curve=list(cur), steps=out[0], bad=out[1], passes=out[2], walks=out[3])


def to_start(K, c, colours):
    """An exit state as an ordinary start one move earlier: ant inside the window, rotated so that it faces north at (0, 0). Returns the black cells;
    busy_onset gives T + 1 (unless the turns already repeat one move earlier). The last move went from (c, K-1) north and flipped that cell."""
    black = {(x, y) for y in range(K) for x in range(K) if colours[y][x]}
    cell = (c, K - 1)
    was_black = cell not in black               # the move flipped it
    black ^= {cell}
    d = 1 if was_black else 3                   # black turned the ant left into north, so it faced east; white: west
    out = set()
    for x, y in black:
        x, y = x - c, y - (K - 1)
        for _ in range(d):                      # undo d clockwise quarter turns: rotate counter-clockwise
            x, y = -y, x
        out.add((x, y))
    return sorted(out)

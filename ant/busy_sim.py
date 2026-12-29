"""
Python wrapper for ant/busyant.c (busy-ant conventions: y NORTH, ant at
(0,0) facing north, T = least move from which the turns repeat every 104).

busy_onset(black, max_steps, size) -> (T or None, steps_run, left_grid)
The shared library is built at image build time (worker/Dockerfile); _load()
also builds it on first use for local runs.
"""
import ctypes
import pathlib
import subprocess

_lib = None


def _load():
    global _lib
    if _lib is None:
        here = pathlib.Path(__file__).resolve().parent
        so = here / "_busyant.so"
        if not so.exists() or so.stat().st_mtime < (here / "busyant.c").stat().st_mtime:
            subprocess.check_call(["gcc", "-O3", "-shared", "-fPIC", "-o", str(so),
                                   str(here / "busyant.c")])
        _lib = ctypes.CDLL(str(so))
        _lib.busy_run.restype = ctypes.c_long
        _lib.busy_run.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int,
                                  ctypes.c_long, ctypes.c_int,
                                  ctypes.POINTER(ctypes.c_long)]
        _lib.busy_cell_at.restype = ctypes.c_int
        _lib.busy_cell_at.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int,
                                      ctypes.c_long, ctypes.c_int,
                                      ctypes.POINTER(ctypes.c_long), ctypes.POINTER(ctypes.c_long),
                                      ctypes.POINTER(ctypes.c_int)]
        _lib.busy_extend.restype = ctypes.c_long
        _lib.busy_extend.argtypes = ([ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int, ctypes.c_long, ctypes.c_int,
                                      ctypes.c_long, ctypes.c_long] + [ctypes.c_int] * 4 + [ctypes.c_void_p] * 4 + [ctypes.c_long])
    return _lib


def busy_onset(black, max_steps=6_000_000, size=4096):
    lib = _load()
    cells = list(black)
    n = len(cells)
    xs = (ctypes.c_int * max(n, 1))(*[c[0] for c in cells])
    ys = (ctypes.c_int * max(n, 1))(*[c[1] for c in cells])
    steps = ctypes.c_long()
    r = lib.busy_run(xs, ys, n, max_steps, size, ctypes.byref(steps))
    if r == -3:
        raise MemoryError("busy_run could not allocate")
    return (r if r >= 0 else None), steps.value, r == -2


def cell_at(black, t, size=4096):
    """The square that move t reads, and whether it is fresh then.
    Returns ((x, y), fresh) or None if the ant left the grid first."""
    lib = _load()
    cells = list(black)
    n = len(cells)
    xs = (ctypes.c_int * max(n, 1))(*[c[0] for c in cells])
    ys = (ctypes.c_int * max(n, 1))(*[c[1] for c in cells])
    cx, cy, fr = ctypes.c_long(), ctypes.c_long(), ctypes.c_int()
    r = lib.busy_cell_at(xs, ys, n, t, size, ctypes.byref(cx), ctypes.byref(cy), ctypes.byref(fr))
    if r == -3:
        raise MemoryError("busy_cell_at could not allocate")
    return None if r else ((cx.value, cy.value), bool(fr.value))


def extend(black, t_from, t_to, box, max_steps=20_000_000, size=4096):
    """Score every start that differs from `black` in one square of the box
    (x0, x1, y0, y1) first read at a move in [t_from, t_to): its colour is
    flipped (white -> black adds a square, black -> white removes one).
    Returns [((x, y), t_read, T)], T = None if undecided, -1 at the grid edge.
    Each child is forked off the parent's walk at t_read, so only its own part
    is simulated; same T as busy_onset on the changed start."""
    lib = _load()
    cells = list(black)
    n, (x0, x1, y0, y1) = len(cells), box
    cap = min(max(t_to - t_from, 0), (x1 - x0 + 1) * (y1 - y0 + 1))
    if cap <= 0:
        return []
    xs = (ctypes.c_int * max(n, 1))(*[c[0] for c in cells])
    ys = (ctypes.c_int * max(n, 1))(*[c[1] for c in cells])
    ox, oy = (ctypes.c_int * cap)(), (ctypes.c_int * cap)()
    ot, oT = (ctypes.c_long * cap)(), (ctypes.c_long * cap)()
    r = lib.busy_extend(xs, ys, n, max_steps, size, t_from, t_to, x0, x1, y0, y1, ox, oy, ot, oT, cap)
    if r == -3:
        raise MemoryError("busy_extend could not allocate")
    if r == -2:
        raise RuntimeError("the parent's ant reached the grid edge")
    return [((ox[i], oy[i]), ot[i], None if oT[i] == -1 else -1 if oT[i] == -2 else oT[i]) for i in range(r)]

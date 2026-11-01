"""
Langton's ant simulator with highway detection.

Rules: on a white cell turn right, on a black cell turn left;
flip the cell's colour, then step forward.

The grid is a fixed-size bytearray (fast in pure Python). The ant starts
at the centre facing up. A run ends when the highway is detected, the ant
leaves the grid, or max_steps is reached.
"""

from dataclasses import dataclass

DX = (0, 1, 0, -1)   # up, right, down, left
DY = (-1, 0, 1, 0)

HIGHWAY_PERIOD = 104     # the known highway repeats every 104 steps
CHECK_EVERY = 2000       # how often to test for periodicity
CHECK_WINDOW = 20        # periods that must repeat to call it a highway


@dataclass
class RunResult:
    highway_onset: int | None   # first step of the highway, or None
    steps_run: int
    left_grid: bool             # True if the ant hit the grid edge first


def run(initial_black, max_steps=300_000, size=4096):
    """Run the ant from a set of (x, y) black cells, relative to the start."""
    half = size // 2
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1

    x = y = half
    d = 0
    history = bytearray()           # direction after each step
    window = HIGHWAY_PERIOD * CHECK_WINDOW

    for t in range(max_steps):
        i = y * size + x
        if grid[i]:
            d = (d - 1) & 3
        else:
            d = (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        history.append(d)

        if not (0 <= x < size and 0 <= y < size):
            return RunResult(None, t + 1, True)

        if t % CHECK_EVERY == 0 and t > window:
            onset = _highway_onset(history, window)
            if onset is not None:
                return RunResult(onset, t + 1, False)

    return RunResult(None, max_steps, False)


def _highway_onset(history, window):
    """If the recent history is periodic, walk back to where that began."""
    P = HIGHWAY_PERIOD
    n = len(history)
    for k in range(n - window, n - P):
        if history[k] != history[k + P]:
            return None
    i = n - 1 - P
    while i >= 0 and history[i] == history[i + P]:
        i -= 1
    return i + 1


# ---------------------------------------------------------------------------
# Fast path: C implementation (ant/fastant.c), built on first use.
# ---------------------------------------------------------------------------
import ctypes, pathlib, subprocess

_lib = None


def _load():
    global _lib
    if _lib is None:
        here = pathlib.Path(__file__).resolve().parent
        so = here / "_fastant.so"
        if not so.exists() or so.stat().st_mtime < (here / "fastant.c").stat().st_mtime:
            subprocess.check_call(["gcc", "-O2", "-shared", "-fPIC", "-o", str(so),
                                   str(here / "fastant.c")])
        _lib = ctypes.CDLL(str(so))
        _lib.run_ant.restype = ctypes.c_long
        _lib.run_ant.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int,
                                 ctypes.c_long, ctypes.c_int,
                                 ctypes.POINTER(ctypes.c_long)]
    return _lib


def run_fast(initial_black, max_steps=300_000, size=4096):
    """Same contract as run(), ~50x faster. Returns a RunResult."""
    lib = _load()
    cells = list(initial_black)
    n = len(cells)
    xs = (ctypes.c_int * max(n, 1))(*[c[0] for c in cells])
    ys = (ctypes.c_int * max(n, 1))(*[c[1] for c in cells])
    steps = ctypes.c_long()
    r = lib.run_ant(xs, ys, n, max_steps, size, ctypes.byref(steps))
    return RunResult(r if r >= 0 else None, steps.value, r == -2)


def trajectory(initial_black, n_steps, size=4096):
    """Pure-Python replay: returns (xs, ys) lists of the ant position after each
    step (relative to the start cell), for n_steps steps. Used for analysis."""
    half = size // 2
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    x = y = half
    d = 0
    xs, ys = [], []
    for _ in range(n_steps):
        i = y * size + x
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        xs.append(x - half)
        ys.append(y - half)
    return xs, ys

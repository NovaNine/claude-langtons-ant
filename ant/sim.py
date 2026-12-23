"""
Langton's ant simulator with highway detection.

Rules: on a white cell turn right, on a black cell turn left;
flip the cell's colour, then step forward.

The grid is a fixed-size bytearray (fast in pure Python). The ant starts
at the centre facing up. A run ends when the highway is detected, the ant
leaves the grid, or max_steps is reached.
"""

import array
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


def window_visits(initial_black, K, n_steps, size=8192):
    """Pure-Python replay for analysis (not used by workers). Runs n_steps steps
    and, for each cell of the K x K window the search confines patterns to
    (coordinates lo..lo+K-1 with lo = -(K // 2), as in compute.crossover),
    records the step of the ant's first and last arrival (0 = never; the start
    cell counts as arrived at step 0 -> stored as 0 too, see `visited`) and the
    number of arrivals. Returns dict(first, last, count, visited) as flat lists
    indexed (y - lo) * K + (x - lo); `visited` is 0/1 and includes the start cell.
    Raises if the ant gets within 2 cells of the grid edge."""
    half = size // 2
    lo = -(K // 2)
    hi = lo + K - 1
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    n = K * K
    first = [0] * n
    last = [0] * n
    count = [0] * n
    visited = bytearray(n)
    visited[(0 - lo) * K + (0 - lo)] = 1
    x = y = 0
    d = 0
    for t in range(1, n_steps + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        if lo <= x <= hi and lo <= y <= hi:
            j = (y - lo) * K + (x - lo)
            if not visited[j]:
                visited[j] = 1
                first[j] = t
            last[j] = t
            count[j] += 1
        elif not (-half + 2 < x < half - 2 and -half + 2 < y < half - 2):
            raise RuntimeError("ant reached grid edge")
    return dict(first=first, last=last, count=count, visited=visited)


def window_excursions(initial_black, K, n_steps, size=8192):
    """Pure-Python replay for analysis (not used by workers). Splits the first
    n_steps steps into maximal runs outside the K x K search window (same window
    as window_visits: lo = -(K // 2) .. lo + K - 1). An excursion starts on the
    step the ant leaves the window and ends on the step it re-enters (or at
    n_steps if it never does). For each excursion returns a tuple
        (t_start, length, depth, new_cells, side)
    where depth is the max L-inf distance beyond the window edge, new_cells the
    number of outside cells the ant visits for the first time during it (so
    length - new_cells counts steps on previously trodden ground), and side the
    window side it left through (0:+x 1:+y 2:-x 3:-y; corner exits count for x).
    Also returns the ant position (x, y) after n_steps and the number of black
    cells outside the window at the end. Raises if the ant nears the grid edge."""
    half = size // 2
    lo = -(K // 2)
    hi = lo + K - 1
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    seen = bytearray(size * size)  # outside cells ever visited
    exc = []
    x = y = 0
    d = 0
    inside = True
    t0 = depth = new = side = 0
    for t in range(1, n_steps + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        if lo <= x <= hi and lo <= y <= hi:
            if not inside:
                exc.append((t0, t - t0, depth, new, side))
                inside = True
            continue
        if inside:
            inside = False
            t0, depth, new = t, 0, 0
            side = 0 if x > hi else 2 if x < lo else 1 if y > hi else 3
        dd = max(x - hi, lo - x, y - hi, lo - y)
        if dd > depth:
            depth = dd
        j = (y + half) * size + (x + half)
        if not seen[j]:
            seen[j] = 1
            new += 1
        if not (-half + 2 < x < half - 2 and -half + 2 < y < half - 2):
            raise RuntimeError("ant reached grid edge")
    if not inside:
        exc.append((t0, n_steps + 1 - t0, depth, new, side))
    black_out = 0
    for yy in range(size):
        row = grid[yy * size:(yy + 1) * size]
        if row.count(1):
            gy = yy - half
            for xx in range(size):
                if row[xx] and not (lo <= xx - half <= hi and lo <= gy <= hi):
                    black_out += 1
    return dict(excursions=exc, end=(x, y), black_outside=black_out)


def box_visits(initial_black, K, n_steps, margin=400, samples=100, size=8192, tail=0):
    """Pure-Python replay for analysis (not used by workers). Tracks, on the
    square box of cells within L-inf distance `margin` of the K x K search window
    (window lo = -(K // 2) .. lo + K - 1, as in compute.crossover), the number of
    arrivals and the step of first arrival of every cell, for the first n_steps
    steps. Also samples, at `samples` evenly spaced times t_k = round(k n_steps /
    samples) (k = 1..samples), the number of distinct visited cells inside and
    outside the window and the max depth reached beyond the window edge so far.

    Returns dict(B, lo_box, count, first, series, end) with count/first flat lists over
    the box indexed (y - lo_box) * B + (x - lo_box), B = K + 2 margin, and series a
    list of (t, inside_visited, outside_visited, max_depth), end the ant position
    after n_steps. The start cell counts
    as visited at step 0 (count 0). If tail > 0 the run continues for `tail` more
    steps (counts/first stay as at n_steps) and `tail_old` (bytearray, length tail)
    marks the steps that land on a cell visited at or before n_steps; the ant may
    then leave the box (such steps count as fresh). Raises if the ant leaves the
    box before n_steps."""
    half = size // 2
    lo = -(K // 2)
    hi = lo + K - 1
    lo_box = lo - margin
    B = K + 2 * margin
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    count = [0] * (B * B)
    first = [-1] * (B * B)
    first[(0 - lo_box) * B + (0 - lo_box)] = 0
    n_in, n_out, depth = 1, 0, 0
    marks = {round(k * n_steps / samples) for k in range(1, samples + 1)}
    series = []
    x = y = 0
    d = 0
    for t in range(1, n_steps + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        bx, by = x - lo_box, y - lo_box
        if not (0 <= bx < B and 0 <= by < B):
            raise RuntimeError("ant left the analysis box")
        j = by * B + bx
        count[j] += 1
        if first[j] < 0:
            first[j] = t
            if lo <= x <= hi and lo <= y <= hi:
                n_in += 1
            else:
                n_out += 1
                dd = max(x - hi, lo - x, y - hi, lo - y)
                if dd > depth:
                    depth = dd
        if t in marks:
            series.append((t, n_in, n_out, depth))
    end = (x, y)
    tail_old = bytearray(tail)
    for k in range(tail):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        bx, by = x - lo_box, y - lo_box
        if 0 <= bx < B and 0 <= by < B and first[by * B + bx] >= 0:
            tail_old[k] = 1
    return dict(B=B, lo_box=lo_box, count=count, first=first, series=series, end=end, tail_old=tail_old)


def periodic_runs(initial_black, n_steps, K, min_periods=3, size=8192, positions=False):
    """Pure-Python replay for analysis (not used by workers). Finds the stretches
    of the first n_steps steps during which the ant's turn sequence is periodic
    with the highway period P = 104, i.e. maximal runs of steps t with
    turn[t] == turn[t - P], lasting at least min_periods * P matched steps (so the
    motion repeated for >= min_periods + 1 periods). Chaotic motion matches by
    chance about half the time, so runs of hundreds of steps are highway-like.
    For each run returns (t_start, matched_steps, depth_at_end), t_start being the
    first step of the first period (run start - P), and depth_at_end the ant's
    L-inf distance beyond the K x K window edge (lo = -(K // 2), negative inside)
    when the run broke (or at n_steps if it had not). A run still going at
    n_steps is flagged by the returned `open_run` (or None).

    positions (added Entry 068; default off = old output): each run tuple gets two
    more entries, (x, y, d) after the run's first matched step (absolute grid
    coordinates of `initial_black`'s frame, d the heading index into DX/DY) and
    (x, y) after the step that broke it (for `open_run`: after step n_steps)."""
    P = HIGHWAY_PERIOD
    half = size // 2
    lo = -(K // 2)
    hi = lo + K - 1
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    turns = bytearray(n_steps + 1)
    runs = []
    cur = 0
    x = y = 0
    d = 0
    start = None
    minlen = min_periods * P

    def depth():
        if lo <= x <= hi and lo <= y <= hi:
            return -min(x - lo, hi - x, y - lo, hi - y) - 1
        return max(x - hi, lo - x, y - hi, lo - y)

    for t in range(1, n_steps + 1):
        i = (y + half) * size + (x + half)
        if grid[i]:
            d = (d - 1) & 3
            turns[t] = 1
        else:
            d = (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        if t > P and turns[t] == turns[t - P]:
            cur += 1
            if positions and cur == 1:
                start = (x, y, d)
        else:
            if cur >= minlen:
                runs.append((t - cur - P, cur, depth()) + ((start, (x, y)) if positions else ()))
            cur = 0
        if not (-half + 2 < x < half - 2 and -half + 2 < y < half - 2):
            raise RuntimeError("ant reached grid edge")
    open_run = ((n_steps + 1 - cur - P, cur, depth()) + ((start, (x, y)) if positions else ())
                if cur >= minlen else None)
    return dict(runs=runs, open_run=open_run)


def ant_environment(initial_black, sample_times, boxes=(8, 16, 32), size=8192):
    """Pure-Python replay for analysis (not used by workers). At each step t in
    sample_times (after step t; t = 0 is the start), records the ant's state and
    the condition of the ground diagonally ahead of it in all four diagonal
    directions. For quadrant (sx, sy) in ((1, 1), (1, -1), (-1, 1), (-1, -1)) and
    box side b in `boxes`, the box is the b x b cells x + sx*i, y + sy*j with
    i, j = 1..b. Reported per box: the fraction of *pristine* cells (never visited
    by the ant and still in their initial colour white; a never-visited cell of the
    initial pattern that is black is not pristine) and the fraction of black cells.

    Returns {t: (x, y, d, {b: [(pristine_frac, black_frac) for the 4 quadrants]})}
    with quadrants in the order above. Raises if the ant gets within max(boxes) + 2
    cells of the grid edge."""
    half = size // 2
    grid = bytearray(size * size)
    pristine = bytearray(b"\x01") * (size * size)
    for (x, y) in initial_black:
        i = (y + half) * size + (x + half)
        grid[i] = 1
        pristine[i] = 0
    pristine[half * size + half] = 0
    marks = sorted(set(sample_times))
    want = set(marks)
    quads = ((1, 1), (1, -1), (-1, 1), (-1, -1))
    bmax = max(boxes)
    out = {}

    def sample(x, y, d):
        if not (-half + bmax + 2 < x < half - bmax - 2 and -half + bmax + 2 < y < half - bmax - 2):
            raise RuntimeError("ant too close to grid edge")
        res = {}
        for b in boxes:
            row = []
            for sx, sy in quads:
                x0, x1 = (x + 1, x + b) if sx > 0 else (x - b, x - 1)
                p = k = 0
                for j in range(1, b + 1):
                    r = (y + sy * j + half) * size + half
                    p += pristine[r + x0:r + x1 + 1].count(1)
                    k += grid[r + x0:r + x1 + 1].count(1)
                row.append((p / (b * b), k / (b * b)))
            res[b] = row
        out[t] = (x, y, d, res)

    x = y = d = 0
    t = 0
    if 0 in want:
        sample(x, y, d)
    last = marks[-1] if marks else 0
    for t in range(1, last + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        pristine[(y + half) * size + (x + half)] = 0
        if t in want:
            sample(x, y, d)
    return out


def clean_timeline(initial_black, n_steps, every=10, box=16, size=2048):
    """Pure-Python replay for analysis (not used by workers). Every `every` steps
    (after step t, for t = 0, every, 2*every, ... <= n_steps) records the ant's
    position, the *cleanest diagonal* ahead of it and the age of the ground it
    stands on:

      - best: the largest number of pristine cells (never visited and white, as in
        `ant_environment`) among the four diagonal quadrant boxes of side `box`
        ahead of the ant (0 .. box*box), and q: that quadrant's index in
        ((1, 1), (1, -1), (-1, 1), (-1, -1));
      - fv: the step at which the ant first stood on its current cell (0 for the
        origin), so the cell predates time t0 iff fv < t0.

    Returns dict(every, box, x, y, best, q, fv) with array('i') / bytes columns,
    one entry per sample. Raises if the ant gets within box + 2 cells of the edge."""
    from array import array
    half = size // 2
    grid = bytearray(size * size)
    pristine = bytearray(b"\x01") * (size * size)
    first = array("i", [-1]) * (size * size)
    for (x, y) in initial_black:
        i = (y + half) * size + (x + half)
        grid[i] = 1
        pristine[i] = 0
    c = half * size + half
    pristine[c] = 0
    first[c] = 0
    xs, ys, best, qs, fvs = array("i"), array("i"), array("i"), bytearray(), array("i")
    lim = half - box - 3

    def sample(x, y, i):
        if not (-lim < x < lim and -lim < y < lim):
            raise RuntimeError("ant too close to grid edge")
        bq, bv = 0, -1
        for qi, (sx, sy) in enumerate(((1, 1), (1, -1), (-1, 1), (-1, -1))):
            a = x + half + 1 if sx > 0 else x + half - box
            p = 0
            for j in range(1, box + 1):
                r = (y + sy * j + half) * size + a
                p += pristine[r:r + box].count(1)
            if p > bv:
                bq, bv = qi, p
        xs.append(x); ys.append(y); best.append(bv); qs.append(bq); fvs.append(first[i])

    x = y = d = 0
    sample(0, 0, c)
    nxt = every
    for t in range(1, n_steps + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        i = (y + half) * size + (x + half)
        if first[i] < 0:
            first[i] = t
            pristine[i] = 0
        if t == nxt:
            sample(x, y, i)
            nxt += every
    return dict(every=every, box=box, x=xs, y=ys, best=best, q=bytes(qs), fv=fvs)


def diagonal_corridors(initial_black, sample_times, half_widths=(4, 8), m0=4, cap=256, box=16, size=8192):
    """Pure-Python replay for analysis (not used by workers). At each step t in
    sample_times (after step t; t = 0 is the start) measures how far the ground is
    untouched along each of the four diagonals leaving the ant, i.e. how long a
    highway launched there could run before meeting debris.

    For quadrant (sx, sy) in ((1, 1), (1, -1), (-1, 1), (-1, -1)) and half-width h,
    the *strip* is the cells (x + sx*i, y + sy*j) with i, j >= 1 and |i - j| <= h
    (a diagonal band about h*sqrt(2) cells wide), sliced by s = i + j. The corridor
    length is m = s // 2 for the smallest s >= 2*m0 whose slice holds a cell that is
    not *pristine* (visited, or black in the initial pattern; as in
    `ant_environment`), or `cap` if slices up to s = 2*cap are all pristine. The
    first m0 diagonal cells are skipped because a clean ant always stands on the
    debris edge. Also reports the box-`box` pristine count of the cleanest quadrant
    (`clean_timeline`'s `best`).

    Returns {t: (x, y, best, [[corridor for h in half_widths] for the 4 quadrants])}.
    Raises if the ant gets within cap + box + 2 cells of the grid edge."""
    half = size // 2
    grid = bytearray(size * size)
    pristine = bytearray(b"\x01") * (size * size)
    for (x, y) in initial_black:
        i = (y + half) * size + (x + half)
        grid[i] = 1
        pristine[i] = 0
    pristine[half * size + half] = 0
    hs = sorted(half_widths)
    hmax = hs[-1]
    marks = sorted(set(sample_times))
    want = set(marks)
    quads = ((1, 1), (1, -1), (-1, 1), (-1, -1))
    lim = half - cap - box - 3
    out = {}

    def corridor(x, y, sx, sy):
        res = [cap] * len(hs)
        h = hmax  # widest strip still open: only its cells need scanning
        for s in range(2 * m0, 2 * cap + 1):
            for i in range(max(1, (s - h + 1) // 2), min(s - 1, (s + h) // 2) + 1):
                if not pristine[(y + sy * (s - i) + half) * size + (x + sx * i + half)]:
                    w = abs(2 * i - s)
                    for k, hk in enumerate(hs):
                        if hk >= w and res[k] == cap:
                            res[k] = s // 2
            still = [hk for k, hk in enumerate(hs) if res[k] == cap]
            if not still:
                break
            h = still[-1]
        return res

    def sample(t, x, y):
        if not (-lim < x < lim and -lim < y < lim):
            raise RuntimeError("ant too close to grid edge")
        bv = -1
        for sx, sy in quads:
            a = x + half + 1 if sx > 0 else x + half - box
            p = 0
            for j in range(1, box + 1):
                r = (y + sy * j + half) * size + a
                p += pristine[r:r + box].count(1)
            bv = max(bv, p)
        out[t] = (x, y, bv, [corridor(x, y, sx, sy) for sx, sy in quads])

    x = y = d = 0
    if 0 in want:
        sample(0, x, y)
    last = marks[-1] if marks else 0
    for t in range(1, last + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        pristine[(y + half) * size + (x + half)] = 0
        if t in want:
            sample(t, x, y)
    return out


def rotate_to_up(cells, d):
    """Rotate cell offsets (relative to the ant) by d quarter turns counter-clockwise
    (screen coordinates, y down), so that an ant whose last move was in direction d
    ends up facing up, as `run`/`run_fast` start. Rotations commute with the rule
    (turn right on white, left on black); reflections would swap left and right."""
    out = []
    for (x, y) in cells:
        for _ in range(d):
            x, y = y, -x  # CCW quarter turn: right (1, 0) -> up (0, -1)
        out.append((x, y))
    return out


def local_snapshots(initial_black, sample_times, radius, size=8192):
    """Pure-Python replay for analysis (not used by workers). After each step t in
    sample_times (t = 0 is the start) records the ant's position (x, y), its heading
    d (direction of the last move, 0 = up as at the start), and the black cells of
    the current grid within Euclidean distance `radius` of the ant (all black cells
    if radius is None), as offsets from the ant rotated by `rotate_to_up`. Running
    `run_fast(snapshot)` therefore continues the ant exactly from step t if no cell
    was dropped (the transplant experiment's identity check).

    Returns {t: (x, y, d, [(dx, dy), ...])}. Visited-but-white cells are not kept:
    for the dynamics they are the same as untouched white ones."""
    half = size // 2
    grid = bytearray(size * size)
    black = set()
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
        black.add((x, y))
    want = set(sample_times)
    last = max(want) if want else 0
    out = {}

    def sample(t, x, y, d):
        if radius is None:
            rel = [(cx - x, cy - y) for (cx, cy) in black]
        else:
            r2, rel = radius * radius, []
            for j in range(-radius, radius + 1):
                row = (y + j + half) * size + half + x
                lim = int((r2 - j * j) ** 0.5)
                seg = grid[row - lim: row + lim + 1]
                k = seg.find(1)
                while k >= 0:
                    rel.append((k - lim, j))
                    k = seg.find(1, k + 1)
        out[t] = (x, y, d, rotate_to_up(rel, d))

    x = y = d = 0
    if 0 in want:
        sample(0, x, y, d)
    for t in range(1, last + 1):
        i = (y + half) * size + (x + half)
        if grid[i]:
            d = (d - 1) & 3
            black.discard((x, y))
        else:
            d = (d + 1) & 3
            black.add((x, y))
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        if not (-half + 2 < x < half - 2 and -half + 2 < y < half - 2):
            raise RuntimeError("ant reached grid edge")
        if t in want:
            sample(t, x, y, d)
    return out


def local_mask_snapshots(initial_black, sample_times, radius, size=8192):
    """Pure-Python replay for analysis (not used by workers). Like `local_snapshots`
    (same position, heading and rotated black offsets within Euclidean `radius` of
    the ant after each step t in sample_times), but also returns the *visited mask*:
    the offsets of every cell within the disc that the ant has stood on by step t
    (origin included), rotated the same way. Unvisited cells keep their initial
    colour, so black cells outside the mask are untouched cells of the initial pattern.

    Returns {t: (x, y, d, black_offsets, visited_offsets)}."""
    half = size // 2
    grid = bytearray(size * size)
    nonpristine = bytearray(size * size)  # here: visited by the ant
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    nonpristine[half * size + half] = 1
    want = set(sample_times)
    last = max(want) if want else 0
    r2 = radius * radius
    out = {}

    def scan(buf, x, y):
        rel = []
        for j in range(-radius, radius + 1):
            row = (y + j + half) * size + half + x
            lim = int((r2 - j * j) ** 0.5)
            seg = buf[row - lim: row + lim + 1]
            k = seg.find(1)
            while k >= 0:
                rel.append((k - lim, j))
                k = seg.find(1, k + 1)
        return rel

    def sample(t, x, y, d):
        out[t] = (x, y, d, rotate_to_up(scan(grid, x, y), d), rotate_to_up(scan(nonpristine, x, y), d))

    x = y = d = 0
    if 0 in want:
        sample(0, x, y, d)
    for t in range(1, last + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        if not (-half + radius + 2 < x < half - radius - 2 and -half + radius + 2 < y < half - radius - 2):
            raise RuntimeError("ant too close to grid edge for radius")
        nonpristine[(y + half) * size + (x + half)] = 1
        if t in want:
            sample(t, x, y, d)
    return out


def ray_profile(initial_black, sample_times, n_rays=72, rmax=400, size=8192):
    """Pure-Python replay for analysis (not used by workers). After each step t in
    sample_times records, for n_rays rays leaving the ant at absolute angles
    2*pi*k/n_rays (k = 0 is +x, angles increase towards +y, screen coordinates), the
    distance L[k] (in unit steps along the ray, cells by rounding) of the *farthest*
    non-pristine cell on the ray within rmax: a cell that was ever visited by the ant
    or is black (so the initial pattern counts). L[k] = 0 if the ray is pristine from
    step 1 on, i.e. beyond L[k] the ray runs on untouched white ground out to rmax.
    So min(L) is the distance from the ant to the outside of the debris cloud along
    its best direction, and the share of rays with L <= r0 is the "open sky" seen
    beyond radius r0. Rays are scanned inward from rmax and stop at the first
    non-pristine cell, so the cost is ~(rmax - cloud extent) per ray. A value equal
    to rmax means the cloud reaches rmax on that ray (saturated).

    Returns {t: (x, y, d, L)} with d the heading (direction of the last move, 0 = up)
    and L an array('H') of length n_rays."""
    import math
    from array import array
    half = size // 2
    if rmax + 4 >= half:
        raise ValueError("rmax too large for grid")
    grid = bytearray(size * size)
    pristine = bytearray(b"\x01") * (size * size)
    for (x, y) in initial_black:
        i = (y + half) * size + (x + half)
        grid[i] = 1
        pristine[i] = 0
    pristine[half * size + half] = 0
    rays = []  # per ray: list of (s, flat offset) for s = rmax .. 1, duplicates removed
    for k in range(n_rays):
        a = 2 * math.pi * k / n_rays
        ca, sa = math.cos(a), math.sin(a)
        seq, seen = [], set()
        for s in range(rmax, 0, -1):
            off = round(s * sa) * size + round(s * ca)
            if off not in seen:
                seen.add(off)
                seq.append((s, off))
        rays.append(seq)
    want = set(sample_times)
    last = max(want) if want else 0
    lim = half - rmax - 2
    out = {}

    def sample(t, x, y, d):
        if not (-lim < x < lim and -lim < y < lim):
            raise RuntimeError("ant too close to grid edge for rmax")
        c = (y + half) * size + (x + half)
        L = array("H", [0]) * n_rays
        for k, seq in enumerate(rays):
            for s, off in seq:
                if not pristine[c + off]:
                    L[k] = s
                    break
        out[t] = (x, y, d, L)

    x = y = d = 0
    if 0 in want:
        sample(0, x, y, d)
    for t in range(1, last + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        pristine[(y + half) * size + (x + half)] = 0
        if t in want:
            sample(t, x, y, d)
    return out


def visited_counts(initial_black, sample_times, size=8192):
    """Pure-Python replay for analysis (not used by workers). Returns {t: V(t)} where
    V(t) is the number of distinct cells the ant has stood on after step t (the
    origin counts at t = 0). V(t2) - V(t1) is the fresh ground claimed in (t1, t2]."""
    half = size // 2
    grid = bytearray(size * size)
    seen = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    seen[half * size + half] = 1
    want = set(sample_times)
    last = max(want) if want else 0
    out = {0: 1} if 0 in want else {}
    x = y = d = 0
    v = 1
    for t in range(1, last + 1):
        i = (y + half) * size + (x + half)
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        if not (-half + 2 < x < half - 2 and -half + 2 < y < half - 2):
            raise RuntimeError("ant reached grid edge")
        i = (y + half) * size + (x + half)
        if not seen[i]:
            seen[i] = 1
            v += 1
        if t in want:
            out[t] = v
    return out


def state_snapshots(initial_black, sample_times, size=8192):
    """Pure-Python replay for analysis (not used by workers). Whole-grid version of
    `local_mask_snapshots`: after each step t in sample_times returns
    (x, y, d, black_offsets, visited_offsets), all offsets relative to the ant and
    rotated by `rotate_to_up`, with visited = every cell the ant has stood on
    (origin included). `run_fast(black_offsets)` continues the orbit exactly, and
    passing visited_offsets as `clean_open_timeline(..., visited=...)` keeps the
    pristine/non-pristine distinction of the original run."""
    half = size // 2
    grid = bytearray(size * size)
    black, seen = set(), {(0, 0)}
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
        black.add((x, y))
    want = set(sample_times)
    last = max(want) if want else 0
    out = {}

    def sample(t, x, y, d):
        out[t] = (x, y, d, rotate_to_up([(cx - x, cy - y) for (cx, cy) in black], d),
                  rotate_to_up([(cx - x, cy - y) for (cx, cy) in seen], d))

    x = y = d = 0
    if 0 in want:
        sample(0, x, y, d)
    for t in range(1, last + 1):
        i = (y + half) * size + (x + half)
        if grid[i]:
            d = (d - 1) & 3
            black.discard((x, y))
        else:
            d = (d + 1) & 3
            black.add((x, y))
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        if not (-half + 2 < x < half - 2 and -half + 2 < y < half - 2):
            raise RuntimeError("ant reached grid edge")
        seen.add((x, y))
        if t in want:
            sample(t, x, y, d)
    return out


def clean_open_timeline(initial_black, n_steps, every=100, extra_times=(), visited=(), box=16,
                        clean_frac=0.75, h=8, m0=10, cap=128, size=8192, track_match=False,
                        entry_cap=None, pos_times=()):
    """Pure-Python replay for analysis (not used by workers). Samples the ant's
    *clean-open* state every `every` steps (after step t, t = 0, every, ...) and at
    each step in extra_times (e.g. nucleation starts), for t <= n_steps.

    clean: the cleanest box-`box` diagonal quadrant ahead of the ant is at least
    `clean_frac` pristine (as in `clean_timeline` / experiments 035-037);
    corridor: only at clean samples, the longest of the four diagonal corridors of
    half-width h (definition and m0 skip as in `diagonal_corridors`, capped at
    `cap`); open: corridor >= cap. Non-clean samples get corridor -1.

    Pristine = never visited and white, where `visited` (offsets in the same frame
    as initial_black) marks cells already visited before this replay started, so a
    replay from a `state_snapshots` state measures what the original run would.

    track_match: also return match=[...], for each sample the longest run of
    consecutive steps with turn[t] == turn[t - 104] (as in `periodic_runs`; 104
    matched steps = the motion repeated for two periods) reached at any step in
    (previous sample, this sample]. Matches are counted from step 105 of this
    replay, so a run already going when a snapshot replay starts is undercounted.

    entry_cap: if set, at every *visit entry* (an open sample whose previous sample
    was not open) also measure each of the four corridors separately with the
    larger cap `entry_cap` (same h, m0), and return entries={t: (x, y, d,
    [corridor for quadrant in ((1, 1), (1, -1), (-1, 1), (-1, -1))])}, d the ant's
    heading index into DX/DY after step t, plus end=(x, y, d) after the last step.
    Only entries cost the long scan, so this adds little to the replay time.
    pos_times: return pos={t: (x, y, d)} after each step t in pos_times (no sample
    is taken there, so the sampling grid is unchanged).

    Returns dict(t=[...], best=[...], corridor=[...]) for the sorted sample times."""
    half = size // 2
    grid = bytearray(size * size)
    pristine = bytearray(b"\x01") * (size * size)
    for (x, y) in initial_black:
        i = (y + half) * size + (x + half)
        grid[i] = 1
        pristine[i] = 0
    for (x, y) in visited:
        pristine[(y + half) * size + (x + half)] = 0
    pristine[half * size + half] = 0
    want = set(range(0, n_steps + 1, every)) | {t for t in extra_times if 0 <= t <= n_steps}
    marks = sorted(want)
    need = int(clean_frac * box * box)
    lim = half - cap - box - 3
    quads = ((1, 1), (1, -1), (-1, 1), (-1, -1))
    T, B, C = [], [], []
    E, POS = {}, {}
    xtra = set(pos_times)
    if 0 in xtra:
        POS[0] = (0, 0, 0)
    if entry_cap:
        lim = half - max(cap, entry_cap) - box - 3

    def corridor(x, y, sx, sy, cap=cap):
        for s in range(2 * m0, 2 * cap + 1):
            for i in range(max(1, (s - h + 1) // 2), min(s - 1, (s + h) // 2) + 1):
                if not pristine[(y + sy * (s - i) + half) * size + (x + sx * i + half)]:
                    return s // 2
        return cap

    def sample(t, x, y, d=0):
        if not (-lim < x < lim and -lim < y < lim):
            raise RuntimeError("ant too close to grid edge")
        bv = -1
        for sx, sy in quads:
            a = x + half + 1 if sx > 0 else x + half - box
            p = 0
            for j in range(1, box + 1):
                r = (y + sy * j + half) * size + a
                p += pristine[r:r + box].count(1)
            bv = max(bv, p)
        T.append(t)
        B.append(bv)
        C.append(max(corridor(x, y, sx, sy) for sx, sy in quads) if bv >= need else -1)
        if entry_cap and C[-1] >= cap and (len(C) == 1 or C[-2] < cap):
            E[t] = (x, y, d, [corridor(x, y, sx, sy, entry_cap) for sx, sy in quads])

    x = y = d = 0
    P = HIGHWAY_PERIOD
    ring = bytearray(P)
    cur = mx = 0
    M = []
    if 0 in want:
        sample(0, x, y)
        M.append(0)
    last = marks[-1] if marks else 0
    for t in range(1, last + 1):
        i = (y + half) * size + (x + half)
        b = grid[i]
        d = (d - 1) & 3 if b else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        pristine[(y + half) * size + (x + half)] = 0
        if track_match:
            k = t % P
            if t > P and ring[k] == b:
                cur += 1
                if cur > mx:
                    mx = cur
            else:
                cur = 0
            ring[k] = b
        if t in xtra:
            POS[t] = (x, y, d)
        if t in want:
            sample(t, x, y, d)
            M.append(mx)
            mx = cur
    out = dict(t=T, best=B, corridor=C)
    if track_match:
        out["match"] = M
    if entry_cap:
        out["entries"] = E
        out["end"] = (x, y, d)
    if pos_times:
        out["pos"] = POS
    return out


_HIGHWAY_TURNS = None


def highway_turns():
    """The highway's 104-step turn word (1 = black cell / left turn), read from the
    empty-grid run well after its onset (~9977). Any rotation of it is the same
    highway at another phase; this one is the canonical phase 0 for `periodic_breaks`."""
    global _HIGHWAY_TURNS
    if _HIGHWAY_TURNS is None:
        size, half = 1024, 512
        grid = bytearray(size * size)
        x = y = d = 0
        turns = bytearray()
        for t in range(1, 12001):
            i = (y + half) * size + (x + half)
            b = grid[i]
            d = (d - 1) & 3 if b else (d + 1) & 3
            grid[i] ^= 1
            x += DX[d]
            y += DY[d]
            turns.append(b)
        _HIGHWAY_TURNS = bytes(turns[-HIGHWAY_PERIOD:])
    return _HIGHWAY_TURNS


def periodic_breaks(initial_black, n_steps, min_match=26, t0=0, last=None, snap_times=(), size=8192):
    """Pure-Python replay for analysis (not used by workers). Anatomy of broken
    104-periodic stretches: whenever a run of consecutive steps with
    turn[t] == turn[t - 104] (as in `periodic_runs`) that has reached >= min_match
    matched steps ends at step t (turn[t] != turn[t - 104]), record

      t, L (matched steps reached), colour b of the cell under the ant at t,
      age = t - (last time that cell was flipped), None if never flipped,
      age104 = the same age for the cell the ant stood on at t - 104, measured then,
      init = True if the break cell is an initially black cell never flipped,
      phase = position in the highway word (`highway_turns`) of the failed step if
      the 104 turns before t are a rotation of the highway word, else None.

    Times are absolute: the replay's first step is t0 + 1. `last` maps cell offsets
    (frame of initial_black) to their last flip time (<= t0), so a replay restarted
    from a snapshot of this function keeps the cells' ages. snap_times (absolute,
    in (t0, t0 + n_steps]) return, after those steps, (black_offsets, last_dict)
    relative to the ant and rotated by `rotate_to_up`, ready to pass back in.
    Matches count from step t0 + 105, so a run already going at t0 is undercounted.

    Returns dict(breaks=[(t, L, b, age, age104, init, phase), ...], snaps={t: ...},
    end_match=current run length at the end)."""
    P = HIGHWAY_PERIOD
    half = size // 2
    H = highway_turns()
    HH = H + H
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    lastd = {}
    if last:
        for (x, y), tt in last.items():
            lastd[(y + half) * size + (x + half)] = tt
    initblack = set((y + half) * size + (x + half) for (x, y) in initial_black) - set(lastd)
    ring = bytearray(P)
    ring_age = [None] * P
    want = set(snap_times)
    snaps = {}
    breaks = []
    cur = 0
    x = y = d = 0
    lim = half - 3
    for s in range(1, n_steps + 1):
        t = t0 + s
        i = (y + half) * size + (x + half)
        b = grid[i]
        lt = lastd.get(i)
        age = None if lt is None else t - lt
        k = t % P
        if s > P and ring[k] == b:
            cur += 1
        else:
            if cur >= min_match and s > P:
                word = bytes(ring[(k + j) % P] for j in range(P))  # turns t-104 .. t-1
                p = HH.find(word)
                breaks.append((t, cur, b, age, ring_age[k], i in initblack and lt is None,
                               None if p < 0 else p % P))
            cur = 0
        ring[k] = b
        ring_age[k] = age
        d = (d - 1) & 3 if b else (d + 1) & 3
        grid[i] ^= 1
        lastd[i] = t
        x += DX[d]
        y += DY[d]
        if not (-lim < x < lim and -lim < y < lim):
            raise RuntimeError("ant reached grid edge")
        if t in want:
            blk, lst = [], {}
            for j, tt in lastd.items():
                cx, cy = j % size - half - x, j // size - half - y
                lst[(cx, cy)] = tt
                if grid[j]:
                    blk.append((cx, cy))
            for j in initblack:
                if j not in lastd:
                    blk.append((j % size - half - x, j // size - half - y))
            keys = list(lst)
            rk = rotate_to_up(keys, d)
            snaps[t] = (rotate_to_up(blk, d), dict(zip(rk, (lst[q] for q in keys))))
    return dict(breaks=breaks, snaps=snaps, end_match=cur)


def first_visits(initial_black, targets, n_steps, size=4096):
    """Pure-Python replay for analysis (not used by workers). Ant starts at (0, 0)
    facing up, as in `run_fast`. Returns {cell: s} for each cell in `targets` that the
    ant stands on within n_steps, where s is the number of moves made when it first
    stands there (0 for the start cell). A one-cell flip at c changes the orbit first
    at that moment, so s is the flip's divergence time. Stops once all are found."""
    half = size // 2
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    want = {(tx + half, ty + half) for (tx, ty) in targets}
    out = {}
    x = y = half
    d = 0
    if (x, y) in want:
        out[(0, 0)] = 0
        want.discard((x, y))
    for s in range(1, n_steps + 1):
        if not want:
            break
        i = y * size + x
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
        if (x, y) in want:
            out[(x - half, y - half)] = s
            want.discard((x, y))
    return out


def highway_depth(turns, s, cap):
    """Analysis helper: the longest prefix of turns[s+1:] (up to cap) that matches the highway's
    turn word at *some* phase, and that phase. Chaos matches some phase for ~7 steps by chance;
    a launching highway matches to the cap."""
    H = highway_turns()
    P = HIGHWAY_PERIOD
    n = min(cap, len(turns) - s - 1)
    best, bphi = 0, None
    for phi in range(P):
        j = 0
        while j < n and turns[s + 1 + j] == H[(phi + j) % P]:
            j += 1
        if j > best:
            best, bphi = j, phi
            if j >= n:
                break
    return best, bphi


def fork_site_passes(initial_black, T, forks, sites, tail=20000, size=4096, probe=None, probe_every=0):
    """Pure-Python replay for analysis (not used by workers; added Entry 069).

    Replays the orbit of `initial_black` for T + tail steps and, at each fork (t_f, n_f) in
    `forks` (t_f increasing, t_f < T), copies the grid, flips the cell under the ant after step
    t_f (= 104's / 106's one-cell "generic" orbit) and runs that branch for n_f + tail more steps
    (n_f = the branch's own onset O). `sites` is a list of absolute ant states (x, y, d); a *pass*
    is a step after which the ant is exactly in one of them.

    Returns dict(main=[(t, site_index, depth, phase), ...], forks=[[...], ...]) with times
    absolute (steps since the start of the original orbit), depth / phase from `highway_depth`
    with cap = tail (depth == tail means a highway followed, as far as the data reach).

    With `probe` (added Entry 072) the replay also keeps `last`, an array of each cell's last flip time
    (absolute; 0 = never; a branch inherits the record's times), and calls probe(f, t, k, grid, last) at
    every pass (f = fork index, -1 = the record; t absolute; k = site index), and, if probe_every > 0, at
    every absolute t divisible by it with k = None. The probe must not modify grid or last."""
    half = size // 2
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    mark = bytearray(size * size)
    sidx = {}
    for k, (sx, sy, sd) in enumerate(sites):
        mark[(sy + half) * size + (sx + half)] = 1
        sidx[(sx, sy, sd)] = k

    last0 = array.array("i", bytes(4 * size * size)) if probe else None

    def go(grid, x, y, d, turns, k0, n, last=None, base=0, f=-1):
        """Advance n steps; turn of step k0 + k goes to turns[k0 + k]; returns hits (k0 + k, site)."""
        hits = []
        for k in range(k0 + 1, k0 + n + 1):
            i = (y + half) * size + (x + half)
            if grid[i]:
                d = (d - 1) & 3
                turns[k] = 1
            else:
                d = (d + 1) & 3
            grid[i] ^= 1
            if last is not None:
                last[i] = base + k
            x += DX[d]
            y += DY[d]
            if not (-half + 2 < x < half - 2 and -half + 2 < y < half - 2):
                raise RuntimeError("ant reached grid edge")
            if mark[(y + half) * size + (x + half)] and (x, y, d) in sidx:
                hits.append((k, sidx[(x, y, d)]))
                if last is not None:
                    probe(f, base + k, sidx[(x, y, d)], grid, last)
            if probe_every and last is not None and (base + k) % probe_every == 0:
                probe(f, base + k, None, grid, last)
        return x, y, d, hits

    x = y = d = 0
    t = 0
    mturns = bytearray(T + tail + 1)
    mhits, branches = [], []
    for fi, (tf, nf) in enumerate(forks):
        x, y, d, h = go(grid, x, y, d, mturns, t, tf - t, last0)
        mhits += h
        t = tf
        g = bytearray(grid)
        g[(y + half) * size + (x + half)] ^= 1
        bl = None
        if probe:
            bl = array.array("i", last0)
            bl[(y + half) * size + (x + half)] = t
        bt = bytearray(nf + tail + 1)
        bh = go(g, x, y, d, bt, 0, nf + tail, bl, t, fi)[3]
        del g
        branches.append([(t + k, j) + highway_depth(bt, k, tail) for k, j in bh])
    x, y, d, h = go(grid, x, y, d, mturns, t, T + tail - t, last0)
    mhits += h
    main = [(k, j) + highway_depth(mturns, k, tail) for k, j in mhits]
    return dict(main=main, forks=branches)


def replay_state(initial_black, t_end, flip_at=None, size=4096, trail=0):
    """Pure-Python replay for analysis (not used by workers; added Entry 070).

    Returns (grid, x, y, d) after t_end steps of the orbit of `initial_black` (grid is a
    size*size bytearray, cell (x, y) at index (y + size//2) * size + x + size//2). If `flip_at`
    is given (0 <= flip_at <= t_end), the cell under the ant after step flip_at is flipped:
    the one-cell "generic" orbit of experiments 104 / 106 / 108. With trail > 0 also returns the
    set of cells (x, y) the ant flipped in its last `trail` steps (its approach): (grid, x, y, d, cells)."""
    half = size // 2
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    x = y = d = 0
    recent = set()
    for t in range(1, t_end + 1):
        if flip_at is not None and t - 1 == flip_at:
            grid[(y + half) * size + (x + half)] ^= 1
        i = (y + half) * size + (x + half)
        if t > t_end - trail:
            recent.add((x, y))
        d = (d - 1) & 3 if grid[i] else (d + 1) & 3
        grid[i] ^= 1
        x += DX[d]
        y += DY[d]
    if flip_at is not None and flip_at == t_end:
        grid[(y + half) * size + (x + half)] ^= 1
    if trail:
        return grid, x, y, d, recent
    return grid, x, y, d


def highway_footprint(grid, x, y, d, n, size=4096):
    """Analysis helper (Entry 070): run n steps from state (x, y, d) on a *copy* of grid and return
    the footprint [(x, y, k, colour), ...]: every cell the ant reads, with k = the index of the
    step that first reads it (0 = the cell under the ant) and the colour it has then. As long as a
    later orbit in state (x, y, d) finds every footprint cell with k < m in its listed colour, it
    retraces these m steps exactly; its first mismatching cell (smallest k) ends the match at depth k.
    (Cells are only changed by the ant, and a cell's first read precedes any change by this path.)"""
    half = size // 2
    g = bytearray(grid)
    seen = {}
    for k in range(n):
        i = (y + half) * size + (x + half)
        if i not in seen:
            seen[i] = (x, y, k, g[i])
        d = (d - 1) & 3 if g[i] else (d + 1) & 3
        g[i] ^= 1
        x += DX[d]
        y += DY[d]
    return list(seen.values())


def fork_site_gates(initial_black, T, forks, sites, footprints, tail=20000, size=4096, sample_every=500, exclude=None, history=0):
    """Pure-Python replay for analysis (not used by workers; added Entry 070).

    Same orbits as `fork_site_passes` (the record's orbit for T + tail steps; branch f flips the cell
    under the ant after step t_f and runs n_f + tail steps). For each site j (state sites[j]) with
    footprint footprints[j] (from `highway_footprint`, the reference launch), tracks which footprint
    cells currently differ from the reference colour ("mismatches"). The site is *open* when there
    are none: a pass through its state then retraces the reference launch for the whole footprint.
    `exclude[j]` (optional, a set of k) removes cells from the *static* footprint: the cells the
    reference's own approach wrote just before it launched. Openness, windows and samples refer to
    the static footprint (all cells if exclude is None); `depth` and n_mis to the full one.

    Per orbit (main and each branch) returns dict with
      passes:  [(t, j, depth, n_mis, n_static_mis, sgate_k, sgate_age), ...] where depth = smallest
               mismatched k (number of footprint steps if none), n_static_mis counts static
               mismatches, sgate_k is the smallest statically mismatched k and sgate_age = t - last
               flip time of that cell (None if not flipped since the orbit's start / t = 0);
      windows: [(j, t_open, t_end, how, k), ...]: maximal open intervals; how = 'launch' (a pass
               while open; tracking of j stops in that orbit), 'close' (a flip of footprint cell k),
               or 'end' (orbit's horizon); t_open of a window already open at the orbit's start is its
               start time;
      samples: every `sample_every` steps (absolute t multiple), [(t, [n_mis_j for j]), ...].
    With history = N > 0 (added Entry 071) every pass tuple gets an 8th element: the ant's last N turns
    before the pass as a string of '0' (white: right) / '1' (black: left), oldest first (fewer if the
    orbit, counting the record's steps before a fork, is shorter). Together with the pass state this
    fixes the ant's last N moves exactly (see `approach_path`).
    Branch times are absolute. Sites may repeat a state with different footprints (a highway can be
    entered at several phases of its first period from the same state); each is tracked separately."""
    half = size // 2
    grid = bytearray(size * size)
    for (x, y) in initial_black:
        grid[(y + half) * size + (x + half)] = 1
    smark = bytearray(size * size)
    sidx = {}                      # several sites may share a state (one per launch phase)
    for j, (sx, sy, sd) in enumerate(sites):
        smark[(sy + half) * size + (sx + half)] = 1
        sidx.setdefault((sx, sy, sd), []).append(j)
    fmark = bytearray(size * size)
    fmap = {}
    nsteps = []
    for j, fp in enumerate(footprints):
        nsteps.append(max(k for _, _, k, _ in fp) + 1 if fp else 0)
        ex = exclude[j] if exclude else ()
        for (fx, fy, k, c) in fp:
            i = (fy + half) * size + (fx + half)
            fmark[i] = 1
            fmap.setdefault(i, []).append((j, k, c, k not in ex))
    NS = len(sites)

    kcell = {}
    for i, lst in fmap.items():
        for (j, k, c, s) in lst:
            kcell[(j, k)] = i

    def init_state(g, t0):
        mis = [set() for _ in range(NS)]
        smis = [set() for _ in range(NS)]
        for i, lst in fmap.items():
            for (j, k, c, s) in lst:
                if g[i] != c:
                    mis[j].add(k)
                    if s:
                        smis[j].add(k)
        opened = [t0 if not smis[j] else None for j in range(NS)]
        return dict(mis=mis, smis=smis, last={}, opened=opened, done=[False] * NS,
                    passes=[], windows=[], samples=[], hist=bytearray())

    def go(g, x, y, d, st, t0, n):
        mis, smis, last, opened, done = st["mis"], st["smis"], st["last"], st["opened"], st["done"]
        hist = st["hist"]
        for t in range(t0 + 1, t0 + n + 1):
            i = (y + half) * size + (x + half)
            if history:
                if len(hist) > 4 * history + 4096:      # keep only the tail we can need
                    del hist[:len(hist) - history]
                hist.append(g[i])
            d = (d - 1) & 3 if g[i] else (d + 1) & 3
            g[i] ^= 1
            if fmark[i]:
                last[i] = t
                v = g[i]
                for (j, k, c, s) in fmap[i]:
                    if done[j]:
                        continue
                    if v == c:
                        mis[j].discard(k)
                        if s:
                            smis[j].discard(k)
                            if not smis[j]:
                                opened[j] = t
                    else:
                        mis[j].add(k)
                        if s:
                            if not smis[j]:
                                st["windows"].append((j, opened[j], t, "close", k))
                                opened[j] = None
                            smis[j].add(k)
            x += DX[d]
            y += DY[d]
            if not (-half + 2 < x < half - 2 and -half + 2 < y < half - 2):
                raise RuntimeError("ant reached grid edge")
            if smark[(y + half) * size + (x + half)] and (x, y, d) in sidx:
                for j in sidx[(x, y, d)]:
                  if not done[j]:
                      depth = min(mis[j]) if mis[j] else nsteps[j]
                      hx = (("".join("1" if c else "0" for c in hist[-history:]),) if history else ())
                      if smis[j]:
                          gk = min(smis[j])
                          gi = kcell[(j, gk)]
                          st["passes"].append((t, j, depth, len(mis[j]), len(smis[j]), gk,
                                               (t - last[gi]) if gi in last else None) + hx)
                      else:
                          st["passes"].append((t, j, depth, len(mis[j]), 0, None, None) + hx)
                          if not mis[j]:
                              st["windows"].append((j, opened[j], t, "launch", None))
                              opened[j] = None
                              done[j] = True
            if t % sample_every == 0:
                st["samples"].append((t, [len(m) if not done[j] else -1 for j, m in enumerate(smis)]))
        return x, y, d

    def finish(st, t):
        for j in range(NS):
            if st["opened"][j] is not None and not st["done"][j]:
                st["windows"].append((j, st["opened"][j], t, "end", None))
        return dict(passes=st["passes"], windows=st["windows"], samples=st["samples"])

    x = y = d = 0
    t = 0
    mst = init_state(grid, 0)
    branches = []
    for (tf, nf) in forks:
        x, y, d = go(grid, x, y, d, mst, t, tf - t)
        t = tf
        g = bytearray(grid)
        g[(y + half) * size + (x + half)] ^= 1
        bst = init_state(g, t)
        if history:
            bst["hist"] += mst["hist"][-history:]
        go(g, x, y, d, bst, t, nf + tail)
        del g
        branches.append(finish(bst, t + nf + tail))
    x, y, d = go(grid, x, y, d, mst, t, T + tail - t)
    return dict(main=finish(mst, T + tail), forks=branches)


def approach_path(x, y, d, turns):
    """Analysis helper (Entry 071): the cells the ant stood on during its last len(turns) moves,
    oldest first, given its state (x, y, d) *after* them and the turn string from
    `fork_site_gates(..., history=N)` ('1' = the cell was black, the ant turned left). The last
    element is the cell it left on the final move (just behind the ant)."""
    cells = []
    for c in reversed(turns):
        x -= DX[d]
        y -= DY[d]
        cells.append((x, y))
        d = (d + 1) & 3 if c == "1" else (d - 1) & 3
    return cells[::-1]


class Tracer:
    """Fast analysis stepper (Entry 073; needs numpy, workers never use it): the same dynamics as
    `run`, ~100M steps/s, keeping the grid and each cell's last flip time between calls.

    step(n) returns (turns, prev): per step the colour read (1 = black, left turn) and the absolute
    time at which that cell was last flipped (0 = never). fork() copies the whole state; flip_here()
    flips the cell under the ant (104's one-cell "generic" orbits) and marks it flipped now.
    `states(start, turns)` gives the ant's packed state before each step and after the last."""
    _lib = None

    def __init__(self, initial_black=(), size=2048):
        import numpy as np
        self.np, self.size, self.t = np, size, 0
        self.grid = np.zeros(size * size, np.uint8)
        self.last = np.zeros(size * size, np.int32)
        self.st = np.array([size // 2, size // 2, 0], np.int32)
        for (x, y) in initial_black:
            self.grid[(y + size // 2) * size + x + size // 2] = 1
        if Tracer._lib is None:
            here = pathlib.Path(__file__).resolve().parent
            so, src = here / "_trace.so", here / "trace.c"
            if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
                subprocess.check_call(["gcc", "-O2", "-shared", "-fPIC", "-o", str(so), str(src)])
            lib = ctypes.CDLL(str(so))
            lib.trace.restype = ctypes.c_long
            lib.trace.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p,
                                  ctypes.c_long, ctypes.c_long, ctypes.c_void_p, ctypes.c_void_p]
            Tracer._lib = lib

    def step(self, n):
        np = self.np
        turns, prev = np.empty(n, np.uint8), np.empty(n, np.int32)
        k = Tracer._lib.trace(self.grid.ctypes.data, self.last.ctypes.data, self.size, self.st.ctypes.data,
                              self.t, n, turns.ctypes.data, prev.ctypes.data)
        self.t += k
        if k < n:
            raise RuntimeError("ant reached grid edge")
        return turns, prev

    def fork(self):
        o = object.__new__(Tracer)
        o.np, o.size, o.t = self.np, self.size, self.t
        o.grid, o.last, o.st = self.grid.copy(), self.last.copy(), self.st.copy()
        return o

    def flip_here(self):
        i = int(self.st[1]) * self.size + int(self.st[0])
        self.grid[i] ^= 1
        self.last[i] = self.t

    def states(self, start, turns):
        """Packed states ((y * size + x) * 4 + d, array coordinates), len(turns) + 1 of them."""
        np = self.np
        d = np.empty(len(turns) + 1, np.int32)
        d[0] = start[2]
        d[1:] = start[2] + np.cumsum(np.where(turns, -1, 1), dtype=np.int32)
        d &= 3
        p = np.empty(len(turns) + 1, np.int32)
        p[0] = start[1] * self.size + start[0]
        p[1:] = np.array([-self.size, 1, self.size, -1], np.int32)[d[1:]]
        return np.cumsum(p, dtype=np.int32) * 4 + d

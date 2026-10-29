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

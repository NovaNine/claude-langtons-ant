/*
 * busyant.c - Langton's ant with a highway test that is safe for sparse starts.
 *
 * Conventions match the busy-ant table (nasqret.github.io/langton/#busy):
 *   - x grows east, y grows NORTH; the ant starts at (0,0) facing north.
 *   - Move t (t = 0, 1, ...) reads the ant's square: white -> turn right,
 *     black -> turn left; flip the square; step forward.
 *   - T is the least t from which the turns repeat every 104 moves.
 *
 * Why a new simulator: ant/fastant.c declares the highway as soon as the
 * motion is 104-periodic for a while. With squares placed far out, a young
 * highway can later run into one of them, so that test is not safe here.
 *
 * The test used here: the turns have repeated every 104 moves since move T
 * (for at least four periods), the ant moved by (+-2, +-2) in the last period,
 * and the ant's position projected on the highway's direction is more than
 * MARGIN beyond (a) every initial black square and (b) every square visited
 * before move T (rounded up to a period boundary, which is conservative).
 * After that the ant only reads squares the highway itself wrote.
 * This is the criterion Bartosz Naskrecki describes for tools/busy.cpp.
 *
 * Returns T (>= 0), -1 if not decided within max_steps (possibly a spiral or
 * just slow), -2 if the ant reached the grid edge.
 */
#include <stdlib.h>
#include <string.h>

#define PERIOD 104
#define PERIODS 3
#define MARGIN 12

long busy_run(const int *xs, const int *ys, int n, long max_steps, int size,
              long *steps_out)
{
    static const int DX[4] = {0, 1, 0, -1}, DY[4] = {1, 0, -1, 0};
    long half = size / 2;
    long nper = max_steps / PERIOD + 2;
    unsigned char *grid = calloc((size_t)size * size, 1);
    unsigned char *turn = malloc(max_steps > 0 ? max_steps : 1);
    long *pm = malloc(sizeof(long) * 4 * nper);   /* pm[4*b+k]: max of projection k over moves < b*PERIOD */
    long px[PERIOD + 1], py[PERIOD + 1];          /* ant position at the last period boundaries */
    long run[4], bmax[4];
    long result = -1, t, lastbad = -1;            /* turns repeat from lastbad+1 on */
    long x = 0, y = 0;
    int d = 0;

    if (!grid || !turn || !pm) { free(grid); free(turn); free(pm); *steps_out = 0; return -3; }
    for (int k = 0; k < 4; k++) { run[k] = -(1L << 60); bmax[k] = -(1L << 60); }
    for (int i = 0; i < n; i++) {
        long gx = xs[i] + half, gy = ys[i] + half;
        if (gx < 1 || gy < 1 || gx >= size - 1 || gy >= size - 1) continue;
        grid[gy * size + gx] = 1;
        long p[4] = {xs[i] + ys[i], xs[i] - ys[i], -xs[i] + ys[i], -xs[i] - ys[i]};
        for (int k = 0; k < 4; k++) if (p[k] > bmax[k]) bmax[k] = p[k];
    }
    px[0] = 0; py[0] = 0;

    for (t = 0; t < max_steps; t++) {
        if (t % PERIOD == 0) {                    /* record prefix maxima at boundary b */
            long b = t / PERIOD;
            for (int k = 0; k < 4; k++) pm[4 * b + k] = run[k];
        }
        /* move t reads (x, y): count it as visited */
        long p[4] = {x + y, x - y, -x + y, -x - y};
        for (int k = 0; k < 4; k++) if (p[k] > run[k]) run[k] = p[k];

        size_t i = (size_t)(y + half) * size + (x + half);
        int black = grid[i];
        turn[t] = (unsigned char)black;
        if (t >= PERIOD && turn[t] != turn[t - PERIOD]) lastbad = t - PERIOD;
        d = black ? (d + 3) & 3 : (d + 1) & 3;
        grid[i] ^= 1;
        x += DX[d]; y += DY[d];
        if (x + half < 1 || y + half < 1 || x + half >= size - 1 || y + half >= size - 1) {
            result = -2; t++; break;
        }

        long m = t + 1;                           /* moves made */
        if (m % PERIOD) continue;
        long b = m / PERIOD;
        long dxp = x - px[(b - 1) % (PERIOD + 1)], dyp = y - py[(b - 1) % (PERIOD + 1)];
        px[b % (PERIOD + 1)] = x; py[b % (PERIOD + 1)] = y;
        long T = lastbad + 1;
        if (m - T < PERIODS * PERIOD + PERIOD) continue;   /* need a few periodic periods */
        if ((dxp != 2 && dxp != -2) || (dyp != 2 && dyp != -2)) continue;
        int k = (dxp > 0 ? 0 : 2) + (dyp > 0 ? 0 : 1);
        long proj = (dxp > 0 ? x : -x) + (dyp > 0 ? y : -y);
        long bT = T / PERIOD;                     /* boundary at or before T */
        long old = pm[4 * bT + k];                /* all squares visited before boundary bT */
        /* squares visited between boundary bT and T: at most one period, scan exactly */
        /* (conservative alternative: use the next boundary) */
        long bT2 = (T + PERIOD - 1) / PERIOD;
        if (bT2 <= b) old = pm[4 * bT2 + k] > old ? pm[4 * bT2 + k] : old;
        if (proj > old + MARGIN && proj > bmax[k] + MARGIN) { result = T; t++; break; }
    }
    *steps_out = t;
    free(grid); free(turn); free(pm);
    return result;
}

/*
 * busy_cell_at: run the same start for t moves and report the square that
 * move t reads, and whether that square is fresh (never read before move t).
 * Adding a black square on a fresh square leaves moves 0..t-1 unchanged.
 * Returns 0, or -2 if the ant reached the grid edge first, -3 on no memory.
 */
int busy_cell_at(const int *xs, const int *ys, int n, long t, int size,
                 long *cx, long *cy, int *fresh)
{
    static const int DX[4] = {0, 1, 0, -1}, DY[4] = {1, 0, -1, 0};
    long half = size / 2;
    unsigned char *grid = calloc((size_t)size * size, 1);   /* bit0 colour, bit1 visited */
    long x = 0, y = 0;
    int d = 0;
    if (!grid) return -3;
    for (int i = 0; i < n; i++) {
        long gx = xs[i] + half, gy = ys[i] + half;
        if (gx < 1 || gy < 1 || gx >= size - 1 || gy >= size - 1) continue;
        grid[gy * size + gx] = 1;
    }
    for (long s = 0; s < t; s++) {
        size_t i = (size_t)(y + half) * size + (x + half);
        int black = grid[i] & 1;
        d = black ? (d + 3) & 3 : (d + 1) & 3;
        grid[i] = (unsigned char)((grid[i] ^ 1) | 2);
        x += DX[d]; y += DY[d];
        if (x + half < 1 || y + half < 1 || x + half >= size - 1 || y + half >= size - 1) {
            free(grid); return -2;
        }
    }
    *cx = x; *cy = y;
    *fresh = !(grid[(size_t)(y + half) * size + (x + half)] & 2);
    free(grid);
    return 0;
}

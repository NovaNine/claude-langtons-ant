/* Analysis-only stepper (Entry 073; workers never call it). Advances the ant n steps on a caller-owned
 * grid and records, per step, the colour read and when that cell was last flipped.
 * st = {x, y, d} (array coordinates); last[] holds each cell's last flip time (absolute step count,
 * 0 = never); t0 = steps already done. Returns steps made (< n only if the ant came within 2 cells of the
 * edge). Build: gcc -O2 -shared -fPIC -o ant/_trace.so ant/trace.c */
static const int DX[4] = {0, 1, 0, -1};
static const int DY[4] = {-1, 0, 1, 0};

long trace(unsigned char *grid, int *last, int size, int *st, long t0, long n,
           unsigned char *turns, int *prev)
{
    int x = st[0], y = st[1], d = st[2];
    long k;
    for (k = 0; k < n; k++) {
        if (x < 2 || y < 2 || x >= size - 2 || y >= size - 2) break;
        long i = (long)y * size + x;
        turns[k] = grid[i];
        prev[k] = last[i];
        d = (grid[i] ? d + 3 : d + 1) & 3;
        grid[i] ^= 1;
        last[i] = (int)(t0 + k + 1);
        x += DX[d]; y += DY[d];
    }
    st[0] = x; st[1] = y; st[2] = d;
    return k;
}

/* C port of ant.sim.run, same semantics (highway detection included).
 * Build: gcc -O2 -shared -fPIC -o ant/_fastant.so ant/fastant.c
 * Returns highway onset (>=0), -1 if unresolved at max_steps, -2 if the ant
 * left the grid. *steps_out receives the number of steps simulated. */
#include <stdlib.h>
#include <string.h>

#define P 104
#define CHECK_EVERY 2000
#define WINDOW (P * 20)

static const int DX[4] = {0, 1, 0, -1};
static const int DY[4] = {-1, 0, 1, 0};

long run_ant(const int *xs, const int *ys, int n, long max_steps, int size,
             long *steps_out)
{
    unsigned char *grid = calloc((size_t)size * size, 1);
    unsigned char *hist = malloc(max_steps + 1);
    int half = size / 2, x = half, y = half, d = 0;
    long result = -1, t;
    for (int i = 0; i < n; i++)
        grid[(size_t)(ys[i] + half) * size + (xs[i] + half)] = 1;
    for (t = 0; t < max_steps; t++) {
        unsigned char *c = &grid[(size_t)y * size + x];
        d = (*c ? d + 3 : d + 1) & 3;
        *c ^= 1;
        x += DX[d]; y += DY[d];
        hist[t] = (unsigned char)d;
        if (x < 0 || x >= size || y < 0 || y >= size) { result = -2; t++; break; }
        if (t % CHECK_EVERY == 0 && t > WINDOW) {
            long len = t + 1, k, ok = 1;
            for (k = len - WINDOW; k < len - P; k++)
                if (hist[k] != hist[k + P]) { ok = 0; break; }
            if (ok) {
                long i = len - 1 - P;
                while (i >= 0 && hist[i] == hist[i + P]) i--;
                result = i + 1; t++; break;
            }
        }
    }
    *steps_out = t;
    free(grid); free(hist);
    return result;
}

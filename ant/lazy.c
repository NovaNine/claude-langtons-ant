/*
 * lazy.c - searches in which the colour of a window cell is decided only when the ant first reads it.
 *
 * Family: every start in which the ant and all black cells fit in a K x K window. The ant leaves the window at some point, and until then it
 * only turns one start of the family into another. So it is enough to start from the FIRST EXIT: ant just above column c (0 <= c < K) of the window,
 * facing north, every window cell undecided, everything else white (reduction from O. Boersma's box5/README.md). Times below count from that exit.
 *
 * Coordinates: y north, window [0, K) x [0, K), ant at (c, K). Move t reads the ant's cell: white -> right, black -> left; flip; step.
 * T is the least t from which the turns repeat every 104 moves (as in busyant.c). A walk is declared a highway once the turns have repeated for
 * >= 4 periods, the last period moved the ant by (+-2, +-2), and the ant is well beyond (MARGIN) the window and every cell visited before the repetition began.
 *
 * lazy_tree: depth-first walk over ALL colourings (exact, small K).   lazy_beam: beam search over partly decided starts, several selection rules.
 */
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define PERIOD 104
#define RING 64            /* prefix maxima are kept for this many period boundaries */
#define EVERY 8            /* visited extent is sampled every EVERY moves (slack is added) */
#define MARGIN 24
#define UNDEC 2            /* grid bit: window cell not yet decided */

typedef struct {
    int64_t t, tread;      /* moves made; move at which the last undecided cell was read */
    int x, y, d, match;    /* match = how many last moves repeated the move 104 before */
    int u, gen;            /* undecided cells left; number of detours >= D so far */
    int run[4], bb[4];     /* sampled maxima of the 4 diagonal projections; bounding box (x0,x1,y0,y1) */
    int ring[RING][4];     /* run[] at the last period boundaries */
    int px, py;            /* position at the last boundary */
    int dx, dy;            /* displacement over the last full period */
    unsigned char turn[PERIOD];
} walk;

typedef struct {
    int size, half, K;
    unsigned char *grid;   /* bit0 colour, bit1 undecided */
    uint32_t *log; int64_t nlog, caplog;
    int64_t steps, max_t;
    uint64_t rng;
} sim;

static uint64_t rnd(sim *s)
{
    uint64_t z = (s->rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline size_t at(const sim *s, int x, int y) { return (size_t)(y + s->half) * s->size + (x + s->half); }

static void extent(walk *w)
{
    int x = w->x, y = w->y, p[4] = {x + y, x - y, -x + y, -x - y};
    for (int k = 0; k < 4; k++) if (p[k] > w->run[k]) w->run[k] = p[k];
    if (x < w->bb[0]) w->bb[0] = x;
    if (x > w->bb[1]) w->bb[1] = x;
    if (y < w->bb[2]) w->bb[2] = y;
    if (y > w->bb[3]) w->bb[3] = y;
}

/* Walk until: 0 = the ant stands on an undecided cell (not yet read); 1 = highway, *T set; 2 = grid edge; 3 = time limit. Flipped cells are logged. */
static int go(sim *s, walk *w, int64_t *T)
{
    static const int DX[4] = {0, 1, 0, -1}, DY[4] = {1, 0, -1, 0};
    const int lim = s->half - 4;
    unsigned char *grid = s->grid;
    int64_t t0 = w->t;
    int r;
    const ptrdiff_t step[4] = {s->size, 1, -(ptrdiff_t)s->size, -1};
    for (;;) {
        int ph = (int)(w->t % PERIOD), k8 = ph % EVERY;
        if (k8 == 0) {
            extent(w);
            if (abs(w->x) > lim - EVERY || abs(w->y) > lim - EVERY) { r = 2; break; }
            if (s->nlog + EVERY > s->caplog) { s->caplog *= 2; s->log = realloc(s->log, sizeof(uint32_t) * s->caplog); }
        }
        if (ph == 0 && !(grid[at(s, w->x, w->y)] & UNDEC)) {
            int64_t b = w->t / PERIOD;
            memcpy(w->ring[b % RING], w->run, sizeof w->run);
            w->dx = w->x - w->px; w->dy = w->y - w->py; w->px = w->x; w->py = w->y;
            if (w->match >= 4 * PERIOD && abs(w->dx) == 2 && abs(w->dy) == 2) {
                int k = (w->dx > 0 ? 0 : 2) + (w->dy > 0 ? 0 : 1);
                int64_t onset = w->t - w->match - PERIOD, bo = (onset + PERIOD - 1) / PERIOD;
                if (bo < b - RING + 1) bo = b - RING + 1;
                int a = (w->dx > 0 ? w->x : -w->x) + (w->dy > 0 ? w->y : -w->y);
                int corner = (w->dx > 0 ? s->K : 0) + (w->dy > 0 ? s->K : 0);
                if (a > w->ring[bo % RING][k] + MARGIN && a > corner + MARGIN) { *T = onset; r = 1; break; }
            }
            if (w->t >= s->max_t) { r = 3; break; }
        }
        /* up to the next multiple of EVERY moves, or an undecided cell */
        int n = EVERY - k8, j = 0, d = w->d, x = w->x, y = w->y, match = w->match;
        size_t i = at(s, x, y);
        uint32_t *log = s->log + s->nlog;
        unsigned char *turn = w->turn + ph;
        for (; j < n; j++) {
            unsigned char c = grid[i];
            if (c & UNDEC) break;
            match = turn[j] == c ? match + 1 : 0;
            turn[j] = c;
            d = (d + 1 + 2 * c) & 3;           /* white: right, black: left */
            grid[i] = c ^ 1;
            log[j] = (uint32_t)i;
            i += step[d]; x += DX[d]; y += DY[d];
        }
        w->d = d; w->x = x; w->y = y; w->match = match; w->t += j; s->nlog += j;
        if (j < n) { r = 0; break; }
    }
    s->steps += w->t - t0;
    return r;
}

static void undo(sim *s, int64_t mark) { while (s->nlog > mark) s->grid[s->log[--s->nlog]] ^= 1; }

static int sim_init(sim *s, int K, int size, int64_t max_t, uint64_t seed)
{
    memset(s, 0, sizeof *s);
    s->size = size; s->half = size / 2; s->K = K; s->max_t = max_t; s->rng = seed;
    s->caplog = 1 << 20;
    s->grid = calloc((size_t)size * size, 1); s->log = malloc(sizeof(uint32_t) * s->caplog);
    return s->grid && s->log ? 0 : -3;
}

static void root(walk *w, int K, int c)
{
    memset(w, 0, sizeof *w);
    memset(w->turn, 2, sizeof w->turn);    /* nothing to match in the first period */
    w->x = w->px = c; w->y = w->py = K; w->u = K * K;
    for (int k = 0; k < 4; k++) w->run[k] = -(1 << 29);
    w->bb[0] = 0; w->bb[1] = K - 1; w->bb[2] = 0; w->bb[3] = K - 1;
    extent(w);
}

/* ---------- full walk with given colours: times of first readings ---------- */
/* col[y*K+x] in {0,1}. tread[n] = move that reads the n-th new cell; cell[n] its index. Returns T; *nread = cells read. */
int64_t lazy_path(int K, int c, const unsigned char *col, int size, int64_t max_t, int64_t *tread, int *cell, int *nread)
{
    sim s; walk w; int64_t T = -1; int r, n = 0;
    if (sim_init(&s, K, size, max_t, 1)) return -3;
    for (int y = 0; y < K; y++) memset(s.grid + at(&s, 0, y), UNDEC, K);
    root(&w, K, c);
    while ((r = go(&s, &w, &T)) == 0) {
        tread[n] = w.t; cell[n++] = w.y * K + w.x;
        s.grid[at(&s, w.x, w.y)] = col[w.y * K + w.x]; s.nlog = 0;
    }
    *nread = n;
    free(s.grid); free(s.log);
    return r == 1 ? T : -1 - r;
}

/* ---------- exhaustive tree ---------- */
typedef struct {
    sim s;
    int nrec, nfull, nmax;             /* record rows (n, t, own delay, subtree mean, subtree best) at depths <= nrec; sample children beyond nfull; stop at depth nmax */
    const int64_t *ct, *cown; const double *cmean;   /* the champion's t, own delay and subtree mean per depth (or NULL) */
    double *total, *gt_t, *eq_t, *gt_own, *eq_own, *gt_mean, *eq_mean;
    float *rows; int64_t nrows, caprows;
    double leaves; int64_t best, bad;
    const unsigned char *pre; int npre;  /* colours forced for the first npre readings */
} tree;
typedef struct { int64_t V, own; double mean; } val;

static val descend(tree *q, walk *w, int n, double wt)
{
    int64_t T = -1, mark = q->s.nlog;
    int r = go(&q->s, w, &T);
    val v = {-1, -1, 0};
    if (r) {
        if (r != 1) { q->bad++; T = w->t; }
        q->leaves += wt; if (T > q->best) q->best = T;
        v.V = v.own = T; v.mean = (double)T;
        undo(&q->s, mark); return v;
    }
    int64_t t = w->t;
    int count = n >= q->npre;
    if (count) {
        q->total[n] += wt;
        if (q->ct) { if (t > q->ct[n]) q->gt_t[n] += wt; else if (t == q->ct[n]) q->eq_t[n] += wt; }
    }
    if (n >= q->nmax) { undo(&q->s, mark); return v; }
    size_t i = at(&q->s, w->x, w->y);
    val a[2];
    for (int c = 0; c < 2; c++) {
        double wc = wt;
        a[c].V = a[c].own = -1; a[c].mean = 0;
        if (n < q->npre) { if (q->pre[n] != c) { a[c].V = -2; continue; } }
        else if (n >= q->nfull) { if (rnd(&q->s) & 1) continue; wc *= 2; }
        walk k = *w;
        k.u--; k.tread = t;
        q->s.grid[i] = (unsigned char)c;
        a[c] = descend(q, &k, n + 1, wc);
        q->s.grid[i] = UNDEC;
    }
    if (n < q->npre) { undo(&q->s, mark); return a[0].V == -2 ? a[1] : a[0]; }
    v.V = a[0].V > a[1].V ? a[0].V : a[1].V; v.own = a[0].own; v.mean = (a[0].mean + a[1].mean) / 2;
    if (q->nmax > 10000) {             /* complete tree: values are exact */
        if (q->cown) { if (v.own > q->cown[n]) q->gt_own[n] += wt; else if (v.own == q->cown[n]) q->eq_own[n] += wt; }
        if (q->cmean) { if (v.mean > q->cmean[n] * (1 + 1e-12)) q->gt_mean[n] += wt; else if (v.mean >= q->cmean[n] * (1 - 1e-12)) q->eq_mean[n] += wt; }
        if (n <= q->nrec && q->nrows < q->caprows) {
            float *o = q->rows + 5 * q->nrows++;
            o[0] = (float)n; o[1] = (float)t; o[2] = (float)v.own; o[3] = (float)v.mean; o[4] = (float)v.V;
        }
    }
    undo(&q->s, mark);
    return v;
}

/* One subtree: column c, first npre colours forced. stats = 7 arrays of K*K+1 doubles. out = {best, bad, leaves, steps, nrows, root V, root own}; out_mean = subtree mean. */
int lazy_tree(int K, int c, const unsigned char *pre, int npre, int nrec, int nfull, int nmax, uint64_t seed, int size, int64_t max_t,
              const int64_t *ct, const int64_t *cown, const double *cmean, double *stats, float *rows, int64_t caprows, double *out)
{
    tree q; walk w; int m = K * K + 1;
    memset(&q, 0, sizeof q);
    if (sim_init(&q.s, K, size, max_t, seed)) return -3;
    for (int y = 0; y < K; y++) memset(q.s.grid + at(&q.s, 0, y), UNDEC, K);
    q.nrec = nrec; q.nfull = nfull; q.nmax = nmax; q.ct = ct; q.cown = cown; q.cmean = cmean; q.pre = pre; q.npre = npre;
    q.total = stats; q.gt_t = stats + m; q.eq_t = stats + 2 * m; q.gt_own = stats + 3 * m; q.eq_own = stats + 4 * m; q.gt_mean = stats + 5 * m; q.eq_mean = stats + 6 * m;
    q.rows = rows; q.caprows = caprows; q.best = -1;
    root(&w, K, c);
    val v = descend(&q, &w, 0, 1.0);
    out[0] = q.best; out[1] = q.bad; out[2] = q.leaves; out[3] = q.s.steps; out[4] = q.nrows; out[5] = v.V; out[6] = v.own; out[7] = v.mean;
    free(q.s.grid); free(q.s.log);
    return 0;
}

/* ---------- beam search ---------- */
typedef struct {
    walk w; uint64_t hash;
    unsigned char *init;   /* K*K: 0/1 decided colour, UNDEC otherwise */
    unsigned char *bits;   /* colours of the bounding box, packed, every row starting on a new byte */
    int x0, x1, y0, y1;
} cand;
typedef struct { double key; uint64_t sig; cand *c; } slot;    /* small, so that heaps and the search for duplicates stay cheap at large widths */
typedef struct { slot *h; int n; } bucket;

static void cand_free(cand *c) { free(c->init); free(c->bits); free(c); }

static void sift_down(slot *h, int n, int i)
{
    for (;;) {
        int l = 2 * i + 1, m = i;
        if (l < n && h[l].key < h[m].key) m = l;
        if (l + 1 < n && h[l + 1].key < h[m].key) m = l + 1;
        if (m == i) return;
        slot t = h[i]; h[i] = h[m]; h[m] = t; i = m;
    }
}
static void sift_up(slot *h, int i)
{
    while (i && h[i].key < h[(i - 1) / 2].key) { int p = (i - 1) / 2; slot t = h[i]; h[i] = h[p]; h[p] = t; i = p; }
}

/* 8 colours (the low bits of 8 grid bytes) <-> 1 byte, first cell in the lowest bit; little-endian machines only */
#define LOW8 0x0101010101010101ULL
static inline unsigned char pack8(const unsigned char *g) { uint64_t v; memcpy(&v, g, 8); return (unsigned char)(((v & LOW8) * 0x0102040810204080ULL) >> 56); }
static inline void unpack8(unsigned char b, unsigned char *g) { uint64_t v = (((uint64_t)b * LOW8) & 0x8040201008040201ULL) + 0x7F7F7F7F7F7F7F7FULL; v = (v >> 7) & LOW8; memcpy(g, &v, 8); }

static void offer(sim *s, bucket *b, int width, double key, const walk *w, const unsigned char *init, uint64_t hash)
{
    if (b->n == width && key <= b->h[0].key) return;
    uint64_t sig = hash ^ ((uint64_t)w->t * 0x9E3779B97F4A7C15ULL);
    for (int i = 0; i < b->n; i++) if (b->h[i].sig == sig && b->h[i].c->w.t == w->t && b->h[i].c->hash == hash) return;   /* same partly decided start */
    cand *c = malloc(sizeof(cand));
    int lim = s->half - 1;
    c->w = *w; c->hash = hash;
    c->x0 = w->bb[0] - EVERY; c->x1 = w->bb[1] + EVERY; c->y0 = w->bb[2] - EVERY; c->y1 = w->bb[3] + EVERY;
    if (c->x0 < -lim) c->x0 = -lim;
    if (c->y0 < -lim) c->y0 = -lim;
    if (c->x1 > lim) c->x1 = lim;
    if (c->y1 > lim) c->y1 = lim;
    size_t nx = c->x1 - c->x0 + 1, ny = c->y1 - c->y0 + 1, row = (nx + 7) / 8;
    c->bits = calloc(row * ny, 1);
    c->init = malloc(s->K * s->K);
    memcpy(c->init, init, s->K * s->K);
    for (int y = c->y0; y <= c->y1; y++) {
        const unsigned char *g = s->grid + at(s, c->x0, y);
        unsigned char *o = c->bits + row * (y - c->y0);
        size_t x = 0;
        for (; x + 8 <= nx; x += 8) o[x >> 3] = pack8(g + x);
        for (; x < nx; x++) o[x >> 3] |= (unsigned char)((g[x] & 1) << (x & 7));
    }
    slot z = {key, sig, c};
    if (b->n == width) { cand_free(b->h[0].c); b->h[0] = z; sift_down(b->h, b->n, 0); }
    else { b->h[b->n++] = z; sift_up(b->h, b->n - 1); }
}

static void load(sim *s, const cand *c)
{
    size_t nx = c->x1 - c->x0 + 1, row = (nx + 7) / 8;
    for (int y = c->y0; y <= c->y1; y++) {
        unsigned char *g = s->grid + at(s, c->x0, y);
        const unsigned char *o = c->bits + row * (y - c->y0);
        size_t x = 0;
        for (; x + 8 <= nx; x += 8) unpack8(o[x >> 3], g + x);
        for (; x < nx; x++) g[x] = (o[x >> 3] >> (x & 7)) & 1;
    }
    for (int i = 0; i < s->K * s->K; i++) if (c->init[i] == UNDEC) s->grid[at(s, i % s->K, i / s->K)] = UNDEC;
}
static void unload(sim *s, const cand *c)
{
    for (int y = c->y0; y <= c->y1; y++) memset(s->grid + at(s, c->x0, y), 0, c->x1 - c->x0 + 1);
}

/* Run to the end from w, undecided cells getting colour 0 (random = 0) or random colours. Everything is restored. Returns T (or the time reached). */
static int64_t rollout(sim *s, const walk *w0, int random, size_t *touched)
{
    walk w = *w0; int64_t T = 0, mark = s->nlog; int r, n = 0;
    while ((r = go(s, &w, &T)) == 0) {
        size_t i = at(s, w.x, w.y);
        touched[n++] = i;
        s->grid[i] = random ? (unsigned char)(rnd(s) & 1) : 0;
    }
    undo(s, mark);
    while (n) s->grid[touched[--n]] = UNDEC;
    return r == 1 ? T : w.t;
}

/*
 * Selection rules (every rule keeps the `width` largest keys per group; groups are worked off in order, which is possible because the group index only grows along a walk):
 *   0 group = undecided cells left, key = moves made t          (eve-beta's rule)
 *   1 group = undecided cells left, key = random                (does picking by t matter?)
 *   2 group = number of detours >= D so far, key = t            (does the grouping matter?)
 *   3 group = log-spaced time bin, key = undecided cells left   (the dual of rule 0)
 *   4 group = undecided cells left, key = own delay, i.e. T if every undecided cell is white (our chains' rule)
 *   5 group = undecided cells left, key = mean T of m random completions
 *   6 no beam: independent random colourings from the roots
 * With D = 0 every reading is a "detour", so rule 2 then has the SAME groups as rule 0: use D > 0 with it (Entry 090's first pass missed this).
 * Budget per group: what is left / groups left for the unread rules. For rules 2 and 3 the number of groups is not known in advance: each gets 1/levels of the
 * pass's budget, so `levels` must be at least the number of groups a long walk goes through, or the late ones get nothing.
 * With ugroup > 1, `ugroup` neighbouring unread counts share a group (needed for large K, to bound memory).
 * A candidate is every reading of an undecided cell that comes >= D moves after the last one. From the kept starts, random completions are run to
 * the highway; each passes candidates on to later groups. `budget` counts ALL simulated moves, rollouts for keys included. If a pass ends with
 * budget left, another starts from the roots (out[2] = passes).
 * horizon = H > 0 (rules 0, 1, 4, 5 only; Entry 092) cuts a walk off once it has passed on candidates to the next H groups, instead of running it to the highway: more
 * starts are then compared per move spent. Only walks within H groups of the end finish. H = 0: no cut, as before.
 * Returns best T; best_init = its colours (never-read cells white; the column is found by re-walking, ant/lazy_sim.py), out = moves, bad, passes, walks.
 */
int64_t lazy_beam(int K, int rule, int width, int64_t D, int m, int ugroup, int levels, int horizon, int64_t budget, uint64_t seed, int size, int64_t max_t,
                  unsigned char *best_init, int64_t *out, int ncurve, int64_t *curve)
{
    sim s; int N = K * K, NG = rule == 3 ? 1200 : rule == 2 ? N + 1 : N / ugroup + 2;
    int64_t best = -1, bad = 0, passes = 0, walks = 0, per_level;
    if (sim_init(&s, K, size, max_t, seed)) return -3;
    uint64_t *zob = malloc(sizeof(uint64_t) * 2 * N);
    { uint64_t keep = s.rng; s.rng = 12345; for (int i = 0; i < 2 * N; i++) zob[i] = rnd(&s); s.rng = keep; rnd(&s); }
    bucket *B = calloc(NG, sizeof(bucket));
    for (int i = 0; i < NG; i++) B[i].h = malloc(sizeof(slot) * (i ? width : (width > K ? width : K)));
    unsigned char *init = malloc(N);
    size_t *touched = malloc(sizeof(size_t) * N), *mine = malloc(sizeof(size_t) * N);
    int nc = 0;
    while (s.steps < budget) {
        int64_t start = s.steps;
        passes++;
        memset(init, UNDEC, N);
        for (int c = 0; c < K; c++) {
            walk w; root(&w, K, c);
            offer(&s, &B[0], width > K ? width : K, (double)c, &w, init, (uint64_t)c * 0x9E3779B97F4A7C15ULL);
        }
        for (int g = 0; g < NG; g++) {
            bucket *b = &B[g];
            if (!b->n) continue;
            if (s.steps >= budget) { for (int i = 0; i < b->n; i++) cand_free(b->h[i].c); b->n = 0; continue; }
            if (rule == 6) per_level = budget - s.steps;
            else if (rule == 2 || rule == 3) per_level = (budget - start) / levels;
            else per_level = (budget - s.steps) / (NG - 1 - g > 0 ? NG - 1 - g : 1);
            int64_t lev0 = s.steps;
            for (int i = 0; i < b->n; i++) {
                cand *c = b->h[i].c;
                int64_t until = lev0 + per_level * (i + 1) / b->n;
                load(&s, c);
                int once = 1;
                while (once || s.steps < until) {
                    once = 0; walks++;
                    walk w = c->w; int64_t T = 0; int r, n = 0; uint64_t hash = c->hash;
                    memcpy(init, c->init, N);
                    while ((r = go(&s, &w, &T)) == 0) {
                        int cell = w.y * K + w.x;
                        if (w.t - w.tread >= D && w.t > c->w.t) {
                            w.gen++;
                            int h; double key = (double)w.t;
                            if (rule == 2) h = w.gen;
                            else if (rule == 3) { h = 1; for (double z = 100; z < (double)w.t && h < NG - 1; z *= 1.05) h++; key = w.u + (double)(rnd(&s) >> 12) / 9007199254740992.0; }
                            else h = (N - w.u + ugroup - 1) / ugroup;
                            if (rule == 1) key = (double)(rnd(&s) >> 12);
                            if (rule == 4) key = (double)rollout(&s, &w, 0, touched);
                            if (rule == 5) { key = 0; for (int j = 0; j < m; j++) key += (double)rollout(&s, &w, 1, touched) / m; }
                            if (rule != 6 && h > g && h < NG) offer(&s, &B[h], width, key, &w, init, hash);
                        }
                        if (horizon && (N - w.u + ugroup - 1) / ugroup >= g + horizon) { r = 4; break; }
                        int col = (int)(rnd(&s) & 1);
                        mine[n++] = at(&s, w.x, w.y);
                        s.grid[mine[n - 1]] = (unsigned char)col; init[cell] = (unsigned char)col; hash ^= zob[2 * cell + col];
                        w.u--; w.tread = w.t;
                    }
                    if (r == 4) { }                        /* cut off at the horizon */
                    else if (r != 1) { bad++; }
                    else if (T > best) {
                        best = T; memcpy(best_init, init, N);
                    }
                    undo(&s, 0);
                    while (n) s.grid[mine[--n]] = UNDEC;
                    while (nc < ncurve && s.steps >= budget / ncurve * (nc + 1)) curve[nc++] = best;
                }
                unload(&s, c);
                cand_free(c);
            }
            b->n = 0;
        }
    }
    while (nc < ncurve) curve[nc++] = best;
    for (int i = 0; i < N; i++) if (best_init[i] == UNDEC) best_init[i] = 0;
    out[0] = s.steps; out[1] = bad; out[2] = passes; out[3] = walks;
    for (int i = 0; i < NG; i++) free(B[i].h);
    free(B); free(zob); free(init); free(touched); free(mine); free(s.grid); free(s.log);
    return best;
}

/* All arms share a PCG64 stream interface and propagation rule. */
#include <stdint.h>
#include <stddef.h>
typedef double (*uniform_fn)(void *);
static inline int step(int i, double u, const double *cdf, const int32_t *dest) {
    const double *v = cdf + 4 * i;
    return dest[5 * i + (u >= v[0]) + (u >= v[1]) + (u >= v[2]) + (u >= v[3])];
}

/* x=-6,-1,0,6 start at indices 26,91,104,182. Count the chosen edge once.
   Abort the whole experiment rather than censor a long path. */
int generate(void *state, uniform_fn draw, int cut, int n, int width,
             const double *edges, const double *cdf, const int32_t *dest,
             int16_t *paths, int32_t *sizes, int64_t *attempt, int64_t *totals) {
    int64_t num = 0, steps = 0;
    int made = 0;
    while (made < n) {
        if (++num > INT64_C(2000000000)) return -1;
        int16_t *path = paths + (size_t)made * width;
        double u = draw(state);
        int idx = 0;
        while (idx < 12 && u >= edges[idx]) ++idx;
        int i = (cut ? 91 : 26) + idx;
        int forward = i + 13;
        path[0] = i;
        int k = 1;
        while (i >= 39 && i < 104) {
            if (k >= width) return -2;
            i = step(i, draw(state), cdf, dest);
            path[k++] = i;
        }
        steps += k;
        if (i >= 104) continue;
        int split = k;
        i = forward;
        for (;;) {
            if (k >= width) return -3;
            path[k++] = i;
            if (i < 39 || i >= 182) break;
            i = step(i, draw(state), cdf, dest);
            ++steps;
        }
        if (i < 39) continue;
        for (int j = 0; j < split / 2; ++j) {
            int16_t tmp = path[j];
            path[j] = path[split-1-j];
            path[split-1-j] = tmp;
        }
        sizes[made] = k;
        attempt[made++] = num;
    }
    totals[0] = num;
    totals[1] = steps;
    return 0;
}

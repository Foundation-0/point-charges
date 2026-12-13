/* Binary64 search only. No test of an inequality here constitutes a proof. */
#include <errno.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if FLT_RADIX != 2 || DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024
#error "The replay requires binary64 doubles"
#endif

enum { MAX_N = 5, STEPS = 16 };
typedef struct { double re, im; } Z;
typedef struct { double v[3]; } Point;
typedef struct {
    double score;
    int start, accepted, t[MAX_N - 1];
    Point sites[MAX_N];
} Best;

enum Shape { TRIANGLE, TETRA, BIPYRAMID, LINE, CLUSTER, PYRAMID, RATIONAL };
static const struct { int n; enum Shape shape; const char *name; } cases[] = {
    {3, TRIANGLE, "triangle"}, {4, TETRA, "tetrahedron"}, {5, BIPYRAMID, "bipyramid"},
    {3, LINE, "line"}, {4, LINE, "line"}, {5, LINE, "line"},
    {3, CLUSTER, "cluster"}, {4, CLUSTER, "cluster"}, {5, CLUSTER, "cluster"},
    {5, PYRAMID, "pyramid"},
    {3, RATIONAL, "rational"}, {4, RATIONAL, "rational"}, {5, RATIONAL, "rational"}
};
enum { CASES = sizeof cases / sizeof cases[0] };

static Z times(Z a, Z b)
{
    return (Z){a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re};
}

static double norm2(Z a)
{
    return a.re*a.re + a.im*a.im;
}

/* Multiply a homogeneous polynomial by a X + b Y, in increasing Y degree. */
static void extend(Z *p, int degree, Z a, Z b)
{
    p[degree+1] = times(p[degree], b);
    for (int k = degree; k > 0; --k) {
        Z u = times(p[k], a), v = times(p[k-1], b);
        p[k] = (Z){u.re + v.re, u.im + v.im};
    }
    p[0] = times(p[0], a);
}

static double score(const Point *p, int n)
{
    Z c[MAX_N][MAX_N];
    double scale = 1;
    for (int i = 0; i < n; ++i)
        c[i][0] = (Z){1, 0};
    for (int i = 0; i < n; ++i) {
        for (int j = i+1; j < n; ++j) {
            double x = p[j].v[0] - p[i].v[0], y = p[j].v[1] - p[i].v[1];
            double z = p[j].v[2] - p[i].v[2], r = sqrt(x*x + y*y + z*z);
            if (r == 0)
                return INFINITY;
            /* Choose a chart that never subtracts nearly equal lengths. */
            Z a = {1, 0}, b = {-1, 0};
            if (z <= 0)
                a = (Z){x/(r-z), y/(r-z)};
            else
                b = (Z){-x/(r+z), y/(r+z)};
            extend(c[i], j-1, a, b);
            extend(c[j], i, (Z){b.re, -b.im}, (Z){-a.re, a.im});
            scale *= norm2(a) + norm2(b);
        }
    }
    /* Row exchanges only affect the sign. */
    Z det = {1, 0};
    for (int k = 0; k < n; ++k) {
        int pivot = k;
        for (int i = k+1; i < n; ++i)
            if (norm2(c[i][k]) > norm2(c[pivot][k]))
                pivot = i;
        if (pivot != k) {
            for (int j = k; j < n; ++j) {
                Z tmp = c[k][j];
                c[k][j] = c[pivot][j];
                c[pivot][j] = tmp;
            }
        }
        Z d = c[k][k];
        double q = norm2(d);
        if (q == 0)
            return 0;
        det = times(det, d);
        for (int i = k+1; i < n; ++i) {
            Z h = times(c[i][k], (Z){d.re, -d.im});
            h = (Z){h.re/q, h.im/q};
            for (int j = k+1; j < n; ++j) {
                Z u = times(h, c[k][j]);
                c[i][j].re -= u.re;
                c[i][j].im -= u.im;
            }
        }
    }
    return norm2(det)/(scale*scale);
}

static uint32_t draw(uint32_t *state)
{
    *state = *state * UINT32_C(1664525) + UINT32_C(1013904223);
    return *state >> 8;
}

static double jitter(uint32_t *state)
{
    return draw(state) * 0x1p-23 - 1;
}

static void seed(Point *p, enum Shape s, int n, uint32_t *state)
{
    const double h = sqrt(3)/2;
    const Point bases[][MAX_N] = {
        [TRIANGLE] = {{{1,0,0}}, {{-0.5,h,0}}, {{-0.5,-h,0}}},
        [TETRA] = {{{1,1,1}}, {{1,-1,-1}}, {{-1,1,-1}}, {{-1,-1,1}}},
        [BIPYRAMID] = {{{1,0,0}}, {{-0.5,h,0}}, {{-0.5,-h,0}}, {{0,0,1}}, {{0,0,-1}}},
        [LINE] = {{{0,0,0}}, {{1,0,0}}, {{2,0,0}}, {{3,0,0}}, {{4,0,0}}},
        [CLUSTER] = {{{0,0,0}}, {{0.01,0,0}}, {{1,1,0}}, {{-1,1,0}}, {{0,-1,0}}},
        [PYRAMID] = {{{1,0,0}}, {{0,1,0}}, {{-1,0,0}}, {{0,-1,0}}, {{0,0,1}}}
    };
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < 3; ++j) {
            double width = 0.125;
            if (s == LINE && j != 0)
                width = 0x1p-7;
            if (s == CLUSTER)
                width = j == 2 ? 0x1p-15 : 0x1p-8;
            p[i].v[j] = bases[s][i].v[j] + width*jitter(state);
        }
    }
}

/* Alternate local coordinate moves with contraction towards the line p0 p1. */
static void propose(Point *p, int n, int step, uint32_t *state)
{
    if (step % 2 == 0) {
        int site = draw(state) % n;
        int axis = draw(state) % 3;
        p[site].v[axis] += jitter(state)/(1 << (step/2));
        return;
    }
    double v[3], den = 0;
    for (int j = 0; j < 3; ++j) {
        v[j] = p[1].v[j] - p[0].v[j];
        den += v[j]*v[j];
    }
    for (int i = 2; i < n; ++i) {
        double a = 0;
        for (int j = 0; j < 3; ++j)
            a += v[j]*(p[i].v[j] - p[0].v[j]);
        a /= den;
        for (int j = 0; j < 3; ++j) {
            double projection = p[0].v[j] + a*v[j];
            p[i].v[j] += 0.625*(projection - p[i].v[j]);
        }
    }
}

static void rational(Point *p, const int *t, int n)
{
    for (int i = 0; i < n-1; ++i)
        p[i] = (Point){{(t[i] - 1.0/t[i])/2, 0, 0}};
    p[n-1] = (Point){{0, 1, 0}};
}

static Best descend(int start)
{
    int id = start % CASES, n = cases[id].n;
    enum Shape s = cases[id].shape;
    uint32_t state = (uint32_t)start + 1;
    Point p[MAX_N];
    Best b = {.start = start};
    if (s == RATIONAL) {
        for (int i = 0; i < n-1; ++i)
            b.t[i] = 32*i + 8 + draw(&state)%16;
        rational(p, b.t, n);
    } else {
        seed(p, s, n, &state);
    }
    b.score = score(p, n);
    for (int step = 0; step < STEPS; ++step) {
        Point trial[MAX_N];
        int t[MAX_N-1];
        if (s == RATIONAL) {
            memcpy(t, b.t, sizeof t);
            if (step % 2 == 0) {
                for (int i = 0; i < n-1; ++i)
                    t[i] = 2*t[i] + draw(&state)%2;
            } else {
                int i = draw(&state) % (n-1);
                t[i] += (draw(&state)%2 ? 1 : -1)*(t[i]/8);
            }
            rational(trial, t, n);
        } else {
            memcpy(trial, p, n*sizeof *p);
            propose(trial, n, step, &state);
        }
        double x = score(trial, n);
        if (x < b.score) {
            ++b.accepted;
            b.score = x;
            if (s == RATIONAL)
                memcpy(b.t, t, sizeof t);
            else
                memcpy(p, trial, n*sizeof *p);
        }
    }
    if (s != RATIONAL)
        memcpy(b.sites, p, n*sizeof *p);
    return b;
}

static uint64_t packed(double x)
{
    uint64_t bits;
    memcpy(&bits, &x, sizeof bits);
    return bits;
}

int main(int argc, char **argv)
{
    char *end;
    if (argc != 2 || sizeof(double) != sizeof(uint64_t))
        return 2;
    errno = 0;
    long count = strtol(argv[1], &end, 10);
    if (errno || *end || count < CASES || count > 100000000)
        return 2;
    uint64_t hash = 0;
    Best best[CASES];
    for (int start = 0; start < count; ++start) {
        Best b = descend(start);
        if (!isfinite(b.score))
            return 1;
        hash = (hash ^ packed(b.score)) * UINT64_C(1099511628211);
        int id = start % CASES;
        if (start < CASES || b.score < best[id].score)
            best[id] = b;
    }
    printf("starts=%ld steps=%d checksum=%016" PRIx64 "\n", count, STEPS, hash);
    /* Scaling a fan by 2ab makes all three input coordinates exact in binary64. */
    const double a = 158563, b = 158564;
    const Point trap[] = {{{(a*a-1)*b,0,0}}, {{(b*b-1)*a,0,0}}, {{0,2*a*b,0}}};
    double rounded = score(trap, 3);
    if (rounded != 0x1.ffffffffffffep-1)
        return 1;
    printf("n=3 scaled-trap score=%.13a t=%.0f,%.0f\n", rounded, a, b);
    for (int id = 0; id < CASES; ++id) {
        Best b = best[id];
        printf("n=%d %s start=%d accepted=%d score=%.13a",
               cases[id].n, cases[id].name, b.start, b.accepted, b.score);
        if (cases[id].shape == RATIONAL) {
            for (int i = 0; i < cases[id].n-1; ++i)
                printf("%s%d", i ? "," : " t=", b.t[i]);
        } else {
            for (int i = 0; i < cases[id].n; ++i)
                for (int j = 0; j < 3; ++j)
                    printf("%s%016" PRIx64, i || j ? "," : " bits=", packed(b.sites[i].v[j]));
        }
        putchar('\n');
    }
    return 0;
}

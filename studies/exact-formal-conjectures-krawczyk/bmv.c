/* Exact search for the word average / product trace. See BMV.md for
   the transfer to the logarithmic bound and signed 64-bit range proof. */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

enum { D = 5, CASES = 240 };
typedef int64_t Int;
typedef struct { Int r, i; } Z;
typedef struct { Z a[D][D]; } Matrix;
typedef struct { int d, n, k, hermitian, shift; } Case;
typedef struct { Int c, product; unsigned trial; } Score;

static uint32_t step(uint32_t *x) {
    *x ^= *x << 13;
    *x ^= *x >> 17;
    *x ^= *x << 5;
    return *x;
}

static Int power(Int x, int n) {
    Int y = 1;
    while (n-- > 0) y *= x;
    return y;
}

static Z multiply_add(Z z, Z x, Z y) {
    z.r += x.r * y.r - x.i * y.i;
    z.i += x.r * y.i + x.i * y.r;
    return z;
}

static Matrix multiply(int d, const Matrix *x, const Matrix *y) {
    Matrix t = {0};
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j)
            for (int l = 0; l < d; ++l)
                t.a[i][j] = multiply_add(t.a[i][j], x->a[i][l], y->a[l][j]);
    return t;
}

static Int trace(int d, const Matrix *a) {
    Z t = {0};
    for (int j = 0; j < d; ++j) {
        t.r += a->a[j][j].r;
        t.i += a->a[j][j].i;
    }
    if (t.i != 0) {
        fputs("nonreal trace\n", stderr);
        exit(EXIT_FAILURE);
    }
    return t.r;
}

/* V = G G* + shift I. Force V[0,1] nonzero with U[0] != U[1]. */
static Matrix sample(Case h, unsigned trial, Int *u) {
    const int d = h.d;
    uint32_t x = (trial + 1u) * UINT32_C(2654435761);
    Matrix g = {0}, v = {0};
    for (int i = 0; i < d; ++i) u[i] = 1 + step(&x) % 4;
    if (u[0] == u[1]) u[1] = 1 + u[0] % 4;
    g.a[0][0].r = d == 2 ? 1 + step(&x) % 2 : 1;
    for (int i = 1; i < d; ++i)
        for (int j = 0; j < d - 1; ++j) {
            g.a[i][j].r = (int)(step(&x) % 3) - 1;
            if (h.hermitian) g.a[i][j].i = (int)(step(&x) % 3) - 1;
        }
    Int t = d == 2 ? 1 + step(&x) % 2 : 1;
    g.a[1][0] = h.hermitian ? (Z){0, t} : (Z){t, 0};
    for (int i = 0; i < d; ++i) {
        v.a[i][i].r = h.shift;
        for (int j = 0; j < d; ++j)
            for (int l = 0; l < d - 1; ++l) {
                Z z = g.a[j][l];
                v.a[i][j] = multiply_add(v.a[i][j], g.a[i][l], (Z){z.r, -z.i});
            }
    }
    return v;
}

static Score evaluate(Case h, unsigned trial) {
    const int d = h.d, n = h.n, k = h.k, q = k > 1 ? k : 2;
    Int u[D] = {0}, a[D] = {0};
    Matrix v = sample(h, trial, u);
    Matrix b = k == 1 ? multiply(d, &v, &v) : v;
    Matrix uv = v, s[5] = {0};
    for (int i = 0; i < d; ++i) {
        a[i] = power(u[i], q);
        Int factor = power(u[i], n);
        for (int j = 0; j < d; ++j) {
            uv.a[i][j].r *= factor;
            uv.a[i][j].i *= factor;
        }
        s[0].a[i][i].r = 1;
    }
    Matrix product = uv;
    for (int i = 1; i < q; ++i) product = multiply(d, &product, &uv);

    /* S(i,j) = A S(i-1,j) + B S(i,j-1) sums words with i A's and j B's. */
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= k; ++j) {
            if (i == 0 && j == 0) continue;
            Matrix t = {0};
            if (j) t = multiply(d, &b, &s[j - 1]);
            if (i)
                for (int r = 0; r < d; ++r)
                    for (int l = 0; l < d; ++l) {
                        t.a[r][l].r += a[r] * s[j].a[r][l].r;
                        t.a[r][l].i += a[r] * s[j].a[r][l].i;
                    }
            s[j] = t;
        }
    return (Score){trace(d, &s[k]), trace(d, &product), trial};
}

/* Compare nonnegative rationals without overflowing a cross product.
   Within a stratum the omitted binomial factor is constant. */
static int smaller(Score x, Score y) {
    Int a = x.c, b = x.product, c = y.c, d = y.product;
    for (;;) {
        if (a / b != c / d) return a / b < c / d;
        Int r = a % b, s = c % d;
        if (!r || !s) return !r && s;
        a = d; c = b; b = s; d = r;
    }
}

int main(int argc, char **argv) {
    char *end = NULL;
    unsigned long count = argc == 2 ? strtoul(argv[1], &end, 10) : 0;
    if (!count || count > 100000000 || *end) {
        fputs("usage: bmv TRIALS (1..100000000)\n", stderr);
        return EXIT_FAILURE;
    }
    Case cases[CASES];
    Score best[CASES] = {0};
    unsigned size = 0;
    for (int m = 3; m <= 8; ++m)
        for (int k = 1; k <= m / 2; ++k)
            for (int s = 0; s <= 1; ++s)
                for (int h = 0; h <= 1; ++h)
                    for (int d = 2; d <= D; ++d)
                        cases[size++] = (Case){d, m - k, k, h, s};
    if (size != CASES) return EXIT_FAILURE;

    uint64_t checksum = 0;
    for (unsigned i = 0; i < count; ++i) {
        unsigned j = i % size;
        Score x = evaluate(cases[j], i);
        if (x.c < 0 || x.product <= 0) {
            fprintf(stderr, "sign failure at trial %u\n", i);
            return EXIT_FAILURE;
        }
        checksum = (checksum * 1000003 + (uint64_t)x.c) * 1000003 + (uint64_t)x.product;
        if (!best[j].product || smaller(x, best[j])) best[j] = x;
    }
    printf("%lu %" PRIu64 "\n", count, checksum);
    for (unsigned j = 0; j < size && j < count; ++j) {
        Case h = cases[j];
        Score x = best[j];
        printf("%d %d %d %d %d %u %" PRId64 " %" PRId64 "\n",
               h.d, h.n, h.k, h.hermitian, h.shift, x.trial, x.c, x.product);
    }
    return 0;
}

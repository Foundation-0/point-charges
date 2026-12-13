/* Exact moment identities and support endpoint inequalities. */
#define _POSIX_C_SOURCE 200809L
#include <ctype.h>
#include <gmp.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#if defined(__linux__)
#include <sys/resource.h>
#endif
#if defined(__x86_64__)
#include <x86intrin.h>
#endif

enum { EDGES, CAP, T, S, UNIFORM, ORDINARY, CORRECTED, FIELDS };
enum { ROWS = 64, DIM = 30 };
typedef struct {
    mpq_t q[FIELDS];
} Row;
typedef struct {
    mpq_t x[DIM][DIM];
} Matrix;

static void require(int good, const char *reason)
{
    if (!good) {
        fprintf(stderr, "failure: %s\n", reason);
        exit(EXIT_FAILURE);
    }
}

/* Reject denominator zero before calling canonicalize. */
static int read_fraction(mpq_t value, const char *token)
{
    if (!token || !isdigit((unsigned char)*token))
        return 0;
    const char *end = token + strspn(token, "0123456789");
    if (*end == '/') {
        ++end;
        if (!isdigit((unsigned char)*end))
            return 0;
        end += strspn(end, "0123456789");
    }
    if (*end || mpq_set_str(value, token, 10) || mpz_sgn(mpq_denref(value)) <= 0)
        return 0;
    mpq_canonicalize(value);
    return 1;
}

static int read_rows(Row *rows)
{
    char buf[2048];
    int count = 0;
    for (;;) {
        size_t used = 0;
        int c;
        while ((c = getchar()) != EOF && c != '\n') {
            require(c != 0 && used + 1 < sizeof buf, "bad input line");
            buf[used++] = (char)c;
        }
        if (c == EOF && !used)
            break;
        buf[used] = '\0';
        const char *sep = " \t\r";
        const char *name = strtok(buf, sep);
        require(name && count < ROWS, "empty row or too many rows");
        mpq_t *q = rows[count++].q;
        for (int j = 0; j < FIELDS; ++j) {
            mpq_init(q[j]);
            require(read_fraction(q[j], strtok(NULL, sep)), "bad rational");
        }
        require(!strtok(NULL, sep), "extra field");
        require(mpq_sgn(q[EDGES]) > 0 && mpz_cmp_ui(mpq_denref(q[EDGES]), 1) == 0,
                "bad edge count");
    }
    require(!ferror(stdin) && count > 0, "missing summary");
    return count;
}

static void moment_test(Row *r)
{
    mpq_t *q = r->q;
    mpq_t x, y, a, b, width;
    mpq_inits(x, y, a, b, width, NULL);
    require(mpq_sgn(q[S]) > 0 && mpq_sgn(q[T]) > 0, "nonpositive moments");
    mpq_div(x, q[T], q[EDGES]);
    require(mpq_equal(x, q[UNIFORM]) && mpq_cmp(q[CAP], x) >= 0, "uniform");
    mpq_div(y, q[EDGES], q[S]);
    require(mpq_equal(y, q[ORDINARY]) && mpq_cmp(x, y) >= 0, "ordinary");
    /* a = (MS - m)/(M - c), b = S - a. Rebuild moments rather
       than recomputing the expression for the corrected threshold. */
    mpq_sub(width, q[CAP], q[CORRECTED]);
    mpq_mul(x, q[CAP], q[S]);
    mpq_sub(x, x, q[EDGES]);
    require(mpq_sgn(width) > 0 && mpq_sgn(x) > 0, "degenerate support");
    mpq_div(a, x, width);
    mpq_sub(b, q[S], a);
    require(mpq_sgn(b) >= 0, "negative mass");
    mpq_mul(x, a, q[CORRECTED]);
    mpq_mul(y, b, q[CAP]);
    mpq_add(a, x, y);
    require(mpq_equal(a, q[EDGES]), "first moment");
    mpq_mul(x, x, q[CORRECTED]);
    mpq_mul(y, y, q[CAP]);
    mpq_add(b, x, y);
    require(mpq_equal(b, q[T]), "second moment");
    mpq_clears(x, y, a, b, width, NULL);
}

static void matrix_init(Matrix *a, int n)
{
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            mpq_init(a->x[i][j]);
}

static void matrix_clear(Matrix *a, int n)
{
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            mpq_clear(a->x[i][j]);
}

/* Exact LDL by successive rank-one subtraction. The lower triangle
   stores the reduced block. A zero pivot forces a zero residual column. */
static int psd_rank(Matrix *a, int n)
{
    mpq_t t;
    mpq_init(t);
    int rank = 0;
    for (int k = 0; k < n; ++k) {
        require(mpq_sgn(a->x[k][k]) >= 0, "negative pivot");
        if (mpq_sgn(a->x[k][k]) == 0) {
            for (int i = k + 1; i < n; ++i)
                require(!mpq_sgn(a->x[i][k]), "nonzero null column");
            continue;
        }
        ++rank;
        for (int i = k + 1; i < n; ++i)
            for (int j = k + 1; j <= i; ++j) {
                mpq_mul(t, a->x[i][k], a->x[j][k]);
                mpq_div(t, t, a->x[k][k]);
                mpq_sub(a->x[i][j], a->x[i][j], t);
            }
    }
    mpq_clear(t);
    return rank;
}

/* Test A, A² - gA and MA - A². Specified ranks also witness multiplicities
   of zero, g and M. The caller discards A after this function. */
static void endpoints(Matrix *a, int n, unsigned g, unsigned cap, unsigned den,
                      int rank, int lower_rank, int upper_rank)
{
    Matrix lower, upper;
    matrix_init(&lower, n);
    matrix_init(&upper, n);
    mpq_t gap, max, square, t;
    mpq_inits(gap, max, square, t, NULL);
    mpq_set_ui(gap, g, den);
    mpq_set_ui(max, cap, den);
    mpq_canonicalize(gap);
    mpq_canonicalize(max);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j) {
            require(mpq_equal(a->x[i][j], a->x[j][i]), "asymmetry");
            mpq_set_ui(square, 0, 1);
            for (int k = 0; k < n; ++k) {
                mpq_mul(t, a->x[i][k], a->x[k][j]);
                mpq_add(square, square, t);
            }
            mpq_mul(t, a->x[i][j], gap);
            mpq_sub(lower.x[i][j], square, t);
            mpq_mul(t, a->x[i][j], max);
            mpq_sub(upper.x[i][j], t, square);
        }
    require(psd_rank(a, n) == rank, "operator rank");
    require(psd_rank(&lower, n) == lower_rank, "lower rank");
    require(psd_rank(&upper, n) == upper_rank, "upper rank");
    mpq_clears(gap, max, square, t, NULL);
    matrix_clear(&lower, n);
    matrix_clear(&upper, n);
}

/* Complete multipartite graphs. The last part can be smaller. */
static void laplacian(int n, int part, unsigned gap)
{
    Matrix a;
    matrix_init(&a, n);
    for (int i = 0; i < n; ++i) {
        int left = n - (i / part) * part;
        mpq_set_ui(a.x[i][i], n - (left < part ? left : part), 1);
        for (int j = 0; j < n; ++j)
            if (i / part != j / part)
                mpq_set_si(a.x[i][j], -1, 1);
    }
    int large = (n - 1) / part;
    endpoints(&a, n, gap, n, 1, n - 1, part == 1 ? 0 : large, n - 1 - large);
    matrix_clear(&a, n);
}

/* Finite even cycles and signed examples. */
static void cycle(int n, int denominator)
{
    Matrix a;
    matrix_init(&a, n);
    for (int i = 0; i < n; ++i) {
        mpq_set_ui(a.x[i][i], 2, 1);
        mpq_set_si(a.x[i][(i + 1) % n], -1, 1);
        mpq_set_si(a.x[i][(i + n - 1) % n], -1, 1);
    }
    /* C6 has gap 1 with multiplicity two. For C30 the certified
       lower endpoint 1/24 lies strictly below every positive eigenvalue. */
    endpoints(&a, n, 1, 4 * denominator, denominator, n - 1,
              n == 6 ? n - 3 : n - 1, n - 2);
    matrix_clear(&a, n);
}

static void signed_cycle(int n)
{
    Matrix a;
    matrix_init(&a, n);
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        /* Negative signs give positive off-diagonal entries. */
        if (n == 3 || i % 2 == 0)
            mpq_set_ui(a.x[i][j], 3, 2);
        else
            mpq_set_si(a.x[i][j], -2, 1);
        mpq_set(a.x[j][i], a.x[i][j]);
        if (n == 3)
            mpq_set_ui(a.x[i][i], 3, 1);
        else
            mpq_set_ui(a.x[i][i], 7, 2);
    }
    if (n == 3)
        endpoints(&a, n, 3, 12, 2, 3, 1, 2);
    else
        endpoints(&a, n, 3, 7, 1, 3, 2, 2);
    matrix_clear(&a, n);
}

/* Each subset of active leaves gives a four-dimensional central block.
   Permutations conjugate subsets of the same size. */
static void star(int active)
{
    Matrix a;
    matrix_init(&a, 4);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            int entry = 0;
            for (int k = 0; k < active; ++k)
                entry += (i == k ? 1 : -1) * (j == k ? 1 : -1);
            mpq_set_si(a.x[i][j], entry, 3);
            mpq_canonicalize(a.x[i][j]);
        }
    endpoints(&a, 4, 4 - active, active == 1 ? 3 : 4, 3, active,
              active - 1, active == 1 ? 0 : 1);
    matrix_clear(&a, 4);
}

static uint64_t ticks(void)
{
#if defined(__x86_64__)
    _mm_lfence();
    uint64_t stamp = __rdtsc();
    _mm_lfence();
    return stamp;
#else
    return 0;
#endif
}

static uint64_t nanos(void)
{
    struct timespec ts;
    require(!clock_gettime(CLOCK_MONOTONIC, &ts), "monotonic clock");
    return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + (uint64_t)ts.tv_nsec;
}

int main(int argc, char **argv)
{
    Row rows[ROWS];
    require(argc == 1 || (argc == 2 && !strcmp(argv[1], "--bench")),
            "usage: check [--bench] < summary.txt");
    int count = read_rows(rows);
    unsigned runs = argc == 2 ? 1000 : 1;
    uint64_t start = nanos(), first = ticks();
    for (unsigned run = 0; run < runs; ++run) {
        for (int i = 0; i < count; ++i)
            moment_test(&rows[i]);
        laplacian(3, 2, 1);
        laplacian(3, 1, 3);
        laplacian(4, 1, 4);
        laplacian(4, 2, 2);
        laplacian(6, 3, 3);
        laplacian(6, 2, 4);
        laplacian(7, 2, 5);
        laplacian(10, 1, 10);
        cycle(6, 1);
        cycle(30, 24);
        signed_cycle(3);
        signed_cycle(4);
        for (int active = 1; active <= 3; ++active)
            star(active);
    }
    uint64_t cycles = ticks() - first, elapsed = nanos() - start;
    for (int i = 0; i < count; ++i)
        for (int j = 0; j < FIELDS; ++j)
            mpq_clear(rows[i].q[j]);
    printf("GMP verified %d moment rows and 45 LDL tests per pass\n", count);
    if (runs > 1) {
        require(elapsed > 0, "zero duration");
        printf("%u passes, %" PRIu64 " ns, %" PRIu64 " passes/s, %" PRIu64
               " TSC ticks\n", runs, elapsed, runs * UINT64_C(1000000000) / elapsed,
               cycles);
#if defined(__linux__)
        struct rusage usage;
        require(getrusage(RUSAGE_SELF, &usage) == 0, "resource usage");
        printf("peak RSS %ld KiB\n", usage.ru_maxrss);
#endif
    }
    return EXIT_SUCCESS;
}

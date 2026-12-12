/* Exact searches for periodic gap certificates. Link with -lgmp. */
#include <gmp.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { TERMS = 6, WIDTH = 16, DIM = 141, SCALE = 1000 };
struct profile {
    int w[TERMS], sum, cost;
};

/* Evaluate every ordered nonzero weight tuple in {1,...,16}^k.
   The two costs are C0-C1 and 3*C0-2*C1. The corrected threshold
   increases with the first cost divided by sum^2, so its minimiser
   is the same if the autocorrelation constraints hold. */
static void enumerate(int k, int *w, int pos, int sum, int c0, int c1,
                      struct profile *best)
{
    if (pos < k) {
        for (int u = 1; u <= WIDTH; ++u) {
            w[pos] = u;
            enumerate(k, w, pos + 1, sum + u, c0 + u*u,
                      c1 + (pos ? u*w[pos-1] : 0), best);
        }
        return;
    }
    /* Cross-products are bounded by 3 * 6 * 16^2 * 96^2. */
    int costs[] = {c0 - c1, 3*c0 - 2*c1};
    for (int i = 0; i < 2; ++i) {
        struct profile *p = &best[i];
        if (!p->sum || costs[i]*p->sum*p->sum < p->cost*sum*sum) {
            p->sum = sum;
            p->cost = costs[i];
            memcpy(p->w, w, sizeof p->w);
        }
    }
}

static void ratio(int a, int b)
{
    int x = a, y = b;
    while (y) {
        int r = x % y;
        x = y;
        y = r;
    }
    printf(" %d %d", a/x, b/x);
}

static void generic(void)
{
    struct profile best[TERMS+1][2] = {0};
    int w[TERMS] = {0};
    for (int k = 2; k <= TERMS; ++k)
        enumerate(k, w, 0, 0, 0, 0, best[k]);
    const char *names[] = {"threshold", "third", "corrected"};
    for (int i = 0; i < 3; ++i) {
        for (int k = 2; k <= TERMS; ++k) {
            struct profile p = best[k][i == 1];
            printf("%s %d", names[i], k + 1);
            if (i == 2) {
                ratio((k*k-1)*p.cost, k*(p.sum*p.sum-p.cost));
                ratio(p.cost, p.sum);
            } else {
                ratio(k*p.cost, (i == 1 ? 3 : 1)*p.sum*p.sum);
            }
            for (int j = 0; j < k; ++j)
                printf(" %d", p.w[j]);
            putchar('\n');
        }
    }
}

/* Physical models. Work at minimal absolute magnetisation with projectors scaled
   by six. Caches contain only integer entries and have fixed size. */
static int dim, count;
static bool spin_flip;
static int proj[TERMS][DIM][DIM], product[TERMS][TERMS][DIM][DIM];
static mpz_t m[DIM][DIM], previous, tmp;
static unsigned checks;

static int weight(int x, int base)
{
    int total = 0;
    for (; x; x /= base)
        total += x % base;
    return total;
}

/* The maximal-spin state of each two-site spin-1 sector has equal
   amplitudes except at total z = 0 where the ratio is 1:2:1.
   On three qubits symmetrisation averages words of equal weight. */
static int entry(int a, int b, int base)
{
    int q = weight(a, base);
    if (weight(b, base) != q)
        return 0;
    if (base == 2)
        return q == 0 || q == 3 ? 6 : 2;
    if (q == 2)
        return (a == 4 ? 2 : 1)*(b == 4 ? 2 : 1);
    return q == 0 || q == 4 ? 6 : 3;
}

static void prepare(int n, int base)
{
    int local = base == 2 ? 8 : 9;
    int states[DIM], size = 1;
    count = n - (base == 2 ? 2 : 1);
    dim = 0;
    spin_flip = n*(base-1) % 2 == 0;
    for (int i = 0; i < n; ++i)
        size *= base;
    for (int x = 0; x < size; ++x) {
        if (weight(x, base) == n*(base-1)/2) {
            if (dim == DIM)
                exit(EXIT_FAILURE);
            states[dim++] = x;
        }
    }
    int stride = 1;
    for (int t = 0; t < count; ++t, stride *= base) {
        for (int i = 0; i < dim; ++i) {
            for (int j = 0; j < dim; ++j) {
                int a = states[i], b = states[j];
                bool outside = a % stride == b % stride &&
                               a / stride / local == b / stride / local;
                proj[t][i][j] = outside ?
                    entry(a / stride % local, b / stride % local, base) : 0;
            }
        }
    }
    for (int a = 0; a < count; ++a)
        for (int b = 0; b < count; ++b)
            for (int i = 0; i < dim; ++i)
                for (int j = 0; j <= i; ++j) {
                    int sum = 0;
                    for (int r = 0; r < dim; ++r)
                        sum += proj[a][i][r]*proj[b][r][j];
                    product[a][b][i][j] = sum;
                }
}

/* Fraction-free symmetric elimination. A zero diagonal requires a
   zero row in the Schur complement. Keep the last nonzero divisor. */
static bool psd(int size)
{
    mpz_set_ui(previous, 1);
    for (int r = 0; r < size; ++r) {
        int sign = mpz_sgn(m[r][r]);
        if (sign < 0)
            return false;
        if (!sign) {
            for (int i = r+1; i < size; ++i)
                if (mpz_sgn(m[i][r]))
                    return false;
            continue;
        }
        for (int i = r+1; i < size; ++i) {
            for (int j = r+1; j <= i; ++j) {
                mpz_mul(tmp, m[i][j], m[r][r]);
                mpz_submul(tmp, m[i][r], m[j][r]);
                mpz_divexact(m[i][j], tmp, previous);
            }
        }
        mpz_set(previous, m[r][r]);
    }
    return true;
}

/* Each superdiagonal sums to SCALE. Only the central entry or pair
   is dependent. The main diagonal comes last, ordered edge to bulk. */
static int coefficients(int *x, int a[TERMS][TERMS])
{
    int pos = 0;
    for (int d = 1; d < count; ++d) {
        int left = 0, right = count-1-d, rest = SCALE;
        while (right-left > 1) {
            rest -= 2*x[pos];
            a[left][left+d] = a[right][right+d] = x[pos++];
            ++left;
            --right;
        }
        a[left][left+d] = a[right][right+d] = rest/(1+right-left);
    }
    int sum = 0;
    for (int i = 0; i < count; ++i) {
        int j = count-1-i;
        sum += a[i][i] = x[pos+(i < j ? i : j)];
        for (int t = 0; t < i; ++t)
            a[i][t] = a[t][i];
    }
    return sum;
}

static bool feasible(int *x, int *value)
{
    ++checks;
    int a[TERMS][TERMS], entries[DIM][DIM];
    *value = coefficients(x, a);
    for (int i = 0; i < dim; ++i)
        for (int j = 0; j <= i; ++j) {
            /* At most 36 products, entries at most 36 in modulus,
               coefficients bounded by 5*SCALE on this grid. */
            int sum = 0;
            for (int s = 0; s < count; ++s)
                for (int t = 0; t < count; ++t)
                    sum += a[s][t]*product[s][t][i][j];
            entries[i][j] = sum;
        }
    /* On a zero-magnetisation sector reversing every spin preserves
       each projector and reverses basis order. Use the unnormalised
       sum and difference of paired basis vectors, keeping a possible
       fixed central vector only in the even block. */
    for (int parity = spin_flip ? -1 : 0; parity <= 1; parity += 2) {
        int size = parity ? (dim + (parity > 0))/2 : dim;
        for (int i = 0; i < size; ++i)
            for (int j = 0; j <= i; ++j) {
                int x = entries[i][j];
                if (parity && 2*j < dim-1)
                    x *= 2;
                if (parity && 2*i < dim-1)
                    x += 2*parity*entries[dim-1-i][j];
                mpz_set_si(m[i][j], x);
            }
        if (!psd(size))
            return false;
    }
    return true;
}

/* Find the smallest feasible central coefficient on [0,SCALE].
   Increasing it adds a positive sum of local projectors. */
static void improve(int *x, int len, int *best, int *score)
{
    int low = -1, high = SCALE, value;
    int a[TERMS][TERMS];
    int copies = count % 2 ? 1 : 2;
    x[len-1] = 0;
    int fixed = coefficients(x, a);
    if (fixed >= *score)
        return;
    int cap = (*score-1-fixed)/copies;
    high = high < cap ? high : cap;
    x[len-1] = high;
    if (!feasible(x, &value))
        return;
    while (high-low > 1) {
        x[len-1] = (low+high)/2;
        if (feasible(x, &value))
            high = x[len-1];
        else
            low = x[len-1];
    }
    x[len-1] = high;
    memcpy(best, x, (size_t)len * sizeof *x);
    *score = fixed + copies*high;
}

static void search(int n, int base, int *seed, int len)
{
    prepare(n, base);
    int best[8], trial[8], score = (count+1)*SCALE;
    for (int b = 0; b <= (count == 4 ? SCALE/2 : 0); b += 32) {
        if (count == 4)
            seed[1] = b;
        for (int a = 0; a <= SCALE/2; a += 16) {
            seed[0] = a;
            improve(seed, len, best, &score);
        }
    }
    if (score > count*SCALE)
        exit(EXIT_FAILURE);
    for (int step = 16; step; step /= 2) {
        for (int i = 0; i < len-1; ++i) {
            for (int sign = -1; sign <= 1; sign += 2) {
                memcpy(trial, best, (size_t)len * sizeof *best);
                trial[i] += sign*step;
                if (trial[i] >= 0 && trial[i] <= SCALE)
                    improve(trial, len, best, &score);
            }
        }
    }
    int value;
    if (!feasible(best, &value) || value != score)
        exit(EXIT_FAILURE);
    printf("%s %d %d", base == 3 ? "AKLT" : "MG", n, SCALE);
    for (int i = 0; i < len; ++i)
        printf(" %d", best[i]);
    putchar('\n');
}

int main(void)
{
    generic();
    mpz_inits(previous, tmp, NULL);
    for (int i = 0; i < DIM; ++i)
        for (int j = 0; j <= i; ++j)
            mpz_init(m[i][j]);

    search(5, 3, (int[3]){0}, 3);
    search(6, 2, (int[3]){0}, 3);
    search(7, 2, (int[]){0, 263, 112, 221, 0}, 5);
    search(8, 2, (int[]){0, 266, 172, 300, 75, 148, 0}, 7);
    search(4, 3, (int[2]){0}, 2);
    search(6, 3, (int[]){0, 250, 26, 174, 0}, 5);

    for (int i = 0; i < DIM; ++i)
        for (int j = 0; j <= i; ++j)
            mpz_clear(m[i][j]);
    mpz_clears(previous, tmp, NULL);
    fprintf(stderr, "%u concrete PSD tests\n", checks);
    return 0;
}
